"""The CONDITIONS switch and the class sample built on it (GEN.791, GEN.688, generation/class_sample.py)."""

import pytest

from planetgen.generation import class_sample, condition_request
from planetgen.generation.config import SystemConfig
from planetgen.generation.system import StarSystem
from planetgen.util import draw


def forced_system(letter, seed, star_type=None):
    config = SystemConfig()
    config.CONDITIONS = condition_request.conditions_of_class(letter)
    if star_type:
        config.STAR_TYPE = star_type
    with draw.bound(draw.Stream(seed)):
        return StarSystem(system_config=config)


def test_the_switch_is_off_by_default():
    assert SystemConfig().CONDITIONS is None
    assert "CONDITIONS" not in SystemConfig().to_dict()


@pytest.mark.parametrize("letter", ["E", "V", "N"])
def test_a_requested_rare_class_is_held_or_reported_unmet(letter):
    conditions = condition_request.conditions_of_class(letter)
    for seed in range(1, 7):
        system = forced_system(letter, seed)
        held = any(condition_request.meets(planet, conditions) for planet in system.primary.orbiters if planet.body_type != "a")
        assert held != bool(system.unmet_requirements)       # a request only raises the odds: one that was reached holds the planet and one that was not says so


@pytest.mark.parametrize("letter", ["O", "T", "K", "L", "F", "P", "G"])
def test_a_class_the_conditions_hardly_give_is_met_or_reported_unmet(letter):
    conditions = condition_request.conditions_of_class(letter)
    # GEN.646: the class is derived from the finished body, so an ocean world (O), a gas dwarf (T: until the envelope law GEN.822), a temperate thin-air world (K), a marginal thick-air world (L) or a reducing world (F) (GEN.1142: the cold ones are E and P now, and
    # a body that keeps under 3 kPa at 273 to 320 K is rare; P and G are derived the same way and 24 seeds do not always draw them) is not reachable by a request at most places; the system says so and never claims a class it does not hold.
    for seed in range(1, 3):
        system = forced_system(letter, seed)
        held = any(condition_request.meets(planet, conditions) for planet in system.primary.orbiters if planet.body_type != "a")
        assert held != bool(system.unmet_requirements)


def test_a_class_the_star_cannot_give_is_reported_unmet():
    system = forced_system("M", 1, star_type="O5V")
    assert len(system.unmet_requirements) == 1 and system.unmet_requirements[0].startswith("a planet that meets ")


def test_the_switch_refuses_slots_and_conditions_that_are_not_conditions():
    config = SystemConfig()
    config.CONDITIONS = condition_request.conditions_of_class("M")
    config.SLOTS = [{"type": "planet"}]
    with pytest.raises(ValueError, match="SLOTS"), draw.bound(draw.Stream(1)):
        StarSystem(system_config=config)
    config = SystemConfig()
    config.CONDITIONS = [{"quantity": "not_a_quantity", "min": 1.0}]
    with pytest.raises(ValueError, match="not a quantity"), draw.bound(draw.Stream(1)):
        StarSystem(system_config=config)
    with pytest.raises(condition_request.ConditionError, match="not a planet class"):
        condition_request.conditions_of_class("1")      # every letter A to Z is a class now, so the unknown one is not a letter


def test_fill_reaches_the_count_and_is_repeatable():
    letters = ["J", "D"]       # a request only raises the odds, so the classes the disk makes often are the ones a few tries reach
    systems, counts, short = class_sample.fill(per_class=2, seed=5, letters=letters)
    assert not short
    assert all(counts[letter] >= 2 for letter in letters)
    again, again_counts, _short = class_sample.fill(per_class=2, seed=5, letters=letters)
    assert [system.name for system in systems] == [system.name for system in again]
    assert counts == again_counts


def test_fill_counts_the_systems_it_is_given_and_reports_a_class_it_cannot_reach():
    systems, counts, _short = class_sample.fill(per_class=1, seed=2, letters=["J"])
    more, more_counts, short = class_sample.fill(per_class=counts["J"], seed=9, letters=["J"], systems=systems)
    assert len(more) == len(systems) and not short
    _none, _counts, short = class_sample.fill(per_class=1, seed=1, letters=["O"], tries_per_body=0)
    assert short == ["O"]
