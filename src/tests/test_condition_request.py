# tests/test_condition_request.py

"""GEN.688: a request for a planet is a list of conditions, never a class letter (`generation/condition_request.py`)."""

import pytest

from planetgen.generation import condition_request as cr
from planetgen.generation.config import SystemConfig
from planetgen.generation.system import StarSystem
from planetgen.physics import class_fit
from planetgen.util import draw


def test_the_text_a_person_types_is_read_by_one_parser():
    assert cr.parse("mass_earth>=1, mass_earth<10") == ({"quantity": "mass_earth", "min": 1.0}, {"quantity": "mass_earth", "lt": 10.0})
    assert cr.parse("hydrosphere=surface ocean; share_o2>=10%") == ({"quantity": "hydrosphere", "equals": "surface ocean"}, {"quantity": "share_o2", "min": 0.1})
    assert cr.parse("body_type=t") == ({"quantity": "body_type", "equals": "t"},)


@pytest.mark.parametrize("text, word", [("", "at least one"), ("bogus>=1", "not a quantity"), ("mass_earth ~ 1", "cannot read"), ("mass_earth>=heavy", "needs a number"),
                                        ("mass_earth>=1,", None), ("mass_earth", "cannot read")])
def test_text_that_is_not_a_request_is_refused_in_words(text, word):
    if word is None:
        assert cr.parse(text) == ({"quantity": "mass_earth", "min": 1.0},)
        return
    with pytest.raises(cr.ConditionError, match=word):
        cr.parse(text)


def test_conditions_that_are_not_conditions_are_refused():
    for bad in ([], (), "mass_earth>=1", [{"quantity": "mass_earth"}], [{"quantity": "mass_earth", "min": 1, "lt": 2}], [{"min": 1}], [5],
                [{"quantity": "mass_earth", "min": "heavy"}], [{"quantity": "mass_earth", "min": True}], [{"quantity": "bogus", "min": 1}],
                [{"quantity": 5, "min": 1}], [{"quantity": ["mass_earth"], "min": 1}]):     # GEN.2055: a quantity that is not text
        with pytest.raises(cr.ConditionError):
            cr.checked(bad)
    assert isinstance(cr.ConditionError("x"), ValueError)


@pytest.mark.parametrize("letter", class_fit.LETTERS)
def test_a_class_letter_is_typed_as_the_conditions_of_its_row(letter):
    conditions = cr.conditions_of_class(letter.lower())
    assert conditions == cr.checked(conditions)
    assert cr.parse(cr.request_text(conditions)) == conditions       # the one parser reads what the one writer wrote
    cls = next(row for row in class_fit.CLASSES if row.letter == letter)
    assert conditions[0] == {"quantity": "body_type", "equals": cls.kind}
    assert all(dict(condition) in conditions for condition in cls.when)
    assert cr.words(conditions)


def test_the_air_gate_of_a_class_is_a_condition():
    assert {"quantity": "pressure_pa", "min": class_fit.GATE_PRESSURE_PA} in cr.conditions_of_class("M")
    assert {"quantity": "pressure_pa", "lt": class_fit.GATE_PRESSURE_PA} in cr.conditions_of_class("D")
    assert not any(condition["quantity"] == "pressure_pa" and condition.get("min") == class_fit.GATE_PRESSURE_PA for condition in cr.conditions_of_class("X"))
    assert cr.conditions_of_class("T") == cr.conditions_of_class("T", kind="g")
    with pytest.raises(cr.ConditionError, match="has no row of kind"):      # GEN.1939: a gas dwarf is a body with a real envelope, so class T has its giant row alone
        cr.conditions_of_class("T", kind="t")
    for bad in ("1", "", "AB", None):
        with pytest.raises(cr.ConditionError, match="not a planet class"):
            cr.conditions_of_class(bad)


def test_a_slot_names_conditions_and_never_a_letter():
    assert cr.slot_conditions({"type": "asteroid_belt"}) == () and cr.slot_conditions(None) == ()
    assert cr.slot_conditions({"type": "planet", "conditions": "mass_earth>=1"}) == ({"quantity": "mass_earth", "min": 1.0},)
    assert cr.slot_conditions({"type": "planet", "conditions": [{"quantity": "mass_earth", "lt": 2}]}) == ({"quantity": "mass_earth", "lt": 2},)
    with pytest.raises(cr.ConditionError, match='"conditions"'):
        cr.slot_conditions({"type": "planet", "planet_class": "M"})
    with pytest.raises(cr.ConditionError, match='"conditions"'):
        cr.slot_conditions({"type": "planet", "planet_class": None})


def test_a_body_is_judged_on_the_conditions_it_finished_with():
    draw.set_run_seed(4)
    config = SystemConfig()
    config.STAR_TYPE = "G2V"
    config.NUM_ORBITS = 4
    system = StarSystem(system_config=config)
    bodies = [planet for planet in system.primary.orbiters if planet.body_type != "a"]
    assert bodies
    for body in bodies:
        mass = class_fit.found_of(body)["mass_earth"]
        assert cr.meets(body, cr.checked([{"quantity": "mass_earth", "min": mass * 0.999}, {"quantity": "mass_earth", "lt": mass * 1.001}]))
        assert not cr.meets(body, cr.checked([{"quantity": "mass_earth", "min": mass * 2.0}]))
        assert not cr.meets(body, cr.checked([{"quantity": "body_type", "equals": "not a kind"}]))
        if body.class_match == 1.0:      # a body that fits its class on every condition meets that class's conditions as a request
            assert cr.meets(body, cr.conditions_of_class(body.planet_class, kind=body.body_type))


def test_a_request_that_nothing_can_meet_is_reported_unmet_and_the_system_is_made():
    config = SystemConfig()
    config.STAR_TYPE = "G2V"
    config.CONDITIONS = cr.checked([{"quantity": "mass_earth", "min": 1.0e9}])
    with draw.bound(draw.Stream(3)):
        system = StarSystem(system_config=config)
    assert system.primary.orbiters and len(system.unmet_requirements) == 1
    assert system.unmet_requirements[0].startswith("a planet that meets ")


def test_a_phase_quantity_of_no_family_is_refused_by_name_and_a_real_family_is_accepted():
    """GEN.2057: `phase_<anything>` used to be accepted as a request and never met."""
    from planetgen.physics import phase_gate
    for family in phase_gate.FAMILIES:
        assert cr.checked([{"quantity": f"phase_{family}", "equals": 1.0}])
    with pytest.raises(cr.ConditionError, match="not a quantity a request can name"):
        cr.checked([{"quantity": "phase_unobtainium", "equals": 1.0}])
