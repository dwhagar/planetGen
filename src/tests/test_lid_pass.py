"""
GEN.2008: the lid a body's air is made on: the ocean is predicted before the air, the regime is drawn on it, and the air is made again once when the real ocean gives another regime.
"""

import types

from planetgen.physics import interior_heat, lid_pass, magnetism
from planetgen.physics import unit_registry as units

EARTH_KG = units.converter("Mearth", "kg")(1.0)


def _body(hydrosphere, regime):
    return types.SimpleNamespace(mass=EARTH_KG, hydrosphere=hydrosphere, lid_regime=regime)


def test_the_mobile_lid_chance_takes_the_ocean_it_is_given_and_the_stored_one_when_none_is():
    body = _body("surface ocean", None)
    assert magnetism.mobile_lid_chance(body, 1.0) == magnetism.MOBILE_LID_CHANCE
    assert magnetism.mobile_lid_chance(body, 1.0, False) == 0.0
    assert magnetism.mobile_lid_chance(_body("dry", None), 1.0, True) == magnetism.MOBILE_LID_CHANCE


def test_no_second_pass_when_the_regime_the_real_ocean_gives_is_the_regime_the_air_was_made_on():
    body = _body("surface ocean", interior_heat.MOBILE)
    assert not lid_pass.needs_second_pass(body, interior_heat.MOBILE, True)


def test_a_second_pass_when_the_regime_changed_and_the_ocean_moved_the_chance():
    body = _body("dry", interior_heat.STAGNANT)
    assert lid_pass.needs_second_pass(body, interior_heat.MOBILE, True)


def test_no_second_pass_when_the_ocean_moved_the_chance_by_nothing():
    small = types.SimpleNamespace(mass=EARTH_KG * 0.1, hydrosphere="dry", lid_regime=interior_heat.STAGNANT)      # under the minimum mass either ocean has chance 0
    assert not lid_pass.needs_second_pass(small, interior_heat.MOBILE, True)


def test_the_count_of_second_passes_goes_up_with_each_logged_one():
    before = lid_pass.count()
    lid_pass.log_second_pass(types.SimpleNamespace(name="x"), True, False, interior_heat.MOBILE, interior_heat.STAGNANT)
    assert lid_pass.count() == before + 1
