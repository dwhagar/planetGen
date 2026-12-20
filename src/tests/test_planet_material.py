"""GEN.2076: the Planet Material setting scales the solids of a star's disk and nothing else."""
import pytest

from planetgen import tuning
from planetgen.galaxy import dials
from planetgen.physics import constants, planet_architecture, planet_mass
from planetgen.util import draw


def test_the_factor_is_the_base_to_the_setting():
    assert planet_mass.material_scale(None) == 1.0
    assert planet_mass.material_scale(0.0) == 1.0
    assert planet_mass.material_scale(1.0) == pytest.approx(tuning.PLANET_MATERIAL_FACTOR_BASE)
    assert planet_mass.material_scale(-1.0) == pytest.approx(1.0 / tuning.PLANET_MATERIAL_FACTOR_BASE)
    assert planet_mass.material_scale(10.0) == pytest.approx(tuning.PLANET_MATERIAL_FACTOR_BASE ** 10)


def test_the_lever_is_a_whole_step_slider_from_minus_ten_to_ten_in_the_census_section_resting_at_zero():
    row = dials.lever("disk_material")
    assert (row.dial, row.label, row.minimum, row.maximum, row.step, row.auto_value) == ("census", "Planet Material", -10.0, 10.0, 1.0, 0.0)


def _built(material):
    return planet_architecture.build(constants.SOLAR_MASS_TO_KG, 2.7, 1.0, 0.0, 30.0, stream=draw.Stream("material:7"), material=material)


def test_a_setting_of_zero_is_the_disk_as_it_was():
    assert _built(1.0) == planet_architecture.build(constants.SOLAR_MASS_TO_KG, 2.7, 1.0, 0.0, 30.0, stream=draw.Stream("material:7"))


def test_the_factor_multiplies_the_disk_scatter_and_the_draws_stay_the_same():
    plain, heavy = _built(1.0), _built(2.0)
    assert heavy.disk_scatter == pytest.approx(2.0 * plain.disk_scatter)
    assert heavy.separation == pytest.approx(plain.separation)


def test_the_inner_system_scale_goes_with_the_factor_to_the_isolation_mass_power():
    plain = planet_architecture.inner_chain(constants.SOLAR_MASS_TO_KG, 1.0, 0.0, stream=draw.Stream("inner:3"), force=True, limit_au=1.0)
    heavy = planet_architecture.inner_chain(constants.SOLAR_MASS_TO_KG, 1.0, 0.0, stream=draw.Stream("inner:3"), force=True, limit_au=1.0, material=2.0)
    assert heavy[0][0] == pytest.approx(plain[0][0])        # the first planet sits where it did; the spacing after it is in mutual Hill radii, which go with the masses
    assert heavy[0][1] == pytest.approx(plain[0][1] * 2.0 ** tuning.INNER_PLANET_MASS_MATERIAL_EXPONENT)       # the same draws, so the first planet's mass is exactly the factor's power
