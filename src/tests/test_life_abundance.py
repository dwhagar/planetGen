"""GEN.2074: the Life Abundance setting scales the energy a world's life has and the pace of its steps, and nothing else."""
import pytest

from planetgen import tuning
from planetgen.galaxy import dials
from planetgen.physics import life_classes


def test_the_factor_is_the_base_to_the_setting():
    assert life_classes.energy_scale({}) == 1.0
    assert life_classes.energy_scale({"life_energy_setting": 0.0}) == 1.0
    assert life_classes.energy_scale({"life_energy_setting": 1.0}) == pytest.approx(tuning.LIFE_ENERGY_FACTOR_BASE)
    assert life_classes.energy_scale({"life_energy_setting": -1.0}) == pytest.approx(1.0 / tuning.LIFE_ENERGY_FACTOR_BASE)


def test_the_lever_is_a_tenth_step_slider_in_the_census_section():
    row = dials.lever("life_energy")
    assert (row.dial, row.label, row.minimum, row.maximum, row.step) == ("census", "Life Abundance", -1.0, 1.0, 0.1)
    assert row.auto_value == tuning.LIFE_ENERGY_DEFAULT
