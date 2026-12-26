"""
The age at which the magma ocean of a rocky body has frozen (GEN.2145, age fix E; `interior_heat.freeze_age_gyr`): where the life clock starts its wait for the first step.
"""

import types

import pytest

from planetgen import tuning
from planetgen.physics import constants, interior_heat as ih, life_timeline, star_age
from tests.tide_support import rocky

EARTH = constants.EARTH_MASS_TO_KG


def test_the_freeze_is_the_age_the_mantle_comes_down_to_the_heat_pipe():
    body = rocky(EARTH, 6371.0)
    frozen = ih.freeze_age_gyr(body)
    heat_pipe = ih.mantle_of(body.mass, body.radius, ih.radiogenic.rock_of(body)).heat_pipe_k
    assert ih.FREEZE_SEARCH_FLOOR_GY < frozen < star_age.of_body(body, "a test")
    assert ih.heat_at(body, frozen * 0.99).mantle_temperature_k > heat_pipe > ih.heat_at(body, frozen * 1.01).mantle_temperature_k


def test_a_small_body_that_stays_hot_for_gigayears_waits_that_long_to_start_its_life_clock():
    """No cap (Boss, 2026-12-26): the one-box mantle of a Mars-sized body is under its heat pipe only after gigayears, and its life clock starts then."""
    small = ih.freeze_age_gyr(rocky(0.1 * EARTH, 3390.0))
    assert small > 10.0 * tuning.LIFE_START_AGE_GYR
    assert life_timeline.start_gyr(0.0, small) == small


def test_a_body_with_no_interior_history_has_none_and_the_life_clock_keeps_the_flat_time():
    giant = types.SimpleNamespace(mass=1.9e27, radius=71492.0, body_type="g", star=types.SimpleNamespace(age=4.5))
    assert ih.freeze_age_gyr(giant) is None
    assert life_timeline.start_gyr(0.0, None) == tuning.LIFE_START_AGE_GYR


def test_the_life_clock_starts_when_the_body_is_whole_and_its_ocean_has_frozen():
    assert life_timeline.start_gyr(6.0e7, 0.02) == pytest.approx(0.06 + 0.02)
    assert life_timeline.start_gyr(0.0, 0.0) == 0.0


def test_a_body_still_molten_at_its_age_never_freezes_before_it():
    young = rocky(EARTH, 6371.0, age_gy=1.0e-3)
    assert ih.freeze_age_gyr(young) == pytest.approx(star_age.of_body(young, "a test"))
