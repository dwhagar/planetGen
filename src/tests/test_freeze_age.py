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


def test_a_small_body_stays_hot_longer_than_an_earth_and_starts_its_life_clock_after_the_flat_time():
    """
    No cap (Boss, 2026-12-26): a small body's one-box mantle comes down to its heat pipe only after the time it takes to lose its heat, and its life clock starts then. With the real peridotite
    solidus (Boss, 2026-12-27, GEN.1937) a Mars-sized body freezes at 0.24 Gyr (2.4 times the flat time), no longer after gigayears; the smaller the body the longer the wait.
    """
    mars = ih.freeze_age_gyr(rocky(0.1 * EARTH, 3390.0))
    earth = ih.freeze_age_gyr(rocky(EARTH, 6371.0))
    smaller = ih.freeze_age_gyr(rocky(0.05 * EARTH, 2400.0))
    assert mars > 2.0 * tuning.LIFE_START_AGE_GYR
    assert smaller > mars > 5.0 * earth
    assert life_timeline.start_gyr(0.0, mars) == mars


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
