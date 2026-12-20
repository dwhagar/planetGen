"""
Rogue planet surface conditions (`rogueSurface`, schema v48): with no
star, a rogue's surface is set by its own heat. Checks Boss's worked
numbers (Earth-like rogue ~35 K, ~12 km ice lid, Jupiter-mass rogue
~99 K / 130-170 K at 1 bar, Stevenson's warm envelope base), every
regime, storage and the v48 back-fill.
"""

import math
import random
import re

import pytest

from planetgen.db import store
from planetgen.physics import constants, hydrosphere, interior_heat, radiogenic, substellar_ceiling
from planetgen import tuning
from planetgen.physics import rogue_surface as rs
from planetgen.generation.config import SystemConfig
from planetgen.generation.phenomena.rogue import RoguePlanet

from planetgen.web.app import create_app  # noqa: E402
from planetgen.api.config import Config  # noqa: E402
from planetgen.web import system_pages  # noqa: E402
from tests import render_support

EARTH = constants.EARTH_MASS_TO_KG
JUPITER = constants.JUPITER_MASS_TO_KG


def test_earth_like_rogue_matches_boss_numbers():
    k, th, u = radiogenic.BULK_SILICATE_EARTH
    earth = radiogenic.Content(k * radiogenic.formation_mix("K")[1], th * radiogenic.formation_mix("Th")[1],
                               u * radiogenic.formation_mix("U")[1], radiogenic.SOLAR_AL26_RATIO)
    rock = radiogenic.Rock(0.675, 0.325, 0.0, radiogenic.BULK_SILICATE_EARTH_AL_MASS_FRACTION)
    flux = interior_heat.heat_flow(earth, interior_heat.Interior(1e12, 250.0), EARTH, 6371, 4.568, rock).flux_w_m2
    # a stagnant lid gives less than the Earth's 0.082 to 0.092 W/m2 (GEN.699); the Earth's own flux is Boss's number
    assert 0.05 <= flux <= 0.1
    assert rs.effective_temperature_k(0.0858) == pytest.approx(35.5, abs=1.0)
    # D = (A / F) ln(273 / 35) ~ 11.6 km at 0.1 W/m^2.
    assert hydrosphere.ice_shell_thickness_km(0.1, 35.0) == pytest.approx(11.6, abs=0.2)


def test_no_heat_means_the_cmb_temperature():
    assert rs.effective_temperature_k(0.0) == pytest.approx(constants.COSMIC_BACKGROUND_TEMPERATURE_K)


def test_jupiter_mass_rogue_is_near_jupiter_without_jupiter_being_an_input():
    """GEN.1982: the heat is the evolution models' (`giant_cooling`), Jupiter's measured 5.4 W/m2 (T_int 99 K) a check only. The models
    leave out the helium's rain (`giant_heat`), so the contraction heat is a third to a half under the measured."""
    flux = rs.giant_internal_flux_w_m2(JUPITER, constants.JUPITER_RADIUS_KM, 4.5)
    assert 2.5 < flux < 5.4
    t_eff = rs.effective_temperature_k(flux)
    assert 80 < t_eff < 99
    gravity = rs.surface_gravity_m_s2(JUPITER, constants.JUPITER_RADIUS_KM)
    assert 110 <= rs.giant_temperature_at_k(t_eff, gravity, 1e5) <= 170


def test_giants_cool_with_age_and_heavier_ones_are_hotter():
    for mass in (0.1, 1.0, 5.0, 13.0, 40.0, 80.0):
        temps = [rs.effective_temperature_k(rs.giant_internal_flux_w_m2(mass * JUPITER, 70000, t))
                 for t in (0.5, 2.0, 8.0)]
        assert temps == sorted(temps, reverse=True)
    by_mass = [rs.effective_temperature_k(rs.giant_internal_flux_w_m2(m * JUPITER, 70000, 4.5))
               for m in (0.06, 0.3, 1.0, 5.0, 13.0, 30.0, 80.0)]
    assert by_mass == sorted(by_mass)
    hottest = rs.effective_temperature_k(rs.giant_internal_flux_w_m2(80 * JUPITER, 55000, 0.1))
    assert hottest <= substellar_ceiling.HOTTEST_K + 1e-6
    old = rs.effective_temperature_k(rs.giant_internal_flux_w_m2(73 * JUPITER, 60000, 5.0))        # just under the hydrogen-burning limit
    assert old <= substellar_ceiling.ceiling_k(5.0) + 1e-6


def test_stevenson_envelope_warms_the_ground():
    """30 K at 0.1 bar, down a gamma = 1.4 adiabat to 1,000 bar: ~417 K (the profile below a giant's photosphere)."""
    assert rs.adiabat_temperature_k(30.0, 1e4, 1e8) == pytest.approx(417, abs=2)
    assert rs.adiabat_temperature_k(30.0, 1e4, 1e7) > 200


def test_a_brown_dwarfs_conditions_are_consistent():
    for seed in range(100):
        rng = random.Random(seed)
        mass = rng.uniform(13, 80) * JUPITER
        c = rs.rogue_surface_conditions(mass, 60000, rng=rng)
        assert c["surface_regime"] == "brown-dwarf" and c["surface_regime"] in rs.SURFACE_REGIMES
        lo, hi = tuning.ROGUE_PLANET_AGE_RANGE_GY
        assert lo <= c["age_gy"] <= hi
        assert c["internal_heat_flux_w_m2"] > 0
        assert c["surface_temperature_k"] >= constants.COSMIC_BACKGROUND_TEMPERATURE_K and math.isfinite(c["surface_temperature_k"])
        assert c["surface_pressure_pa"] == 1e5 and c["has_internal_heat"] and not c["has_liquid_water"]
        assert c["ice_shell_thickness_km"] is None and c["ocean_depth_km"] is None


def test_seeded_conditions_repeat():
    a = rs.rogue_surface_conditions(40 * JUPITER, 60000, rng=random.Random("Wanderer"))
    b = rs.rogue_surface_conditions(40 * JUPITER, 60000, rng=random.Random("Wanderer"))
    assert a == b


def test_a_brown_dwarf_carries_and_describes_its_surface():
    planet = RoguePlanet(SystemConfig())
    text = render_support.prose_text(render_support.phenomenon_section(planet))
    assert "only heat is its own" in text
    data = planet.to_dict()
    for field in rs.ROGUE_SURFACE_FIELDS:
        assert field in data


def test_phenomenon_page_rows():
    class _Config(Config):
        TESTING = True
        SECRET_KEY = "test"

    detail = {"planet_type": "g", "age_gy": 4.5, "internal_heat_flux_w_m2": 87.0, "effective_temperature_k": 620.0,
              "surface_regime": "brown-dwarf", "surface_temperature_k": 820.0, "surface_pressure_pa": 1e5,
              "has_internal_heat": 1}
    with create_app(_Config).test_request_context("/"):
        fields = {label: re.sub(r"<[^>]*>", "", str(text)) for label, text, _url in system_pages.phenomenon_fields("rogue_planet", detail)}
    assert fields["Surface"] == "No solid surface (1 bar level)"
    assert fields["Internal Heat Flow"] == "87 W/m²"
    assert fields["Geologically Active"] == "Yes"


def test_columns_follow_the_fields():
    assert tuple(column for column, _kind in store.ROGUE_SURFACE_COLUMNS) == rs.ROGUE_SURFACE_FIELDS


