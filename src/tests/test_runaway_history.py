# tests/test_runaway_history.py

"""
GEN.639: the runaway greenhouse limit depends on the planet's mass (the three [R2447] sets), and a body that was
past the limit while its star was young and bright loses water to the energy-limited escape of its steam, deterministically.
"""

import types

import pytest

from planetgen import tuning
from planetgen.generation import plausibility
from planetgen.generation.config import SystemConfig
from planetgen.generation.planet import Planet
from planetgen.generation.star import Star
from planetgen.physics import constants, hydrosphere, orbits, runaway_history
from planetgen.util import draw
from planetgen.generation.build_record import BuildRecord


def _generate_hydrosphere(body, internal_flux_w_m2):
    """`generate_hydrosphere` after the surface water is drawn, as `planets.calculate_atmospheric_conditions` does."""
    return hydrosphere.generate_hydrosphere(body, internal_flux_w_m2, hydrosphere.draw_surface_water(body) if body.body_type != "g" else 0.0)


EARTH_OCEAN_KG = hydrosphere.EARTH_OCEAN_KG if hasattr(hydrosphere, "EARTH_OCEAN_KG") else 1.4e21
EARTH = (constants.EARTH_MASS_TO_KG, 6371.0)


def _star(mass_sol, luminosity_sol, temperature, age_gy, yerkes="V", log_lx_lbol=None):
    star = types.SimpleNamespace(
        mass=mass_sol * constants.SOLAR_MASS_TO_KG, luminosity=luminosity_sol * constants.SOLAR_LUMINOSITY,
        temperature=temperature, age=age_gy, yerkes_class=yerkes)
    if log_lx_lbol is not None:
        star.log_lx_lbol = log_lx_lbol
    return star


def test_the_one_earth_mass_set_is_the_old_edge():
    for teff in (2800.0, 4000.0, 5780.0, 7200.0):
        assert orbits.runaway_greenhouse_flux(teff, 1.0) == pytest.approx(
            orbits.kopparapu_flux(orbits.KOPPARAPU_RUNAWAY_GREENHOUSE, teff))
    inner, outer = orbits.hz_limits(constants.SOLAR_LUMINOSITY, 5772.0, 1.0)
    assert (inner, outer) == pytest.approx((0.9504, 1.676), abs=2e-3)


def test_a_heavier_planet_keeps_its_water_to_a_higher_flux():
    fluxes = [orbits.runaway_greenhouse_flux(5780.0, mass) for mass in (0.1, 0.3, 1.0, 3.0, 5.0)]
    assert fluxes == sorted(fluxes)
    assert fluxes[0] == pytest.approx(0.99 + 0.0, abs=0.02) and fluxes[-1] == pytest.approx(1.188, abs=0.02)
    # outside the span the nearest set is taken
    assert orbits.runaway_greenhouse_flux(5780.0, 0.01) == orbits.runaway_greenhouse_flux(5780.0, 0.1)
    assert orbits.runaway_greenhouse_flux(5780.0, 50.0) == orbits.runaway_greenhouse_flux(5780.0, 5.0)


def test_the_inner_edge_moves_with_mass_and_the_outer_does_not():
    light = orbits.hz_limits(constants.SOLAR_LUMINOSITY, 5772.0, 0.1)
    heavy = orbits.hz_limits(constants.SOLAR_LUMINOSITY, 5772.0, 5.0)
    assert heavy[0] < light[0]  # a heavier planet keeps its water to a higher flux, so its edge is nearer the star
    assert light[1] == heavy[1]


def test_a_sun_like_star_leaves_the_earth_its_ocean():
    assert runaway_history.loss_kg(_star(1.0, 1.0, 5772.0, 4.6), 1.0, *EARTH) == 0.0


def test_a_planet_well_inside_the_zone_of_a_sun_like_star_loses_oceans():
    # the median Sun leaves saturation at 23 Myr (GEN.493): a Venus-orbit Earth loses about two oceans, the 100 Myr of the earlier table gave seven
    assert runaway_history.loss_kg(_star(1.0, 1.0, 5772.0, 4.6), 0.72, *EARTH) > 1 * EARTH_OCEAN_KG


def test_a_cool_star_dries_the_planets_of_its_present_zone():
    star = _star(0.3, 0.011, 3416.0, 5.0)     # a 0.3 solar mass star on the MIST main sequence at 5 Gy (GEN.652)
    zone = orbits.hz_limits(star.luminosity, star.temperature)
    # GEN.1174: the star is pre-main-sequence for the 130 Myr its radius takes (BHAC15), not MIST's 417, so the middle of the zone loses a fraction of an ocean and its
    # hot edge a few ([R2769]: the habitable zone of a 0.1 to 0.3 solar mass star loses from one to several oceans while the star contracts)
    assert runaway_history.loss_kg(star, zone[0], *EARTH) > 1 * EARTH_OCEAN_KG
    # GEN.2013: the middle of the zone keeps its water since the verdict is the 3D limit of the planet's rotation (a locked planet of a 3,400 K star holds an ocean to 1.5 times the one-dimensional flux, [R2448];
    # a fast one to 1.33 times, [R2605]), where the one-dimensional limit of [R2447] took a fraction of an ocean from it; the hot edge of the zone still loses several
    assert runaway_history.loss_kg(star, zone[1] * 0.5 + zone[0] * 0.5, *EARTH) == 0.0
    assert runaway_history.loss_kg(star, zone[0], *EARTH) < runaway_history.loss_kg(star, zone[0], *EARTH, locked=False) * 1.0000001
    assert runaway_history.loss_kg(star, 1.0, *EARTH) == 0.0


def test_the_loss_grows_as_the_planet_moves_in():
    star = _star(0.3, 0.013, 3400.0, 5.0)
    losses = [runaway_history.loss_kg(star, au, *EARTH) for au in (0.3, 0.2, 0.15, 0.1)]
    assert losses == sorted(losses) and losses[0] < losses[-1]


def test_a_heavier_planet_loses_less_of_its_water_fraction():
    star = _star(0.3, 0.013, 3400.0, 5.0)
    small = runaway_history.loss_kg(star, 0.12, 0.5 * constants.EARTH_MASS_TO_KG, 5000.0) / (0.5 * constants.EARTH_MASS_TO_KG)
    big = runaway_history.loss_kg(star, 0.12, 4.0 * constants.EARTH_MASS_TO_KG, 9500.0) / (4.0 * constants.EARTH_MASS_TO_KG)
    assert 0.0 < big < small


def test_no_loss_where_the_past_is_not_followed():
    young = _star(0.3, 0.013, 3400.0, tuning.RUNAWAY_HISTORY_START_YR / 1e9 / 2)
    assert runaway_history.loss_kg(young, 0.1, *EARTH) == 0.0
    giant = _star(1.0, 100.0, 4500.0, 10.0, yerkes="III")
    assert runaway_history.loss_kg(giant, 0.5, *EARTH) == 0.0
    assert runaway_history.loss_kg(_star(0.3, 0.013, 3400.0, 5.0), None, *EARTH) == 0.0
    assert runaway_history.loss_kg(_star(12.0, 1e4, 30000.0, 0.01), 0.1, *EARTH) == 0.0


def test_the_loss_is_deterministic_and_follows_the_stars_own_activity():
    import math
    star = _star(0.3, 0.013, 3400.0, 5.0)
    assert runaway_history.loss_kg(star, 0.05, *EARTH) == runaway_history.loss_kg(star, 0.05, *EARTH)
    activity = runaway_history.activity
    t_sat, decay = activity.saturation_age_gy(0.3), activity.decay_exponent(0.3)
    nominal = activity.lx_lbol_at(5.0, activity.saturated_lx_lbol(0.3), t_sat, decay)
    # at 0.05 AU the planet is past the limit the whole time (GEN.2013: at 0.1 AU the 3D limit of a locked planet is under the light only while the star is saturated), so the decaying activity after saturation counts
    quiet = _star(0.3, 0.013, 3400.0, 5.0, log_lx_lbol=math.log10(nominal) - 0.7)
    loud = _star(0.3, 0.013, 3400.0, 5.0, log_lx_lbol=math.log10(nominal) + 0.7)
    assert (runaway_history.loss_kg(quiet, 0.05, *EARTH) < runaway_history.loss_kg(star, 0.05, *EARTH)
            < runaway_history.loss_kg(loud, 0.05, *EARTH))


def _planet(star_type, mass_earth, seed):
    cfg = SystemConfig()
    cfg.STAR_TYPE = star_type
    with draw.bound(1):
        star = Star(cfg)
    with draw.bound(seed):
        planet = Planet(cfg, star, star.habitable_zone, plausibility.distance_for_zone(star, "e"),
                        mass=mass_earth * constants.EARTH_MASS_TO_KG, zone_override="e", moon_count=0)
    return star, planet


def test_the_surface_water_a_planet_keeps_is_what_its_class_gave_less_what_it_lost(monkeypatch):
    lost_any = False
    for seed in range(6):
        _, sunlike = _planet("G2V", 1.0, seed)
        with monkeypatch.context() as patch:
            patch.setattr(hydrosphere.runaway_history, "loss_kg", lambda *args, **kwargs: 0.0)
            _, sunlike_untouched = _planet("G2V", 1.0, seed)
        assert sunlike.ocean_fraction == sunlike_untouched.ocean_fraction  # the Sun-like zone loses nothing
        _, cool = _planet("M5V", 1.0, seed)      # GEN.1174: an M3V habitable zone now loses too little to show in all six draws; an M5V one does
        with monkeypatch.context() as patch:
            patch.setattr(hydrosphere.runaway_history, "loss_kg", lambda *args, **kwargs: 0.0)
            _, untouched = _planet("M5V", 1.0, seed)      # GEN.1174: an M3V habitable zone now loses too little to show in all six draws; an M5V one does
        assert cool.water_mass_fraction == untouched.water_mass_fraction  # the bulk water of the composition stays
        assert cool.ocean_fraction <= untouched.ocean_fraction  # the escape takes surface water, never makes it
        # the cover is 1.0 on a world that holds many oceans, so the loss shows in the surface water itself (TEST.504)
        with draw.bound(seed):
            surface = hydrosphere.draw_surface_water(cool)
        with monkeypatch.context() as patch, draw.bound(seed):                    # the same buffer draw with and without the loss
            patch.setattr(hydrosphere.runaway_history, "loss_kg", lambda *args, **kwargs: 0.0)
            surface_untouched = hydrosphere.draw_surface_water(cool)
        assert surface <= surface_untouched
        lost_any = lost_any or surface < surface_untouched
    assert lost_any  # the zone of a 0.15 solar-mass star lost some of its surface water while the star was young


def test_the_loss_comes_off_the_surface_first_and_the_mantle_gives_part_back(monkeypatch):
    class Body:
        body_type = "r"
        planet_class = "M"
        mass = constants.EARTH_MASS_TO_KG
        radius = 6371.0
        gravity = 1.0
        surface_temperature = 288.0
        atmospheric_pressure = 101325.0
        water_mass_fraction = 1e-3
        rock_mass_fraction = 0.67      # GEN.1365: the most water the mantle stores comes from its mass, radius and rock; an Earth's holds the whole 1e-3, so the partition decides
        star = None
        build = BuildRecord()

    monkeypatch.setattr(hydrosphere, "surface_water_fraction", lambda water, *args, **kwargs: water / 2.0)  # the partition fixed at half (GEN.1574 made it a pressure law; this test is of the loss)
    monkeypatch.setattr(hydrosphere.runaway_history, "loss_kg", lambda *args, **kwargs: 2e-4 * Body.mass)
    layers = []
    real = hydrosphere.water_layer_depth_km
    monkeypatch.setattr(hydrosphere, "water_layer_depth_km", lambda mass, radius, fraction: layers.append(fraction) or real(mass, radius, fraction))
    body = Body()
    _generate_hydrosphere(body, 0.08)
    # 1e-3 in all, half of it at the surface: the loss of 2e-4 is the surface's, and the mantle's 5e-4 gives back
    # its share (0.3, at most the loss), so 5e-4 - 2e-4 + 1.5e-4 = 4.5e-4 lies at the surface; the bulk water is the composition's and stays
    assert layers[0] == pytest.approx(5e-4 - 2e-4 + min(2e-4, tuning.MANTLE_OUTGAS_SHARE * 5e-4))
    assert body.water_mass_fraction == 1e-3


def test_the_water_loss_efficiency_is_the_atmosphere_escape_efficiency():
    """Boss, 2026-11-07: the water-loss history and the atmosphere's escape take the same share of the XUV."""
    from planetgen.physics import thermosphere
    assert tuning.ENERGY_LIMITED_EFFICIENCY == thermosphere.ENERGY_LIMITED_EFFICIENCY


def test_the_verdict_is_the_one_dimensional_limit_times_the_factor_of_the_rotation():
    """GEN.2013: fast rotators 1.33 ([R2605]: 375 W/m2 absorbed against the saturated column's 282), locked planets of stars of 3,700 K and up 2.0 ([R5399]: 2.23 against 1.21 of the Sun's flux), locked planets of cooler
    stars 1.5 ([R2448]: up to 25 percent lower); the habitable zone's own edge is still the one-dimensional limit."""
    one_d = orbits.runaway_greenhouse_flux(5772.0, 1.0)
    assert orbits.runaway_limit_flux(5772.0, 1.0) == pytest.approx(1.33 * one_d)
    assert orbits.runaway_limit_flux(5772.0, 1.0, locked=True) == pytest.approx(2.0 * one_d)
    cool = orbits.runaway_greenhouse_flux(3400.0, 1.0)
    assert orbits.runaway_limit_flux(3400.0, 1.0, locked=True) == pytest.approx(1.5 * cool)
    assert orbits.runaway_limit_flux(3400.0, 1.0) == pytest.approx(1.33 * cool)
    assert 1.1 <= orbits.RUNAWAY_3D_FACTOR_FAST <= orbits.RUNAWAY_3D_FACTOR_LOCKED_COOL <= orbits.RUNAWAY_3D_FACTOR_LOCKED <= 2.0
    inner, _ = orbits.hz_limits(constants.SOLAR_LUMINOSITY, 5772.0, 1.0)
    assert inner == pytest.approx(0.9504, abs=2e-3)


def test_the_fast_rotator_verdict_is_the_threshold_the_column_runs_away_at():
    """GEN.2013, no double count: the fast-rotator factor and the humidity of `radiative_convective` (GEN.2044) are the one number of [R2605]. An Earth-like planet (albedo 0.3) at the verdict's flux absorbs about 350 W/m2,
    inside the 330 to 400 of the column's own hot-ocean runaway (`test_a_world_past_the_three_dimensional_runaway_threshold_holds_no_cool_ocean`); the column's humidity carries the 3D result, the factor only says where to
    ask, and nothing multiplies one by the other."""
    absorbed = orbits.runaway_limit_flux(5772.0, 1.0) * tuning.RUNAWAY_FLUX_REFERENCE_W_M2 * (1.0 - 0.3) / 4.0
    assert 330.0 < absorbed < 400.0


def test_a_body_still_past_its_limit_at_its_age_has_the_mantle_return_stripped_by_the_escape_left(monkeypatch):
    """GEN.2013: the water volcanism returns is exposed to the escape that is left after the first reservoir is gone, while the body is still in the runaway at its age; a body whose runaway ended keeps it."""
    mass = 1.0e25
    body = types.SimpleNamespace(water_mass_fraction=0.05, mass=mass, radius=7000.0, rock_mass_fraction=0.5, star=None, build=BuildRecord())
    monkeypatch.setattr(hydrosphere, "surface_water_fraction", lambda *args: 0.01)
    monkeypatch.setattr(hydrosphere.runaway_history, "body_locked", lambda planet: False)

    def losing(trace_tail):
        def loss(star, distance, mass_kg, radius_km, trace=None, locked=None):
            trace.extend([(1.0e9, 0.01 * mass), trace_tail])
            return 0.03 * mass
        return loss

    monkeypatch.setattr(hydrosphere.runaway_history, "loss_kg", losing((2.0e9, 0.03 * mass)))      # still losing at the end
    assert hydrosphere.draw_surface_water(body) == pytest.approx(0.0, abs=1e-12)
    assert body.build.first_surface_w == 0.01
    monkeypatch.setattr(hydrosphere.runaway_history, "loss_kg", losing((2.0e9, 0.01 * mass)))      # the runaway ended with the first step: the potential is the first reservoir alone
    assert hydrosphere.draw_surface_water(body) == pytest.approx(0.01)


def test_the_water_of_an_age_is_the_first_reservoir_less_what_escape_had_stripped_and_never_under_the_final_water(monkeypatch):
    """GEN.2014: `air_history._with_water_of_age` read the uncapped escape potential and gave the whole bulk water at every anchor but the last; it gives `max(final, first - lost(t))`."""
    from planetgen.physics import air_history

    mass = 1.0e25
    body = types.SimpleNamespace(water_mass_fraction=0.05, mass=mass, radius=7000.0, star=None, build=BuildRecord(first_surface_w=0.01))
    monkeypatch.setattr(air_history.runaway_history, "loss_kg", lambda *args, trace=None, **kwargs: trace.extend([(0.5e9, 0.004 * mass), (1.0e9, 0.009 * mass), (4.0e9, 3.0 * mass)]))
    monkeypatch.setattr(air_history.surface_air, "setting_with_water", lambda aged, planet, surface_w, lost: (surface_w, lost))
    aged = types.SimpleNamespace(giant=False, water_kg=0.002 * mass)
    assert air_history._with_water_of_age(aged, body, 0.5) == pytest.approx((0.006, True))
    assert air_history._with_water_of_age(aged, body, 1.0)[0] == pytest.approx(0.002)      # 0.01 less 0.009 is 0.001: not under the final 0.002
    body.build.first_surface_w = None
    assert air_history._with_water_of_age(aged, body, 0.5) is aged
