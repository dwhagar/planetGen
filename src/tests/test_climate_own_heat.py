# tests/test_climate_own_heat.py

"""
GEN.1932: the heat a solid body carries out (its interior's and its tides') is in the balance that gives its surface temperature,
`sigma T_s^4 = ((1 - A) S / 4 + F)(1 + G)`, and the record of the temperature keeps it (`climate_heat_flux_w_m2`, `physics/climate_draws.py`). Before, the heat was added
only for a body with no star, so a small body far from a dim star was stored on the 2.725 K floor while it carried milliwatts out, and two readers were wrong for a body
with no star:

* GEN.1945: a body with surface water and no air took the ice law's answer from the starlight alone, so with no star it was stored at 2.725 K whatever heat it had;
* GEN.1946: the temperature map read the stored temperature as the work of a starlight (`temperature_coverage.starlight_w_m2`), so a body with no star was given a
  day side.

These tests hold the readers of the record; `test_climate_draws.py` holds the formulas and the stored numbers of generated planets.
"""

import types

import numpy as np
import pytest

from planetgen.generation.build_record import BuildRecord
from planetgen.physics import air_final, climate_branches, climate_draws, constants, mixture_subject, surface_air, temperature_coverage

SIGMA = constants.STEFAN_BOLTZMANN_CONSTANT
FLOOR_K = constants.COSMIC_BACKGROUND_TEMPERATURE_K


def _row(albedo, factor, light, heat, **more):
    """The columns of a body made with these numbers."""
    return {"bond_albedo": albedo, "greenhouse_factor": factor, "climate_heat_flux_w_m2": heat,
            "surface_temperature_k": climate_draws.surface_temperature_k(albedo, factor, light, heat or 0.0), **more}


# --- the stored starlight (the temperature map and the refuge light read it) --------------------------------------------------------------------------------

@pytest.mark.parametrize("albedo, factor, light, heat", [(0.3, 0.62, 1361.0, 0.09), (0.12, 0.0, 3.0e-3, 9.3e-3), (0.07, 0.0, 14.0, 2.4), (0.55, 4.1, 0.8, 0.02)])
def test_the_starlight_read_from_a_row_is_what_is_left_after_its_own_heat(albedo, factor, light, heat):
    found, found_albedo = temperature_coverage.starlight_w_m2(_row(albedo, factor, light, heat))
    assert found == pytest.approx(light, rel=1e-9) and found_albedo == albedo
    blind, _ = temperature_coverage.starlight_w_m2(_row(albedo, factor, light, heat) | {"climate_heat_flux_w_m2": None})
    assert blind == pytest.approx(light + 4.0 * heat / (1.0 - albedo), rel=1e-9)        # the heat read as light, what a row with the heat left out gave


@pytest.mark.parametrize("heat", [None, 0.0])
def test_a_row_with_no_own_heat_reads_the_starlight_it_always_did_to_the_last_bit(heat):
    """A giant stores 0 and a row made before the column stores nothing: the same float as the form without the term."""
    for albedo, factor, light in ((0.3, 0.0, 1361.0), (0.29, 12.5, 50.3), (0.503, 0.37, 3.7), (0.06, 0.0, 9126.0)):
        row = _row(albedo, factor, light, heat)
        mean = row["surface_temperature_k"]
        assert temperature_coverage.starlight_w_m2(row) == (4.0 * SIGMA * mean ** 4 / ((1.0 - albedo) * (1.0 + factor)), albedo)


def test_a_body_with_no_star_has_no_starlight_to_read_however_warm_its_own_heat_keeps_it():
    """GEN.1946: 30 K of own heat under no star was read as 0.26 W/m2 of starlight, and the map made a day side of it."""
    row = _row(0.3, 0.0, 0.0, 0.046)
    assert 29.0 < row["surface_temperature_k"] < 31.0
    assert temperature_coverage.starlight_w_m2(row | {"starless": True}) == (None, None)
    assert temperature_coverage.starlight_w_m2(row | {"day_share_mean": 0.0}) == (None, None)       # a stored row says it by its day share (GEN.1496)
    assert temperature_coverage.starlight_w_m2(row) == (None, None)                                 # and the balance itself: the heat is all of it
    under_air = _row(0.3, 5.0, 0.0, 0.046)
    assert temperature_coverage.starlight_w_m2(under_air) == (None, None)
    assert temperature_coverage.series_of_values(row | {"rotation_period_hours": 20.0, "period_years": 3.0, "starless": True}) is None       # one temperature everywhere


def test_a_body_its_own_heat_keeps_warm_under_a_star_too_faint_to_place_has_one_temperature_everywhere():
    """GEN.1932: the planet of a cold neutron star. Its own heat keeps it at 10 to 30 K and its star sends it a few parts in ten billion of a watt per square meter, some billionths of
    its balance: over the rounding that says "no star" (`OWN_HEAT_ONLY`) and under the least light the series places (`seasonal_swing.MIN_FLUX_W_M2`). Before the own heat was in
    the stored temperature such a body sat on the 2.725 K floor and was given no starlight; with it, the faint light was handed to the series, which refused it
    (`SeasonalSwingError`), and every system of a neutron star with a planet failed to build. It has no series: its temperature is one everywhere."""
    from planetgen.physics import seasonal_swing
    for light, heat in ((2.0e-11, 1.0e-3), (3.3e-10, 0.01), (9.0e-10, 0.046)):
        row = _row(0.3, 0.0, light, heat) | {"rotation_period_hours": 20.0, "period_years": 3.0, "axial_tilt_deg": 20.0, "gravity_g": 0.4, "day_share_mean": 0.5}
        read, albedo = temperature_coverage.starlight_w_m2(row)
        assert read == pytest.approx(light, rel=1e-3) and albedo == 0.3                # the light is still read off the record: it is over the rounding of the balance
        assert read < seasonal_swing.MIN_FLUX_W_M2
        assert temperature_coverage.series_of_values(row) is None
        cover = temperature_coverage.coverage_of_values(row)                          # and what is read off the map is read off the one temperature
        assert cover.hottest.temperature_k == pytest.approx(row["surface_temperature_k"]) and cover.coldest.temperature_k == pytest.approx(row["surface_temperature_k"])
    lit = _row(0.3, 0.0, 2.0e-9, 0.046) | {"rotation_period_hours": 20.0, "period_years": 3.0, "axial_tilt_deg": 20.0, "gravity_g": 0.4, "day_share_mean": 0.5}
    assert temperature_coverage.series_of_values(lit) is not None                     # just over the least light, the series is made
    with pytest.raises(seasonal_swing.SeasonalSwingError):
        seasonal_swing.temperature_series(20.0, 3.0 * 8766.0, 20.0, 30.0, 3.3e-10, 0.3, 0.0, 4.0, 0.0, internal_flux_w_m2=0.046)


def test_a_body_with_no_star_and_no_stored_heat_is_still_given_no_starlight():
    """A row made before the column (no heat stored) of a body with no star: the flag and the day share say so, whatever the balance would read."""
    row = {"bond_albedo": 0.3, "greenhouse_factor": 0.0, "surface_temperature_k": 30.0, "climate_heat_flux_w_m2": None}
    assert temperature_coverage.starlight_w_m2(row | {"starless": True}) == (None, None)
    assert temperature_coverage.starlight_w_m2(row | {"day_share_mean": 0.0}) == (None, None)
    assert temperature_coverage.starlight_w_m2(row)[0] == pytest.approx(4.0 * SIGMA * 30.0 ** 4 / 0.7, rel=1e-12)      # a lit row with no heat stored reads as before


def test_a_lit_body_keeps_its_starlight_when_its_own_heat_is_small_beside_it():
    row = _row(0.3, 0.6, 1361.0, 0.087)
    light, _ = temperature_coverage.starlight_w_m2(row | {"day_share_mean": 0.5, "starless": False})
    assert light == pytest.approx(1361.0, rel=1e-9)


# --- the temperature of every place --------------------------------------------------------------------------------------------------------------------------

def _series(mean_k, light, albedo, heat=None, pressure_pa=0.0):
    """The series of a slow airless turner of a third of the Earth's gravity (300 hour day, 3 year orbit, 10 degrees of tilt)."""
    from planetgen.physics import seasonal_swing
    more = {} if heat is None else {"internal_flux_w_m2": heat}
    return seasonal_swing.temperature_series(300.0, 3.0 * constants.HOURS_PER_YEAR, 10.0, mean_k, light, albedo, pressure_pa, 3.3, 0.0, **more)


def test_the_own_heat_warms_every_place_alike_where_the_starlight_warms_the_day_side():
    """A body whose balance is three quarters own heat (a strongly tide-heated moon, 90 K): its night side cannot be colder than the heat alone keeps it, 84 K. Read as
    starlight (the heat left out of the record), the same mean temperature gave a night side of 66 K and a day side of 105 K."""
    albedo, light, heat = 0.12, 4.2, 2.8                         # 0.92 W/m2 of light absorbed beside 2.8 W/m2 of own heat
    mean = climate_draws.surface_temperature_k(albedo, 0.0, light, heat)
    series = _series(mean, light, albedo, heat)
    floor_of_heat = (heat / SIGMA) ** 0.25
    assert 83.0 < floor_of_heat < 85.0 and 89.0 < mean < 91.0
    assert series.temperature_k.min() >= floor_of_heat * 0.999
    as_light = _series(mean, light + 4.0 * heat / (1.0 - albedo), albedo)
    assert as_light.temperature_k.min() < 0.9 * floor_of_heat
    spread, spread_as_light = (float(np.ptp(found.temperature_k)) for found in (series, as_light))
    assert spread < 0.5 * spread_as_light


def test_a_body_with_no_own_heat_has_the_series_it_always_had_to_the_last_bit():
    mean = climate_draws.surface_temperature_k(0.3, 0.0, 50.0)
    assert np.array_equal(_series(mean, 50.0, 0.3).temperature_k, _series(mean, 50.0, 0.3, 0.0).temperature_k)


def test_the_series_refuses_an_own_heat_that_leaves_no_starlight_to_place():
    mean = climate_draws.surface_temperature_k(0.3, 0.0, 50.0, 2.0)
    with pytest.raises(ValueError):
        _series(mean, 50.0, 0.3, 2.0 * SIGMA * mean ** 4)
    with pytest.raises(ValueError):
        _series(mean, 50.0, 0.3, -1.0)


def test_the_series_of_a_stored_row_is_made_with_its_stored_heat():
    row = _row(0.2, 0.0, 0.5, 0.2, rotation_period_hours=30.0, period_years=3.0, gravity_g=0.34, day_share_mean=0.5)
    key = temperature_coverage._inputs(row)
    assert key[-1] == 0.2 and key[4] == pytest.approx(0.5, rel=1e-9)             # the heat, and the starlight left once it is taken off
    series = temperature_coverage.series_of_values(row)
    assert series.temperature_k.min() >= (0.2 / SIGMA) ** 0.25 * 0.999


# --- a body with surface water and no air (the ice law's own answer) ----------------------------------------------------------------------------------------

LAW = climate_branches.IceAlbedoLaw(ice_free=0.3, ice_covered=0.62)


def test_an_airless_wet_body_with_no_star_is_as_warm_as_its_own_heat_keeps_it():
    """GEN.1945: the ice law's fixed point was taken on the starlight alone, so with no star it was the 2.725 K floor."""
    heat = 0.05
    temperature, albedo = surface_air.airless_state(LAW, 0.0, FLOOR_K, heat)
    assert temperature == pytest.approx((heat / SIGMA) ** 0.25, rel=1e-12) and 30.0 < temperature < 31.0
    assert albedo == pytest.approx(0.62)                    # frozen over, which changes nothing where there is no light to return
    assert surface_air.airless_state(LAW, 0.0, FLOOR_K)[0] == FLOOR_K           # no heat and no light: the floor, as before


def test_an_airless_wet_body_under_a_star_settles_with_its_own_heat_in_the_balance():
    light, heat = 30.0, 0.4
    start = climate_draws.equilibrium_temperature_k(0.3, light, heat)
    temperature, albedo = surface_air.airless_state(LAW, light, start, heat)
    assert albedo == pytest.approx(0.62)
    assert temperature == pytest.approx(climate_draws.equilibrium_temperature_k(0.62, light, heat), rel=1e-12)
    assert temperature > surface_air.airless_state(LAW, light, start)[0]
    assert surface_air.airless_state(LAW, light, start, 0.0) == surface_air.airless_state(LAW, light, start)       # no heat: the answer it always gave


def test_the_own_heat_of_a_body_is_its_interiors_and_its_tides():
    assert surface_air.own_heat_w_m2(types.SimpleNamespace(internal_heat_flux_w_m2=0.07, tidal_flux_w_m2=0.02)) == pytest.approx(0.09)
    assert surface_air.own_heat_w_m2(types.SimpleNamespace(internal_heat_flux_w_m2=None, tidal_flux_w_m2=0.5)) == 0.5
    assert surface_air.own_heat_w_m2(types.SimpleNamespace()) == 0.0


# --- the final air (what the record is made from) -----------------------------------------------------------------------------------------------------------

def _moon():
    return types.SimpleNamespace(is_moon=True, body_type="t", mass=None, star=types.SimpleNamespace(temperature=None), build=BuildRecord())


def test_the_final_air_hands_the_ice_law_the_own_heat(monkeypatch):
    monkeypatch.setattr(surface_air, "solve", lambda setting, start_k: None)
    final = air_final.make(_moon(), types.SimpleNamespace(albedo_law=LAW), 2.725, 0.0, 1.0e5, 0.3, False, 1.0e-3, no_air_internal_w_m2=0.05)
    assert final.temperature_k == pytest.approx((0.05 / SIGMA) ** 0.25, rel=1e-12) and final.greenhouse_factor == 0.0 and final.pressure_pa == 0.0


def _knee_air(temperature_k, own_factor):
    state = types.SimpleNamespace(mean_molar_mass_kg_mol=0.044, density_kg_m3=1.5, scale_height_m=1.0e4)
    return types.SimpleNamespace(partials_pa={"CO2": 2.0e4}, temperature_k=temperature_k, greenhouse_factor=own_factor, albedo=None, at_ceiling=False, warming=None, knee=True, converged=False, jump=False,
                                 pressure_pa=2.0e4, state=state, retention_cap_pa=None, co2_sink=None, entry_state=None, late_state=None, late=None, degassed=None)


def test_a_greenhouse_factor_taken_from_the_temperature_is_taken_against_the_light_and_the_own_heat(monkeypatch):
    """The air of a knee (or of a body held at its ceiling) stores the factor its temperature gives: with the own heat in the balance, so the three stored numbers reproduce it."""
    light, albedo, heat = 40.0, 0.25, 1.5
    monkeypatch.setattr(surface_air, "solve", lambda setting, start_k: _knee_air(120.0, 0.0))
    final = air_final.make(_moon(), types.SimpleNamespace(albedo_law=None, haze_draws=None), 90.0, light, 1.0, albedo, False, None, no_air_internal_w_m2=heat)
    assert final.temperature_k == 120.0 and final.albedo == albedo
    assert climate_draws.surface_temperature_k(final.albedo, final.greenhouse_factor, light, heat) == pytest.approx(120.0, rel=1e-12)
    lit_only = air_final.make(_moon(), types.SimpleNamespace(albedo_law=None, haze_draws=None), 90.0, light, 1.0, albedo, False, None)
    assert lit_only.greenhouse_factor > final.greenhouse_factor            # with the heat left out the same temperature asked more of the air


def test_an_air_colder_than_its_balance_with_no_star_keeps_the_airs_own_factor(monkeypatch):
    """A negative factor is kept in the albedo (Train 28 gate), which needs starlight to keep it in; a body with no star keeps the factor of its air."""
    monkeypatch.setattr(surface_air, "solve", lambda setting, start_k: _knee_air(20.0, 0.37))
    final = air_final.make(_moon(), types.SimpleNamespace(albedo_law=None, haze_draws=None), 30.0, 0.0, 1.0e5, 0.3, False, None, no_air_internal_w_m2=0.05)
    assert (final.albedo, final.greenhouse_factor, final.temperature_k) == (0.3, 0.37, 20.0)


def test_an_air_colder_than_its_balance_under_a_star_keeps_the_difference_in_the_albedo_with_the_heat_counted(monkeypatch):
    light, albedo, heat = 2400.0, 0.3383, 0.8
    cold = climate_draws.equilibrium_temperature_k(albedo, light, heat) * 0.99
    monkeypatch.setattr(surface_air, "solve", lambda setting, start_k: _knee_air(cold, 0.0))
    final = air_final.make(_moon(), types.SimpleNamespace(albedo_law=None, haze_draws=None), 250.0, light, 1.0, albedo, False, None, no_air_internal_w_m2=heat)
    assert final.greenhouse_factor == 0.0 and albedo < final.albedo < 1.0
    assert climate_draws.surface_temperature_k(final.albedo, 0.0, light, heat) == pytest.approx(cold, rel=1e-12)


# --- the mixture's subject (the escape filter reads its equilibrium temperature) ----------------------------------------------------------------------------

def test_the_mixture_subject_reads_the_own_heat_of_the_record():
    """With no own heat in the record the equilibrium and day-side temperatures are the ones they were; with it, both take it, and only the light is the day side's alone."""
    from tests.test_mixture_subject import _earth
    ratio = mixture_subject.DAYSIDE_OVER_EQUILIBRIUM
    plain = mixture_subject.quantities_of_body(_earth(), ts_k=288.0, pressure_bar=1.0)
    none = mixture_subject.quantities_of_body(_earth(climate_heat_flux_w_m2=0.0), ts_k=288.0, pressure_bar=1.0)
    assert (none["teq_k"], none["tday_k"], none["tp_k"]) == (plain["teq_k"], plain["teq_k"] * ratio, plain["teq_k"] * ratio)
    far = _earth(distance=3000.0, climate_heat_flux_w_m2=9.3e-3)           # 0.15 milliwatts per square meter of light, 9.3 of own heat
    light = constants.SOLAR_LUMINOSITY / (4.0 * 3.141592653589793 * (3000.0 * constants.AU_TO_M) ** 2)
    q = mixture_subject.quantities_of_body(far, ts_k=20.0, pressure_bar=1.0e-6)
    assert q["teq_k"] == pytest.approx(climate_draws.equilibrium_temperature_k(0.306, light, 9.3e-3), rel=1e-6) and 19.0 < q["teq_k"] < 21.0
    assert q["tday_k"] == q["tp_k"] == pytest.approx(climate_draws.equilibrium_temperature_k(0.306, light * ratio ** 4, 9.3e-3), rel=1e-6)
    assert q["teq_k"] < q["tday_k"] < q["teq_k"] * ratio
    dark = mixture_subject.quantities_of_body(_earth(distance=3000.0), ts_k=20.0, pressure_bar=1.0e-6)
    assert dark["teq_k"] < 6.0                                              # the light alone, as the subject read every body before


# --- generated bodies with no star --------------------------------------------------------------------------------------------------------------------------

@pytest.fixture(scope="module")
def ejected():
    """Small bodies thrown out of a system (`starless_host.build_ejected_planet`), a few masses and seeds."""
    from planetgen.generation.phenomena import starless_host
    from planetgen.util import draw
    from tests.fuzz_support import deterministic_entropy
    from tests.test_gen_builder_internals import make_system
    with deterministic_entropy(1932):
        system = make_system()
    bodies = []
    for mass_earth in (0.05, 0.3, 1.0):
        for seed in range(3):
            with draw.bound(f"own-heat-{mass_earth}-{seed}"):
                bodies.append(starless_host.build_ejected_planet(system.system_config, system.star, 4.5, mass_earth * constants.EARTH_MASS_TO_KG, formation_au=5.0, moon_count=0))
    return bodies


def test_every_ejected_body_with_a_surface_is_stored_as_warm_as_its_own_heat_keeps_it(ejected):
    """GEN.1945 in a generated body: none is on the floor while it carries heat out, with or without surface water or air, and its record gives its temperature back."""
    from planetgen.physics import atmosphere, ionization, planet_type
    checked = 0
    for body in ejected:
        if not planet_type.has_ground(body):
            continue
        heat = body.climate_heat_flux_w_m2
        assert heat is not None and heat > 0.0
        bare = (heat / SIGMA) ** 0.25
        assert bare > 5.0 and body.surface_temperature >= bare * (1.0 - 1e-9)        # the heat alone gives tens of kelvin, and an air only adds to it
        stored = min(climate_draws.surface_temperature_k(body.bond_albedo, body.greenhouse_factor, 0.0, heat), ionization.ceiling_of(atmosphere.gas_partials_pa(body)))
        assert body.surface_temperature == pytest.approx(stored, rel=1e-6)
        checked += 1
    assert checked >= 3


def test_the_map_of_an_ejected_body_has_no_day_side(ejected):
    """GEN.1946 in a generated body: no starlight is read from its record, so its temperature is one everywhere."""
    from planetgen.physics import habitability_world, planet_type
    checked = 0
    for body in ejected:
        if not planet_type.has_ground(body):
            continue
        values = habitability_world.values_from_body(body)
        assert values["climate_heat_flux_w_m2"] == body.climate_heat_flux_w_m2
        assert temperature_coverage.starlight_w_m2(values) == (None, None)
        assert temperature_coverage.starlight_w_m2(values | {"starless": False, "day_share_mean": None}) == (None, None)      # the balance alone says it too
        assert temperature_coverage.series_of_values(values) is None
        checked += 1
    assert checked >= 3
