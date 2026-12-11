# tests/test_climate_draws.py

"""
GEN.412: a planet or moon keeps the albedo and the greenhouse quantity it drew, and its surface temperature is exactly
what they give (`physics/climate_draws.py`); a stored row is inverted back to them with no draw, or takes a seeded class draw
where the inverse has no solution.
"""

import math

import pytest

from planetgen import tuning
from planetgen.generation import plausibility
from planetgen.generation.config import SystemConfig
from planetgen.generation.planet import Planet
from planetgen.generation.star import Star
from planetgen.physics import albedo_color, atmosphere, climate_branches, climate_draws, cloud_albedo, constants, giant_draw, greenhouse, ground_albedo, ionization, orbit_elements, planet_type, surface_air
from planetgen.util import draw

TOLERANCE = 1e-9
"""float: The relative error the inverse may have (it is exact up to floating-point rounding)."""


@pytest.fixture(scope="module")
def host_star():
    cfg = SystemConfig()
    cfg.STAR_TYPE = "G2V"
    return Star(cfg)


def _flux(planet, star):
    # GEN.727: the light of an eccentric orbit, averaged over it, is that of a circle of radius a (1 - e^2)^(1/4)
    distance_km = orbit_elements.flux_distance_au(float(planet.distance), planet.eccentricity) * constants.AU_TO_KM
    return climate_draws.starlight_w_m2(star.luminosity, distance_km)


def _stored_row(planet):
    """The columns a saved body would hold, by their column names."""
    return {
        "planet_class": planet.planet_class, "body_type": planet.body_type, "atmosphere": planet.atmosphere,
        "surface_temperature_k": planet.surface_temperature, "scale_height_km": planet.scale_height,
        "atm_molar_density": planet.atm_molar_density, "gravity_g": planet.gravity, "atm_density": planet.atm_density,
        "atmospheric_pressure_pa": planet.atmospheric_pressure,
    }


def test_the_formulas_are_inverses():
    flux = 1361.0
    for albedo in (0.0, 0.12, 0.3, 0.8):
        for factor in (0.0, 0.5, 40.0, 100.0):
            temperature = climate_draws.surface_temperature_k(albedo, factor, flux)
            assert temperature >= climate_draws.equilibrium_temperature_k(albedo, flux)
            assert climate_draws.greenhouse_from_temperature(temperature, albedo, flux) == pytest.approx(
                factor, rel=1e-9, abs=1e-9)


def test_no_air_means_no_greenhouse():
    assert climate_draws.surface_temperature_k(0.3, 0.0, 1361.0) == climate_draws.equilibrium_temperature_k(0.3, 1361.0)


def test_nothing_is_colder_than_the_background():
    assert climate_draws.equilibrium_temperature_k(0.3, 1e-30) == constants.COSMIC_BACKGROUND_TEMPERATURE_K
    assert climate_draws.surface_temperature_k(0.3, 5.0, 1e-30) == constants.COSMIC_BACKGROUND_TEMPERATURE_K


def _temperature_of_draws(planet, flux):
    """What the stored albedo, greenhouse quantity and own heat give: `T_e (1 + G)^(1/4)`, with the own heat of a body with a surface in `T_e` (GEN.1932) and a
    giant's against the starlight alone (its own heat flux radiated with the starlight is inside the stored G, GEN.1030), so the stored numbers reproduce the
    temperature (GEN.412); the air solve stops at the ionization ceiling of its air."""
    return min(climate_draws.surface_temperature_k(planet.bond_albedo, planet.greenhouse_factor, flux, planet.climate_heat_flux_w_m2),
               ionization.ceiling_of(atmosphere.gas_partials_pa(planet)))


@pytest.mark.parametrize("zone", ["h", "e", "c"])
def test_every_body_stores_the_draws_its_temperature_is_made_of(host_star, zone):
    for seed in range(5):
        with draw.bound(seed):
            planet = Planet(SystemConfig(), host_star, host_star.habitable_zone,
                            plausibility.distance_for_zone(host_star, zone), zone_override=zone, moon_count=0)
        flux = _flux(planet, host_star)
        assert planet.albedo_basis == climate_draws.BASIS_GENERATED
        assert planet.bond_albedo is not None and 0.0 <= planet.bond_albedo < 1.0
        assert planet.greenhouse_factor is not None and planet.greenhouse_factor >= 0.0
        assert planet.climate_heat_flux_w_m2 is not None and planet.climate_heat_flux_w_m2 >= 0.0
        if not planet_type.has_ground(planet):
            assert planet.climate_heat_flux_w_m2 == 0.0         # GEN.1030: the own heat of a giant (or of a planet under a deep envelope) is inside its G
        elif (planet.internal_heat_flux_w_m2 or 0.0) > 0.0:
            assert planet.climate_heat_flux_w_m2 > 0.0          # GEN.1932: a body with a surface carries heat out, and its temperature is made with it
        assert planet.surface_temperature == pytest.approx(_temperature_of_draws(planet, flux), rel=TOLERANCE)
        if planet.atmosphere == "None":
            assert planet.greenhouse_factor == 0.0
        if planet.body_type == "t":
            low, high = climate_draws.albedo_range(planet.body_type, planet.water_mass_fraction, flux, getattr(planet.star, "temperature", None))
            if climate_draws.is_dry_ground(planet.body_type, planet.water_mass_fraction, flux):
                low, high = 0.0, ground_albedo.fresh_bond_albedo(planet)      # GEN.684 A: a dry rock draws nothing; its fresh ground albedo is the ceiling (weathering only darkens)
            # GEN.972: the draw is the ice-free albedo; the ice raises it, to the covered value at most
            covered = albedo_color.shifted_range((climate_branches.ICE_COVERED_ALBEDO,) * 2, "frozen", getattr(planet.star, "temperature", None))[0]
            # GEN.974: the cloud moves it either way by its amount term (a warm world is darker than it drew, a cold one brighter) and a locked one gains its deck
            assert low - cloud_albedo.DELTA_MAX <= planet.bond_albedo <= min(max(high, covered) + cloud_albedo.DELTA_MAX + cloud_albedo.DECK_DELTA_MAX, cloud_albedo.MAX_ALBEDO)


def test_a_giant_stores_the_pair_that_gives_its_temperature_with_its_own_heat_in_the_greenhouse(host_star):
    """GEN.1030: a giant radiates its own heat as well, which the air's factor leaves out of T_e; the stored G is against the starlight alone."""
    for seed in range(4):
        with draw.bound(seed):
            planet = Planet(SystemConfig(), host_star, host_star.habitable_zone, plausibility.distance_for_zone(host_star, "c"),
                            mass=300.0 * constants.EARTH_MASS_TO_KG, zone_override="c", moon_count=0)
        assert planet.body_type == "g"
        low, high = climate_draws.GIANT_BOND_ALBEDO_RANGE
        assert low <= planet.bond_albedo <= high
        assert planet.climate_heat_flux_w_m2 == 0.0
        assert planet.surface_temperature == pytest.approx(
            climate_draws.surface_temperature_k(planet.bond_albedo, planet.greenhouse_factor, _flux(planet, host_star)), rel=TOLERANCE)


def test_a_body_held_at_the_ionization_ceiling_stores_the_greenhouse_that_gives_the_ceiling(host_star, monkeypatch):
    """GEN.1236, GEN.1580: the fixed point holds a runaway greenhouse at the ionization ceiling of its air, and the stored G follows the stored temperature (it kept the
    uncapped warming's, 107 and 79 on two class N planets, which with the albedo gave 2370 K and 2600 K). A body here is an error in the test suite; this test turns that off."""
    import dataclasses

    from planetgen.physics import surface_air

    real = surface_air.atmosphere_state.greenhouse_warming
    monkeypatch.setattr(surface_air.atmosphere_state, "greenhouse_warming",
                        lambda *args: dataclasses.replace(real(*args), surface_temperature_k=1.0e6, factor=1.0e6))
    monkeypatch.delenv("PLANETGEN_CEILING_IS_ERROR")
    with draw.bound(3):
        # inside the runaway flux, so the steam limit of GEN.1329 (`moist_limit.limit_k`) does not hold the surface down
        planet = Planet(SystemConfig(), host_star, host_star.habitable_zone, 0.4 * host_star.habitable_zone[0],
                        mass=constants.EARTH_MASS_TO_KG, moon_count=0)
    assert planet.atmospheric_pressure > 0.0
    ceiling = ionization.ceiling_k(atmosphere.gas_partials_pa(planet))
    assert planet.surface_temperature == pytest.approx(ceiling)
    assert planet.greenhouse_factor != 1.0e6
    assert climate_draws.surface_temperature_k(planet.bond_albedo, planet.greenhouse_factor, _flux(planet, host_star), planet.climate_heat_flux_w_m2) == pytest.approx(
        ceiling, rel=TOLERANCE)


def _old_convention_row(albedo, factor, flux, gravity_g, molar_kg_mol=0.029):
    """The columns of a body saved before the albedo and greenhouse columns existed: its scale height keeps the no-air temperature
    (`H = R T_e / (M g)`, the barometric law the generator then used), its temperature is `T_e (1 + G)^(1/4)`."""
    equilibrium = climate_draws.equilibrium_temperature_k(albedo, flux)
    gravity = gravity_g * constants.EARTH_GRAVITY
    height_m = constants.R * equilibrium / (molar_kg_mol * gravity)
    pressure = 101325.0
    return {
        "atmosphere": "a mix of nitrogen and oxygen", "surface_temperature_k": climate_draws.surface_temperature_k(albedo, factor, flux),
        "scale_height_km": height_m / 1000.0, "atm_molar_density": molar_kg_mol, "gravity_g": gravity_g,
        "atm_density": 2.0 * pressure / (gravity * height_m * gravity_g), "atmospheric_pressure_pa": pressure,
    }


@pytest.mark.parametrize("albedo, factor, gravity_g, flux", [
    (0.12, 0.0, 1.0, 1361.0), (0.30, 0.8, 1.0, 1361.0), (0.35, 40.0, 0.9, 1361.0), (0.05, 100.0, 1.3, 2400.0),
    (0.60, 0.05, 0.4, 600.0), (0.25, 3.0, 2.0, 100.0),
])
def test_the_inverse_returns_the_drawn_values_of_a_body_saved_before_the_columns(albedo, factor, gravity_g, flux):
    row = _old_convention_row(albedo, factor, flux, gravity_g)
    recovered_albedo, recovered_factor, reason = climate_draws.from_stored(row, flux)
    assert reason is None
    assert recovered_albedo == pytest.approx(albedo, rel=1e-9)
    assert recovered_factor == pytest.approx(factor, rel=1e-9, abs=1e-9)


def test_the_inverse_says_when_it_has_no_solution():
    base = {"surface_temperature_k": 280.0, "atmosphere": "N2", "scale_height_km": 8.0, "atm_molar_density": 0.029,
            "gravity_g": 1.0, "atm_density": 1.2, "atmospheric_pressure_pa": 101325.0}
    flux = 1361.0
    assert climate_draws.from_stored({**base, "surface_temperature_k": 2.725}, flux)[2] == "the surface sits on the background floor"
    assert "no starlight" in climate_draws.from_stored(base, 0.0)[2]
    assert "missing" in climate_draws.from_stored({**base, "scale_height_km": None}, flux)[2]
    assert "barometric law" in climate_draws.from_stored({**base, "atmospheric_pressure_pa": 1e9}, flux)[2]
    # a scale height that makes the no-air temperature hotter than the sun allows: the albedo would be negative
    assert "albedo" in climate_draws.from_stored({**base, "scale_height_km": 40.0}, flux)[2]


def test_the_backfill_draw_keeps_the_stored_temperature_and_is_seeded():
    row = {"body_type": "t", "water_mass_fraction": 1e-6, "surface_temperature_k": 288.0}
    flux = 1361.0
    first = climate_draws.backfill_draw(row, flux, "planets:7")
    assert first == climate_draws.backfill_draw(row, flux, "planets:7")
    assert first != climate_draws.backfill_draw(row, flux, "planets:8")
    albedo, factor = first
    low, high = climate_draws.albedo_range("t", 1e-6, flux)
    assert low <= albedo <= high
    assert factor >= 0.0
    assert climate_draws.surface_temperature_k(albedo, factor, flux) == pytest.approx(288.0, rel=1e-9)


def test_a_backfill_draw_never_gives_a_negative_greenhouse():
    # A cold body far from its star: the range's low albedo would need G < 0, so the albedo is lifted.
    row = {"body_type": "t", "water_mass_fraction": 1e-6, "surface_temperature_k": 40.0}
    flux = 0.5
    for seed in range(20):
        albedo, factor = climate_draws.backfill_draw(row, flux, f"moons:{seed}")
        assert factor >= -1e-9 and math.isfinite(albedo)
        assert climate_draws.surface_temperature_k(albedo, max(factor, 0.0), flux) == pytest.approx(40.0, rel=1e-6)


def test_the_albedo_range_follows_the_water_and_the_cold():
    sun = 1361.0
    assert climate_draws.albedo_range("g", 0.3, sun) == climate_draws.GIANT_BOND_ALBEDO_RANGE == (0.29, 0.503)
    assert climate_draws.albedo_range("t", 1e-6, sun) == climate_draws.DEFAULT_ALBEDO_RANGE
    assert climate_draws.albedo_range("t", 1e-3, 0.0) == climate_draws.DEFAULT_ALBEDO_RANGE
    assert climate_draws.albedo_range("t", 1e-3, sun) == tuning.ALBEDO_WET_RANGE
    assert climate_draws.albedo_range("t", 1e-3, 0.3 * 1361.0) == tuning.ALBEDO_WET_RANGE      # GEN.972: the ice is the temperature's, not the draw's


def test_a_giant_backfill_takes_the_open_bracket():
    assert climate_draws.backfill_albedo_range({"body_type": "g"}, 50.0) == climate_draws.GIANT_ALBEDO_RANGE


def test_a_body_with_no_light_is_warmed_by_its_own_heat_the_way_the_rogue_chain_has_it():
    """GEN.1111, TEST.498: with no starlight the equilibrium temperature is the effective temperature of the heat flux
    (`rogue_surface.effective_temperature_k`, which adds the 2.725 K background as a flux where this takes the larger, so they agree to a part in
    ten thousand once the heat dominates it), not the floor the bound chain returned for a body far from a star."""
    from planetgen.physics import rogue_surface
    for flux in (0.02, 0.09, 1.5, 40.0):
        assert climate_draws.equilibrium_temperature_k(0.3, 0.0, flux) == pytest.approx(rogue_surface.effective_temperature_k(flux), rel=1e-3)
    assert climate_draws.equilibrium_temperature_k(0.3, 0.0, 0.0) == constants.COSMIC_BACKGROUND_TEMPERATURE_K


def test_the_heat_of_a_rocky_planet_changes_its_temperature_under_a_star_by_less_than_a_part_in_a_thousand():
    earth = climate_draws.equilibrium_temperature_k(0.3, 1361.0)
    assert climate_draws.equilibrium_temperature_k(0.3, 1361.0, 0.09) == pytest.approx(earth, rel=1e-3)
    assert climate_draws.equilibrium_temperature_k(0.3, 1361.0, 0.0) == earth, "no internal heat is the old value exactly"


def test_the_heat_of_a_small_body_under_a_dim_star_is_most_of_its_temperature():
    """GEN.1932: the part-in-a-thousand rule is the Earth's. A small body far from a white dwarf absorbs a fraction of a microwatt per square meter and carries out
    a few milliwatts, so its own heat sets its temperature: about 20 K, where the light alone leaves it on the 2.725 K floor."""
    light, heat = 2.0e-7, 9.3e-3                # W/m2 at the orbit (one seventh of a microwatt absorbed at albedo 0.3) and the own heat of a body of 0.023 Earth masses
    lit_only = climate_draws.equilibrium_temperature_k(0.3, light)
    assert lit_only == constants.COSMIC_BACKGROUND_TEMPERATURE_K
    with_heat = climate_draws.equilibrium_temperature_k(0.3, light, heat)
    assert with_heat == pytest.approx((heat / constants.STEFAN_BOLTZMANN_CONSTANT) ** 0.25, rel=1e-4)
    assert 19.0 < with_heat < 21.0


@pytest.mark.parametrize("albedo, factor, light, heat", [(0.3, 0.0, 1361.0, 0.0), (0.3, 0.62, 1361.0, 0.09), (0.12, 0.0, 3.0e-3, 9.3e-3), (0.5, 3.0, 0.0, 0.026), (0.07, 0.0, 14.0, 2.4)])
def test_the_stored_numbers_and_their_inverses_agree_with_the_own_heat_in_the_balance(albedo, factor, light, heat):
    """GEN.1932: `sigma T_s^4 = ((1 - A) S / 4 + F)(1 + G)`, and each inverse gives back the number it is the inverse for."""
    temperature = climate_draws.surface_temperature_k(albedo, factor, light, heat)
    assert constants.STEFAN_BOLTZMANN_CONSTANT * temperature ** 4 == pytest.approx(((1.0 - albedo) * light / 4.0 + heat) * (1.0 + factor), rel=1e-12)
    assert climate_draws.greenhouse_from_temperature(temperature, albedo, light, heat) == pytest.approx(factor, abs=1e-9)
    if light > 0.0:
        no_air = climate_draws.equilibrium_temperature_k(albedo, light, heat)
        assert climate_draws.albedo_for_temperature(no_air, light, heat) == pytest.approx(albedo, abs=1e-9)
    else:
        assert climate_draws.albedo_for_temperature(temperature, light, heat) is None        # no light to keep a balance in


def test_with_no_own_heat_the_formulas_are_the_ones_they_were_to_the_last_bit():
    """GEN.1932 changes no body that has no own heat in its record (a giant, a row made before the column): the same floats as the form without the term."""
    sigma = constants.STEFAN_BOLTZMANN_CONSTANT
    for albedo, factor, light in ((0.3, 0.0, 1361.0), (0.29, 12.5, 50.3), (0.503, 0.37, 3.7), (0.06, 0.0, 9126.0), (0.343, 1.0e-4, 1.1e-5)):
        assert climate_draws.equilibrium_temperature_k(albedo, light) == max(constants.COSMIC_BACKGROUND_TEMPERATURE_K, ((1.0 - albedo) * light / (4.0 * sigma) + 0.0 / sigma) ** 0.25)
        assert climate_draws.surface_temperature_k(albedo, factor, light) == max(constants.COSMIC_BACKGROUND_TEMPERATURE_K, ((1.0 - albedo) * light * (1.0 + factor) / (4.0 * sigma)) ** 0.25)
        temperature = climate_draws.surface_temperature_k(albedo, factor, light)
        assert climate_draws.greenhouse_from_temperature(temperature, albedo, light) == pytest.approx(4.0 * sigma * temperature ** 4 / ((1.0 - albedo) * light) - 1.0, rel=1e-13, abs=1e-13)
    assert climate_draws.greenhouse_from_temperature(288.0, 0.3, 0.0) is None and climate_draws.greenhouse_from_temperature(288.0, 1.0, 1361.0) is None


def test_the_record_keeps_the_own_heat_beside_the_albedo_and_the_greenhouse():
    from types import SimpleNamespace
    body = SimpleNamespace()
    climate_draws.record(body, 0.31, 0.5, 0.0123)
    assert (body.bond_albedo, body.greenhouse_factor, body.climate_heat_flux_w_m2, body.albedo_basis) == (0.31, 0.5, 0.0123, climate_draws.BASIS_GENERATED)
    climate_draws.record(body, 0.4, 2.0)
    assert body.climate_heat_flux_w_m2 == 0.0                # a giant's record: its heat is inside its G
    assert "climate_heat_flux_w_m2" in climate_draws.CLIMATE_FIELDS


@pytest.mark.parametrize("mass_earth", [5.0, 12.0, 20.0, 50.0, 95.0, 150.0, 300.0, 600.0, 1500.0, 4000.0])
def test_a_giants_stored_pair_and_its_backfill_both_reproduce_its_temperature_at_every_mass(host_star, mass_earth):
    """GEN.1059: a giant radiates its own heat as well (GEN.816), which is inside its stored G (GEN.1030), so the pair reads the temperature back from the
    starlight alone. A row without the pair cannot be inverted from its scale height (`from_stored` says so) and its backfill, whose G is worked out from
    the stored temperature, reproduces it too."""
    found = 0
    for zone in ("h", "c", "e"):
        for seed in range(2):
            with draw.bound(seed):
                planet = Planet(SystemConfig(), host_star, host_star.habitable_zone, plausibility.distance_for_zone(host_star, zone),
                                mass=mass_earth * constants.EARTH_MASS_TO_KG, zone_override=zone, moon_count=0)
            if planet.body_type != "g":
                continue
            found += 1
            flux = _flux(planet, host_star)
            assert climate_draws.surface_temperature_k(planet.bond_albedo, planet.greenhouse_factor, flux) == pytest.approx(planet.surface_temperature, rel=TOLERANCE)
            row = _stored_row(planet)
            assert climate_draws.from_stored(row, flux)[0] is None and "giant" in climate_draws.from_stored(row, flux)[2]
            albedo, factor = climate_draws.backfill_draw(row, flux, f"giant:{mass_earth}:{zone}:{seed}")
            assert climate_draws.surface_temperature_k(albedo, factor, flux) == pytest.approx(planet.surface_temperature, rel=TOLERANCE)
    assert found or mass_earth < 50.0                     # a body of 5 to 20 Earth masses is a giant only some of the time
