"""
Hydrosphere and ocean chemistry (GEN.88, `planetgen.physics.hydrosphere`):
the design doc's section 5 numbers, the ocean-class rules and what every
generated body stores.
"""

import types

import pytest

from planetgen.generation.config import SystemConfig
from planetgen.generation.system import StarSystem
from planetgen.physics import constants, hydrosphere as hy, planet_type, tidal_heating, water_layer as wl
from planetgen.util import draw
from planetgen.util.random import log_uniform

from tests.air_support import air, fold_air
from tests.fuzz_support import deterministic_entropy


def _generate_hydrosphere(body, internal_flux_w_m2):
    """`generate_hydrosphere` after the surface water is drawn, as `planets.calculate_atmospheric_conditions` does."""
    return hy.generate_hydrosphere(body, internal_flux_w_m2, hy.draw_surface_water(body) if body.body_type != "g" else 0.0)


EARTH = constants.EARTH_MASS_TO_KG


@pytest.mark.parametrize("bottom_k, pressure_mpa", [
    (251.165, 208.566), (256.164, 350.1), (273.31, 632.4), (355.0, 2216.0),     # the four triple points of the liquid with the high-pressure ices
    (254.0, 268.685), (265.0, 479.640), (320.0, 1356.76), (550.0, 6308.71),     # the check values of the IAPWS release R14-08 (ice III, V, VI and VII)
])
def test_the_liquidus_follows_the_iapws_melting_curves(bottom_k, pressure_mpa):
    """GEN.1190: the liquidus is the IAPWS R14-08 melting pressure of ice III, V, VI and VII [R4585]; the release prints these values to 5 figures."""
    assert wl.liquidus_pressure_pa(bottom_k) == pytest.approx(pressure_mpa * 1e6, rel=1e-5)


def test_the_deepest_liquid_at_earth_gravity_is_about_seventy_kilometres():
    """The design doc 5.2 had 73 km at a fixed 1050 kg/m3; the water is lighter than that over the first 700 MPa."""
    deepest = wl.column(EARTH, 6371.0, 0.02 * EARTH, bottom_temperature_k=280.0)
    assert deepest.liquid_km == pytest.approx(65.5, rel=0.03)
    assert deepest.hp_ice_km > 0 and deepest.base_pressure_pa > wl.liquidus_pressure_pa(280.0)


def test_earths_water_covers_seven_tenths():
    layer = hy.water_layer_depth_km(EARTH, 6371.0, hy.EARTH_OCEAN_FRACTION)
    assert layer == pytest.approx(2.74, rel=0.03)
    assert hy.ocean_fraction(layer, constants.EARTH_GRAVITY) == pytest.approx(0.71, abs=0.02)
    assert hy.ocean_fraction(hy.water_layer_depth_km(EARTH, 6371.0, 2e-3), constants.EARTH_GRAVITY) == 1.0


def test_europas_lid_and_tides():
    assert hy.ice_shell_thickness_km(0.05, 100.0) == pytest.approx(11.4, abs=0.2)
    assert hy.pressure_melted_shell_km(0.05, 100.0, 1.3) < hy.ice_shell_thickness_km(0.05, 100.0)
    europa = tidal_heating.peale_power_w(3e-4, tidal_heating.Forcing(constants.JUPITER_MASS_TO_KG, 6.709e8, 0.009), 1560.8e3)
    assert europa == pytest.approx(1.4e11, rel=0.15)


def test_the_lid_counts_by_mass_and_high_pressure_ice_seals_the_ocean():
    # A lid of 10 km of ice is 9.17e6 kg/m2: a column lighter than that freezes solid.
    area = 4 * 3.141592653589793 * (6371.0e3) ** 2
    light = wl.column(EARTH, 6371.0, 9.0e6 * area, shell_km=10.0, bottom_temperature_k=273.15)
    assert light.liquid_km == 0.0 and light.hp_ice_km == 0.0 and light.ice_shell_km == pytest.approx(9.0e6 / 917.0 / 1000.0)
    open_ocean = wl.column(EARTH, 6371.0, 2.0e7 * area, shell_km=10.0, bottom_temperature_k=273.15)
    assert open_ocean.ice_shell_km == 10.0 and open_ocean.liquid_km == pytest.approx(10.34, rel=0.02) and open_ocean.hp_ice_km == 0.0
    deep = wl.column(EARTH, 6371.0, 0.05 * EARTH, bottom_temperature_k=300.0)
    assert deep.liquid_km == pytest.approx(88.1, rel=0.03) and deep.hp_ice_km > 0


def _ocean(**gases):
    return types.SimpleNamespace(mantle_redox=gases.pop("redox", "intermediate"), **air(**gases))


def test_ocean_classes_follow_the_rules():
    assert hy.ocean_class(_ocean(), 5.0, 1e-3, 1.0) == "ice-sealed"
    assert hy.ocean_class(_ocean(), 0.0, 1e-5, 0.1) == "chloride brine"
    acid = _ocean(redox="oxidized", p_so2_kpa=1.0, p_co2_kpa=10.0)
    assert hy.ocean_class(acid, 0.0, 1e-3, 0.5) == "acid sulfate"
    soda = _ocean(redox="reduced", p_so2_kpa=0.0, p_co2_kpa=50.0)
    assert hy.ocean_class(soda, 0.0, 1e-3, 0.95) == "soda"
    assert hy.ocean_class(soda, 0.0, 1e-3, 0.5) == "neutral"


# The water mass fraction range a test body of each kind of world draws from (log-uniform): an Earth-like world, a dry rock, a snowball,
# an ocean world and an icy moon.
TEST_WATER_MASS_FRACTION = {"M": (1e-4, 5e-4), "C": (1e-6, 1e-4), "P": (1e-4, 1e-3), "O": (1e-2, 0.1), "D": (0.05, 0.5)}


def _body(planet_class, temperature, pressure_pa, mass_earth=1.0, radius_km=6371.0, **extra):
    fields = dict(body_type="t", planet_class=planet_class, mass=mass_earth * EARTH, radius=radius_km, rock_mass_fraction=0.67,
                  water_mass_fraction=log_uniform(*TEST_WATER_MASS_FRACTION[planet_class]),
                  gravity=mass_earth / (radius_km / 6371.0) ** 2, surface_temperature=temperature,
                  atmospheric_pressure=pressure_pa, is_moon=False, mantle_redox="intermediate",
                  p_co2_kpa=0.04, p_so2_kpa=0.0, p_h2_kpa=0.0, star=types.SimpleNamespace(age=4.6))
    fields.update(extra)
    return types.SimpleNamespace(**fold_air(fields))


def test_states_by_temperature_and_pressure():
    draw.set_run_seed(88)
    earth = _body("M", 288.0, 101325.0)
    _generate_hydrosphere(earth, 0.087)
    assert earth.hydrosphere == "surface ocean" and earth.ocean_class in hy.OCEAN_CLASSES
    assert earth.ocean_fraction + earth.land_fraction == pytest.approx(1.0)
    assert 6.5 <= earth.ocean_ph <= 8.5 or earth.ocean_class != "neutral"
    venus = _body("M", 740.0, 9.2e6)
    _generate_hydrosphere(venus, 0.087)
    assert venus.hydrosphere == "vapor" and venus.ocean_depth_km is None
    moon = _body("C", 250.0, 0.0)
    _generate_hydrosphere(moon, 0.02)
    assert moon.hydrosphere == "dry" and moon.land_fraction == 1.0
    snowball = _body("P", 200.0, 50000.0)
    _generate_hydrosphere(snowball, 0.087)
    assert snowball.hydrosphere in ("ice", "ice-covered ocean") and snowball.ice_shell_km > 0
    hycean = _body("O", 300.0, 1e6, p_h2_kpa=900.0)
    _generate_hydrosphere(hycean, 0.087)
    assert hycean.hydrosphere == "hycean"
    giant = types.SimpleNamespace(body_type="g", water_mass_fraction=0.3)
    _generate_hydrosphere(giant, 1.0)
    assert giant.water_mass_fraction == 0.3
    assert all(getattr(giant, field) is None for field in hy.HYDROSPHERE_FIELDS if field != "water_mass_fraction")


def test_a_sea_of_so_little_water_that_it_holds_rock_salt_to_saturation_is_a_halite_sea_and_a_perchlorate_brine_is_a_seep(monkeypatch):
    """GEN.1730 (after GEN.908): surface water under `BRINE_MAX_WATER_FRACTION` of the mass is saturated with rock salt (water activity 0.753) where it is liquid above 252 K, a surface ocean when it is deep enough; a
    liquid colder than that is a perchlorate brine, a seep. A shallower sea than `SEA_MIN_DEPTH_KM` is a seep."""
    draw.set_run_seed(1730)
    for temperature, pressure in ((288.0, 101325.0), (262.0, 30000.0)):
        sea = _body("M", temperature, pressure, water_mass_fraction=3e-6)
        _generate_hydrosphere(sea, 0.087)
        assert sea.ocean_class == "chloride brine" and sea.hydrosphere == "surface ocean" and sea.ocean_depth_km >= hy.SEA_MIN_DEPTH_KM
        assert sea.water_activity == hy.NACL_SATURATION_ACTIVITY == 0.753
    cold = _body("M", 240.0, 30000.0, water_mass_fraction=3e-6)
    _generate_hydrosphere(cold, 0.087)
    assert cold.ocean_class == "chloride brine" and cold.hydrosphere == hy.BRINE_SEEP == "brine seep" and cold.water_activity != hy.NACL_SATURATION_ACTIVITY
    monkeypatch.setattr(hy, "SEA_MIN_DEPTH_KM", 10.0)
    puddle = _body("M", 288.0, 101325.0, water_mass_fraction=3e-6)
    _generate_hydrosphere(puddle, 0.087)
    assert puddle.hydrosphere == "brine seep" and puddle.water_activity == hy.NACL_SATURATION_ACTIVITY and puddle.ocean_depth_km
    wet = _body("M", 288.0, 101325.0, water_mass_fraction=3e-4)
    _generate_hydrosphere(wet, 0.087)
    assert wet.hydrosphere == "surface ocean" and wet.ocean_class != "chloride brine"


def test_the_brine_line_is_the_water_that_holds_earths_salt_at_the_saturation_of_rock_salt():
    earth_salt_per_mass = 4.9e19 / 6e24
    assert hy.BRINE_MAX_WATER_FRACTION == pytest.approx(earth_salt_per_mass * 0.736 / 0.264, rel=0.15)
    assert hy.salts_concentrated(hy.BRINE_MAX_WATER_FRACTION / 2.0) and not hy.salts_concentrated(hy.BRINE_MAX_WATER_FRACTION * 2.0)
    assert hy.halite_sea(hy.BRINE_MAX_WATER_FRACTION / 2.0, 253.0) and not hy.halite_sea(hy.BRINE_MAX_WATER_FRACTION / 2.0, 250.0)
    assert not hy.halite_sea(hy.BRINE_MAX_WATER_FRACTION * 2.0, 288.0)


def test_a_brine_seep_is_liquid_water_but_not_a_sunlit_sea_nor_a_wet_world_nor_an_induction_ocean():
    from planetgen.physics import biogenic_oxygen, habitability_world, magnetism, planet_classes
    assert "brine seep" not in biogenic_oxygen.LIVING_HYDROSPHERES
    assert "brine seep" not in magnetism.INDUCTION_HYDROSPHERES
    seep = types.SimpleNamespace(hydrosphere="brine seep")
    assert magnetism.mobile_lid_chance(seep, 1.0) == 0.0
    values = {"hydrosphere": "brine seep", "surface_temperature_k": 250.0, "water_mass_fraction": 3e-6}
    assert habitability_world.solvent(values) == "water" and habitability_world.water_source(values) == "liquid"


def test_a_brine_seep_has_no_light_class_but_keeps_the_chemical_ones():
    """GEN.908: the sunlit classes (1a, 1b, 1c, 2) need an open sea; the chemical ones need liquid water over rock."""
    from planetgen.physics import life_classes
    from tests.test_life_classes import world
    scores = life_classes.score_classes(world(hydrosphere="brine seep"))
    assert all(scores[c].score == 0 for c in ("1a", "1b", "1c", "2"))
    assert scores["3a"].score > 0 and scores["4b"].score > 0


def test_ocean_worlds_are_mostly_ice_sealed():
    draw.set_run_seed(9)
    worlds = [_body("O", 290.0, 101325.0) for _ in range(100)]
    for world in worlds:
        _generate_hydrosphere(world, 0.087)
    assert all(world.ocean_fraction == 1.0 for world in worlds)
    sealed = [world for world in worlds if world.ocean_class == "ice-sealed"]
    assert len(sealed) > 50
    assert all(world.hp_ice_km > 0 for world in sealed)


def _held_activity_range(body):
    """The water activities a liquid body can hold, `(low, high)`: its class's drawn range, and for a chloride brine that is a saturated halite sea (activity exactly GEN.1730's
    `NACL_SATURATION_ACTIVITY`, set and not drawn) up to that figure; an ordinary chloride brine stays in its drawn range (TEST.803)."""
    low, high = hy.OCEAN_CHEMISTRY[body.ocean_class][1]
    if body.ocean_class == "chloride brine" and body.water_activity == hy.NACL_SATURATION_ACTIVITY:
        high = hy.NACL_SATURATION_ACTIVITY
    return low, high


def test_generated_bodies_store_a_consistent_hydrosphere():
    seen = set()
    for seed in range(40):
        with deterministic_entropy(seed):
            system = StarSystem(system_config=SystemConfig())
        for planet in system.primary.orbiters:
            if not hasattr(planet, "moons"):
                continue
            for body in [planet, *planet.moons]:
                if not planet_type.has_ground(body):      # a giant, or a planet under a deep envelope (GEN.1334)
                    assert all(getattr(body, field) is None for field in hy.HYDROSPHERE_FIELDS
                               if field != "water_mass_fraction")
                    continue
                seen.add(body.hydrosphere)
                assert body.hydrosphere in hy.HYDROSPHERE_STATES
                assert body.water_mass_fraction >= 0  # 0: its early runaway greenhouse took it all (GEN.639), or a disk moon inside its ice line was anhydrous from the start (GEN.466)
                if body.water_mass_fraction == 0:
                    assert body.hydrosphere == "dry"
                assert body.ocean_fraction + body.land_fraction == pytest.approx(1.0)
                liquid = body.hydrosphere in ("ice-covered ocean", "surface ocean", "brine seep", "hycean")
                assert (body.ocean_depth_km is not None) == liquid == (body.ocean_class is not None)
                if liquid:
                    ph_lo, ph_hi = hy.OCEAN_CHEMISTRY[body.ocean_class][0]
                    aw_lo, aw_hi = _held_activity_range(body)      # a halite sea's saturated 0.753 is set, not drawn (GEN.1730, TEST.803)
                    assert ph_lo <= body.ocean_ph <= ph_hi and aw_lo <= body.water_activity <= aw_hi
    # a runaway-greenhouse vapor world is rare (2 in 590 bodies) and is checked by hand above, so a sample need not hold one
    assert {"ice", "dry"} <= seen


def test_only_a_saturated_halite_sea_may_hold_the_saturated_salt_activity():
    """TEST.803: a halite sea holds the saturated rock-salt solution's 0.753 (GEN.1730), above the 0.65 the deliquescent brines are drawn to; any other chloride brine, and the other classes, stay in their drawn range."""
    def body(kind, activity):
        return types.SimpleNamespace(ocean_class=kind, water_activity=activity)
    assert hy.NACL_SATURATION_ACTIVITY > hy.OCEAN_CHEMISTRY["chloride brine"][1][1]
    assert _held_activity_range(body("chloride brine", hy.NACL_SATURATION_ACTIVITY)) == (0.30, hy.NACL_SATURATION_ACTIVITY)
    assert _held_activity_range(body("chloride brine", 0.5)) == hy.OCEAN_CHEMISTRY["chloride brine"][1]
    for kind in ("ice-sealed", "acid sulfate", "soda", "neutral"):
        assert _held_activity_range(body(kind, hy.NACL_SATURATION_ACTIVITY)) == hy.OCEAN_CHEMISTRY[kind][1]


def _moon(planet_class, mass_earth, radius_km, distance_au, **extra):
    return _body(planet_class, 100.0, 0.0, mass_earth=mass_earth, radius_km=radius_km, is_moon=True,
                 primary_mass_kg=constants.JUPITER_MASS_TO_KG, distance=distance_au, **extra)


def test_the_tide_stored_with_the_heat_model_thickens_the_melt_of_a_lid():
    """GEN.737: the hydrosphere reads the tide the heat model stored (`tidal_flux_w_m2`) and adds it to the body's own heat flow; it no longer
    draws an eccentricity or a resonance boost of its own."""
    for seed in range(8):
        draw.set_run_seed(seed)
        europa = _moon("D", 8.0e-3, 1560.8, 6.709e8 / constants.AU_TO_M, tidal_flux_w_m2=4.6e-3)
        _generate_hydrosphere(europa, 0.002)
        assert europa.tidal_flux_w_m2 == 4.6e-3
        draw.set_run_seed(seed)
        cold = _moon("D", 8.0e-3, 1560.8, 6.709e8 / constants.AU_TO_M)
        _generate_hydrosphere(cold, 0.002)
        assert not hasattr(cold, "tidal_flux_w_m2")
        assert (europa.ice_shell_km or 0.0) <= (cold.ice_shell_km or 0.0)  # more heat from below, a thinner lid


def test_the_tide_is_in_the_chemical_energy_of_an_ocean_under_ice():
    from planetgen.physics import habitability_world as hw
    body = types.SimpleNamespace(body_type="t", surface_temperature=100.0, tidal_flux_w_m2=0.004)
    values = {"hydrosphere": "ice-covered ocean"}
    heat = 0.002 + body.tidal_flux_w_m2
    assert hw.energy_flux_w_m2(values, None, None, heat) == pytest.approx(hw.CHEMICAL_SHARE * 0.006)
    assert hw.energy_flux_w_m2(values, None, None, heat) > 2.5 * hw.energy_flux_w_m2(values, None, None, 0.002)


def test_gen833_a_small_icy_moon_that_holds_a_thick_ice_shell_is_covered_by_it():
    """GEN.833: a cold moon of 200 km radius with a fifth of its mass as water is ice through its outer layers; the ground draw
    reads its cover and it is all of the surface, not the toy cover of the water a liquid ocean would have had."""
    for seed in range(8):
        draw.set_run_seed(seed)
        moon = _body("D", 70.0, 0.0, mass_earth=3.0e-6, radius_km=200.0, is_moon=True, water_mass_fraction=0.2,
                     primary_mass_kg=constants.JUPITER_MASS_TO_KG, distance=0.01)
        _generate_hydrosphere(moon, 0.002)
        assert moon.hydrosphere in hy.FROZEN_COVER_STATES
        assert moon.ice_cover_fraction == 1.0                     # GEN.1567: the ice is kept apart from the liquid sea
        if moon.hydrosphere == "ice":                             # ice through and through: no liquid sea, and the ice lies on land that stays land
            assert moon.ocean_fraction == 0.0 and moon.land_fraction == 1.0
        else:                                                     # an ice lid over its sea
            assert moon.ocean_fraction + moon.land_fraction == pytest.approx(1.0) and moon.ocean_fraction <= moon.ice_cover_fraction


def test_gen833_the_cover_follows_the_water_the_body_holds():
    """GEN.833: a frozen body with little water is covered in part, and one with more water is covered more."""
    covers = []
    for water in (1e-5, 1e-4, 1e-3, 1e-2, 0.2):
        body = types.SimpleNamespace(mass=3.0e-6 * EARTH, radius=200.0, water_mass_fraction=water)
        gravity = 3.0e-6 / (200.0 / 6371.0) ** 2 * constants.EARTH_GRAVITY
        covers.append(hy.frozen_cover(body, gravity))
    assert covers == sorted(covers) and covers[0] < 0.5 and covers[-1] == 1.0
    assert hy.frozen_cover(types.SimpleNamespace(mass=EARTH, radius=6371.0, water_mass_fraction=0.0), constants.EARTH_GRAVITY) == 0.0


def test_gen833_below_earths_gravity_ice_relief_does_not_grow_but_a_rock_basins_does():
    layer_km = 5.0
    small = 0.05 * constants.EARTH_GRAVITY
    assert hy.ocean_fraction(layer_km, small, icy=True) == hy.ocean_fraction(layer_km, constants.EARTH_GRAVITY, icy=True)
    assert hy.ocean_fraction(layer_km, small, icy=True) > hy.ocean_fraction(layer_km, small)
    heavy = 3.0 * constants.EARTH_GRAVITY
    assert hy.ocean_fraction(layer_km, heavy, icy=True) == hy.ocean_fraction(layer_km, heavy)


def test_gen1222_a_thick_cold_lid_does_not_melt_its_own_base_under_the_surface_temperature():
    """GEN.1222: the pressure of a lid lowers its base melting point, but not past the ice III triple point; with no floor a cold, low-heat
    body's thick lid pulled its base under 25 K, the shell came out 0 and the body a liquid ocean at the surface."""
    gravity = 0.1
    for flux in (1e-6, 1e-5, 1e-4, 1e-3):
        shell = hy.pressure_melted_shell_km(flux, 25.0, gravity)
        assert shell > 0.0
        assert shell >= hy.ice_shell_thickness_km(flux, 25.0, wl.ICE_IH_III_TRIPLE_K)
    # the Earth-like case stays where it was: a warm top under a thin lid is untouched by the floor
    assert hy.pressure_melted_shell_km(0.06, 273.0 - 1.0, 9.8) == pytest.approx(hy.ice_shell_thickness_km(0.06, 272.0, hy.WATER_MELTING_K), rel=0.2)


def test_gen1222_a_warm_world_under_a_crushing_air_has_no_surface_ocean():
    """GEN.1222: at 278 K under 4.5 GPa the water is high-pressure ice all the way down, so the state is `ice` and no ocean column is stored (it was
    `surface ocean` with no ocean depth, chemistry or pH)."""
    draw.set_run_seed(1222)
    crushed = _body("O", 278.0, 4.5e9, mass_earth=3.6, radius_km=9000.0)
    _generate_hydrosphere(crushed, 0.087)
    assert crushed.hydrosphere == "ice" and crushed.ocean_depth_km is None and crushed.ocean_class is None
    assert crushed.ice_shell_km and crushed.ice_shell_km == crushed.hp_ice_km


def test_gen1147_the_cover_rises_with_the_water_through_the_two_level_surface():
    """GEN.1147: no land only when the water is a few kilometres deep, the continents come up over the first kilometre, Earth's layer covers 0.71 and
    the cover is one only past about two Earth oceans; heavier gravity flattens the relief, so the same water covers more."""
    g = constants.EARTH_GRAVITY
    covers = [hy.ocean_fraction(layer, g) for layer in (0.0, 0.01, 0.2, 0.64, 1.3, 2.7, 3.4, 5.0, 12.0)]
    assert covers == sorted(covers) and covers[0] == 0.0 and covers[-1] == 1.0
    assert hy.ocean_fraction(0.64, g) == pytest.approx(0.5, abs=0.02) and hy.ocean_fraction(0.2, g) == pytest.approx(0.27, abs=0.02)
    assert 0.55 < hy.ocean_fraction(1.3, g) < 0.65     # the shelf between the continents and the basins: a real range of partial land
    assert hy.ocean_fraction(2.0, 3.0 * g) > hy.ocean_fraction(2.0, g) > hy.ocean_fraction(2.0, g / 3.0)


def test_gen1567_the_ice_of_a_frozen_body_is_not_counted_in_its_sea():
    """GEN.1567: `ocean_fraction` is the liquid sea alone and `ice_cover_fraction` the ice; a body that is ice through has no sea and all its land, a liquid world no ice, a dry one neither."""
    seen = set()
    for seed in range(12):
        draw.set_run_seed(seed)
        for water, temperature in ((0.2, 70.0), (0.05, 150.0), (2e-3, 288.0), (1e-9, 288.0)):
            body = _body("D", temperature, 0.0 if temperature < 100.0 else 101325.0, mass_earth=3.0e-6 if temperature < 100.0 else 1.0,
                         radius_km=200.0 if temperature < 100.0 else 6371.0, water_mass_fraction=water)
            _generate_hydrosphere(body, 0.002)
            seen.add(body.hydrosphere)
            assert body.ocean_fraction + body.land_fraction == pytest.approx(1.0)
            if body.hydrosphere == "ice":
                assert body.ocean_fraction == 0.0 and body.land_fraction == 1.0 and body.ice_cover_fraction > 0.0
            elif body.hydrosphere in ("surface ocean", "brine seep", "hycean"):
                assert body.ice_cover_fraction == 0.0 and body.ocean_fraction > 0.0
            elif body.hydrosphere == "ice-covered ocean":
                assert body.ice_cover_fraction >= body.ocean_fraction > 0.0
            elif body.hydrosphere in ("dry", "vapor"):
                assert body.ocean_fraction == 0.0 and body.ice_cover_fraction == 0.0
    assert "ice" in seen or "ice-covered ocean" in seen


def test_gen1567_water_cover_is_the_larger_of_the_sea_and_the_ice():
    assert hy.water_cover(types.SimpleNamespace(ocean_fraction=0.7, ice_cover_fraction=0.0)) == 0.7
    assert hy.water_cover(types.SimpleNamespace(ocean_fraction=0.0, ice_cover_fraction=0.4)) == 0.4
    assert hy.water_cover(types.SimpleNamespace(ocean_fraction=None, ice_cover_fraction=None)) == 0.0


def test_gen1573_a_heavy_ocean_sinks_its_basins_and_keeps_the_continents_dry_until_the_basin_is_too_deep():
    """GEN.1573 ([R0914: Eq. 10]): Earth's 2.7 km layer still covers 0.71; more water deepens the basins instead of flooding the land
    (cover never falls, and stays under a waterworld's until the mean basin passes 11.4 km / g~); past it the continents go under."""
    g = constants.EARTH_GRAVITY
    assert hy.ocean_fraction(2.7, g) == pytest.approx(0.71, abs=0.02)
    layers = [0.5, 1.0, 2.0, 2.7, 3.5, 4.5, 5.5, 6.5, 6.84, 7.5, 8.0, 9.0, 10.0, 14.0, 40.0]
    covers = [hy.ocean_fraction(layer, g) for layer in layers]
    assert covers == sorted(covers)                                    # monotone in the load
    assert max(covers[3:8]) < 0.75                                      # 2.7 to 6.5 km: land left (the code flooded at 4 to 5 km)
    assert hy.ocean_fraction(6.0, g) < 0.75 and hy.ocean_fraction(10.0, g) == 1.0
    basin = hy.ISOSTATIC_BASIN_KM * hy.HYPSOMETRY[0][0]                  # the layer whose basin is as deep as they get at 1 g
    assert hy.ocean_fraction(basin * 1.5, g) == 1.0 and hy.ocean_fraction(basin * 0.95, g) < 0.8
    for gravity in (0.5 * g, 2.0 * g):                                    # the limit scales as 1 / g
        limit = basin * g / gravity
        assert hy.ocean_fraction(limit * 0.9, gravity) < 0.8 < hy.ocean_fraction(limit * 1.4, gravity)


def test_gen1573_the_ice_of_a_frozen_body_does_not_sink_its_basins():
    assert hy.ocean_fraction(6.0, constants.EARTH_GRAVITY, icy=True) > 0.95
    assert hy.ocean_fraction(6.0, constants.EARTH_GRAVITY) < 0.75


def test_a_little_water_under_a_thick_hot_air_stands_as_vapor_and_a_deep_sea_does_not():
    """GEN.1773: 1.4e20 kg of water on a Venus-mass body (about 26 bar if it were all vapor) at 586 K is under water's saturation pressure there (about 75 bar), so it is all
    vapor even under 118 bar of air that keeps it from boiling; the same body with an Earth ocean's mass per area (about 270 bar) is saturated and keeps its sea."""
    venus = types.SimpleNamespace(mass=4.867e24, radius=6052.0)
    gravity = 8.87
    area = 4.0 * 3.141592653589793 * (venus.radius * 1000.0) ** 2
    assert hy._all_vapor(venus, 1.36e20, 586.0, gravity)
    assert not hy._all_vapor(venus, 270e5 * area / gravity, 586.0, gravity)
    assert not hy._all_vapor(venus, 1.36e20, 700.0, gravity)        # past the critical point there is no saturation curve to compare with


def test_the_relief_of_a_small_water_rich_body_is_bounded_by_its_radius():
    """GEN.1951: relief scaled as 1 / g, so a 60 km body at 0.005 g had basins hundreds of km deep."""
    small_g = 0.005 * constants.EARTH_GRAVITY
    free = hy.relief_scale(small_g)
    held = hy.relief_scale(small_g, radius_km=60.0)
    assert free > 100.0 and held < 60.0 / hy.ISOSTATIC_BASIN_KM + 1e-9
    assert hy.relief_scale(constants.EARTH_GRAVITY, radius_km=6371.0) == pytest.approx(1.0)
    assert 0.0 <= hy.ocean_fraction(1.0, small_g, radius_km=60.0) <= 1.0
