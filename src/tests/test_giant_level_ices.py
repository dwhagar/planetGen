# tests/test_giant_level_ices.py

"""
The ices of a giant's air at the level it is stored for (GEN.1938).

A giant, a brown dwarf and an envelope store the air of their 1 bar level at that level's own temperature. The mixture is quoted for a thinner and warmer layer (0.3 bar at the
subject's layer temperature), so before GEN.1938 a cold giant listed more methane, ammonia and water vapor than its stored level can carry as a gas. The checks below hold the cap
to the saturation curves, the redistribution to its own arithmetic, and generated giants to the statement itself: no stored gas stands over its saturation pressure at the stored
temperature.
"""

import math

import pytest

from planetgen.generation.config import SystemConfig
from planetgen.generation.planet import Planet
from planetgen.generation.star import Star
from planetgen.physics import constants, mixture_giant as mg, saturation, surface_air
from planetgen.util import draw

BAR = 1.0e5


def clausius_bar(triple_k, triple_bar, sublimation_j_mol, temperature_k):
    """The vapor pressure over an ice by the Clausius-Clapeyron law from its triple point: an independent hand check of the saturation table."""
    return triple_bar * math.exp(-sublimation_j_mol / constants.GAS_CONSTANT * (1.0 / temperature_k - 1.0 / triple_k))


@pytest.mark.parametrize("formula, temperature_k, expected_bar", [
    ("CH4", 72.0, clausius_bar(90.69, 0.117, 9700.0, 72.0)),          # 4.2e-3 bar: a 72 K level holds 0.4 percent of methane
    ("NH3", 165.0, clausius_bar(195.4, 0.0606, 31200.0, 165.0)),      # 1.8e-3 bar
    ("H2O", 165.0, clausius_bar(273.16, 611.66e-5, 51060.0, 165.0)),  # 2.4e-9 bar
])
def test_the_cap_of_a_gas_is_its_saturation_pressure_at_the_levels_temperature(formula, temperature_k, expected_bar):
    assert mg.cap_bar(formula, temperature_k) == pytest.approx(expected_bar, rel=0.15)
    assert mg.cap_bar(formula, temperature_k) == saturation.saturation(formula, temperature_k).pressure_pa / saturation.BAR_TO_PA


def test_nothing_caps_a_gas_over_its_critical_point_or_a_gas_with_no_curve():
    assert mg.cap_bar("CH4", 200.0) is None          # critical at 190.6 K
    assert mg.cap_bar("H2", 60.0) is None            # critical at 33 K
    assert mg.cap_bar("He", 60.0) is None
    assert not saturation.has("PH3") and mg.cap_bar("PH3", 60.0) is None
    assert mg.cap_bar("LiCl", 1200.0) == mg.nasa_saturation_pa("LiCl", 1200.0) / saturation.BAR_TO_PA      # the one gas whose curve is the NASA database's


def test_a_gas_over_the_top_of_its_fit_goes_on_by_clausius_clapeyron_and_a_hot_level_is_not_refused():
    """Train 74: the cap of lithium chloride was read from the database at every temperature the solver asked for, and a hot step of the air solver (6480.5 K, over the 6000 K the
    fits cover) raised "no thermodynamic fit" and stopped the build of a hot giant. Above the top of the fits the curve goes on by Clausius-Clapeyron from the top edge (registry
    BD5), with the heat of the fit's own last 100 K; no value of the database is made up and no temperature is clamped."""
    top = 6000.0
    edge = mg.nasa_saturation_pa("LiCl", top)
    step = mg.CLAUSIUS_STEP_K
    below = mg.nasa_saturation_pa("LiCl", top - step)
    heat_over_r = -(math.log(edge) - math.log(below)) / (1.0 / top - 1.0 / (top - step))        # L / R, K
    assert 5.0e3 < heat_over_r < 3.0e4                                                           # 70 kJ/mol at 6000 K from the fit: under the 150 kJ/mol near the boiling point, as the heat of vaporization falls with temperature
    for temperature in (6000.5, 6480.5, 8000.0, 20000.0):
        expected = edge * math.exp(-heat_over_r * (1.0 / temperature - 1.0 / top))
        assert mg.nasa_saturation_pa("LiCl", temperature) == pytest.approx(expected, rel=1e-12)
        assert mg.cap_bar("LiCl", temperature) == pytest.approx(expected / saturation.BAR_TO_PA, rel=1e-12)
    ladder = [mg.nasa_saturation_pa("LiCl", t) for t in (5900.0, 6000.0, 6000.5, 6480.5, 8000.0)]
    assert ladder == sorted(ladder) and len(set(ladder)) == len(ladder)                          # hotter liquid, thicker vapor, with no step at the edge
    assert mg.nasa_saturation_pa("LiCl", 6000.5) == pytest.approx(edge, rel=1e-3)
    assert mg.nasa_saturation_pa("LiCl", 1655.0) / saturation.BAR_TO_PA == pytest.approx(1.0, rel=0.6)     # the normal boiling point of lithium chloride, 1,655 K, measured
    hot = {"H2": 0.9, "He": 0.09, "LiCl": 0.01}
    assert mg.held_at_level(hot, 6480.5, 1.0) is hot                  # a level that hot carries all of its lithium chloride: its cap is tens of bar over a bar


def test_an_air_with_no_gas_over_its_cap_is_given_back_as_it_is():
    shares = {"H2": 0.86, "He": 0.139, "CH4": 0.001}
    assert mg.held_at_level(shares, 160.0, 1.0) is shares          # the same object: a warm giant's stored numbers do not move by a rounding


def test_a_gas_over_its_cap_is_held_at_it_and_the_rest_fill_the_room_in_their_own_proportions():
    shares = {"H2": 0.84, "He": 0.14, "CH4": 0.02}
    held = mg.held_at_level(shares, 72.0, 1.0)
    cap = mg.cap_bar("CH4", 72.0)
    assert held["CH4"] == cap < 0.02
    assert math.fsum(held.values()) == pytest.approx(1.0, rel=1e-12)
    assert held["H2"] / held["He"] == pytest.approx(0.84 / 0.14, rel=1e-12)
    assert held["H2"] == pytest.approx(0.84 * (1.0 - cap) / 0.98, rel=1e-12)


def test_a_gas_the_room_pushes_over_its_cap_is_held_too():
    methane, argon = mg.cap_bar("CH4", 80.0), mg.cap_bar("Ar", 80.0)
    assert methane < 0.05 and 0.38 < argon < 0.42
    shares = {"H2": 0.3, "CH4": 0.3, "Ar": 0.95 * argon, "He": 0.4 - 0.95 * argon}        # the argon starts under its cap
    assert math.fsum(shares.values()) == pytest.approx(1.0, rel=1e-12) and shares["He"] > 0.0
    held = mg.held_at_level(shares, 80.0, 1.0)
    assert held["CH4"] == methane and held["Ar"] == argon            # the room the methane leaves would carry the argon over its own curve
    assert math.fsum(held.values()) == pytest.approx(1.0, rel=1e-12)
    assert held["H2"] / held["He"] == pytest.approx(shares["H2"] / shares["He"], rel=1e-12)


def test_a_thinner_level_carries_a_larger_share_of_the_same_gas():
    shares = {"H2": 0.84, "He": 0.14, "CH4": 0.02}
    layer_bar = mg.LAYER_PRESSURE_BAR["giant"]
    at_one_bar = mg.held_at_level(shares, 72.0, 1.0)["CH4"]
    at_the_quoted_layer = mg.held_at_level(shares, 72.0, layer_bar)["CH4"]
    assert layer_bar < 1.0
    assert at_the_quoted_layer == pytest.approx(at_one_bar / layer_bar, rel=1e-12)      # a saturation pressure is a pressure: the share it allows goes as 1 / P


def test_holding_an_air_twice_at_one_level_changes_nothing_the_first_hold_left():
    shares = {"H2": 0.85, "He": 0.14, "CH4": 0.01}
    once = mg.held_at_level(shares, 76.0, 1.0)
    assert once["CH4"] == mg.cap_bar("CH4", 76.0) < 0.01
    assert mg.held_at_level(once, 76.0, 1.0) is once


# mass (Earth masses), distance (AU), star: ice giants and small envelopes far out, cold and warm Jupiters, heavy giants their own heat keeps warm
GIANTS = [(17.0, 30.0, "G2V"), (8.0, 60.0, "M3V"), (17.0, 60.0, "G2V"), (318.0, 30.0, "G2V"), (318.0, 10.0, "K5V"), (17.0, 1.0, "M3V"), (95.0, 20.0, "G2V"),
          (1500.0, 10.0, "G2V"), (1500.0, 30.0, "K5V"), (318.0, 1.0, "G2V"), (54.0, 3.0, "G2V")]


@pytest.fixture(scope="module")
def airs():
    """`(planet, air)` of each body of `GIANTS`, the air being the solver's own record (`surface_air.Air`)."""
    solved = []
    real_solve = surface_air.solve

    def spy(setting, start_temperature_k):
        air = real_solve(setting, start_temperature_k)
        solved.append(air)
        return air

    made = []
    surface_air.solve = spy
    try:
        for mass_earth, distance_au, star_type in GIANTS:
            config = SystemConfig()
            config.STAR_TYPE = star_type
            del solved[:]
            with draw.bound(f"giant-level-ices:{star_type}:{mass_earth}:{distance_au}"):
                star = Star(config)
                planet = Planet(config, star, star.habitable_zone, distance_au, mass=mass_earth * constants.EARTH_MASS_TO_KG, moon_count=0)
            made.append((planet, solved[-1]))
    finally:
        surface_air.solve = real_solve
    return made


def _quoted_and_caps(air):
    """What the mixture quotes for the reference pressure, Pa, and what the stored level carries of each gas, Pa (`None` for a gas nothing caps)."""
    reference_pa = surface_air.REFERENCE_PRESSURE_BAR * BAR
    quoted = {formula: share * reference_pa for formula, share in air.mixture.mole_fractions.items()}
    caps = {formula: None if mg.cap_bar(formula, air.temperature_k) is None else mg.cap_bar(formula, air.temperature_k) * BAR for formula in quoted}
    return quoted, caps


def test_no_stored_gas_of_a_giant_stands_over_its_saturation_pressure_at_the_stored_level(airs):
    for planet, air in airs:
        assert air.mixture.family in surface_air.GIANT_FAMILIES and air.converged
        assert planet.surface_temperature == air.temperature_k
        _quoted, caps = _quoted_and_caps(air)
        for formula, partial in air.partials_pa.items():
            assert caps[formula] is None or partial <= caps[formula] * (1.0 + 1.0e-12), (planet.mass, formula, partial, caps[formula])
        assert air.pressure_pa == math.fsum(air.partials_pa.values())
        assert air.pressure_pa == pytest.approx(surface_air.REFERENCE_PRESSURE_BAR * BAR, rel=1e-6)       # what is under `STORE_MIN_FRACTION` is not stored


def test_methane_ammonia_and_water_vapor_are_each_held_on_a_giant_of_the_set(airs):
    # the precondition of the checks around this one: the mixtures of the set do quote more of each of the three ices than the stored level of some body carries
    held = set()
    for _planet, air in airs:
        quoted, caps = _quoted_and_caps(air)
        held |= {formula for formula, cap in caps.items() if cap is not None and quoted[formula] > cap}
    assert {"CH4", "NH3", "H2O"} <= held


def test_a_held_gas_is_stored_at_its_curve_and_the_gases_under_theirs_keep_their_proportions(airs):
    floor_pa = surface_air.STORE_MIN_FRACTION * surface_air.REFERENCE_PRESSURE_BAR * BAR
    at_the_curve = 0
    for _planet, air in airs:
        quoted, caps = _quoted_and_caps(air)
        for formula, cap in caps.items():
            if cap is None or quoted[formula] <= cap:
                continue
            if cap >= floor_pa:
                assert air.partials_pa[formula] == pytest.approx(cap, rel=1e-12)
                at_the_curve += 1
            else:
                assert formula not in air.partials_pa          # an ice whose curve is under what an air stores leaves the level altogether
        assert air.partials_pa["H2"] / air.partials_pa["He"] == pytest.approx(quoted["H2"] / quoted["He"], rel=1e-9)
        assert air.partials_pa["H2"] >= quoted["H2"]            # the room the ices leave is filled by the gases that stay
    assert at_the_curve >= 3


def test_a_giant_with_nothing_over_its_curve_stores_its_mixture_as_it_was_quoted(airs):
    untouched = 0
    for _planet, air in airs:
        quoted, caps = _quoted_and_caps(air)
        if any(cap is not None and quoted[formula] > cap for formula, cap in caps.items()):
            continue
        untouched += 1
        for formula, partial in air.partials_pa.items():
            assert partial == quoted[formula]          # to the last bit: the hold gives the mixture back as it is
    assert untouched >= 1
