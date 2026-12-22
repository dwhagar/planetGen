# tests/test_secular_rates.py

"""GEN.2191: the secular rates (`physics/secular_rates.py`) against their textbook limits."""

import math

import pytest

from planetgen.physics import constants
from planetgen.physics import secular_rates as sr

G = constants.G
SUN = 1.989e30
EARTH = 5.972e24
YEAR = constants.SECONDS_PER_YEAR


def test_general_relativity_gives_mercury_43_arcseconds_a_century():
    a, e = 5.7909e10, 0.2056
    rate = sr.gr_rates(a, e, G * SUN)["omega"]
    arcsec_per_century = math.degrees(rate) * 3600.0 * 100.0 * YEAR
    assert arcsec_per_century == pytest.approx(42.98, rel=0.01)


def test_j2_makes_a_sun_synchronous_orbit_turn_its_node_one_degree_a_day_eastward():
    mu, j2, radius = 3.986004418e14, 1.08263e-3, 6.378137e6
    rate = sr.j2_rates(7.078e6, 0.0, math.radians(98.19), mu, j2, radius)["node"]
    assert math.degrees(rate) * 86400.0 == pytest.approx(0.9856, rel=0.01)


def test_j2_leaves_the_periapsis_still_at_the_critical_inclination():
    critical = math.acos(1.0 / math.sqrt(5.0))
    assert sr.j2_rates(7.0e6, 0.01, critical, 3.986e14, 1.08e-3, 6.378e6)["omega"] == pytest.approx(0.0, abs=1e-18)


def test_the_kozai_critical_inclination_is_39_degrees():
    assert sr.KOZAI_CRITICAL_DEG == pytest.approx(39.23, abs=0.01)


def _evolve(i_deg, e0=0.01, omega_deg=45.0, orbits=4.0):
    t_k = 1.0e9
    elements = {"e": e0, "i": math.radians(i_deg), "node": 0.0, "omega": math.radians(omega_deg)}
    peak = e0
    for k in range(1, 41):
        elements = sr.advance_kozai(elements, t_k, orbits * t_k / 40.0, steps=400)
        peak = max(peak, elements["e"])
    return elements, peak


def test_the_kozai_quadrupole_conserves_its_two_integrals():
    start = {"e": 0.1, "i": math.radians(70.0), "node": 0.0, "omega": math.radians(30.0)}
    end = sr.advance_kozai(start, 1.0e9, 2.0e9, steps=4000)

    def kozai_constant(s):
        return math.sqrt(1.0 - s["e"] ** 2) * math.cos(s["i"])

    def energy(s):
        return (2.0 + 3.0 * s["e"] ** 2) * (3.0 * math.cos(s["i"]) ** 2 - 1.0) + 15.0 * s["e"] ** 2 * math.sin(s["i"]) ** 2 * math.cos(2.0 * s["omega"])

    assert kozai_constant(end) == pytest.approx(kozai_constant(start), rel=1e-6)
    assert energy(end) == pytest.approx(energy(start), rel=1e-6, abs=1e-6)


def test_a_near_circular_orbit_grows_eccentric_above_the_critical_inclination_and_not_below_it():
    _, high = _evolve(60.0)
    _, low = _evolve(20.0)
    assert high > 0.5
    assert low < 0.05
    expected_peak = math.sqrt(1.0 - (5.0 / 3.0) * math.cos(math.radians(60.0)) ** 2)
    assert high == pytest.approx(expected_peak, rel=0.05)  # e_max = sqrt(1 - 5/3 cos^2 i0)


def test_the_kozai_time_scales_as_the_cube_of_the_perturbers_distance():
    mu = G * SUN
    near = sr.kozai_time_s(1.5e11, mu, EARTH, 1.9e27, 7.8e11)
    far = sr.kozai_time_s(1.5e11, mu, EARTH, 1.9e27, 1.56e12)
    assert far / near == pytest.approx(8.0, rel=1e-9)


def test_rates_add_and_advance_the_elements_and_a_bad_input_is_refused():
    total = sr.total_rates(sr.gr_rates(1.0e11, 0.1, G * SUN), sr.j2_rates(1.0e11, 0.1, 0.2, G * SUN, 1.0e-7, 7.0e8))
    assert total["omega"] > sr.gr_rates(1.0e11, 0.1, G * SUN)["omega"] and total["e"] == 0.0
    moved = sr.advance_elements({"e": 0.1, "i": 0.2, "node": 0.0, "omega": 0.0}, total, 1.0e9)
    assert moved["omega"] == pytest.approx(total["omega"] * 1.0e9 % (2 * math.pi))
    with pytest.raises(sr.SecularError):
        sr.gr_rates(1.0e11, 1.2, G * SUN)
    with pytest.raises(sr.SecularError):
        sr.total_rates({"mass": 1.0})
