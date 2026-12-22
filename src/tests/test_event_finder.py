# tests/test_event_finder.py

"""GEN.2190 and GEN.2193: the Path record and the event finder."""

import math

import pytest

from planetgen.physics import collision_screen, constants, event_finder, event_record, orbit_path
from planetgen.physics import orbit_value as ov
from planetgen.util import draw

G = constants.G
SUN = 1.989e30
AU = 1.495978707e11
YEAR = constants.SECONDS_PER_YEAR


def _circular(inclination_deg, phase_rad, a=AU, mass=1.0e20):
    return ov.Orbit.from_elements("sun", G * SUN, a, 0.0, math.radians(inclination_deg), 0.0, 0.0, phase_rad, mass_kg=mass)


def _meeting_pair(hours=200.0):
    """Two circular orbits of one axis, one tilted 10 degrees about the node line, both reaching the node together `hours` from now."""
    a = AU
    n = math.sqrt(G * SUN / a ** 3)
    meet_s = hours * 3600.0
    phase = -n * meet_s
    return _circular(0.0, phase), _circular(10.0, phase), meet_s


def test_a_path_reproduces_its_samples_and_interpolates_a_kepler_orbit_to_fourth_order():
    orbit = _circular(0.0, 0.0)
    path = orbit_path.from_orbit(orbit, 0.0, 2.0e6, 21)
    for t, p, v in zip(path.times_s, path.positions_m, path.velocities_m_s):
        assert path.state_at(t)[0] == pytest.approx(p, rel=1e-12) and path.state_at(t)[1] == pytest.approx(v, rel=1e-12)
    t = 1.234567e6
    exact = orbit.state_at(t)
    assert path.state_at(t)[0] == pytest.approx(exact[0], rel=0, abs=100.0)  # a hundred metres on 1.5e11, with 1e5 s between samples
    with pytest.raises(orbit_path.PathError):
        path.state_at(3.0e6)
    assert path.integrator == "kepler"


def test_a_path_refuses_a_bad_record():
    with pytest.raises(orbit_path.PathError):
        orbit_path.Path((0.0,), ((0.0, 0.0, 0.0),), ((0.0, 0.0, 0.0),))
    with pytest.raises(orbit_path.PathError):
        orbit_path.Path((1.0, 0.0), ((0.0,) * 3, (0.0,) * 3), ((0.0,) * 3, (0.0,) * 3))


def test_the_contact_of_two_crossing_orbits_is_found_at_the_right_time():
    first, second, meet_s = _meeting_pair()
    radius = 1.0e7
    found = event_finder.find(first, second, 0.0, 3.0e6, radius, radius, ("a", "b"), regular=True)
    assert found is not None and found.kind == "collision"
    relative_speed = 2.0 * math.sqrt(G * SUN / AU) * math.sin(math.radians(5.0))
    time_s = found.time_yr * YEAR
    assert meet_s - 2.0 * radius / relative_speed * 1.1 < time_s <= meet_s
    assert found.forecast.basis == "integrated" and found.forecast.integrator == "kepler"
    assert found.number("separation_m") <= 2.0 * radius * 1.0001


def test_a_pass_is_not_missed_at_a_large_chunk():
    first, second, meet_s = _meeting_pair(hours=1500.0)
    found = event_finder.find(first, second, 0.0, 1.0e7, 1.0e7, 1.0e7, chunk_s=2.0e6)
    assert found is not None and abs(found.time_yr * YEAR - meet_s) < 5.0e4


def test_orbits_that_never_cross_are_dropped_by_the_screen():
    inner = _circular(0.0, 0.0, a=0.5 * AU)
    outer = _circular(0.0, 0.0, a=3.0 * AU)
    assert event_finder.find(inner, outer, 0.0, 1.0e8, 1.0e7, 1.0e7) is None


def test_a_miss_is_none():
    first, _second, _meet = _meeting_pair()
    offset = _circular(10.0, 1.0)  # same axis, tilted, but not at the node when the first is there
    assert event_finder.find(first, offset, 0.0, 2.0e6, 1.0e3, 1.0e3) is None


def test_a_path_can_stand_for_a_perturbed_body():
    first, second, meet_s = _meeting_pair()
    path = orbit_path.from_orbit(second, 0.0, 3.0e6, 3001)
    found = event_finder.find(first, second, 0.0, 3.0e6, 1.0e7, 1.0e7, paths={"second": path})
    assert found is not None and abs(found.time_yr * YEAR - meet_s) < 5000.0


def test_a_chaotic_group_is_forecast_only_to_its_horizon_and_the_law_time_is_seeded():
    first, second, _meet_s = _meeting_pair(hours=1.0e3)
    regular = event_finder.find(first, second, 0.0, 5.0e9, 1.0e7, 1.0e7, regular=True)
    chaotic = event_finder.find(first, second, 0.0, 5.0e9, 1.0e7, 1.0e7, regular=False)
    assert regular.forecast.horizon_yr == pytest.approx(5.0e9 / YEAR)  # a regular orbit is forecast to the end of the window
    assert chaotic.forecast.horizon_yr == pytest.approx(collision_screen.predictability_horizon_yr(False, first.period_s / YEAR))  # a chaotic one to its few Lyapunov times
    assert chaotic.forecast.horizon_yr < regular.forecast.horizon_yr
    one = event_finder.law_time(draw.Stream("law:1"), 1.0e6, 0.0, 1.0e8)
    two = event_finder.law_time(draw.Stream("law:1"), 1.0e6, 0.0, 1.0e8)
    assert one == two and one is not None and one > 0.0
    assert event_finder.law_time(draw.Stream("law:1"), 1.0, 0.0, 1.0e-12) is None
