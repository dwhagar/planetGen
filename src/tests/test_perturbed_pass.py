# tests/test_perturbed_pass.py

"""GEN.343: the perturbed pass (`physics/perturbed_pass.py`): against a direct three-body integration, energy in an isolated system, a head-on fall, a far pass against the tidal impulse, a long step against short ones."""

import math

import numpy as np
import pytest
from scipy.integrate import solve_ivp

from planetgen.physics import constants, kepler
from planetgen.physics import perturbed_pass as pp

G = constants.G
SUN = 1.989e30
AU = 1.495978707e11
YEAR = 3.15576e7
EARTH = 5.972e24
JUPITER = 1.898e27


def _circular(mass_host, a, phase=0.0, inclination=0.0):
    speed = math.sqrt(G * mass_host / a)
    return ((a * math.cos(phase), a * math.sin(phase), 0.0), (-speed * math.sin(phase), speed * math.cos(phase) * math.cos(inclination), speed * math.cos(phase) * math.sin(inclination)))


def _body(mass, a, phase=0.0, radius=7.0e7, **extra):
    position, velocity = _circular(SUN, a, phase)
    return pp.Body(mass, radius, position, velocity, **extra)


def _direct_barycentric(host_mass, bodies, dt):
    """An independent integration of the same problem in the barycentric frame, host as a body, to compare the pass with."""
    masses = np.array([host_mass] + [b.mass_kg for b in bodies])
    pos = np.vstack([np.zeros(3)] + [np.array(b.position_m) for b in bodies])
    vel = np.vstack([np.zeros(3)] + [np.array(b.velocity_m_s) for b in bodies])

    def rhs(_, y):
        p, v = y[:len(masses) * 3].reshape(-1, 3), y[len(masses) * 3:].reshape(-1, 3)
        acc = np.zeros_like(p)
        for i in range(len(masses)):
            for j in range(len(masses)):
                if i != j:
                    d = p[j] - p[i]
                    acc[i] += G * masses[j] * d / np.linalg.norm(d) ** 3
        return np.concatenate([v.ravel(), acc.ravel()])

    solution = solve_ivp(rhs, (0.0, dt), np.concatenate([pos.ravel(), vel.ravel()]), method="DOP853", rtol=1e-13, atol=1e-6)
    y = solution.y[:, -1]
    p = y[:len(masses) * 3].reshape(-1, 3)
    v = y[len(masses) * 3:].reshape(-1, 3)
    return p[1:] - p[0], v[1:] - v[0]


def test_a_pass_matches_a_direct_barycentric_integration_of_a_planet_and_a_near_sibling():
    bodies = [_body(JUPITER, 5.0 * AU, 0.0), _body(0.3 * JUPITER, 6.0 * AU, 0.4)]
    dt = 6.0 * YEAR
    result = pp.integrate(SUN, bodies, dt)
    pos, vel = _direct_barycentric(SUN, bodies, dt)
    for i, body in enumerate(result.bodies):
        assert np.allclose(body.position_m, pos[i], rtol=0, atol=1.0e-6 * AU)
        assert np.allclose(body.velocity_m_s, vel[i], rtol=1e-6, atol=1.0e-3)


def test_energy_and_angular_momentum_are_held_in_an_isolated_system_through_a_close_pass():
    bodies = [_body(JUPITER, 1.0 * AU, 0.0), _body(JUPITER, 1.02 * AU, 0.05)]
    result = pp.integrate(SUN, bodies, 3.0 * YEAR)
    assert result.converged and result.energy_error < 1.0e-8 and result.angular_momentum_error < 1.0e-8


def test_a_head_on_fall_follows_the_analytic_cycloid_and_the_pass_ends_at_contact():
    """A light body let go at rest at r0 falls radially: r = r0 (1 + cos eta) / 2 at t = sqrt(r0^3 / (8 G M)) (eta + sin eta). Half way down (eta = pi / 2) it is at r0 / 2."""
    r0 = 1.0 * AU
    t_half = math.sqrt(r0 ** 3 / (8.0 * G * SUN)) * (math.pi / 2.0 + 1.0)
    body = pp.Body(1.0e3, 1.0, (r0, 0.0, 0.0), (0.0, 0.0, 0.0))
    far = pp.Body(1.0, 1.0, (1.0e14, 0.0, 0.0), (0.0, 0.0, 0.0))
    result = pp.integrate(SUN, [body, far], t_half)
    assert result.bodies[0].position_m[0] == pytest.approx(r0 / 2.0, rel=1.0e-6)
    assert abs(result.bodies[0].position_m[1]) < 1.0e-3 * r0
    touching = pp.integrate(SUN, [pp.Body(1.0e3, 1.0e9, (r0, 5.0e9, 0.0), (0.0, 0.0, 0.0)), pp.Body(1.0e3, 1.0e9, (r0, -5.0e9, 0.0), (0.0, 0.0, 0.0))], 2.0e7)
    assert touching.event is not None and touching.event.kind == "contact" and 0.0 < touching.time_s < 2.0 * t_half


def test_a_far_pass_changes_a_planets_velocity_as_the_tidal_impulse_says():
    planet = _body(EARTH, 5.0 * AU, math.pi / 2.0)  # at right angles to the path, where the tidal impulse does not cancel
    distance = 50.0 * AU
    speed = 3.0e6
    start = (-8.0 * distance, distance, 0.0)
    perturber = pp.Body(SUN, 7.0e8, start, (speed, 0.0, 0.0))
    dt = 16.0 * distance / speed
    quiet = pp.integrate(SUN, [planet, pp.Body(1.0, 1.0, (1.0e14, 0.0, 0.0), (0.0, 0.0, 0.0))], dt)
    loud = pp.integrate(SUN, [planet, perturber], dt)
    dv_pass = np.array(loud.bodies[0].velocity_m_s) - np.array(quiet.bodies[0].velocity_m_s)
    r = np.array(planet.position_m)
    times = np.linspace(0.0, dt, 4001)
    tide = np.zeros(3)
    for t0, t1 in zip(times[:-1], times[1:]):
        d = np.array(start) + np.array([speed, 0.0, 0.0]) * 0.5 * (t0 + t1)
        norm = np.linalg.norm(d)
        tide += G * SUN * (3.0 * np.dot(r, d) * d / norm ** 5 - r / norm ** 3) * (t1 - t0)
    assert np.linalg.norm(dv_pass) == pytest.approx(np.linalg.norm(tide), rel=0.3)


def test_one_long_step_matches_thirty_short_ones():
    bodies = [_body(JUPITER, 5.0 * AU, 0.0), _body(0.3 * JUPITER, 6.0 * AU, 0.4)]
    whole = pp.integrate(SUN, bodies, 30.0 * YEAR)
    state = bodies
    for _ in range(30):
        state = list(pp.integrate(SUN, state, YEAR).bodies)
    for a, b in zip(whole.bodies, state):
        assert np.allclose(a.position_m, b.position_m, rtol=0, atol=1.0e-5 * AU)


def test_a_system_with_no_perturber_and_well_apart_planets_takes_the_clockwork():
    bodies = [_body(EARTH, 1.0 * AU, 0.0), _body(EARTH, 5.0 * AU, 1.0)]
    result = pp.advance(SUN, bodies, 7.0 * YEAR)
    assert result.steps == 0
    expected, _ = kepler.universal_step(bodies[0].position_m, bodies[0].velocity_m_s, G * SUN, 7.0 * YEAR)
    assert np.allclose(result.bodies[0].position_m, expected)


def test_close_siblings_or_a_perturber_make_it_integrate():
    close = [_body(JUPITER, 5.0 * AU, 0.0), _body(JUPITER, 5.2 * AU, 1.0)]
    assert pp.advance(SUN, close, YEAR).steps > 0
    far = [_body(EARTH, 1.0 * AU, 0.0)]
    perturber = pp.Body(SUN, 7.0e8, (1.0e13, 1.0e13, 0.0), (-1.0e3, 0.0, 0.0))
    assert pp.advance(SUN, far, YEAR, perturbers=[perturber]).steps > 0


def test_two_bodies_that_touch_end_the_pass_at_the_contact_time():
    a = pp.Body(JUPITER, 7.0e7, (5.0 * AU, 0.0, 0.0), (0.0, 0.0, 0.0))
    b = pp.Body(JUPITER, 7.0e7, (5.0 * AU + 1.0e9, 0.0, 0.0), (0.0, 0.0, 0.0))
    result = pp.integrate(SUN, [a, b], 1.0e6 * 10)
    assert result.event is not None and result.event.kind == "contact" and result.time_s < 1.0e7


def test_a_moon_inside_its_parents_roche_limit_ends_the_pass_with_a_roche_event():
    planet = pp.Body(JUPITER, 7.0e7, (5.0 * AU, 0.0, 0.0), (0.0, 13000.0, 0.0), density_kg_m3=1300.0)
    moon = pp.Body(7.0e22, 1.7e6, (5.0 * AU + 1.0e8, 0.0, 0.0), (0.0, 13000.0, 0.0), parent=0, density_kg_m3=3000.0)
    result = pp.integrate(SUN, [planet, moon], 1.0e4)
    assert result.event is not None and result.event.kind == "roche" and result.event.second == 0


def test_bad_inputs_are_refused():
    with pytest.raises(pp.PerturbedPassError):
        pp.integrate(SUN, [], YEAR)
    with pytest.raises(pp.PerturbedPassError):
        pp.integrate(SUN, [_body(EARTH, AU)], -1.0)
    with pytest.raises(pp.PerturbedPassError):
        pp.integrate(SUN, [pp.Body(1.0, 1.0, (0.0, 0.0, 0.0), (0.0, 0.0, 0.0))], 1.0)


def test_the_radau_spacings_are_the_roots_of_the_legendre_combination():
    """The eight-point Gauss-Radau rule on [0, 1] has the node 0 and the roots of (P7 + P8) / (1 + x) mapped from [-1, 1]; the table of the paper must be those roots."""
    from numpy.polynomial import legendre
    coefficients = np.zeros(9)
    coefficients[8] = coefficients[7] = 1.0
    roots = np.sort(legendre.legroots(coefficients).real)
    assert roots[0] == pytest.approx(-1.0, abs=1e-12)
    assert np.allclose((roots[1:] + 1.0) / 2.0, pp.RADAU, rtol=0, atol=1e-15)


def test_the_integrator_names_itself_and_holds_energy_through_an_eccentric_orbit():
    e = 0.9
    a = 1.0 * AU
    speed = math.sqrt(G * SUN / a * (1.0 + e) / (1.0 - e))
    body = pp.Body(1.0e3, 1.0, (a * (1.0 - e), 0.0, 0.0), (0.0, speed, 0.0))
    far = pp.Body(1.0, 1.0, (1.0e14, 0.0, 0.0), (0.0, 0.0, 0.0))
    period = 2.0 * math.pi * math.sqrt(a ** 3 / (G * SUN))
    result = pp.integrate(SUN, [body, far], 20.0 * period)
    assert result.integrator == "ias15" == pp.INTEGRATOR
    assert result.energy_error < 1.0e-11 and result.angular_momentum_error < 1.0e-11
    assert result.steps < 20 * 400  # a few hundred steps an orbit at e = 0.9, as many as the close part asks for


def test_a_head_on_close_pass_of_two_planets_far_from_the_origin_reaches_its_contact():
    # two Earth-mass planets 0.01 AU apart closing at 10 km/s: the step used to shrink below the rounding floor of the positions and the run stalled at 26,000 km
    speed = math.sqrt(constants.G * 1.989e30 / constants.AU_M)
    first = pp.Body(5.97e24, 6.4e6, (constants.AU_M, 0.0, 0.0), (5.0e3, speed, 0.0))
    second = pp.Body(5.97e24, 6.4e6, (1.01 * constants.AU_M, 0.0, 0.0), (-5.0e3, speed, 0.0))
    result = pp.integrate(1.989e30, [first, second], 0.5 * constants.SECONDS_PER_YEAR)
    assert result.event is not None and result.event.kind == "contact"
    assert result.steps < 1000 and result.energy_error < 1.0e-9
