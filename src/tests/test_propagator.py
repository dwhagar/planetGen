# tests/test_propagator.py

"""GEN.2159: the tier rule of the position query (`physics/propagator.py`): which tier a group gets and that each tier moves it as its own rule says."""

import math

import numpy as np
import pytest

from planetgen.physics import constants, kepler, perturbed_pass, propagator, secular_rates, state_vectors

G = constants.G
SUN = 1.989e30
AU = 1.495978707e11
YEAR = constants.SECONDS_PER_YEAR
JUPITER = 1.898e27
SATURN = 5.683e26
EARTH = 5.97e24


def _planet(mass, a, phase=0.0, e=0.0, inclination=0.0, radius=7.0e7):
    r = a * (1.0 - e)
    speed = math.sqrt(G * SUN / a * (1.0 + e) / (1.0 - e))
    return perturbed_pass.Body(mass, radius, (r * math.cos(phase), r * math.sin(phase), 0.0),
                               (-speed * math.sin(phase), speed * math.cos(phase) * math.cos(inclination), speed * math.cos(phase) * math.sin(inclination)))


def _giants():
    return [_planet(JUPITER, 5.2 * AU, 0.0, 0.048), _planet(SATURN, 9.58 * AU, 2.0, 0.056)]


def test_a_quiet_group_is_clockwork_and_each_body_goes_on_its_own_conic():
    bodies = _giants()
    answer = propagator.advance(SUN, bodies, 10.0 * YEAR)
    assert (answer.tier, answer.integrator, answer.grid_s, answer.steps) == (propagator.TIER_CLOCKWORK, "clockwork", 0.0, 0)
    assert answer.valid_until_s == 10.0 * YEAR
    for moved, body in zip(answer.bodies, bodies):
        position, _velocity = kepler.universal_step(body.position_m, body.velocity_m_s, G * SUN, 10.0 * YEAR)
        assert np.allclose(moved.position_m, position, rtol=0, atol=1.0)


def test_the_tier_climbs_with_the_flag_the_secular_time_and_the_neighbour():
    bodies = _giants()
    assert propagator.choose_tier(SUN, bodies, 1.0 * YEAR, secular_time_s=1.0e6 * YEAR) == propagator.TIER_CLOCKWORK
    assert propagator.choose_tier(SUN, bodies, 1.0e4 * YEAR, secular_time_s=1.0e6 * YEAR) == propagator.TIER_SECULAR
    assert propagator.choose_tier(SUN, bodies, 1.0 * YEAR, flagged=True) == propagator.TIER_WISDOM_HOLMAN
    assert propagator.choose_tier(SUN, bodies, 1.0 * YEAR, perturbers=[_planet(1.0e30, 50.0 * AU)]) == propagator.TIER_IAS15
    close = [_planet(JUPITER, 5.2 * AU, 0.0), _planet(JUPITER, 5.25 * AU, 0.01)]
    assert propagator.choose_tier(SUN, close, 1.0 * YEAR) == propagator.TIER_IAS15
    with pytest.raises(propagator.PropagatorError):
        propagator.choose_tier(SUN, bodies, -1.0)


def test_the_secular_tier_with_no_rates_is_the_clockwork_step():
    bodies = [_planet(EARTH, 1.0 * AU, 0.3, e=0.05)]
    secular = propagator.advance(SUN, bodies, 1.0e4 * YEAR, secular_time_s=1.0e5 * YEAR, rates=[dict.fromkeys(secular_rates.ELEMENT_KEYS, 0.0)])
    clock = propagator.advance(SUN, bodies, 1.0e4 * YEAR)
    assert secular.tier == propagator.TIER_SECULAR and clock.tier == propagator.TIER_CLOCKWORK
    assert np.allclose(secular.bodies[0].position_m, clock.bodies[0].position_m, rtol=0, atol=1.0e-3 * AU * 1.0e-6)


def test_the_secular_tier_turns_the_periapsis_by_the_rate_and_keeps_the_axis():
    body = _planet(EARTH, 1.0 * AU, 0.0, e=0.2)
    rate = {"e": 0.0, "i": 0.0, "node": 0.0, "omega": 1.0e-12}
    span = 5.0e3 * YEAR
    answer = propagator.advance(SUN, [body], span, secular_time_s=1.0e5 * YEAR, rates=[rate])
    before = state_vectors.elements_from_state(body.position_m, body.velocity_m_s, G * SUN)
    after = state_vectors.elements_from_state(answer.bodies[0].position_m, answer.bodies[0].velocity_m_s, G * SUN)
    assert after["semi_major_axis"] == pytest.approx(before["semi_major_axis"], rel=1e-9)
    assert after["eccentricity"] == pytest.approx(before["eccentricity"], rel=1e-9)
    assert (after["arg_periapsis"] - before["arg_periapsis"]) % (2.0 * math.pi) == pytest.approx(1.0e-12 * span, rel=1e-6)


def test_the_secular_tier_needs_its_rates():
    with pytest.raises(propagator.PropagatorError):
        propagator.advance(SUN, [_planet(EARTH, AU)], 1.0e4 * YEAR, secular_time_s=1.0e5 * YEAR)


def test_a_flagged_group_goes_on_the_map_with_a_grid_of_equal_steps():
    bodies = _giants()
    answer = propagator.advance(SUN, bodies, 60.0 * YEAR, flagged=True)
    assert (answer.tier, answer.integrator) == (propagator.TIER_WISDOM_HOLMAN, "wisdom-holman")
    assert answer.steps * answer.grid_s == pytest.approx(60.0 * YEAR, rel=1e-12)
    assert answer.valid_until_s is None
    exact = perturbed_pass.integrate(SUN, bodies, 60.0 * YEAR)
    for a, b in zip(answer.bodies, exact.bodies):
        assert np.allclose(a.position_m, b.position_m, rtol=0, atol=2.0e-4 * AU)


def test_an_outside_perturber_sends_the_group_to_the_pass_and_the_perturber_comes_back_last():
    bodies = [_planet(EARTH, 1.0 * AU)]
    star = perturbed_pass.Body(2.0e30, 7.0e8, (60.0 * AU, 20.0 * AU, 0.0), (-3.0e3, 0.0, 0.0))
    answer = propagator.advance(SUN, bodies, 0.5 * YEAR, perturbers=[star])
    assert (answer.tier, answer.integrator) == (propagator.TIER_IAS15, perturbed_pass.INTEGRATOR)
    assert len(answer.bodies) == 2 and answer.bodies[1].mass_kg == 2.0e30
    assert answer.steps > 0


def test_a_map_stepped_group_that_comes_into_the_encounter_radius_is_handed_to_the_pass():
    bodies = [_planet(EARTH, 1.0 * AU, 0.0, radius=6.4e6), _planet(EARTH, 1.03 * AU, math.pi, radius=6.4e6)]      # opposite at the start, 0.03 AU apart (inside three mutual Hill radii) in conjunction at 11.5 years
    assert propagator.choose_tier(SUN, bodies, 11.6 * YEAR, flagged=True) == propagator.TIER_WISDOM_HOLMAN
    answer = propagator.advance(SUN, bodies, 11.6 * YEAR, flagged=True)
    assert answer.tier == propagator.TIER_IAS15
    assert answer.integrator == "wisdom-holman+" + perturbed_pass.INTEGRATOR
    assert answer.time_s == pytest.approx(11.6 * YEAR, rel=1e-9) and answer.grid_s > 0.0
    gap = np.linalg.norm(np.array(answer.bodies[0].position_m) - np.array(answer.bodies[1].position_m))
    assert gap < 0.05 * AU       # the pass took over inside the encounter radius and carried the pair through the conjunction


def test_the_same_inputs_give_the_same_bits():
    bodies = _giants()
    first = propagator.advance(SUN, bodies, 20.0 * YEAR, flagged=True)
    second = propagator.advance(SUN, bodies, 20.0 * YEAR, flagged=True)
    assert [b.position_m for b in first.bodies] == [b.position_m for b in second.bodies]
