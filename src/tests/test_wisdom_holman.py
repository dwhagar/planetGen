# tests/test_wisdom_holman.py

"""N2: the Wisdom-Holman map (`physics/wisdom_holman.py`): a bounded energy error, agreement with the IAS15-class pass, the fixed grid and the encounter flag."""

import math

import numpy as np
import pytest

from planetgen.physics import constants, perturbed_pass
from planetgen.physics import wisdom_holman as wh

G = constants.G
SUN = 1.989e30
AU = 1.495978707e11
YEAR = 3.15576e7
JUPITER = 1.898e27
SATURN = 5.683e26


def _planet(mass, a, phase=0.0, e=0.0):
    r = a * (1.0 - e)
    speed = math.sqrt(G * SUN / a * (1.0 + e) / (1.0 - e))
    return perturbed_pass.Body(mass, 7.0e7, (r * math.cos(phase), r * math.sin(phase), 0.0), (-speed * math.sin(phase), speed * math.cos(phase), 0.0))


def _giants():
    return [_planet(JUPITER, 5.2 * AU, 0.0, 0.048), _planet(SATURN, 9.58 * AU, 2.0, 0.056)]


def test_the_energy_error_stays_small_and_bounded_over_hundreds_of_orbits():
    bodies = _giants()
    start = wh.energy(SUN, bodies)
    step = wh.default_step_s(SUN, bodies)
    worst = 0.0
    for _ in range(10):
        bodies = wh.advance(SUN, bodies, step, 400)
        worst = max(worst, abs(wh.energy(SUN, bodies) - start) / abs(start))
    assert worst < 1.0e-6


def test_it_agrees_with_the_ias15_class_pass_over_sixty_years():
    bodies = _giants()
    step = wh.default_step_s(SUN, bodies)
    steps = 100
    reached = wh.advance(SUN, bodies, step, steps)
    exact = perturbed_pass.integrate(SUN, bodies, steps * step)
    for a, b in zip(reached, exact.bodies):
        assert np.allclose(a.position_m, b.position_m, rtol=0, atol=2.0e-4 * AU)  # a second-order map: a phase error of about 1e-5 of the orbit radius over 60 years


def test_the_time_reached_is_a_whole_number_of_steps_and_no_step_is_shortened():
    bodies = _giants()
    step = wh.default_step_s(SUN, bodies)
    once = wh.advance(SUN, bodies, step, 10)
    twice = wh.advance(SUN, wh.advance(SUN, bodies, step, 4), step, 6)
    for a, b in zip(once, twice):
        assert np.allclose(a.position_m, b.position_m, rtol=0, atol=1.0e-9 * AU)
    with pytest.raises(wh.WisdomHolmanError):
        wh.advance(SUN, bodies, step, 2.5)


def test_the_encounter_flag_is_set_for_close_siblings_and_clear_for_well_spaced_ones():
    assert not wh.encounter_flag(SUN, _giants())
    close = [_planet(JUPITER, 5.2 * AU, 0.0), _planet(JUPITER, 5.25 * AU, 0.1)]
    assert wh.encounter_flag(SUN, close)


def test_a_unbound_body_or_a_test_body_is_refused():
    with pytest.raises(wh.WisdomHolmanError):
        wh.advance(SUN, [perturbed_pass.Body(0.0, 1.0, (AU, 0.0, 0.0), (0.0, 3.0e4, 0.0))], 1.0e5, 1)
    with pytest.raises(wh.WisdomHolmanError):
        wh.default_step_s(SUN, [perturbed_pass.Body(1.0, 1.0, (AU, 0.0, 0.0), (0.0, 6.0e4, 0.0))])
