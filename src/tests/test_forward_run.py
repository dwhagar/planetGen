"""GEN.2169: one forward run for the update and the view (`physics/forward_run.py`)."""

import math

import numpy as np
import pytest

from planetgen.physics import constants, kepler, orbit_path, perturbed_pass, propagator
from planetgen.physics import forward_run as fr

G = constants.G
SUN = 1.989e30
AU = constants.AU_M
YEAR = constants.SECONDS_PER_YEAR
EARTH = 5.97e24


def _planet(mass, a, phase=0.0, radius=6.4e6):
    speed = math.sqrt(G * SUN / a)
    return perturbed_pass.Body(mass, radius, (a * math.cos(phase), a * math.sin(phase), 0.0), (-speed * math.sin(phase), speed * math.cos(phase), 0.0))


def test_a_quiet_group_is_one_closed_form_piece_whatever_the_samples_ask():
    bodies = [_planet(EARTH, AU), _planet(EARTH, 1.5 * AU, 1.0)]
    run = fr.forward_run(SUN, bodies, ["a", "b"], 0.0, 10.0 * YEAR, samples=8)
    assert run.pieces == ((propagator.TIER_CLOCKWORK, "clockwork", 0.0, 0),)
    assert run.event is None and run.end_s == 10.0 * YEAR
    position, _ = kepler.universal_step(bodies[0].position_m, bodies[0].velocity_m_s, G * SUN, 10.0 * YEAR)
    assert np.allclose(run.paths["a"].state_at(10.0 * YEAR)[0], position, rtol=0, atol=1.0)


def test_a_flagged_group_is_moved_in_the_pieces_asked_and_the_paths_pass_through_every_sample():
    bodies = [_planet(EARTH, AU), _planet(EARTH, 1.5 * AU, 1.0)]
    run = fr.forward_run(SUN, bodies, ["a", "b"], 0.0, 4.0 * YEAR, samples=8, flagged=True)
    assert len(run.pieces) == 8 and all(piece[1] == "wisdom-holman" for piece in run.pieces)
    path = run.paths["a"]
    assert len(path.times_s) == 9 and path.times_s[0] == 0.0 and path.times_s[-1] == pytest.approx(4.0 * YEAR)
    assert isinstance(path, orbit_path.Path)
    middle = path.state_at(2.0 * YEAR)[0]
    assert abs(math.hypot(*middle) - AU) < 0.01 * AU


def test_an_outside_perturber_comes_back_with_its_own_path():
    star = perturbed_pass.Body(2.0e30, 7.0e8, (60.0 * AU, 20.0 * AU, 0.0), (-3.0e3, 0.0, 0.0))
    run = fr.forward_run(SUN, [_planet(EARTH, AU)], ["earth"], 0.0, 0.5 * YEAR, samples=4, perturbers=[star], perturber_ids=["flyby"])
    assert set(run.paths) == {"earth", "flyby"}
    assert all(piece[0] == propagator.TIER_IAS15 for piece in run.pieces)


def test_a_contact_ends_the_run_at_its_time_and_is_marked_preview():
    # two planets a hundredth of an AU apart closing at 10 km/s along one line: they touch within days
    speed = math.sqrt(G * SUN / AU)
    first = perturbed_pass.Body(EARTH, 6.4e6, (AU, 0.0, 0.0), (5.0e3, speed, 0.0))
    second = perturbed_pass.Body(EARTH, 6.4e6, (AU + 0.01 * AU, 0.0, 0.0), (-5.0e3, speed, 0.0))
    run = fr.forward_run(SUN, [first, second], ["inner", "outer"], 0.0, 0.5 * YEAR, samples=4, flagged=True)
    assert run.event is not None and run.event.preview is True
    assert {run.event.first, run.event.second} == {"inner", "outer"}
    assert run.event.kind == "contact" and run.end_s == pytest.approx(run.event.time_s)
    assert 0.0 < run.end_s < 20.0 * 86400.0


def test_a_bad_request_is_refused():
    with pytest.raises(fr.ForwardRunError):
        fr.forward_run(SUN, [_planet(EARTH, AU)], ["a", "b"], 0.0, YEAR)
    with pytest.raises(fr.ForwardRunError):
        fr.forward_run(SUN, [_planet(EARTH, AU)], ["a"], YEAR, 0.0)
