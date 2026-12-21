"""OPS.311: the physics says it is moving through a hook its caller sets (`util/alive.py`), and a world's final pass tells the unit at each step of an air solve."""

from planetgen.util import alive


def test_moving_does_nothing_where_nobody_is_listening():
    alive.moving()


def test_a_block_hears_every_step_and_the_one_before_it_comes_back_after():
    outer, inner = [], []
    with alive.reporting(lambda: outer.append(1)):
        alive.moving()
        with alive.reporting(lambda: inner.append(1)):
            alive.moving()
            alive.moving()
        alive.moving()
    alive.moving()
    assert (len(outer), len(inner)) == (2, 2)


def test_a_block_that_fails_gives_the_hook_back():
    heard = []
    try:
        with alive.reporting(lambda: heard.append(1)):
            raise ValueError("a failed solve")
    except ValueError:
        pass
    alive.moving()
    assert heard == []


def test_each_step_of_an_air_solve_is_a_beat_of_the_unit(monkeypatch):
    """A body's final pass in `StarSystem` (`_finish_planet`) reports each step of the solves it makes to `bodybeat.settled`."""
    from planetgen.generation import bodybeat, system
    beats = []
    monkeypatch.setattr(bodybeat, "settled", lambda: beats.append(1))
    steps_seen = []

    def fake_refresh(body):
        for _ in range(3):
            alive.moving()
            steps_seen.append(1)

    monkeypatch.setattr(system.planetPhysics, "refresh_at_final_age", fake_refresh)
    for name in ("update_heat",):
        monkeypatch.setattr(system.interior_heat, name, lambda body: None)
    monkeypatch.setattr(system.planetPhysics, "prepare_class", lambda body: None)
    monkeypatch.setattr(system.magnetism, "generate_stellar_induction", lambda body: None)
    monkeypatch.setattr(system.planetLife, "apply_life_data", lambda body: None)
    monkeypatch.setattr(system.planetLife, "decide_flavor_text", lambda body: None)
    from types import SimpleNamespace
    system.StarSystem._finish_planet(SimpleNamespace(_set_life_energy=lambda body: None), object())
    assert len(steps_seen) == 3 and len(beats) == 3 + 1       # the three steps and the pass's own closing beat
