"""A balance of the thermal and the gravitational tide cannot turn a planet past the fraction of its breakup rate no body exceeds (seen as the red
`test_orbital_motion` rotation-period test: a 3.5 Earth mass planet of 9 Earth radii at 6.2 hours, where it would leave the ground at 24)."""

import math

from planetgen.generation.config import SystemConfig
from planetgen.generation.system import StarSystem
from planetgen.physics import planets, spin, spin_torques
from planetgen.util import draw


def _rocky_planet_without_moons():
    for seed in range(1, 40):
        draw.set_run_seed(seed)
        cfg = SystemConfig()
        cfg.STAR_TYPE = "G2V"
        system = StarSystem(system_config=cfg)
        for planet in system.primary.orbiters:
            if planet.body_type == "t" and not planet.moons and not planet.build.born_moons:
                return planet
    raise AssertionError("no rocky planet without moons in 39 seeds")


def test_an_asynchronous_balance_faster_than_the_breakup_fraction_is_held_at_it(monkeypatch):
    planet = _rocky_planet_without_moons()
    breakup = spin.BREAKUP_FRACTION * spin.critical_spin_rad_s(planet.mass, planet.radius)
    too_fast = spin_torques.SpinResult(3.0 * breakup, None, "asynchronous")
    monkeypatch.setattr(planets.body_spin, "evolve", lambda *args, **kwargs: too_fast)
    planets.generate_spin(planet, planet.primary_mass_kg, birth=planet.build.birth_spin)
    assert math.isclose(planet.rotation_period_hours, 2.0 * math.pi / breakup / 3600.0, rel_tol=1e-9)


def test_a_balance_slower_than_the_breakup_fraction_is_left_as_it_is(monkeypatch):
    planet = _rocky_planet_without_moons()
    breakup = spin.BREAKUP_FRACTION * spin.critical_spin_rad_s(planet.mass, planet.radius)
    slow = spin_torques.SpinResult(0.1 * breakup, None, "asynchronous")
    monkeypatch.setattr(planets.body_spin, "evolve", lambda *args, **kwargs: slow)
    planets.generate_spin(planet, planet.primary_mass_kg, birth=planet.build.birth_spin)
    assert math.isclose(planet.rotation_period_hours, 2.0 * math.pi / (0.1 * breakup) / 3600.0, rel_tol=1e-9)


def test_a_giant_drawn_a_day_past_what_it_can_hold_is_held_at_the_breakup_fraction(monkeypatch):
    """GEN.2068: a giant's day is drawn 8 to 20 hours; a puffy one at that day stood at 1.37 of its breakup."""
    import types
    giant = types.SimpleNamespace(body_type="g", is_moon=False, mass=3.0e26, radius=1.2e5)      # about 0.16 Jupiter masses at 1.7 Jupiter radii
    critical = spin.critical_spin_rad_s(giant.mass, giant.radius)
    monkeypatch.setattr(spin, "planet_day_hours", lambda body_type: 8.0)
    monkeypatch.setattr(planets.giant_tilt, "tilt_after_merger_deg", lambda mass, radius, tilt: tilt)
    assert 2.0 * math.pi / (8.0 * 3600.0) > spin.BREAKUP_FRACTION * critical      # the drawn day is past what it can hold
    with draw.bound(5):
        rate, _tilt, _units = planets.draw_birth_spin(giant)
    assert math.isclose(rate, spin.BREAKUP_FRACTION * critical, rel_tol=1e-12)


def test_a_giant_that_can_hold_its_drawn_day_keeps_it(monkeypatch):
    import types
    jupiter_like = types.SimpleNamespace(body_type="g", is_moon=False, mass=1.898e27, radius=7.1e4)
    monkeypatch.setattr(spin, "planet_day_hours", lambda body_type: 10.0)
    monkeypatch.setattr(planets.giant_tilt, "tilt_after_merger_deg", lambda mass, radius, tilt: tilt)
    with draw.bound(5):
        rate, _tilt, _units = planets.draw_birth_spin(jupiter_like)
    assert math.isclose(rate, 2.0 * math.pi / (10.0 * 3600.0), rel_tol=1e-12)
