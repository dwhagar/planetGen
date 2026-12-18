# tests/test_orbit_velocity.py

"""GEN.121: every body's velocity, set at generation, stored, kept in step with its position and loaded back."""

import math

import pytest

from planetgen.db import store
from planetgen.galaxy.sector import SpaceSector
from planetgen.galaxy.system_position import galactic_velocity_ms
from planetgen.generation.comet import Comet
from planetgen.generation.config import SystemConfig
from planetgen.generation.planet import Planet
from planetgen.generation.system import StarSystem
from planetgen.physics import body_state, constants as pc, planets, spin, vec3
from planetgen.physics import state_vectors as sv

KM_S_PER_AU_YR = pc.AU_TO_KM / pc.SECONDS_PER_YEAR


def _speed(body):
    return math.sqrt(body.velocity_x_kms ** 2 + body.velocity_y_kms ** 2 + body.velocity_z_kms ** 2)


def _system(predicate):
    for _ in range(300):
        cfg = SystemConfig()
        cfg.COMETS = True        # GEN.1775: comets are asked for, not left to the draw
        system = StarSystem(system_config=cfg)
        if predicate(system):
            return system
    pytest.fail("no system matching")


def _with_planets_and_comets(system):
    return any(isinstance(p, Planet) for p in system.primary.orbiters) and bool(system.comets)


def test_a_planet_moon_and_comet_move_at_their_orbital_speed_along_their_orbit():
    system = _system(lambda s: _with_planets_and_comets(s) and any(getattr(p, "moons", None) for p in s.primary.orbiters))
    planet = next(p for p in system.primary.orbiters if isinstance(p, Planet) and p.moons)
    for body in (planet, planet.moons[0], system.comets[0]):
        assert _speed(body) == pytest.approx(body.orbital_speed_kms, rel=1e-9)
    for body in (planet, planet.moons[0]):  # the velocity is vis-viva's (GEN.727: the orbit is an ellipse; a circle's is perpendicular to the radius)
        radius = math.sqrt(body.position_x ** 2 + body.position_y ** 2 + body.position_z ** 2)
        mu = (2.0 * math.pi / body.period) ** 2 * body.distance ** 3
        assert _speed(body) == pytest.approx(math.sqrt(mu * (2.0 / radius - 1.0 / body.distance)) * KM_S_PER_AU_YR, rel=1e-9)
    assert planet.spatial.get_speed("system") == pytest.approx(planet.orbital_speed_kms * 1000.0, rel=1e-9)


def test_a_comet_velocity_conserves_the_orbits_energy():
    system = _system(_with_planets_and_comets)
    comet = system.comets[0]
    mu = 4.0 * math.pi ** 2 * comet.primary_mass_solar
    position = (comet.position_x_au, comet.position_y_au, comet.position_z_au)
    velocity = tuple(v / KM_S_PER_AU_YR for v in (comet.velocity_x_kms, comet.velocity_y_kms, comet.velocity_z_kms))
    elements = sv.elements_from_state(position, velocity, mu)
    assert elements["periapsis_distance"] == pytest.approx(comet.perihelion_distance_au, rel=1e-6)
    assert elements["inclination"] == pytest.approx(math.radians(comet.inclination_deg), rel=1e-6, abs=1e-9)


def test_the_velocity_survives_a_dict_round_trip_and_staging():
    system = _system(_with_planets_and_comets)
    planet = next(p for p in system.primary.orbiters if isinstance(p, Planet))
    clone = Planet.from_dict(planet.to_dict(), system.star, system.system_config)
    assert (clone.velocity_x_kms, clone.velocity_y_kms, clone.velocity_z_kms) == pytest.approx(
        (planet.velocity_x_kms, planet.velocity_y_kms, planet.velocity_z_kms))
    comet = system.comets[0]
    again = Comet.from_dict(comet.to_dict(), system.system_config)
    assert (again.velocity_x_kms, again.velocity_y_kms, again.velocity_z_kms) == pytest.approx(
        (comet.velocity_x_kms, comet.velocity_y_kms, comet.velocity_z_kms))
    assert again.spatial.get_speed("system") == pytest.approx(comet.spatial.get_speed("system"))


def test_a_body_with_no_position_stages_its_velocity_until_it_has_one():
    comet = Comet(SystemConfig(), primary_mass_solar=1.0, orbit_type="elliptical")
    comet.spatial = None
    comet.velocity_x_kms, comet.velocity_y_kms, comet.velocity_z_kms = 1.0, 2.0, 3.0
    assert comet.spatial is None and comet.velocity_y_kms == 2.0
    comet.set_position_au(1.0, 0.0, 0.0)
    assert comet.spatial.get_velocity_vector("system") == pytest.approx((1000.0, 2000.0, 3000.0))
    assert comet.velocity_z_kms == pytest.approx(3.0)


def test_stars_move_on_the_rotation_curve_and_their_bodies_carry_it():
    speed = 220.0
    assert galactic_velocity_ms((8000.0, 0.0, 5.0), speed) == pytest.approx((0.0, 220_000.0, 0.0))
    assert galactic_velocity_ms((0.0, -3.0, 0.0), speed) == pytest.approx((220_000.0, 0.0, 0.0))
    assert galactic_velocity_ms((0.0, 0.0, 9.0), speed) == (0.0, 0.0, 0.0)
    assert galactic_velocity_ms((1.0, 0.0, 0.0), None) == (0.0, 0.0, 0.0)
    assert galactic_velocity_ms((1.0, 0.0, 0.0), 0.0) == (0.0, 0.0, 0.0)

    system = _system(_with_planets_and_comets)
    sector = SpaceSector("Moving", edge_ly=13.05)
    sector.place_in_galaxy((26000.0, 0.0, 0.0))
    entry = sector.add_system(system, position=(1.0, 0.0, 0.0))
    assert system.star.galactic_orbital_speed_kms > 0
    galactic = entry.spatial.get_velocity_vector("galactic")
    assert math.sqrt(sum(v * v for v in galactic)) == pytest.approx(system.star.galactic_orbital_speed_kms * 1000.0, rel=1e-6)
    planet = next(p for p in system.primary.orbiters if isinstance(p, Planet))
    # A planet's galactic velocity is its star's plus its own round it; its system velocity is its own.
    own = tuple(c * 1000.0 for c in (planet.velocity_x_kms, planet.velocity_y_kms, planet.velocity_z_kms))
    assert planet.spatial.get_velocity_vector("system") == pytest.approx(own)
    anchor = entry.spatial.get_velocity_vector("galactic") if not getattr(system, "binary_type", None) == "wide" else None
    if anchor is not None:
        assert planet.spatial.get_velocity_vector("galactic") == pytest.approx(
            tuple(a + o for a, o in zip(anchor, own)), abs=1e-6)
    for moon in getattr(planet, "moons", [])[:1]:
        moon_own = tuple(c * 1000.0 for c in (moon.velocity_x_kms, moon.velocity_y_kms, moon.velocity_z_kms))
        assert moon.spatial.get_velocity_vector("galactic") == pytest.approx(
            tuple(a + o for a, o in zip(planet.spatial.get_velocity_vector("galactic"), moon_own)), abs=1e-6)


def test_a_phenomenon_entry_moves_with_its_own_galactic_speed():
    from planetgen.generation.phenomena.compact_remnant import BlackHole

    sector = SpaceSector("Hole", edge_ly=13.05)
    hole = BlackHole(SystemConfig())
    sector.place_in_galaxy((0.0, 26000.0, 0.0))
    entry = sector.add_phenomenon(hole, "black-hole", position=(0.0, 0.0, 0.0))
    assert hole.galactic_orbital_speed_kms > 0
    velocity = entry.spatial.get_velocity_vector("galactic")
    assert velocity[0] < 0.0 and velocity[1] == pytest.approx(0.0, abs=1e-6)
    assert math.sqrt(sum(v * v for v in velocity)) == pytest.approx(hole.galactic_orbital_speed_kms * 1000.0, rel=1e-6)


# --- The database ------------------------------------------------------------------------

def _saved_system(mysql_config, with_moons=True):
    system = _system(lambda s: _with_planets_and_comets(s) and (not with_moons or any(
        getattr(p, "moons", None) for p in s.primary.orbiters)))
    conn = store.get_connection(mysql_config)
    try:
        with conn:
            system_id = store.insert_star_system(conn, system, system.system_config)
    finally:
        conn.close()
    return system, system_id


def test_a_saved_system_keeps_every_bodys_velocity(mysql_config):
    system, system_id = _saved_system(mysql_config)
    conn = store.get_connection(mysql_config)
    try:
        planets = conn.execute("SELECT * FROM planets WHERE star_system_id = ? ORDER BY orbital_index",
                               (system_id,)).fetchall()
        moons = conn.execute("SELECT * FROM moons WHERE star_system_id = ?", (system_id,)).fetchall()
        comets = conn.execute("SELECT * FROM comets WHERE star_system_id = ?", (system_id,)).fetchall()
        for row in list(planets) + list(moons) + list(comets):
            speed = math.sqrt(row["velocity_x_kms"] ** 2 + row["velocity_y_kms"] ** 2 + row["velocity_z_kms"] ** 2)
            assert speed == pytest.approx(row["orbital_speed_kms"], rel=1e-9)
        loaded = store.load_star_system(conn, system_id)
    finally:
        conn.close()
    original = next(p for p in system.primary.orbiters if isinstance(p, Planet) and p.moons)
    reloaded = next(p for p in loaded.primary.orbiters if isinstance(p, Planet) and p.name == original.name)
    assert (reloaded.velocity_x_kms, reloaded.velocity_y_kms, reloaded.velocity_z_kms) == pytest.approx(
        (original.velocity_x_kms, original.velocity_y_kms, original.velocity_z_kms))
    assert reloaded.spatial.get_speed("system") == pytest.approx(original.spatial.get_speed("system"))
    again = loaded.comets[0]
    assert again.spatial.get_speed("system") == pytest.approx(system.comets[0].spatial.get_speed("system"))


def test_advancing_the_orbits_moves_the_velocity_with_the_position(mysql_config):
    _system, system_id = _saved_system(mysql_config)
    conn = store.get_connection(mysql_config)
    try:
        store.advance_orbital_phases(conn, store.orbit_clock(conn, 0.37))
        store.advance_comet_orbits(conn, store.orbit_clock(conn, 0.37))
        loaded = store.load_star_system(conn, system_id)
        for table in ("planets", "moons"):
            for row in conn.execute(f"SELECT * FROM {table} WHERE star_system_id = ?", (system_id,)).fetchall():
                # the speed at the new place is vis-viva's, and the angular momentum is still along the orbit's normal
                position = tuple(row[f"position_{axis}_km"] for axis in "xyz")
                velocity = tuple(row[f"velocity_{axis}_kms"] for axis in "xyz")
                radius = math.sqrt(sum(c * c for c in position))
                mu = 4.0 * math.pi ** 2 * row["distance_km"] ** 3 / row["period_years"] ** 2   # km^3 / yr^2
                speed_km_yr = math.sqrt(sum(c * c for c in velocity)) * pc.SECONDS_PER_YEAR
                assert speed_km_yr ** 2 == pytest.approx(mu * (2.0 / radius - 1.0 / row["distance_km"]), rel=1e-7)
                momentum = (position[1] * velocity[2] - position[2] * velocity[1], position[2] * velocity[0] - position[0] * velocity[2],
                            position[0] * velocity[1] - position[1] * velocity[0])
                inclination, node = math.radians(row["orbital_inclination_deg"]), math.radians(row["orbital_ascending_node_deg"])
                normal = (math.sin(node) * math.sin(inclination), -math.cos(node) * math.sin(inclination), math.cos(inclination))
                if table == "moons":    # GEN.1352, GEN.2045: a moon's inclination and node are against the plane it was set in (its Laplace plane, or its planet's equator), the one the system's own turn gives
                    planet = next(body for host in loaded.hosts for body in host.orbiters if getattr(body, "db_id", None) == row["planet_id"])
                    moon = next(body for body in planet.moons if body.db_id == row["id"])
                    normal = spin.turn_to_axis(normal, planets._moon_frame_axis(moon, planet, spin.spin_axis_of(planet), vec3.unit(spin.orbit_normal_of(planet))))
                size = math.sqrt(sum(c * c for c in momentum))
                assert sum(m * n for m, n in zip(momentum, normal)) / size == pytest.approx(1.0, abs=1e-9)
        for row in conn.execute("SELECT * FROM comets WHERE star_system_id = ?", (system_id,)).fetchall():
            speed = math.sqrt(row["velocity_x_kms"] ** 2 + row["velocity_y_kms"] ** 2 + row["velocity_z_kms"] ** 2)
            assert speed == pytest.approx(row["orbital_speed_kms"], rel=1e-9)
            assert speed > 0.0
    finally:
        conn.close()


