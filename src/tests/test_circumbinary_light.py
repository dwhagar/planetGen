# tests/test_circumbinary_light.py

"""GEN.1484: a planet of a close pair keeps the share of its light the two stars' eclipses leave, stored as `light_factor`; every other body keeps all of it.

TEST.887: what a planet of a pair may keep comes from the law, not from one system. Seen from the pair's own plane each star crosses the middle of the other once a period. The
overlap of two equal disks of radius `R`, summed along that track, is `16 R^3 / 3`, so two equal stars a distance `s` apart lose `8 R / (3 pi^2 s)` of their light, at any
distance of the planet. A planet whose orbit is tilted to that plane sees the crossings off-center, or only near its nodes, and loses less. So every factor lies between 1 less
the pair's edge-on loss and 1. (The test asked for more than 0.99, which was the number of the pair its seed once gave: two red dwarfs 8.5 radii apart lose 3.2 percent edge on,
and their planets tilted 5 to 6 degrees keep 0.976 to 0.977.)
"""

import math
from types import SimpleNamespace

import pytest

from planetgen.generation.config import SystemConfig
from planetgen.generation.system import StarSystem
from planetgen.physics import climate_draws, constants, eclipses, orbit_elements, radiation_field, spin
from planetgen.util import draw

from tests.fuzz_support import first_seed_with

PAIR_SEEDS = range(100000, 100200)
"""range: The run seeds searched for a close pair with planets (TEST.714: no seed is pinned, since a change to what the seeds draw moves the case)."""


def _is_a_close_pair_with_planets(system):
    return any(hasattr(p, "planet_class") and p.light_factor is not None for p in system.primary.orbiters)


@pytest.fixture(scope="module")
def pair_system():
    _seed, system = first_seed_with(lambda seed: StarSystem(system_config=SystemConfig()), _is_a_close_pair_with_planets,
                                    seeds=PAIR_SEEDS, what="a close pair with planets")
    return system


def _tilt_to_the_pair_deg(planet):
    """The angle between the planet's orbit and the plane its two stars swing in, degrees (as `eclipses.light_factor_of` takes it)."""
    pair = planet.star.pair_orbit
    return spin.obliquity_between(spin.orbit_normal_of(planet), spin.orbit_normal(pair.inclination_deg, pair.ascending_node_deg))


def _loss(planet, tilt_deg):
    """The share of the pair's light a planet at this planet's distance loses when its orbit is tilted `tilt_deg` to the pair's plane."""
    host = planet.star
    return eclipses.pair_light_lost(host.stars[0], host.stars[1], host.pair_orbit.separation_au, host.pair_orbit.period_years, float(planet.distance), tilt_deg, constants.AU_TO_KM)


def _is_lawful(factor, edge_on_loss):
    """Whether a stored factor is one the pair's eclipses can leave: none stored (no crossing seen, all the light kept), or at least what a planet in the pair's own plane
    keeps and less than all of it."""
    return factor is None or 1.0 - edge_on_loss - 1e-12 <= factor < 1.0


@pytest.mark.parametrize("separation_radii", [8.5, 20.0, 43.0])
def test_two_equal_stars_seen_from_their_own_plane_lose_the_closed_form_share_of_their_light(separation_radii):
    """`8 R / (3 pi^2 s)`: 3.2 percent for two stars 8.5 radii apart, 0.63 percent for two Suns 0.2 AU apart, the same from any distance."""
    star = SimpleNamespace(radius=1.0e5, luminosity=3.8e23)
    separation_au = separation_radii * star.radius / constants.AU_TO_KM
    closed_form = 8.0 / (3.0 * math.pi ** 2 * separation_radii)
    for distance_au in (0.3, 12.0):
        assert eclipses.pair_light_lost(star, star, separation_au, 9.0e-4, distance_au, 0.0, constants.AU_TO_KM) == pytest.approx(closed_form, rel=2e-3)


def test_the_planets_of_a_close_pair_keep_between_the_edge_on_share_and_all_of_their_light(pair_system):
    planets = [p for p in pair_system.primary.orbiters if hasattr(p, "planet_class")]
    assert planets and any(p.light_factor is not None for p in planets)
    for planet in planets:
        edge_on = _loss(planet, 0.0)
        assert 0.0 < edge_on < 8.0 / (3.0 * math.pi ** 2 * 2.0)                 # under the loss of two equal stars that touch
        assert _is_lawful(planet.light_factor, edge_on), (planet.name, planet.light_factor, edge_on)
        own = _loss(planet, _tilt_to_the_pair_deg(planet))
        assert eclipses.kept_share(planet.light_factor) == pytest.approx(1.0 - own, rel=1e-12)     # the stored share is the law's at the planet's own tilt
    assert all(moon.light_factor is None for p in planets for moon in p.moons)


def test_the_more_a_planets_orbit_is_tilted_to_the_pair_the_more_of_its_light_it_keeps(pair_system):
    """The crossings of a tilted planet are off-center by `(s / d) sin(tilt) sin(u)` against disks of `R / d`, so the distance drops out and the tilt alone orders the planets."""
    planets = [p for p in pair_system.primary.orbiters if hasattr(p, "planet_class")]
    by_tilt = sorted(planets, key=lambda p: abs(math.sin(math.radians(_tilt_to_the_pair_deg(p)))))
    kept = [eclipses.kept_share(p.light_factor) for p in by_tilt]
    assert all(later >= earlier - 1e-12 for earlier, later in zip(kept, kept[1:])), kept


def test_a_factor_under_the_edge_on_share_and_a_factor_of_all_the_light_are_refused(pair_system):
    """The bound bites: a planet cannot lose more than one in the pair's own plane does, and a stored factor is never the whole light."""
    planet = next(p for p in pair_system.primary.orbiters if hasattr(p, "planet_class") and p.light_factor is not None)
    edge_on = _loss(planet, 0.0)
    assert _is_lawful(1.0 - edge_on, edge_on) and _is_lawful(1.0 - 0.5 * edge_on, edge_on) and _is_lawful(None, edge_on)
    assert not _is_lawful(1.0 - 1.01 * edge_on, edge_on)           # a hundredth more than the edge-on loss
    assert not _is_lawful(1.0 - 2.0 * edge_on, edge_on)            # each crossing counted twice
    assert not _is_lawful(1.0, edge_on) and not _is_lawful(1.0 + edge_on, edge_on)


def test_the_temperature_of_a_circumbinary_planet_follows_the_light_it_keeps(pair_system):
    checked = 0
    for planet in pair_system.primary.orbiters:
        if getattr(planet, "body_type", None) != "t" or planet.bond_albedo is None:
            continue
        flux = radiation_field.starlight_w_m2(planet.star, orbit_elements.flux_distance_au(float(planet.distance), planet.eccentricity)) * planet.light_factor
        assert planet.surface_temperature == pytest.approx(climate_draws.surface_temperature_k(planet.bond_albedo, planet.greenhouse_factor, flux, planet.climate_heat_flux_w_m2), rel=1e-6)
        checked += 1
    assert checked > 0


def test_a_lone_star_stores_no_factor():
    draw.set_run_seed(100000)
    config = SystemConfig()
    config.STAR_TYPE = "G2V"
    system = StarSystem(system_config=config)
    for planet in system.primary.orbiters:
        if hasattr(planet, "planet_class"):
            assert planet.light_factor is None
