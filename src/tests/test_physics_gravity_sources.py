# tests/test_physics_gravity_sources.py

"""GEN.2210: the sources of a body from one recursive rule, big to tiny, each mass counted once."""

import itertools
import math

import numpy as np
import pytest

from planetgen.physics import constants, gravity_tree
from planetgen.physics import gravity_sources as gs

SUN, EARTH, MOON, VENUS, JUPITER = 1.989e30, 5.972e24, 7.342e22, 4.867e24, 1.898e27
AU = 1.495978707e11


def _tree(order=1):
    moon = gs.Group("moon", MOON, (AU + 3.844e8, 0.0, 0.0))
    earth = gs.Group("earth", EARTH, (AU, 0.0, 0.0), (moon,))
    venus = gs.Group("venus", VENUS, (0.72 * AU, 0.0, 0.0))
    jupiter = gs.Group("jupiter", JUPITER, (0.0, 5.2 * AU, 0.0), (gs.Group("io", 8.9e22, (0.0, 5.2 * AU + 4.2e8, 0.0)),))
    members = [earth, venus, jupiter][::order]
    return gs.Group("sun", SUN, (0.0, 0.0, 0.0), tuple(members))


def test_the_moon_is_pulled_by_its_planet_then_the_sun_then_the_other_planets_each_a_point():
    found = gs.sources(_tree(), "moon")
    assert [(s.uid, s.level) for s in found] == [("earth", 0), ("sun", 1), ("jupiter", 1), ("venus", 1)]
    jupiter = next(s for s in found if s.uid == "jupiter")
    assert jupiter.mu == pytest.approx(constants.G * (JUPITER + 8.9e22))          # a planet with its moon is one point
    assert jupiter.position_m[1] == pytest.approx(5.2 * AU, rel=1.0e-7)


def test_every_mass_is_counted_once_and_the_target_and_what_it_holds_are_left_out():
    root = _tree()
    total = constants.G * (SUN + EARTH + MOON + VENUS + JUPITER + 8.9e22)
    moon_sources = gs.sources(root, "moon")
    assert sum(s.mu for s in moon_sources) == pytest.approx(total - constants.G * MOON)
    earth_sources = gs.sources(root, "earth")
    assert [s.uid for s in earth_sources] == ["sun", "jupiter", "venus"]
    assert sum(s.mu for s in earth_sources) == pytest.approx(total - constants.G * (EARTH + MOON))      # its moon moves with it


def test_the_same_tree_in_any_listing_order_gives_the_same_sources_and_the_cells_come_last():
    cell = gravity_tree.CellSummary(5, 1.0e20, (1.0e16, 0.0, 0.0), 1.0e15)
    first = gs.sources(_tree(1), "venus", extra=[cell])
    assert first == gs.sources(_tree(-1), "venus", extra=[cell])
    assert first[-1].level == -1 and first[-1].mu == 1.0e20


def test_the_pull_on_the_moon_is_its_planets_with_the_suns_tide_on_top():
    pull = gs.pull(_tree(), "moon")
    earth_alone = constants.G * EARTH / 3.844e8 ** 2
    assert pull[0] == pytest.approx(-earth_alone - constants.G * SUN / AU ** 2, rel=0.02)           # toward the Earth and the Sun, both on the -x side
    assert np.linalg.norm(pull) > earth_alone * 0.95


def test_an_unknown_body_or_a_repeated_identifier_is_refused():
    with pytest.raises(gs.SourcesError):
        gs.sources(_tree(), "pluto")
    twin = gs.Group("sun", SUN, (0.0,) * 3, (gs.Group("a", 1.0, (1.0, 0.0, 0.0)), gs.Group("a", 1.0, (2.0, 0.0, 0.0))))
    with pytest.raises(gs.SourcesError):
        gs.sources(twin, "a")
