# tests/test_system_chain.py

"""GEN.581, GEN.583, GEN.576 (pure half): the heaviest first, the barycenter sums and the state-preserving change of parent."""

import itertools
import math

import pytest

from planetgen.physics import constants, system_chain as sc

SUN = 1.989e30
EARTH = 5.972e24
AU = 1.495978707e11


def _group():
    return [sc.Body("c", 7.3e22, (AU + 3.844e8, 0.0, 1.0e6), (0.0, 29780.0 + 1022.0, 0.0)),
            sc.Body("a", SUN, (1.0e3, -2.0e4, 5.0), (0.1, 0.2, 0.0)),
            sc.Body("b", EARTH, (AU, 0.0, 0.0), (0.0, 29780.0, 0.0)),
            sc.Body("d", 3.3e23, (0.39 * AU, 1.0e8, 0.0), (0.0, 47000.0, 0.0))]


def test_the_heaviest_is_first_in_whatever_order_and_equal_masses_go_by_identifier():
    group = _group()
    ordered = sc.primary_first(group)
    assert [body.uid for body in ordered] == ["a", "b", "d", "c"]
    for permutation in itertools.permutations(group):
        assert sc.primary_first(permutation) == ordered
    assert sc.primary_first(ordered) == ordered
    twin = [sc.Body("y", EARTH, (0.0, 0.0, 0.0), (0.0, 0.0, 0.0)), sc.Body("x", EARTH, (1.0, 0.0, 0.0), (0.0, 0.0, 0.0))]
    assert [body.uid for body in sc.primary_first(twin)] == ["x", "y"]


def test_a_group_with_a_repeated_identifier_or_a_massless_body_is_refused():
    with pytest.raises(sc.ChainError):
        sc.primary_first([sc.Body("a", 1.0, (0.0,) * 3, (0.0,) * 3)] * 2)
    with pytest.raises(sc.ChainError):
        sc.Body("a", 0.0, (0.0,) * 3, (0.0,) * 3)


def test_the_barycenter_is_the_same_bits_in_any_order_and_the_offsets_sum_to_zero():
    group = _group()
    first = sc.barycenter(group)
    for permutation in itertools.permutations(group):
        assert sc.barycenter(permutation) == first
    shifted = sc.offsets(group)
    for axis in range(3):
        assert math.fsum(body.mass_kg * body.position_m[axis] for body in shifted) == pytest.approx(0.0, abs=1.0e-6 * SUN)
        assert math.fsum(body.mass_kg * body.velocity_m_s[axis] for body in shifted) == pytest.approx(0.0, abs=1.0e-6 * SUN)
    assert shifted[0].uid == "a"
    assert sc.check(group) == []


def test_the_central_object_sits_the_mass_weighted_offset_from_the_barycenter():
    star = sc.Body("s", 1.0, (0.0, 0.0, 0.0), (0.0, 0.0, 0.0))
    planet = sc.Body("p", 1.0e-3, (5.0, 0.0, 0.0), (0.0, 0.0, 0.0))
    shifted = sc.offsets([planet, star])
    assert shifted[0].position_m[0] == pytest.approx(-5.0e-3 / 1.001)
    assert shifted[1].position_m[0] == pytest.approx(5.0 - 5.0e-3 / 1.001)


def test_a_change_of_parent_moves_nobody():
    """The absolute position and velocity of the body are what they were, whichever parent its state is held about."""
    group = _group()
    sun, earth, moon = group[1], group[2], group[0]
    about_earth = sc.reparent(moon, sun, earth)
    assert tuple(a + b for a, b in zip(about_earth.position_m, earth.position_m)) == pytest.approx(moon.position_m)
    assert tuple(a + b for a, b in zip(about_earth.velocity_m_s, earth.velocity_m_s)) == pytest.approx(moon.velocity_m_s)
    assert about_earth.position_m[0] == pytest.approx(3.844e8)
    with pytest.raises(sc.ChainError):
        sc.reparent(moon, sun, moon)


def test_a_group_about_a_new_central_object_and_back_gives_the_states_it_started_with():
    group = _group()
    about_earth = sc.re_primary(group, "b")
    assert about_earth[0].uid == "b" and about_earth[0].position_m == (0.0, 0.0, 0.0)
    earth = group[2]
    absolute = {body.uid: tuple(a + b for a, b in zip(body.position_m, earth.position_m)) for body in about_earth}
    for body in group:
        assert absolute[body.uid] == pytest.approx(body.position_m, rel=1.0e-12, abs=1.0e-3)


def test_the_orbit_of_a_member_about_the_heaviest_has_the_period_of_its_pair():
    orbits = sc.orbits_about(_group())
    earth = orbits["b"]
    assert earth.mu == pytest.approx(constants.G * (SUN + EARTH))
    assert earth.period_s == pytest.approx(3.156e7, rel=0.02)
    assert earth.parent == "a"
    about_earth = sc.orbits_about(_group(), "b")
    assert about_earth["c"].parent == "b" and about_earth["c"].period_s == pytest.approx(2.36e6, rel=0.02)
