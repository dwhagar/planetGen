# tests/test_comet_cloud_edge.py

"""GEN.1466: the passing stars of a place end a star's comet cloud (`StarSystem._cloud_aphelion_limit_au`, `place_terms.cloud_limit_au`): a comet's orbit stays inside the edge, the denser the place the nearer."""

import pytest

from planetgen import tuning
from planetgen.generation import place_terms
from planetgen.generation.system import StarSystem
from planetgen.physics import comet_supply
from planetgen.util import draw
from tests.test_systems import make_config

WEIGHTS = {"jupiter_family": 0.0, "halley_type": 0.0, "long_period": 1.0}
"""dict: Only the long-period family, the one that reaches the cloud's edge."""


def _system(density, monkeypatch):
    monkeypatch.setattr(comet_supply, "family_weights", lambda belts: WEIGHTS)
    system = StarSystem(system_config=make_config("G2V", PLANETS=False, COMETS=True))
    system.system_config.PLACE_TERMS = place_terms.PlaceTerms(density, 30.0)
    return system


def _aphelia(system, trials=60):
    found = []
    for seed in range(trials):
        with draw.bound(f"cloud-edge:{seed}"):
            found.extend(comet.perihelion_distance_au * (1.0 + comet.eccentricity) / (1.0 - comet.eccentricity)
                         for comet in system._generate_comets(system.star, None, []) if comet.orbit_type == "elliptical")
    return found


def test_the_edge_is_twice_the_clouds_semi_major_axis_limit_of_the_places_passes(monkeypatch):
    system = _system(0.1, monkeypatch)
    star = system.star
    mass = star.mass / 1.98847e30
    expected = 2.0 * place_terms.cloud_limit_au(system.system_config.PLACE_TERMS, mass, star.age)
    assert system._cloud_aphelion_limit_au(star, mass) == pytest.approx(expected)


def test_no_comet_reaches_past_the_edge_the_passes_leave(monkeypatch):
    system = _system(20.0, monkeypatch)      # a dense place (a cluster's): the cloud ends a few hundred AU out
    edge = system._cloud_aphelion_limit_au(system.star, system.star.mass / 1.98847e30)
    assert edge < validation_ceiling(system)
    aphelia = _aphelia(system)
    assert aphelia and max(aphelia) <= edge * (1 + 1e-9)
    assert max(_aphelia(_system(0.05, monkeypatch), trials=240)) > edge       # the orbits it cut were there; 240 trials, since the longest of 60 sat within 2% of the edge and any change to the comet draws could tip it


def test_a_sparse_place_keeps_the_star_inside_its_hill_sphere_as_before(monkeypatch):
    system = _system(1.0e-12, monkeypatch)    # nothing passes: the edge is infinite and the star's own ceiling is the wall
    assert system._cloud_aphelion_limit_au(system.star, 1.0) > validation_ceiling(system)
    aphelia = _aphelia(system, trials=30)
    assert aphelia and max(aphelia) <= validation_ceiling(system) * (1 + 1e-9)


def test_a_denser_place_ends_the_cloud_nearer(monkeypatch):
    sparse, dense = _system(0.05, monkeypatch), _system(20.0, monkeypatch)
    mass = sparse.star.mass / 1.98847e30
    assert dense._cloud_aphelion_limit_au(dense.star, mass) < sparse._cloud_aphelion_limit_au(sparse.star, mass)
    assert max(_aphelia(dense)) < max(_aphelia(sparse))


def validation_ceiling(system):
    from planetgen.generation import validation
    return validation.orbit_ceiling_au(system.star)
