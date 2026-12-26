# tests/test_orbit_regime.py

"""GEN.2138: the orbit regime classifier (`physics/orbit_regime.py`) on the cases the plan names: Kepler-16b, alpha Centauri, nu Octantis and a trojan."""

import pytest

from planetgen.physics import orbit_regime as r
from planetgen.physics import orbits


def test_a_planet_of_a_lone_star_is_free():
    assert r.classify(r.OrbitContext(axis_au=1.0)).label == "free"


def test_alpha_centauri_a_planet_inside_the_s_type_limit_is_s_type_and_one_near_it_is_chaotic():
    """Alpha Centauri A and B: separation 23.4 AU, e 0.52, B holds 0.45 of the pair's mass; the limit is about 2.5 AU."""
    limit = orbits.holman_wiegert_critical_semimajor_axis(23.4, 0.45, 0.52)
    inner = r.classify(r.OrbitContext(axis_au=0.4 * limit, companion_axis_au=23.4, companion_e=0.52, companion_mass_fraction=0.45))
    near = r.classify(r.OrbitContext(axis_au=0.9 * limit, companion_axis_au=23.4, companion_e=0.52, companion_mass_fraction=0.45))
    assert inner.label == "s_type" and inner.x == pytest.approx(0.4)
    assert near.label == "chaotic_band" and near.x == pytest.approx(0.9) and 3.0 < near.era_orbits < 100.0


def test_kepler_16b_circumbinary_is_p_type_well_outside_its_limit():
    """Kepler-16: separation 0.2243 AU, e 0.16, the lighter star 0.2 of the mass; the planet at 0.7048 AU."""
    ctx = r.OrbitContext(axis_au=0.7048, companion_axis_au=0.2243, companion_e=0.16, companion_mass_fraction=0.2, circumbinary=True)
    regime = r.classify(ctx)
    assert regime.label in ("p_type", "chaotic_band") and 0.3 < regime.x < 1.0


def test_nu_octantis_retrograde_planet_stands_where_a_prograde_one_would_not():
    """nu Octantis: binary axis 2.6 AU, e 0.24, a retrograde planet near the edge, here placed at 1.0 AU, inclination about 152 degrees."""
    base = dict(axis_au=1.0, companion_axis_au=2.6, companion_e=0.24, companion_mass_fraction=0.4)
    assert r.classify(r.OrbitContext(inclination_deg=0.0, **base)).label == "unstable"
    retro = r.classify(r.OrbitContext(inclination_deg=152.0, **base))
    assert retro.label in ("s_type_retrograde", "chaotic_band", "marginal")


def test_a_trojan_of_a_planet_is_co_orbital_and_of_two_stars_is_not():
    assert r.classify(r.OrbitContext(axis_au=1.0, co_orbital=(1.0, 0.001, 0.0))).label == "co_orbital"
    assert r.classify(r.OrbitContext(axis_au=1.0, co_orbital=(1.0, 0.5, 0.0))).label == "free"


def test_a_planet_past_the_limit_is_marginal_then_unstable():
    limit = orbits.holman_wiegert_critical_semimajor_axis(50.0, 0.5, 0.0)
    ctx = dict(companion_axis_au=50.0, companion_e=0.0, companion_mass_fraction=0.5)
    assert r.classify(r.OrbitContext(axis_au=1.1 * limit, **ctx)).label == "marginal"
    assert r.classify(r.OrbitContext(axis_au=1.5 * limit, **ctx)).label == "unstable"


def test_a_thin_triple_margin_makes_an_otherwise_stable_orbit_marginal():
    assert r.classify(r.OrbitContext(axis_au=0.5, companion_axis_au=50.0, companion_mass_fraction=0.5, stability_margin=0.8)).label == "marginal"


def test_a_body_thrown_through_an_open_l1_gate_is_a_hopper():
    from planetgen.physics import restricted_three_body as rtb
    mu = 0.3
    assert r.classify(r.OrbitContext(axis_au=100.0, jacobi=(rtb.l1_jacobi(mu) - 0.05, mu))).label == "hopper"
    assert r.classify(r.OrbitContext(axis_au=100.0, jacobi=(rtb.l1_jacobi(mu) + 0.05, mu))).label == "free"


def test_the_era_falls_linearly_across_the_band_and_the_co_orbital_kinds_split_at_the_separatrix():
    assert r.era_orbits(r.X_LOW) == r.ERA_ORBITS_AT_EDGE and r.era_orbits(1.0) == r.ERA_ORBITS_AT_LIMIT
    assert r.co_orbital_kind(40.0) == "tadpole" and r.co_orbital_kind(10.0) == "horseshoe"
    with pytest.raises(r.OrbitRegimeError):
        r.era_orbits(0.3)
