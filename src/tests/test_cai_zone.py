"""The mean mass fraction of refractory inclusions in the solids of a zone (GEN.1992 slice a, [R5393])."""

import pytest

from planetgen.physics import cai_zone as cz, volatile_depletion

SNOW = volatile_depletion.REFERENCE_SNOW_LINE_AU


def test_the_gapless_profile_passes_through_the_papers_points():
    for distance, expected in ((1.5, 0.071), (3.0, 0.019), (4.0, 0.002), (5.0, 1.0e-4)):
        assert cz.gapless_share(distance, SNOW) == pytest.approx(expected, rel=1e-3)


def test_the_gapless_profile_falls_with_distance_and_is_held_at_its_ends():
    shares = [cz.gapless_share(d, SNOW) for d in (0.3, 1.0, 1.5, 2.0, 3.0, 3.5, 4.0, 4.5, 5.0, 20.0)]
    assert shares == sorted(shares, reverse=True)
    assert cz.gapless_share(0.3, SNOW) == cz.gapless_share(1.5, SNOW) == 0.071
    assert cz.gapless_share(20.0, SNOW) == 1.0e-4


def test_a_star_with_a_colder_disk_takes_the_profile_scaled_by_its_snow_line():
    assert cz.gapless_share(6.0, 2.0 * SNOW) == pytest.approx(cz.gapless_share(3.0, SNOW))


def test_the_bump_follows_the_papers_giants_at_3_4_and_5_2_au():
    assert cz.bump_share(3.0, SNOW) == pytest.approx(0.034)
    assert cz.bump_share(4.0, SNOW) <= 0.004
    assert cz.bump_share(5.2, SNOW) == pytest.approx(1.0e-4, rel=2.5)
    assert cz.bump_share(2.0, SNOW) == cz.bump_share(3.0, SNOW), "a giant nearer than the tested orbits has the nearest one's bump"


def test_a_belt_in_the_bump_has_inclusions_and_one_inside_the_gap_has_none():
    assert cz.share(3.6, SNOW, (3.0,)) == pytest.approx(0.034)
    assert cz.share(2.0, SNOW, (3.0,)) == cz.DEPLETED_SHARE
    assert cz.share(3.2, SNOW, (3.0,)) == cz.DEPLETED_SHARE, "inside the bump's inner edge is the gap"


def test_a_belt_outside_the_bump_has_the_gapless_profile():
    assert cz.share(6.0, SNOW, (3.0,)) == cz.gapless_share(6.0, SNOW)


def test_a_system_with_no_giant_has_the_gapless_profile():
    assert cz.share(2.0, SNOW) == cz.gapless_share(2.0, SNOW)


def test_the_highest_bump_of_several_giants_counts():
    assert cz.share(3.6, SNOW, (3.0, 3.1)) == cz.bump_share(3.0, SNOW), "3.6 AU is in the first giant's bump only (the second's is 3.63 to 3.88 AU)"
    assert cz.share(3.8, SNOW, (3.0, 3.1)) == cz.bump_share(3.1, SNOW)


def test_the_chondrite_contrast_is_what_the_law_gives():
    """A check, not a target ([R5393: Table 1]): the bump has the carbonaceous 1 to 5 percent, the gap the under 0.1 percent of the ordinary and enstatite chondrites."""
    assert 0.01 <= cz.share(3.6, SNOW, (3.0,)) <= 0.06
    assert cz.share(2.0, SNOW, (3.0,)) < 1.0e-3


def test_bad_inputs_are_refused():
    with pytest.raises(ValueError):
        cz.share(-1.0, SNOW)
    with pytest.raises(ValueError):
        cz.share(2.0, SNOW, (0.0,))
    with pytest.raises(ValueError):
        cz.gapless_share(1.0, 0.0)


def test_the_dry_taxon_of_a_zone_is_a_label_of_its_inclusion_share():
    assert cz.label(0.0) == cz.label(cz.ORDINARY_SHARE) == "S"
    assert cz.label(cz.CARBONACEOUS_O_SHARE) == "K" and cz.label(cz.CARBONACEOUS_V_SHARE) == "L"
    assert cz.label(0.5, reduced=True) == "E"
    assert cz.K_LINE < cz.L_LINE
    with pytest.raises(ValueError):
        cz.label(-0.1)


def test_the_giants_of_a_system_are_the_gap_openers_at_where_they_formed():
    from types import SimpleNamespace as body
    earth = 5.972e24
    bodies = [body(body_type='g', mass=300 * earth, distance=5.2, formation_distance_au=3.1),
              body(body_type='g', mass=10 * earth, distance=8.0, formation_distance_au=None),     # a Neptune-sized planet opens no gap
              body(body_type='g', mass=100 * earth, distance=2.0, formation_distance_au=None),
              body(body_type='t', mass=earth, distance=1.0), body(body_type='a')]
    assert cz.giants_of(bodies) == (2.0, 3.1)
    assert cz.giants_of(()) == ()
