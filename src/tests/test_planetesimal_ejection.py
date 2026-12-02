# tests/test_planetesimal_ejection.py

"""GEN.1918: the planetesimals a system's giants throw out of their chaotic zones (`planetesimal_ejection`): the zone's planetesimals that no belt holds times the share its Safronov
number throws out, the sum held to the giants' own cores (GEN.1925). The Solar System's giants are a test target, never an input."""

import pytest

from planetgen.generation import disk_ejection
from planetgen.physics import belt_origin as bo, constants, planetesimal_ejection as pe, swept_hand_on

EARTH = constants.EARTH_MASS_TO_KG
SUN = constants.SOLAR_MASS_TO_KG
JUPITER = 1.898e27
SNOW = 2.7


def giant(a, mass=JUPITER, e=0.05, formed=None, radius_km=71492.0, core_kg=None):
    return bo.Body(a, mass, e, True, False, formed, radius_km, None, core_kg)


def rocky(a, mass=5.97e24):
    return bo.Body(a, mass, 0.0)


def ejected(chain, stretches=()):
    return pe.ejected_earth(chain, list(stretches), SUN, SNOW, SNOW)


def test_a_chain_with_no_giant_throws_nothing_out():
    assert ejected([rocky(1.0), rocky(1.5)]) == 0.0 and ejected([]) == 0.0


def test_a_giant_throws_out_what_its_zone_holds_by_its_safronov_number():
    chain = [giant(5.2, core_kg=1000.0 * EARTH)]
    low, high = pe._zone(chain[0], SUN)
    holds = bo.planetesimals_earth(low, high, SUN, SNOW, SNOW)
    theta = pe.safronov_number(chain[0], SUN)
    assert theta > 10.0 and holds > 0.0
    assert ejected(chain) == pytest.approx(holds * swept_hand_on.ejected_share(theta), rel=1e-9)
    assert 0.0 < ejected(chain) <= holds


def test_a_giant_of_a_safronov_number_under_one_throws_little_out():
    ice_giant = giant(19.2, mass=8.7e25, radius_km=25362.0)
    heavy = giant(19.2, mass=JUPITER)
    assert pe.safronov_number(ice_giant, SUN) < pe.safronov_number(heavy, SUN)
    assert ejected([ice_giant]) < ejected([heavy])


def test_a_stretch_a_belt_holds_is_not_counted_again():
    chain = [giant(5.2)]
    low, high = pe._zone(chain[0], SUN)
    assert ejected(chain, [(low - 1.0, high + 1.0)]) == 0.0
    half = ejected(chain, [(low, (low + high) / 2.0)])
    assert 0.0 <= half < ejected(chain)


def test_the_zones_of_two_neighbouring_giants_are_counted_once():
    near, far = giant(5.2), giant(5.6)
    both = ejected([near, far])
    one_wide = ejected([near]) + ejected([far])
    assert 0.0 < both < one_wide


def test_the_total_is_held_to_the_cores_of_the_giants():
    """GEN.1925: a system does not eject more than its planetary budget ([R3679] section 3.2): the cores of its giants, a cap on the total and not on each zone."""
    uncapped = ejected([giant(5.2, core_kg=1000.0 * EARTH)])
    assert uncapped > 0.1
    small = 0.1 * EARTH
    assert ejected([giant(5.2, core_kg=small)]) == pytest.approx(0.1)
    two = ejected([giant(5.2, core_kg=small), giant(12.0, core_kg=small)])
    assert two == pytest.approx(0.2)


def test_a_giant_no_seed_made_holds_its_own_mass_as_the_budget():
    assert pe.budget_earth(giant(5.2)) == pytest.approx(JUPITER / EARTH)
    assert pe.budget_earth(giant(5.2, core_kg=10.0 * EARTH)) == pytest.approx(10.0)
    assert ejected([giant(5.2)]) == ejected([giant(5.2, core_kg=1000.0 * EARTH)])


def test_a_core_over_the_zone_does_not_empty_it():
    """GEN.1925: the isolation core of GEN.1918 took the whole zone of 29 of 30 giants; the core of a seed is a budget on the total and never takes a zone's planetesimals one by one."""
    chain = [giant(14.7, mass=20.0 * EARTH, radius_km=25000.0, core_kg=20.0 * EARTH)]
    assert ejected(chain) > 0.0


def test_the_count_of_planetesimals_is_the_one_a_belt_starts_with():
    """`belt_origin._trace` and the zone use `planetesimals_earth`: a stretch past the snow line holds the share `planetesimal_share` of its solids."""
    warm = bo.planetesimals_earth(1.0, 2.0, SUN, SNOW, SNOW)
    cold = bo.planetesimals_earth(10.0, 20.0, SUN, SNOW, SNOW)
    raw = bo._primordial(10.0, 20.0, SUN, SNOW, 1.0, 1.0)
    assert warm == pytest.approx(bo._primordial(1.0, 2.0, SUN, SNOW, 1.0, 1.0))
    assert cold == pytest.approx(raw * bo.planetesimal_share(1.0))


def test_the_debris_of_the_outer_disks_is_the_ejected_share_less_the_rogue_bodies():
    from types import SimpleNamespace
    disk = SimpleNamespace(body_type='a', origin="outer-disk", scatter_fates={"ejected": 0.5}, primordial_mass_earth=4.0)
    inner = SimpleNamespace(body_type='a', origin="gap", scatter_fates=None, primordial_mass_earth=1.0)
    still = SimpleNamespace(body_type='a', origin="outer-disk", scatter_fates={"ejected": 0.0}, primordial_mass_earth=9.0)
    assert disk_ejection.disk_debris_kg([disk, inner, still]) == pytest.approx(disk_ejection.debris_kg(2.0 * EARTH))
    assert disk_ejection.disk_debris_kg([]) == 0.0
