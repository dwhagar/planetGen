# tests/test_planetesimal_ejection.py

"""GEN.1918: the planetesimals a system's giants throw out of their chaotic zones (`planetesimal_ejection`): the zone's planetesimals that no belt holds, less the giant's own core, times the share its Safronov
number throws out. The Solar System's giants are a test target, never an input."""

import pytest

from planetgen.generation import disk_ejection
from planetgen.physics import belt_origin as bo, constants, planetesimal_ejection as pe, swept_hand_on

EARTH = constants.EARTH_MASS_TO_KG
SUN = constants.SOLAR_MASS_TO_KG
JUPITER = 1.898e27
SNOW = 2.7


def giant(a, mass=JUPITER, e=0.05, formed=None, radius_km=71492.0):
    return bo.Body(a, mass, e, True, False, formed, radius_km)


def rocky(a, mass=5.97e24):
    return bo.Body(a, mass, 0.0)


def ejected(chain, stretches=()):
    return pe.ejected_earth(chain, list(stretches), SUN, SNOW, SNOW)


def test_a_chain_with_no_giant_throws_nothing_out():
    assert ejected([rocky(1.0), rocky(1.5)]) == 0.0 and ejected([]) == 0.0


def test_a_giant_throws_out_what_its_zone_holds_beyond_its_core_by_its_safronov_number():
    chain = [giant(5.2)]
    low, high = pe._zone(chain[0], SUN)
    holds = bo.planetesimals_earth(low, high, SUN, SNOW, SNOW)
    core = pe.own_core_earth(chain[0], SUN, SNOW)
    theta = pe.safronov_number(chain[0], SUN)
    assert theta > 10.0 and 0.0 < core < holds
    assert ejected(chain) == pytest.approx((holds - core) * swept_hand_on.ejected_share(theta), rel=1e-9)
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


def test_the_core_is_not_left_for_ejection_and_is_capped_at_the_zone():
    chain = [giant(5.2)]
    low, high = pe._zone(chain[0], SUN)
    holds = bo.planetesimals_earth(low, high, SUN, SNOW, SNOW)
    assert pe.own_core_earth(chain[0], SUN, SNOW) > 0.0
    assert ejected(chain) < holds * swept_hand_on.ejected_share(pe.safronov_number(chain[0], SUN))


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
