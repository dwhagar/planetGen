# tests/test_wind_erosion.py

"""GEN.2216: the wind and ejection erosion of `physics/wind_erosion.py`: a shielded and an unshielded twin differ by the open share, and the rate follows the wind."""

import pytest

from planetgen.physics import constants, ion_escape, wind_erosion as we

EARTH_M, EARTH_R = constants.EARTH_MASS_TO_KG, constants.EARTH_RADIUS_M
WIND_PA, WIND_V = 2.0e-9, 4.0e5


def _rate(**kw):
    args = dict(ram_pressure_pa=WIND_PA, wind_speed_m_s=WIND_V, radius_m=EARTH_R, mass_kg=EARTH_M)
    args.update(kw)
    return we.erosion_kg_s(**args)


def test_a_shielded_twin_loses_by_the_open_share_of_its_field():
    bare = _rate(magnetopause_rp=None)
    shielded = _rate(magnetopause_rp=10.0)
    assert shielded / bare == pytest.approx(ion_escape.open_share(10.0), rel=1e-9)
    assert 0.0 < shielded < bare


def test_a_stronger_or_faster_wind_takes_more_and_no_wind_takes_nothing():
    assert _rate(ram_pressure_pa=4.0 * WIND_PA) == pytest.approx(4.0 * _rate(), rel=1e-9)
    assert _rate(wind_speed_m_s=2.0 * WIND_V) == pytest.approx(2.0 * _rate(), rel=1e-9)
    assert _rate(ram_pressure_pa=0.0) == 0.0 and _rate(wind_speed_m_s=0.0) == 0.0


def test_a_small_body_loses_more_per_kilogram_of_air_column_than_a_big_one():
    small = _rate(radius_m=0.53 * EARTH_R, mass_kg=0.107 * EARTH_M) / (0.53 * EARTH_R) ** 2
    big = _rate() / EARTH_R ** 2
    assert small > big


def test_the_ejections_raise_the_rate_with_the_star_activity():
    assert we.cme_factor(1.0) == pytest.approx(we.CME_MEAN_POWER_FACTOR)
    assert we.cme_factor(0.0) == 1.0
    assert _rate(activity_ratio=10.0) > _rate(activity_ratio=1.0) > _rate(activity_ratio=0.0)


def test_what_leaves_is_split_by_mass_share_and_held_to_the_air():
    fractions = {"N2": 0.8, "O2": 0.2}
    mass = {"N2": 0.028014, "O2": 0.031998}
    held = {"N2": 1.0e20, "O2": 1.0e20}
    taken = we.erosion_mol(1.0e3, fractions, mass, held)
    assert taken["N2"] * mass["N2"] + taken["O2"] * mass["O2"] == pytest.approx(1.0e3, rel=1e-9)
    assert we.erosion_mol(1.0e30, fractions, mass, held) == {"N2": 1.0e20, "O2": 1.0e20}
