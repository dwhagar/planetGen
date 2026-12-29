"""
The starlight an air takes up before it reaches its reference level (GEN.1717): the share the gases' near-infrared bands take and where, read from the same
correlated-k tables the infrared model reads, in the form `radiative_convective.solve` takes. Needs the two infrared datasets and is skipped without them.
"""

import math

import pytest

from planetgen.datasets import fetch, hitran_cia, ir_ktables
from planetgen.physics import radiative_convective, starlight_aloft

DATA_PRESENT = not any(fetch.locate(dataset).missing for dataset in (ir_ktables.DATASET, hitran_cia.DATASET))
needs_data = pytest.mark.skipif(not DATA_PRESENT, reason="the infrared k-tables and collision-induced files are not in the cache folder")

ENVELOPE = {"H2": 75290.0, "He": 13808.0, "H2O": 3622.0, "CO": 2522.0, "CH4": 2044.0, "Ne": 1820.0, "NH3": 624.0, "H2S": 215.0, "N2": 37.0}
ENVELOPE_G = 9.80665 * 5.0 / 4.0
THIN = {"H2": 86000.0, "He": 13600.0}


def test_a_blackbodys_share_in_the_bands_is_what_planck_gives_and_rises_with_a_cooler_star():
    sun, cool = starlight_aloft.band_shares(5772.0), starlight_aloft.band_shares(3000.0)
    assert 0.3 < sun.sum() < 0.5          # the part of a Sun's light longer than 0.83 micron
    assert 0.7 < cool.sum() < 0.95        # most of a cool star's
    assert (sun >= 0.0).all()


def test_no_star_or_no_absorber_takes_no_sunlight_aloft():
    assert starlight_aloft.of_air(ENVELOPE, ENVELOPE_G, None, 300.0) == starlight_aloft.NONE
    assert starlight_aloft.of_air(ENVELOPE, ENVELOPE_G, 5772.0, 0.0) == starlight_aloft.NONE


def test_the_shares_of_a_haze_and_the_gases_combine_in_the_order_the_light_meets_them():
    gas = starlight_aloft.Deposit(0.4, 1.0e3)
    taken = starlight_aloft.combine(0.2, 1.0e1, gas)
    assert taken.share == pytest.approx(0.2 + 0.8 * 0.4)
    assert 1.0e1 < taken.pressure_pa < 1.0e3
    assert starlight_aloft.combine(0.0, None, gas) == gas
    assert starlight_aloft.combine(0.3, 5.0, starlight_aloft.NONE) == starlight_aloft.Deposit(0.3, 5.0)
    assert starlight_aloft.combine(0.0, None, starlight_aloft.NONE) == starlight_aloft.NONE
    assert starlight_aloft.combine(0.95, 5.0, gas).share <= starlight_aloft.MAX_SHARE


@needs_data
def test_a_metal_rich_envelope_takes_a_large_share_high_up_and_a_bare_hydrogen_air_takes_little():
    rich = starlight_aloft.of_air(ENVELOPE, ENVELOPE_G, 5772.0, 400.0)
    assert 0.1 < rich.share <= starlight_aloft.MAX_SHARE
    total = sum(ENVELOPE.values())
    assert total * radiative_convective.TOP_FRACTION < rich.pressure_pa < total
    assert rich.pressure_pa < 0.1 * total          # near-infrared bands of water, methane and ammonia are optically thick high up
    thin = starlight_aloft.of_air(THIN, 24.8, 5772.0, 165.0)
    assert thin.share < rich.share or thin == starlight_aloft.NONE


@needs_data
def test_more_water_never_takes_less_sunlight_and_the_answer_is_deterministic():
    shares = [starlight_aloft.of_air({**THIN, "H2O": water}, ENVELOPE_G, 5772.0, 400.0).share for water in (1.0, 10.0, 100.0, 1000.0)]
    assert shares == sorted(shares) and shares[-1] > 2.0 * shares[0]
    assert starlight_aloft.of_air(ENVELOPE, ENVELOPE_G, 5772.0, 400.0) == starlight_aloft.of_air(ENVELOPE, ENVELOPE_G, 5772.0, 400.0)


@needs_data
def test_the_deposit_cools_the_one_bar_level_of_the_model_a_little_as_a_deposit_of_the_model_does():
    """The layers below the tropopause are convective, so where the light lands moves the 1 bar temperature by a few percent only (GEN.1717)."""
    deposit = starlight_aloft.of_air(ENVELOPE, ENVELOPE_G, 5772.0, 400.0)
    without = radiative_convective.solve(ENVELOPE, ENVELOPE_G, 997.0).surface_temperature_k
    with_it = radiative_convective.solve(ENVELOPE, ENVELOPE_G, 997.0, deposit.share, deposit.pressure_pa).surface_temperature_k
    assert 0.9 * without < with_it < without


@needs_data
def test_a_ground_planets_thick_air_takes_starlight_aloft_and_an_earth_like_air_is_under_the_gate():
    """GEN.1964: surface_air asks for this deposit when the air is at THICK_AIR_PA or more; a Venus-like air has a real share and Earth's air is under the gate."""
    venus = starlight_aloft.of_air({"CO2": 9.2e6, "N2": 3.5e5, "H2O": 2.0e2}, 8.87, 5772.0, 735.0)
    assert venus.share > 0.1 and venus.pressure_pa < 9.5e6
    assert 1.0e5 < starlight_aloft.THICK_AIR_PA


def test_reuse_hands_back_the_last_deposit_only_for_a_near_identical_air(monkeypatch):
    """The reuse rule alone, with `of_air` replaced by one that makes a new deposit at every call (the real one hands back the shared `NONE` where the runner's k-tables are the small fixtures)."""
    made = []

    def fresh(partial_pressures_pa, gravity_m_s2, star_temperature_k, temperature_k):
        deposit = starlight_aloft.Deposit(0.4, 2.0e4 + temperature_k)
        made.append(deposit)
        return deposit

    monkeypatch.setattr(starlight_aloft, "of_air", fresh)
    air = {"CO2": 1.0e8, "H2O": 1.0e6, "N2": 5.0e5}
    memo = starlight_aloft.Reuse()
    first = memo.of_air(air, 9.0, 5700.0, 1500.0)
    assert memo.of_air({**air, "CO2": 1.0e8 * (1.0 + 0.5 * starlight_aloft.REUSE_PARTIAL)}, 9.0, 5700.0, 1500.0 + 0.5 * starlight_aloft.REUSE_TEMPERATURE_K) is first
    assert memo.of_air(air, 9.0, 5700.0, 1500.0 + 2.0 * starlight_aloft.REUSE_TEMPERATURE_K) is not first      # a warmer air is asked afresh
    assert memo.of_air({**air, "CO2": 1.1e8}, 9.0, 5700.0, 1500.0 + 2.0 * starlight_aloft.REUSE_TEMPERATURE_K) is not first
    assert len(made) == 3
    assert memo.of_air(air, 9.0, 5700.0, 1500.0) is made[-1]
