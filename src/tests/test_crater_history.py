"""The craters a solid body wears (`planetgen/physics/crater_history.py`) and how the look record carries them."""

import pytest

from planetgen.physics import crater_history as ch
from planetgen.web.maps import bodylook as bl

MOON = dict(radius_km=1737.0, mass_kg=7.35e22, density_g_cm3=3.34, age_gyr=4.5)
VENUS = dict(radius_km=6052.0, mass_kg=4.87e24, density_g_cm3=5.24, age_gyr=4.5, orbital_speed_ms=35000.0)


def _total(record):
    return sum(count for _, count in record)


def test_integrated_flux_is_the_present_rate_for_an_old_flat_stretch_and_far_more_early():
    assert ch.integrated_flux_ratio(6.0, 7.0) == pytest.approx(1.0)
    assert ch.integrated_flux_ratio(0.0, 0.5) > 100 * ch.integrated_flux_ratio(4.0, 4.5)
    assert ch.integrated_flux_ratio(1.0, 0.0) == ch.integrated_flux_ratio(0.0, 1.0)


def test_the_air_stops_small_impactors_and_a_thicker_air_stops_more():
    assert ch.reaching_share(10.0, None) == 1.0
    assert ch.reaching_share(10.0, 101_325.0) < ch.reaching_share(10.0, 600.0) < 1.0
    assert ch.air_cut_diameter_m(9.2e6) > 5 * ch.air_cut_diameter_m(101_325.0)


def test_a_bigger_impactor_makes_a_bigger_crater_and_gravity_shrinks_it():
    small = ch.final_crater_km(100.0, 20000.0, 9.8, 3320.0, 2630.0)
    assert ch.final_crater_km(1000.0, 20000.0, 9.8, 3320.0, 2630.0) > small
    assert ch.final_crater_km(100.0, 20000.0, 1.6, 3320.0, 2630.0) > small
    assert 1.0 < ch.final_crater_km(50.0, 20000.0, 9.8, 7800.0, 2630.0) < 2.0, "Meteor Crater: 50 m iron, about 1.2 km"


def test_an_airless_stagnant_body_keeps_more_than_one_with_air_or_a_mobile_lid_or_a_molten_one():
    bare = ch.crater_record(**MOON)
    assert bare and bare == sorted(bare)
    assert ch.crater_record(**MOON, lid_regime="mobile") == [] or _total(ch.crater_record(**MOON, lid_regime="mobile")) < _total(bare) / 5
    assert ch.crater_record(**MOON, temperature_k=1500.0) == []
    assert _total(ch.crater_record(**MOON, hydrosphere="ice-covered ocean")) < _total(bare)


def test_an_older_body_has_more_and_the_record_is_deterministic():
    assert _total(ch.crater_record(**dict(MOON, age_gyr=1.0))) < _total(ch.crater_record(**MOON))
    assert ch.crater_record(**MOON) == ch.crater_record(**MOON)


def _row(**over):
    row = {"id": 3, "body_type": "t", "atmosphere": "None", "radius_km": 1737.0, "mass_kg": 7.35e22, "density_g_cm3": 3.34,
           "hydrosphere": "dry", "surface_temperature_k": 250.0, "_system_age_gyr": 4.5, "orbital_speed_kms": 29.8}
    row.update(over)
    return row


def test_the_look_carries_the_craters_and_leaves_them_out_without_the_stars_age():
    look = bl.planet_look(_row())
    assert look["craters"] and all(len(pair) == 2 for pair in look["craters"])
    assert "craters" not in bl.planet_look(_row(_system_age_gyr=None))
    assert "craters" not in bl.planet_look(_row(body_type="g"))
    assert bl.planet_look(_row()) == look
