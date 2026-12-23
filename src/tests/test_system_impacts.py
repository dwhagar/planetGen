"""Where a body's impactors come from (`physics/system_impacts.py`, `web/maps/impactsources.py`)."""

import json

from planetgen.physics import constants, crater_history, late_supply, system_impacts
from planetgen.web.maps import impactsources

AU_KM = constants.AU_M / 1000.0
EARTH_KG = 5.972e24


def _belt_early(au_low, au_high, mass_kg=3e23):
    return late_supply.Early("belt", mass_kg, au_low, au_high, inward_share=0.1)


def _scale(reservoirs, bodies, mine=0):
    return system_impacts.flux_scale(bodies[mine], bodies, 1.0, reservoirs, bodies[mine][2] / EARTH_KG)


def test_a_body_with_no_source_takes_the_floor_and_one_with_a_big_belt_takes_more():
    earth = (6371.0, 1.0, EARTH_KG)
    assert _scale([], [earth]) == system_impacts.FLOOR_SCALE
    assert _scale([_belt_early(2.0, 3.5, 3e24)], [earth]) > system_impacts.FLOOR_SCALE


def test_a_giant_between_the_belt_and_the_body_shields_it():
    earth = (6371.0, 1.0, EARTH_KG)
    giant = (71492.0, 5.2, 1.9e27)
    belt = [_belt_early(30.0, 50.0, 3e24)]
    assert _scale(belt, [earth, giant]) < _scale(belt, [earth])


def _rows():
    star = {"id": 1, "mass_kg": 1.989e30, "snow_line_km": 2.7 * AU_KM, "temperature_k": 5772.0, "age_gy": 4.5}
    planet = {"id": 10, "star_id": 1, "body_type": "t", "mass_kg": EARTH_KG, "radius_km": 6371.0, "distance_km": 1.0 * AU_KM}
    belt = {"id": 5, "star_id": 1, "lower_limit_km": 2.0 * AU_KM, "upper_limit_km": 3.5 * AU_KM, "primordial_mass_earth": 0.5,
            "stirred": 0, "scatter_fates": json.dumps(None)}
    return [star], [planet], [belt]


def test_the_row_adapter_gives_a_solid_planet_a_scale_and_leaves_a_giant_out():
    stars, planets, belts = _rows()
    scales = impactsources.flux_scales(stars, planets, belts)
    assert scales[10] > system_impacts.FLOOR_SCALE
    planets.append(dict(planets[0], id=11, body_type="g", distance_km=1.5 * AU_KM, mass_kg=1.9e27, radius_km=71492.0))
    assert 11 not in impactsources.flux_scales(stars, planets, belts)
    assert impactsources.flux_scales(stars, planets, belts)[10] < scales[10], "the giant shields the planet from the belt"


def test_a_richer_source_makes_more_craters():
    low = crater_history.crater_record(1737.0, 7.35e22, 3.34, 4.5, flux_scale=0.2)
    high = crater_history.crater_record(1737.0, 7.35e22, 3.34, 4.5, flux_scale=5.0)
    assert sum(c for _, c in high) >= sum(c for _, c in low)
    assert high[-1][1] > low[-1][1]
