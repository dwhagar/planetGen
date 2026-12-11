# tests/test_ring_origin.py

"""
GEN.1054: where a ring comes from (`planetgen.physics.ring_origin`): a moon that fell inside the Roche limit, a comet that passed inside it, none close to the star, Saturn and Phobos
as cases, and a giant with nothing in its past has no ring.
"""

import pytest

from planetgen.physics import ring_origin, rings
from planetgen.physics.ring_origin import CometPassage, FallenMoon, Planet
from planetgen.util import draw

YEAR = 1.0
SATURN = Planet(**ring_origin.SATURN)
JUPITER = Planet(1.898e27, 69911.0, 5.2, 1.989e30)
MARS = Planet(6.417e23, 3389.5, 1.524, 1.989e30)
URANUS = Planet(8.681e25, 25362.0, 19.2, 1.989e30)
AGE = 4.5e9


def test_a_giant_with_nothing_in_its_past_has_no_ring():
    for giant in (SATURN, JUPITER, URANUS):
        result = ring_origin.ring_origin(giant, AGE)
        assert not result.exists and result.origin is None and result.mass_kg == 0.0


def test_saturns_rings_come_out_of_a_mimas_sized_moon_a_hundred_million_years_ago():
    """Saturn's rings hold 1.5e19 kg ([R2077], recalled) and are put at 1e8 to 4e8 years old; a moon of Mimas's 3.7e19 kg that fell then leaves that to a factor of two."""
    result = ring_origin.ring_origin(SATURN, AGE, [FallenMoon(3.7e19, AGE - 1.5e8)])
    assert result.exists and result.origin == "disrupted_moon"
    assert result.mass_kg == pytest.approx(1.5e19, rel=0.5)
    assert result.age_yr == pytest.approx(1.5e8)
    assert result.mass_kg <= rings.MAX_MASS_OVER_PLANET * SATURN.mass_kg


def test_phobos_would_leave_mars_a_ring_that_lasts_about_a_billion_years():
    """Mars is inside its star's snow line, so the ring is bare rock (GEN.1943: `cold` is the planet's own answer)."""
    phobos = 1.066e16
    result = ring_origin.ring_origin(MARS, AGE, [FallenMoon(phobos, AGE - 4.0e7)], cold=False)
    assert result.exists and result.origin == "disrupted_moon"
    assert result.mass_kg == pytest.approx(0.3 * phobos * 0.906, rel=0.02)
    assert ring_origin.spread(0.3 * phobos, 1.0e9, MARS, False) == pytest.approx(0.27 * 0.3 * phobos, rel=0.05)      # a quarter of it is left after a billion years
    assert not ring_origin.ring_origin(MARS, 1.0e10, [FallenMoon(phobos, 1.0)], cold=False).exists      # worn away in ten billion years


def test_a_ring_of_bare_rock_has_a_closer_roche_limit_and_a_history_of_its_own():
    """GEN.1943: inside the snow line a ring keeps no ice. Rock is denser than a ring's ice, so the Roche limit is closer in and the annulus smaller: a heavy ring is denser there
    and spreads faster, a light one offers the meteoroids less area and lasts longer. `ring_origin` worked every history for an icy ring whatever the planet."""
    warm_giant = Planet(JUPITER.mass_kg, JUPITER.radius_km, 1.0, JUPITER.star_mass_kg)
    for planet in (MARS, SATURN, JUPITER, warm_giant):
        assert ring_origin.roche_limit_km(planet, False) < 0.8 * ring_origin.roche_limit_km(planet, True)
        assert ring_origin.annulus_area_m2(planet, False) < 0.55 * ring_origin.annulus_area_m2(planet, True)
    heavy, light = FallenMoon(1.0e21, AGE - 1.0e9), FallenMoon(1.0e17, AGE - 1.0e7)
    for moon, since in ((heavy, 1.0e9), (light, 1.0e7)):
        cold = ring_origin.ring_origin(warm_giant, AGE, [moon], cold=True)
        warm = ring_origin.ring_origin(warm_giant, AGE, [moon], cold=False)
        assert cold.mass_kg == pytest.approx(ring_origin.spread(0.3 * moon.mass_kg, since, warm_giant, True))
        assert warm.mass_kg == pytest.approx(ring_origin.spread(0.3 * moon.mass_kg, since, warm_giant, False))
    assert ring_origin.spread(0.3e21, 1.0e9, warm_giant, False) < 0.5 * ring_origin.spread(0.3e21, 1.0e9, warm_giant, True)
    assert ring_origin.spread(0.3e17, 1.0e7, warm_giant, False) > 2.0 * ring_origin.spread(0.3e17, 1.0e7, warm_giant, True)
    assert ring_origin.ring_origin(warm_giant, AGE, [heavy]).mass_kg == ring_origin.ring_origin(warm_giant, AGE, [heavy], cold=True).mass_kg      # an icy ring unless told


def test_the_dust_ring_of_small_moons_is_worked_for_the_planets_own_ring_material():
    warm_giant = Planet(JUPITER.mass_kg, JUPITER.radius_km, 1.0, JUPITER.star_mass_kg)
    feeders = [ring_origin.FeederMoon(60.0, 1.8 * JUPITER.radius_km)]
    for cold in (True, False):
        result = ring_origin.ring_origin(warm_giant, AGE, feeders=feeders, cold=cold)
        assert result.exists and result.mass_kg == pytest.approx(ring_origin.dust_supply_mass_kg(warm_giant, feeders, cold))
    assert ring_origin.dust_supply_mass_kg(warm_giant, feeders, False) != ring_origin.dust_supply_mass_kg(warm_giant, feeders, True)


def test_a_ring_loses_mass_by_spreading_and_by_meteoroid_erosion_and_never_gains_any():
    assert ring_origin.spread(1.0e18, 0.0, SATURN) == 1.0e18
    assert ring_origin.spread(0.0, 1.0e9, SATURN) == 0.0
    last = 1.0e18
    for years in (1.0e6, 1.0e7, 1.0e8, 1.0e9, 4.5e9):
        now = ring_origin.spread(1.0e18, years, SATURN)
        assert 0.0 <= now < last
        last = now


def test_saturns_rings_lose_about_two_thirds_of_their_mass_in_the_age_of_the_solar_system():
    """GEN.1171: the spreading time of `RING_SPREAD_TIME_YR` at Saturn's own ring mass, with the erosion of [R5074]'s meteoroid flux added."""
    left = ring_origin.spread(ring_origin.SATURN_RING_MASS_KG, AGE, SATURN)
    assert 0.2 < left / ring_origin.SATURN_RING_MASS_KG < 0.45
    flux = ring_origin.meteoroid_flux_kg_m2_s(SATURN)
    assert flux == pytest.approx(ring_origin.METEOROID_FLUX_KG_M2_S)
    erosion = ring_origin.EROSION_YIELD * flux * ring_origin.annulus_area_m2(SATURN) * 3.15576e7
    assert 1.0e19 / erosion > 1.0e10          # the meteoroids alone would take Saturn's ring in more than ten billion years


def test_a_light_ring_is_worn_away_by_meteoroids_and_a_heavy_one_spreads_faster_than_a_light_one():
    """GEN.1171: 1e13 kg rings of fallen moons no longer persist for ten billion years, and a ring ten times as dense loses its share faster."""
    for planet in (SATURN, MARS, Planet(5.972e24, 6371.0, 1.0, 1.989e30)):
        assert ring_origin.spread(1.0e13, 1.0e9, planet) == 0.0
    heavy = ring_origin.spread(1.0e21, 1.0e8, SATURN) / 1.0e21
    light = ring_origin.spread(1.0e19, 1.0e8, SATURN) / 1.0e19
    assert heavy < light < 1.0


def test_meteoroids_fall_less_thickly_on_a_ring_further_from_the_star():
    near = ring_origin.meteoroid_flux_kg_m2_s(Planet(5.683e26, 58232.0, 5.0, 1.989e30))
    far = ring_origin.meteoroid_flux_kg_m2_s(Planet(5.683e26, 58232.0, 20.0, 1.989e30))
    assert near > far


def test_a_comet_that_passed_inside_the_limit_leaves_a_captured_body_ring():
    result = ring_origin.ring_origin(SATURN, AGE, comet_passages=[CometPassage(1.0e19, AGE - 1.0e8)])
    assert result.exists and result.origin == "captured_body" and result.from_comets_kg > 0.0 and result.from_moons_kg == 0.0
    small = ring_origin.ring_origin(SATURN, AGE, comet_passages=[CometPassage(1.0e7, AGE - 1.0e8)])
    assert not small.exists


def test_the_largest_source_names_the_origin_and_the_ring_is_capped_at_a_ten_thousandth_of_the_planet():
    result = ring_origin.ring_origin(SATURN, AGE, [FallenMoon(1.0e17, AGE - 1.0e7)], [CometPassage(1.0e19, AGE - 1.0e7)])
    assert result.origin == "captured_body"
    heavy = ring_origin.ring_origin(MARS, AGE, [FallenMoon(1.0e23, AGE - 1.0e3)])
    assert heavy.mass_kg == pytest.approx(rings.MAX_MASS_OVER_PLANET * MARS.mass_kg)


def test_no_ring_close_to_the_star():
    hot = Planet(SATURN.mass_kg, SATURN.radius_km, 0.05, SATURN.star_mass_kg)
    assert not ring_origin.ring_origin(hot, AGE, [FallenMoon(3.7e19, AGE - 1.0e7)]).exists
    assert ring_origin.comet_passage_rate_per_gyr(hot) == 0.0


def test_the_comet_rate_is_the_reference_at_saturn_and_scales_with_the_roche_sphere_and_focusing():
    assert ring_origin.comet_passage_rate_per_gyr(SATURN) == pytest.approx(ring_origin.COMET_PASSAGES_PER_GYR)
    jupiter, uranus = ring_origin.comet_passage_rate_per_gyr(JUPITER), ring_origin.comet_passage_rate_per_gyr(URANUS)
    assert jupiter > ring_origin.COMET_PASSAGES_PER_GYR > uranus > 0.0
    assert ring_origin.roche_limit_km(SATURN) == pytest.approx(1.3e5, rel=0.1)       # Saturn's A ring ends at 1.37e5 km


def test_drawn_comet_passages_follow_the_rate_and_come_from_the_units_stream():
    draw.set_run_seed(5)
    counts = [len(ring_origin.draw_comet_passages(JUPITER, 1.0e11)) for _ in range(40)]
    expected = ring_origin.comet_passage_rate_per_gyr(JUPITER) * 100.0
    assert sum(counts) / len(counts) == pytest.approx(expected, rel=0.25)
    draw.set_run_seed(5)
    again = ring_origin.draw_comet_passages(JUPITER, 1.0e11)
    draw.set_run_seed(5)
    assert again == ring_origin.draw_comet_passages(JUPITER, 1.0e11)
    low, high = ring_origin.COMET_MASS_KG_RANGE
    assert all(low <= c.mass_kg <= high and 0.0 <= c.time_yr <= 1.0e11 for c in again)


def test_small_moons_near_a_giant_keep_a_faint_dust_ring_by_a_steady_supply():
    """GEN.1233: the four inner moons of Jupiter keep a dust ring of 1e7 to 1e9 kg ([R5114]: Jupiter's faint rings) with no moon ever having fallen."""
    inner = [ring_origin.FeederMoon(21.0, 128.0e3), ring_origin.FeederMoon(8.2, 129.0e3), ring_origin.FeederMoon(83.5, 181.4e3), ring_origin.FeederMoon(49.0, 222.0e3)]
    assert 1.0e7 < ring_origin.dust_supply_mass_kg(JUPITER, inner) < 1.0e9
    result = ring_origin.ring_origin(JUPITER, AGE, feeders=inner)
    assert result.exists and result.origin == "moon_erosion" and result.age_yr == AGE


def test_only_small_moons_near_the_planet_feed_a_dust_ring():
    big = [ring_origin.FeederMoon(1821.0, 422.0e3)]                  # Io is no feeder: over 100 km and outside 3 radii
    far = [ring_origin.FeederMoon(20.0, 4.0 * JUPITER.radius_km)]
    assert ring_origin.dust_supply_mass_kg(JUPITER, big) == 0.0 and ring_origin.dust_supply_mass_kg(JUPITER, far) == 0.0
    assert not ring_origin.ring_origin(JUPITER, AGE, feeders=far).exists
    close = Planet(JUPITER.mass_kg, JUPITER.radius_km, 0.05, JUPITER.star_mass_kg)
    assert ring_origin.dust_supply_mass_kg(close, [ring_origin.FeederMoon(20.0, 2.0 * close.radius_km)]) == 0.0      # no ring inside 0.1 AU


def test_a_ring_of_a_fallen_moon_and_a_steady_dust_ring_add_and_the_larger_names_the_origin():
    inner = [ring_origin.FeederMoon(21.0, 128.0e3)]
    result = ring_origin.ring_origin(SATURN, AGE, [FallenMoon(3.7e19, AGE - 1.5e8)], feeders=inner)
    assert result.origin == "disrupted_moon" and result.from_moons_kg > ring_origin.spread(0.3 * 3.7e19, 1.5e8, SATURN)


def test_the_drawn_moonlets_are_small_near_and_counted_by_the_mean():
    counts = []
    for seed in range(200):
        with draw.bound(draw.Stream(seed)):
            found = ring_origin.draw_feeders(JUPITER)
        counts.append(len(found))
        for f in found:
            assert ring_origin.FEEDER_RADIUS_KM_RANGE[0] <= f.radius_km <= ring_origin.FEEDER_RADIUS_KM_RANGE[1]
            assert ring_origin.FEEDER_DISTANCE_RADII_RANGE[0] * JUPITER.radius_km <= f.distance_km <= ring_origin.FEEDER_DISTANCE_RADII_RANGE[1] * JUPITER.radius_km
    assert sum(counts) / len(counts) == pytest.approx(ring_origin.FEEDER_MEAN_COUNT, rel=0.15)
