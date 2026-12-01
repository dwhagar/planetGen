# tests/test_comet_ice_budget.py

"""GEN.595: the ices of a comet from the zone of the disk it formed in (`physics/comet_ice_budget.py`; [R3322]). GEN.1911: the one disk temperature law, through the star's own snow line."""

import math

import pytest

from planetgen.physics import comet_ice_budget as cib, condensate_shares

SNOW = cib.SUN_SNOW_LINE_AU


def test_the_law_passes_through_the_snow_line_at_the_water_condensation_temperature_whatever_the_star():
    """GEN.1911: the water line is the star's own snow line, so every reader that finds a body inside or outside it finds the same temperature there."""
    for snow_line in (0.3, SNOW, 9.0):
        assert cib.disk_temperature_k(snow_line, snow_line) == pytest.approx(condensate_shares.ICE_CONDENSATION_K["H2O"])
        assert cib.ice_line_au("H2O", snow_line) == pytest.approx(snow_line)


def test_the_law_falls_as_the_square_root_inside_the_snow_line_and_more_steeply_beyond_it():
    inside = cib.disk_temperature_k(SNOW / 4.0, SNOW) / cib.disk_temperature_k(SNOW, SNOW)
    assert inside == pytest.approx(2.0)                                                                  # d^-1/2: the blackbody disk the snow line is found with
    outside = cib.disk_temperature_k(SNOW, SNOW) / cib.disk_temperature_k(SNOW * 4.0, SNOW)
    assert outside == pytest.approx(4.0 ** cib.OUTER_INDEX) and cib.OUTER_INDEX > cib.INNER_INDEX


def test_the_outer_slope_reaches_the_co_line_of_the_average_disk_round_the_sun():
    """The one derived number: from the water line (182 K) at the Sun's blackbody snow line to the CO line (20 K) where the average disk of [R0115] puts it, 41 AU."""
    assert cib.OUTER_INDEX == pytest.approx(0.771, abs=0.002)
    assert cib.ice_line_au("CO", SNOW) == pytest.approx(41.0, abs=0.5) == pytest.approx(cib.SUN_CO_LINE_AU, abs=0.5)
    assert cib.disk_temperature_k(cib.SUN_CO_LINE_AU, SNOW) == pytest.approx(cib.ICE_LINES_K["CO"])


def test_the_snow_lines_of_a_sun_like_star_lie_where_the_one_law_puts_them():
    """The water line 2.3 AU (the star's snow line), the CO2 line 14 AU and the CO line 41 AU, the 40 AU Oberg et al. give for the average disk."""
    assert cib.ice_line_au("H2O", SNOW) == pytest.approx(2.34, abs=0.02)
    assert cib.ice_line_au("CO2", SNOW) == pytest.approx(13.5, abs=0.3)
    assert cib.ice_line_au("CO", SNOW) == pytest.approx(41.0, abs=0.5)
    assert cib.disk_temperature_k(cib.ice_line_au("CO2", SNOW), SNOW) == pytest.approx(cib.ICE_LINES_K["CO2"])


def test_a_star_with_a_wider_snow_line_has_every_line_out_by_the_same_factor():
    for ice in cib.ICE_LINES_K:
        assert cib.ice_line_au(ice, 4.0 * SNOW) == pytest.approx(4.0 * cib.ice_line_au(ice, SNOW))


def test_the_law_needs_a_place_and_a_snow_line():
    for arguments in ((0.0, SNOW), (1.0, 0.0), (-1.0, SNOW)):
        with pytest.raises(ValueError):
            cib.disk_temperature_k(*arguments)
    with pytest.raises(ValueError):
        cib.ice_line_au("N2", SNOW)


def test_the_nebula_holds_a_third_as_much_co2_and_one_and_two_thirds_as_much_co_as_water():
    co2, co = cib.nebular_ratios()
    assert co2 == pytest.approx(0.3 / 0.9) and co == pytest.approx(1.5 / 0.9)


def test_carbon_scales_the_carbon_ices_and_oxygen_the_water():
    co2, co = cib.nebular_ratios()
    assert cib.nebular_ratios(carbon=2.0) == pytest.approx((2.0 * co2, 2.0 * co))
    rock = cib.condensate_shares.ROCK_OXYGEN_SHARE
    assert cib.nebular_ratios(oxygen=1.0 + (1.0 - rock) * 0.5)[0] == pytest.approx(co2 / 1.5)
    with pytest.raises(ValueError):
        cib.nebular_ratios(oxygen=rock)            # all the oxygen in rock: no water to be a ratio of
    with pytest.raises(ValueError):
        cib.nebular_ratios(carbon=-1.0)


def test_each_zone_keeps_what_its_temperature_lets_it():
    co2, co = cib.nebular_ratios()
    trapped = cib.TRAPPED_FRACTION
    assert cib.zone_of(1.0, SNOW) == "dry" and cib.ice_ratios(1.0, SNOW) is None
    assert cib.zone_of(5.0, SNOW) == "water" and cib.ice_ratios(5.0, SNOW) == pytest.approx((trapped * co2, trapped * co))
    assert cib.zone_of(20.0, SNOW) == "carbon dioxide" and cib.ice_ratios(20.0, SNOW) == pytest.approx((co2, trapped * co))
    assert cib.zone_of(60.0, SNOW) == "carbon monoxide" and cib.ice_ratios(60.0, SNOW) == pytest.approx((co2, co))
    assert cib.ice_ratios(20.0, SNOW, trapped=0.0) == pytest.approx((co2, 0.0))
    with pytest.raises(ValueError):
        cib.ice_ratios(20.0, SNOW, trapped=1.5)


def test_the_ratios_step_up_outward_at_each_line():
    previous = (0.0, 0.0)
    for distance in (3.0, 15.0, 60.0):
        now = cib.ice_ratios(distance, SNOW)
        assert now[0] >= previous[0] and now[1] >= previous[1]
        previous = now


def test_equal_masses_form_in_equal_intervals_of_ln_r():
    shares = cib.zone_shares(5.0, 50.0, SNOW)
    assert sum(shares.values()) == pytest.approx(1.0) and shares["dry"] == 0.0
    assert shares["water"] == pytest.approx(math.log(cib.ice_line_au("CO2", SNOW) / 5.0) / math.log(10.0))
    assert shares["carbon monoxide"] == pytest.approx(math.log(50.0 / cib.ice_line_au("CO", SNOW)) / math.log(10.0))
    wide = cib.zone_shares(0.5, 500.0, SNOW)
    assert sum(wide.values()) == pytest.approx(1.0) and all(share > 0.0 for share in wide.values())
    with pytest.raises(ValueError):
        cib.zone_shares(10.0, 5.0, SNOW)


def test_borisov_is_a_comet_of_the_carbon_monoxide_zone():
    """2I/Borisov had CO/H2O of 130 to 155 percent [R0439]: the zone beyond the CO line holds 167 percent for a Sun-like budget, to within 30 percent."""
    _, co = cib.ice_ratios(100.0, SNOW)
    for measured in (1.30, 1.55):
        assert abs(math.log(co / measured)) < math.log(1.3)


def test_the_median_comet_of_the_solar_system_lies_between_the_zones_not_in_one():
    """CO2/H2O 10.9 and CO/H2O 2.5 percent are under the CO2 zone's (0.5 and 0.7 dex) and over the warm zone's (CO2 8 times under; CO 5 times over): the model's absolute level for the
    comets of the Solar System is the stand-in that stays, and the order (more CO2 than CO) is the CO2 zone's, not the water zone's."""
    median_co2, median_co = 0.109, 0.025
    co2_zone, warm_zone = cib.ice_ratios(20.0, SNOW), cib.ice_ratios(5.0, SNOW)
    assert 0.4 < math.log10(co2_zone[0] / median_co2) < 0.6 and 0.6 < math.log10(co2_zone[1] / median_co) < 0.8
    assert warm_zone[0] < median_co2 and warm_zone[1] > median_co
    assert median_co2 > median_co and co2_zone[0] > co2_zone[1] and warm_zone[0] < warm_zone[1]


def test_the_co2_of_3i_atlas_is_beyond_any_zone_of_this_budget():
    """CO2/H2O 7.6 [R0890] is over twenty times the most carbon and oxygen of a solar star give."""
    assert 7.6 / cib.nebular_ratios()[0] > 20.0
    assert 7.6 / cib.nebular_ratios(carbon=2.0)[0] > 10.0


def test_a_comet_forms_between_the_snow_line_and_the_edge_of_the_disk_in_equal_masses_per_interval_of_ln_r():
    """GEN.595 wiring: the uniform draw is a position in ln r, so u = 0 is the inner edge (the water zone) and u near 1 the outer (the CO zone)."""
    inner = cib.formation_ratios(2.7, 50.0, 1.0, 1.0, 0.0)
    outer = cib.formation_ratios(2.7, 50.0, 1.0, 1.0, 0.999)
    assert inner == cib.ice_ratios(2.7, 2.7)
    assert outer == cib.ice_ratios(50.0 ** 0.999 * 2.7 ** 0.001, 2.7) and outer[1] > inner[1]
    shares = cib.zone_shares(2.7, 50.0, 2.7)
    hits = [cib.zone_of(2.7 * (50.0 / 2.7) ** ((i + 0.5) / 4000), 2.7) for i in range(4000)]
    for zone in ("water", "carbon dioxide", "carbon monoxide"):
        assert hits.count(zone) / 4000 == pytest.approx(shares[zone], abs=0.01)


def test_a_disk_that_ends_inside_the_snow_line_still_gives_the_ice_at_its_inner_edge():
    assert cib.formation_ratios(1.0, 1.5, 1.0, 1.0, 0.5) is not None
    assert cib.formation_ratios(1.0, 0.5, 1.0, 1.0, 0.5) is not None


def test_a_formation_draw_must_be_a_fraction():
    with pytest.raises(ValueError):
        cib.formation_ratios(2.7, 50.0, 1.0, 1.0, 1.0)
