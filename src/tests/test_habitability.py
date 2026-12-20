# tests/test_habitability.py

"""
The habitability index's reference maths (GEN.84,
`planetgen.physics.habitability`): the worked examples in
docs/design/habitability/habitability-index.md section 2 reproduce, and the bands and
derived constants hold.
"""

import math

import pytest

from planetgen.physics import constants, equipment, radiation
from planetgen.physics import habitability as hab
from planetgen.physics.habitability import World, scores
from planetgen.physics.protection_limits import limit


EARTH = World(101.3, 15, {"N2": 0.78, "O2": 0.21, "CO2": 0.0004}, ph=8.1, relative_humidity=0.7)

EXAMPLES = {
    "Earth": (EARTH, ("Blue",) * 6, 1.0, 0.969, 0.968, ""),
    "Dense CO2": (World(300, 40, {"CO2": 0.95, "N2": 0.05}, ph=6.5, relative_humidity=0.8, energy_flux_w_m2=40),
                  ("Yellow", "Yellow", "Red", "Blue", "Blue", "Red"), 0.6682, 0.969, 0.0, "B1h S2"),
    "Hycean": (World(2000, 60, {"H2": 0.9, "He": 0.1}, ph=7, relative_humidity=0.99, energy_flux_w_m2=20,
                     life_stage="microbial"),
               ("Yellow", "Yellow", "Red", "Blue", "Blue", "Yellow"), 0.6504, 0.969, 0.0, "B2d S3"),
    "Photochemical CO": (World(100, 10, {"N2": 0.9, "CO2": 0.05, "CO": 0.05}, ph=7.5),
                         ("Yellow", "Blue", "Red", "Blue", "Blue", "Red"), 0.7023, 0.969, 0.0, "S2"),
    "Ice-sealed ocean": (World(1e-6, -170, {}, gravity_ms2=1.3, ph=8, energy_flux_w_m2=1e-3, surface_dose_sv_yr=0.05,
                               habitat_dose_sv_yr=0.002, water_source="ice", relative_humidity=0.05,
                               life_stage="microbial", life_on_surface=False),
                         ("Red", "Red", "Red", "Blue", "Green", "Red"), 0.0, 0.533, 0.0, "B4p F100 S2 L B"),
    "Mars-analog brine": (World(0.6, -60, {"CO2": 0.95, "N2": 0.03}, gravity_ms2=3.71, water_activity=0.5,
                                chaotropicity_kj_kg=90, ph=8, inventories={"C": 0.05, "N": 0.01, "H": 0.05},
                                phosphate_umol_l=0.5, energy_flux_w_m2=40, water_source="ice",
                                relative_humidity=0.05),
                          ("Red", "Red", "Red", "Red", "Yellow", "Red"), 0.3921, 0.006, 0.0, "B4p F100 S2 H3 [R2]"),
    "Dune world": (World(90, 45, {"N2": 0.78, "O2": 0.21, "CO2": 0.001}, relative_humidity=0.05, water_activity=0.7,
                         ph=8, water_source="vapor", inventories={"C": 0.5, "N": 0.5, "H": 0.05},
                         life_stage="macroscopic"),
                   ("Blue", "Yellow", "Blue", "Yellow", "Blue", "Red"), 0.7499, 0.638, 0.637, "B1h"),
    "Europan ocean": (World(1e-9, -160, {}, gravity_ms2=1.31, ph=9, energy_flux_w_m2=1e-4, surface_dose_sv_yr=2000,
                            habitat_dose_sv_yr=0.002, water_source="ice", relative_humidity=0.05,
                            life_stage="microbial", life_on_surface=False),
                      ("Red", "Red", "Red", "Green", "Red", "Red"), 0.0, 0.395, 0.0,
                      "B4p F100 S2 L B H3 R2"),
}
"""dict: `(world, the six tiers, PHI-4, PHI_bio, PHI_cpx, the equipment code)`. The Earth world has a
biosphere (its `life_stage` is set below); the others carry the stage the example needs."""
EARTH.life_stage = "biosphere"


@pytest.mark.parametrize("name", list(EXAMPLES))
def test_the_worked_examples_reproduce(name):
    world, tiers, phi4, bio, cpx, kit = EXAMPLES[name]
    got = scores(world)
    assert tuple(got[d][1] for d in hab.DOMAINS) == tiers
    assert got["PHI-4"] == pytest.approx(phi4, abs=1e-3)
    assert (got["PHI_bio"], got["PHI_cpx"]) == pytest.approx((bio, cpx), abs=2e-3)
    assert "Phi_tech" not in got
    assert equipment.code(equipment.compute(world)) == kit


def test_the_mask_limit_is_derived_from_the_armstrong_limit():
    assert hab.MASK_MIN_KPA == pytest.approx(14.3)
    pure_o2 = World(hab.MASK_MIN_KPA, 20, {"O2": 1.0})
    assert hab.inspired_o2_kpa(pure_o2) == pytest.approx(hab.INSPIRED_O2_MIN_KPA)


def test_band_edges_score_their_tier_boundaries():
    band = hab.TEMPERATURE_BAND
    assert hab.band_score(10, band) == 1.0
    assert hab.band_score(5, band) == 1.0 and hab.band_score(-10, band) == pytest.approx(0.75)       # GEN.1677: the climates people live in, not clothing
    assert hab.band_score(38, band) == pytest.approx(0.75)
    assert hab.band_score(122, band) == pytest.approx(0.4)
    assert hab.band_score(200, band) == 0.0
    assert hab.band_score(-20, band) == pytest.approx(0.4)
    assert [hab.tier(s) for s in (1.0, 0.8, 0.5, 0.2)] == ["Blue", "Green", "Yellow", "Red"]


def test_a_world_with_no_stored_dose_reads_the_one_cosmic_ray_curve_of_the_radiation_model():
    """GEN.445: the second curve (soft and hard exponentials fitted by hand) is gone; the fallback is `radiation.gcr_dose_msv_yr`."""
    for name in ("gcr_surface_dose_sv_yr", "column_mass_g_cm2", "GCR_SOFT_SV_YR", "GCR_HARD_SV_YR", "GROUND_SV_YR"):
        assert not hasattr(hab, name), name
    moon = World(0.0, -20, {}, gravity_ms2=1.62)
    mars = World(0.6, -60, {"CO2": 0.95}, gravity_ms2=3.71)
    earth = World(101.3, 15, {"O2": 0.21})
    assert moon.dose_sv_yr == pytest.approx(0.5, rel=0.1)                 # the Moon's surface, 0.50 Sv/yr [R4884, R4888]
    assert 0.2 < mars.dose_sv_yr < 0.3                                    # Mars, about 0.25 Sv/yr [R1843]
    assert earth.dose_sv_yr == pytest.approx(radiation.gcr_dose_msv_yr(1033.0) / 1000.0, rel=0.02)
    assert moon.dose_sv_yr > mars.dose_sv_yr > earth.dose_sv_yr
    assert World(101.3, 15, {}, surface_dose_sv_yr=0.01).dose_sv_yr == 0.01


def test_an_uncompensable_wet_bulb_is_never_better_than_yellow():
    humid = World(40, 38, {"N2": 0.79, "O2": 0.21}, relative_humidity=0.9)
    assert hab.wet_bulb_c(38, 0.9) > hab.WET_BULB_CRIT_C
    assert hab.tier(hab.temperature_score(humid)) == "Yellow"


def test_no_solvent_means_no_microbial_life():
    dry = World(101.3, 15, {"N2": 0.79, "O2": 0.21}, solvent=None)
    assert hab.phi_bio(dry) == 0.0
    assert hab.phi_cpx(dry) == 0.0


def test_dose_tiers_are_blue_to_20_msv_green_to_100_msv_yellow_to_1_sv():
    """GEN.148: Boss's defaults (2026-10-10), with no gap between 100 mSv/yr and the Red edge."""
    def colour(sv):
        return hab.tier(hab.radiation_score(World(101.3, 15, {"O2": 0.21}, surface_dose_sv_yr=sv)))
    assert [colour(sv) for sv in (0.002, 0.02, 0.03, 0.1, 0.236, 0.52, 0.99, 1.1, 50.0)] == [
        "Blue", "Blue", "Green", "Green", "Yellow", "Yellow", "Yellow", "Red", "Red"]
    assert hab.band_score(1000.0, hab.DOSE_BAND, log=True) == 0.0
    assert hab.SINGLE_YEAR_DOSE_SV == 0.05


def test_l_rad_reads_absorbed_dose_in_gy_not_effective_dose_in_sv():
    """Mars's surface is 0.236 Sv/yr in 0.077 Gy/yr, 130 times under the 10 Gy/yr line (B8); a microbe's line is 1,000 Gy/yr (GEN.876)."""
    mars = World(0.6, -60, {"CO2": 0.95}, gravity_ms2=3.71, surface_dose_sv_yr=0.236)
    assert mars.habitat_dose_gy_yr == pytest.approx(0.077, abs=1e-3)
    assert hab.l_rad(mars) == 1.0 and hab.l_rad_animal(mars) == 1.0
    # 31 Sv/yr is 10 Gy/yr: the animal threshold is in Gy, and a dose in Sv reaches it 3 times later.
    edge = World(0.6, -60, {}, surface_dose_sv_yr=10.0 * hab.SV_PER_GY)
    assert hab.l_rad_animal(edge) == 1.0 and hab.l_rad(edge) == 1.0
    assert hab.l_rad_animal(World(0.6, -60, {}, surface_dose_sv_yr=(10.0 + 100.0) * hab.SV_PER_GY)) == pytest.approx(math.exp(-0.5), abs=1e-6)
    microbe_edge = hab.MICROBE_DOSE_THRESH_GY + hab.MICROBE_SIGMA_DOSE_GY
    assert hab.l_rad(World(0.6, -60, {}, surface_dose_sv_yr=microbe_edge * hab.SV_PER_GY)) == pytest.approx(math.exp(-0.5), abs=1e-6)


def test_a_dose_that_an_animal_cannot_stand_leaves_microbes_and_costs_complex_life():
    """GEN.876: 300 Gy/yr is 2.9 sigma past an animal's line and nothing to a microbe's; PHI_cpx is PHI_bio times the animal's dose term over the microbe's."""
    world = World(101.3, 15, {"O2": 0.21}, surface_dose_sv_yr=300.0 * hab.SV_PER_GY)
    assert hab.l_rad(world) == 1.0 and hab.l_rad_animal(world) < 0.02
    assert hab.animal_dose_share(world) == pytest.approx(hab.l_rad_animal(world))
    assert hab.phi_cpx(world) == pytest.approx(hab.phi_bio(world) * hab.animal_dose_share(world) * hab.t_metazoa(world))
    assert hab.phi_bio(world) > 0.5 > hab.phi_cpx(world)


def test_phi_bio_is_the_liebig_blend_of_the_four_likelihoods():
    world = World(101.3, 15, {"O2": 0.21}, water_activity=0.64, ph=8.1)
    terms = [hab.l_solv(world), hab.l_chem(world), hab.l_ener(world), hab.l_rad(world)]
    geometric = math.prod(terms) ** 0.25
    assert min(terms) < 0.9 * geometric  # one weak term
    expected = min(terms) ** 0.65 * math.prod(terms) ** (0.35 / 4)
    assert hab.phi_bio(world) == pytest.approx(expected)
    assert math.prod(terms) < hab.phi_bio(world) < geometric  # kinder than the product, stricter than the mean
    # A term at 0 is a gate; with one term short and the rest at 1 the exponents add to 0.65 + 0.35 / 4.
    assert hab.phi_bio(World(101.3, 15, {}, solvent=None)) == 0.0
    one_short = World(101.3, 15, {"O2": 0.21}, energy_flux_w_m2=hab.ENERGY_FLUX_REF_W_M2)
    assert hab.phi_bio(one_short) == pytest.approx(hab.l_chem(one_short) ** (0.65 + 0.35 / 4))


# --- GEN.207: six domains, the colour gates and Suitability ---------------------------------

BLUE_ALL = {name: 1.0 for name in hab.DOMAINS}
SCORE_OF = {"Blue": 1.0, "Green": 0.8, "Yellow": 0.5, "Red": 0.2}


def _overall(**colours):
    """The overall score and colour with the named domains at the given colours and the rest Blue."""
    domains = {name: SCORE_OF[colours.get(name, "Blue")] for name in hab.DOMAINS}
    score = hab.overall_score(domains)
    return score, hab.tier(score)


def test_radiation_and_temperature_cap_the_overall_colour_at_their_own():
    assert _overall(Radiation="Yellow")[1] == "Yellow"
    assert _overall(Radiation="Red")[1] == "Red"
    assert _overall(Temperature="Yellow")[1] == "Yellow"
    assert _overall(Temperature="Red")[1] == "Red"
    assert _overall(Radiation="Green")[1] == "Green"  # a Green one only stops Blue


def test_pressure_red_is_red_and_yellow_is_yellow_unless_a_full_suit_is_needed_anyway():
    assert _overall(Pressure="Red")[1] == "Red"
    assert _overall(Pressure="Yellow")[1] == "Yellow"
    # Air in Red already needs an environment suit, so the pressure adds nothing: Air Red alone gives Yellow.
    assert _overall(Air="Red")[1] == "Yellow"
    assert _overall(Pressure="Red", Air="Red")[1] == "Yellow"
    assert _overall(Pressure="Yellow", Air="Red")[1] == "Yellow"
    # Temperature or Radiation Red is Red whatever the pressure does.
    assert _overall(Pressure="Red", Temperature="Red")[1] == "Red"


def test_air_and_water_in_yellow_or_red_cap_the_overall_at_yellow_never_lower():
    for colour in ("Yellow", "Red"):
        assert _overall(Air=colour)[1] == "Yellow"
        assert _overall(Water=colour)[1] == "Yellow"
    assert _overall(Air="Green", Water="Green")[1] == "Green"


def test_a_red_suitability_drops_the_overall_to_yellow_but_never_to_red():
    assert _overall(Suitability="Red")[1] == "Yellow"
    assert _overall(Suitability="Yellow")[1] == "Green"


def test_blue_overall_needs_all_six_blue():
    assert hab.overall_score(BLUE_ALL) == 1.0
    for name in hab.DOMAINS:
        domains = {**BLUE_ALL, name: 0.99}
        assert hab.overall_score(domains) < 1.0 and hab.tier(hab.overall_score(domains)) == "Green"


def test_the_gates_come_first_then_the_geometric_mean_inside_them():
    # A Yellow temperature among Blues has a mean of 0.5 ** (1/6), 0.89, which the Yellow gate pulls under 0.75.
    domains = {**BLUE_ALL, "Temperature": 0.5}
    assert math.prod(domains.values()) ** (1 / 6) > 0.85
    assert hab.overall_score(domains) == pytest.approx(0.7499)
    # A mean already under its gate stays the mean.
    low = {name: 0.6 for name in hab.DOMAINS}
    assert hab.overall_score(low) == pytest.approx(0.6)
    # A zero in Radiation, Temperature or Pressure makes it 0; one in Air, Water or Suitability cannot.
    assert hab.overall_score({**BLUE_ALL, "Radiation": 0.0}) == 0.0
    for name in ("Air", "Water", "Suitability"):
        assert hab.tier(hab.overall_score({**BLUE_ALL, name: 0.0})) == "Yellow"


def _core(**colours):
    return {name: SCORE_OF[colours.get(name, "Blue")] for name in hab.CORE_DOMAINS}


def test_suitability_is_red_if_radiation_temperature_pressure_or_water_is_red():
    for name in ("Radiation", "Temperature", "Pressure", "Water"):
        assert hab.suitability_ceiling(_core(**{name: "Red"})) == "Red", name


def test_suitability_is_at_most_yellow_if_any_of_the_first_four_has_a_yellow_and_for_red_air():
    for name in ("Radiation", "Temperature", "Pressure", "Air", "Water"):
        assert hab.suitability_ceiling(_core(**{name: "Yellow"})) == "Yellow", name
    assert hab.suitability_ceiling(_core(Air="Red")) == "Yellow"


def test_suitability_is_green_only_if_the_first_five_are_green_or_blue_and_blue_only_if_all_blue():
    assert hab.suitability_ceiling(_core()) == "Blue"
    assert hab.suitability_ceiling(_core(Pressure="Green", Air="Green")) == "Green"


def test_suitability_is_the_lowest_of_water_food_and_shelter():
    world = World(101.3, 15, {"O2": 0.21}, ph=8.1, life_stage="biosphere")
    assert hab.suitability_score(world) == 1.0
    assert hab.suitability_score(World(101.3, 15, {"O2": 0.21}, ph=8.1, life_stage="macroscopic")) == 0.85
    assert hab.suitability_score(World(101.3, 15, {"O2": 0.21}, ph=8.1, life_stage="microbial")) == 0.5
    assert hab.suitability_score(World(101.3, 15, {"O2": 0.21}, ph=8.1, life_stage="none")) == 0.2
    # water within reach: ice is Yellow, a surface lake is Green when the water is not Blue
    ice = World(101.3, 15, {"O2": 0.21}, ph=8.1, life_stage="biosphere", water_source="ice")
    assert hab.suitability_score(ice) == pytest.approx(0.6)
    brine = World(101.3, 15, {"O2": 0.21}, ph=5.5, life_stage="biosphere")
    assert 0.75 <= hab.suitability_score(brine) < 1.0
    # shelter follows the radiation dose
    irradiated = World(101.3, 15, {"O2": 0.21}, ph=8.1, life_stage="biosphere", surface_dose_sv_yr=0.5)
    assert hab.suitability_score(irradiated) == pytest.approx(hab.radiation_score(irradiated))


def test_microbes_in_an_ocean_under_ice_are_no_food_but_flora_and_fauna_are():
    """Boss, 2026-10-24: a world scored with Flora, Fauna and a civilization had no food because its ocean is under ice."""
    microbes = World(101.3, 15, {"O2": 0.21}, ph=8.1, life_stage="microbial", life_on_surface=False)
    assert hab.food_score(microbes) == hab.FOOD_SCORE["none"]
    for stage in ("macroscopic", "biosphere"):
        world = World(101.3, 15, {"O2": 0.21}, ph=8.1, life_stage=stage, life_on_surface=False)
        assert hab.food_score(world) == hab.FOOD_SCORE[stage]


def test_a_world_with_no_liquid_water_has_red_water_and_red_suitability_so_yellow_overall():
    dry = World(101.3, 15, {"O2": 0.21}, solvent=None, life_stage="biosphere")
    got = scores(dry)
    assert got["Water"][1] == "Red"
    assert got["Suitability"][1] == "Red"
    assert got["PHI-4"] <= 0.7499 and hab.tier(got["PHI-4"]) == "Yellow"
    assert equipment.line(equipment.compute(dry)) == ""  # drinking and eating are not the kit


def test_the_equipment_does_not_depend_on_water_chemistry_or_suitability():
    sour = World(101.3, 15, {"O2": 0.21}, ph=3.0, life_stage="none")
    assert hab.tier(hab.water_score(sour)) in ("Yellow", "Red")
    assert equipment.line(equipment.compute(sour)) == ""
    # a surface liquid strong enough to burn is a hazard to the body, not a water score
    assert equipment.compute(World(101.3, 15, {"O2": 0.21}, ph=1.5, life_stage="none"))["eq_body_kind"] == \
        equipment.BODY_KINDS.index("chemical")


def test_a_light_that_swings_moves_the_temperature_by_the_fourth_root_of_the_flux():
    """GEN.148: T goes as the fourth root of the insolation, so f peak to peak moves it by (1 +- f/2)^(1/4)."""
    steady = World(pressure_kpa=101.3, temperature_c=15.0, gases={"N2": 0.78, "O2": 0.21})
    assert hab.temperature_extremes_c(steady) == (15.0, 15.0)
    swinging = World(pressure_kpa=101.3, temperature_c=15.0, gases={"N2": 0.78, "O2": 0.21}, flux_variation=0.2)
    cold, hot = hab.temperature_extremes_c(swinging)
    assert cold == pytest.approx(288.15 * 0.9 ** 0.25 - 273.15)
    assert hot == pytest.approx(288.15 * 1.1 ** 0.25 - 273.15)
    assert cold < 15.0 < hot


def test_the_temperature_score_reads_the_series_not_the_flux_variation():
    """GEN.1265: the score is read off the series of a circular orbit, so `flux_variation` (an eccentric orbit's swing in the light) is not in it yet; the extremes the text quotes still take it."""
    near_the_edge = dict(pressure_kpa=101.3, temperature_c=29.0, gases={"N2": 0.78, "O2": 0.21})
    steady = World(**near_the_edge)
    swinging = World(**near_the_edge, flux_variation=0.3)
    assert hab.temperature_score(steady) == hab.temperature_score(swinging) == 1.0
    assert hab.temperature_extremes_c(swinging)[1] > hab.temperature_extremes_c(steady)[1]


def test_a_world_with_no_atmosphere_has_red_air_and_a_zero_score():
    """GEN.215: with no air at all the Air domain is Red and 0, not Green for lack of toxins."""
    for pressure in (0.0, 1e-9, 0.04):
        got = scores(World(pressure, -227, {}, gravity_ms2=1.3, ph=8, energy_flux_w_m2=1e-3, relative_humidity=0.05))
        assert got["Air"] == (0.0, "Red"), pressure
    assert scores(EARTH)["Air"][1] == "Blue"


def test_low_oxygen_is_rated_by_the_air_and_not_by_the_mask_that_fixes_it():
    """GEN.1676 (Boss, 11-12): a rating is the planet's conditions, never what equipment can fix, so an air with no oxygen is Red and thin oxygen falls from Blue through Green and Yellow."""
    def air(o2_kpa):          # inspired O2 of o2_kpa at 100 kPa: the fraction F satisfies F (100 - 6.3) = o2_kpa
        return hab.air_score(World(100.0, 15, {"N2": 1.0 - o2_kpa / 93.7, "O2": o2_kpa / 93.7}))
    assert air(0.0) == 0.0 and hab.tier(air(0.0)) == "Red"
    assert hab.tier(air(2.0)) == "Red" and hab.tier(air(4.5)) == "Yellow" and hab.tier(air(6.5)) == "Green"
    assert hab.tier(air(8.0)) == "Green" and hab.tier(air(14.8)) == "Green" and hab.tier(air(15.1)) == "Blue"      # GEN.1703: Blue needs the 16 kPa of oxygen of class M (at 100 kPa: 15.0 inspired), not only the 8 kPa a lung lives on
    assert air(0.0) < air(2.0) < air(4.0) < air(5.7) < air(8.0)
    assert air(5.7) == pytest.approx(0.75, abs=1e-3) and air(4.0) == pytest.approx(0.4, abs=1e-3)


def test_the_blue_air_rung_reads_the_oxygen_floor_of_class_m_and_a_species_scales_it_with_its_own_minimum():
    """GEN.1703: the one number is the `min` of class M's oxygen condition; a species that lowers its inspired minimum lowers the floor in proportion."""
    from planetgen.physics import class_fit
    assert hab.blue_o2_floor_kpa() == class_fit.floor_of("M", "o2_partial_pa") / 1000.0 == 16.0
    thin = World(100.0, 15, {"N2": 0.9, "O2": 0.10})            # 10 kPa of oxygen
    assert hab.tier(hab.air_score(thin)) == "Green"
    hardy = hab.bands({"inspired_o2_min_kpa": 4.0})              # half the minimum: half the floor, 8 kPa
    assert hab.tier(hab.air_score(thin, hardy)) == "Blue"


def test_the_gases_a_filter_takes_out_are_scored_on_the_body_and_the_pressure_edge_is_the_everest_summit():
    """GEN.1676 (Boss, 11-12): no credit for a respirator (CO, H2S and SO2 are Yellow only up to their acute limit), and the Green edge of the pressure score is 33.7 kPa, not the mask's 14.3."""
    breathable = {"N2": 0.78, "O2": 0.21}
    acute = hab.GAS_LIMITS_KPA["CO"][1]
    chronic = hab.GAS_LIMITS_KPA["CO"][0]
    assert hab.tier(hab.air_score(World(100.0, 15, {**breathable, "CO": 0.5 * chronic / 100.0}))) == "Blue"
    assert hab.tier(hab.air_score(World(100.0, 15, {**breathable, "CO": 3.0 * acute / 100.0}))) == "Red"      # past the acute limit with no respirator credit
    assert hab.band_score(hab.limit("pressure_green_kpa"), hab.pressure_band(), log=True) == pytest.approx(0.75, abs=1e-6)
    assert hab.tier(hab.pressure_score(World(20.0, 15, breathable))) == "Yellow" and hab.tier(hab.pressure_score(World(40.0, 15, breathable))) == "Green"


def test_blue_and_green_are_habitable_from_three_quarters():
    """Boss, 2026-10-23: Blue or Green is habitable (a request for a habitable world no longer settles for less, GEN.1130, GEN.1248)."""
    assert hab.is_habitable(1.0) and hab.is_habitable(0.8) and hab.is_habitable(0.75)
    assert not hab.is_habitable(0.7499) and not hab.is_habitable(0.7) and not hab.is_habitable(None)


def test_the_ultraviolet_dose_is_part_of_the_radiation_score_and_moves_it():
    """GEN.445: a world with Earth's air and dose scores Blue on radiation at Earth's UV and falls through the tiers as the ground UV rises
    (an ozone hole, a hot star); the lower of the dose's and the UV's score counts; no UV index leaves the dose alone."""
    def tier_at(uv, dose=0.002):
        return hab.tier(hab.radiation_score(World(101.3, 15, {"O2": 0.21}, surface_dose_sv_yr=dose, uv_index=uv)))

    assert [tier_at(uv) for uv in (1.0, 5.0, 100.0, 1000.0)] == ["Blue", "Green", "Yellow", "Red"]
    assert tier_at(0.0) == tier_at(None) == "Blue"
    assert tier_at(1.0, dose=0.5) == "Yellow"                       # the dose is the worse of the two
    assert tier_at(1000.0, dose=0.5) == "Red"                       # and so is the UV
    assert hab.radiation_score(World(101.3, 15, {}, surface_dose_sv_yr=0.002, uv_index=1e4)) == 0.0


def test_hydrogen_sulfide_and_sulfur_dioxide_leave_less_of_animal_life_as_they_rise():
    """GEN.1253: the air an acid-eating life makes is not clean air for an animal; the factor is 1 for none and falls at the chronic limits' scale."""
    clean = World(101.3, 15, {"N2": 0.78, "O2": 0.21}, ph=8.1, relative_humidity=0.7)
    assert hab.toxin_factor(clean) == pytest.approx(1.0)
    for gas, scale in (("H2S", hab.H2S_TOX_KPA), ("SO2", hab.SO2_TOX_KPA)):
        share = scale / 101.3
        mild = World(101.3, 15, {"N2": 0.78 - share, "O2": 0.21, gas: share}, ph=8.1, relative_humidity=0.7)
        assert hab.toxin_factor(mild) == pytest.approx(math.exp(-1.0), rel=1e-6), gas
        assert hab.t_metazoa(mild) < hab.t_metazoa(clean)
        idlh = World(101.3, 15, {"N2": 0.68, "O2": 0.21, gas: 0.1}, ph=8.1, relative_humidity=0.7)
        assert hab.toxin_factor(idlh) < 1e-6, gas
    assert hab.H2S_TOX_KPA == 2.0 * hab.GAS_LIMITS_KPA["H2S"][0] and hab.SO2_TOX_KPA == 2.0 * hab.GAS_LIMITS_KPA["SO2"][0]


def _earth_air_at(gravity_g):
    return World(101.3, 15, {"N2": 0.78, "O2": 0.21, "CO2": 0.0004}, ph=8.1, relative_humidity=0.7, gravity_ms2=gravity_g * constants.EARTH_GRAVITY)


def test_gravity_is_scored_in_the_pressure_domain_at_the_edges_of_the_rigs_and_the_frame():
    """GEN.2036 (Boss 10:20 PM EST 12-09) and GEN.2083 (Boss, 12-18): the gear's limits set the colours. Earth's air is Blue from 0.75 g up to the gravity an antigravity rig is first recommended at (1.25 g),
    Green out to where one is required (1.5 g) and down to where a gravity rig is (0.37 g, just under Mars), Yellow out to where no frame helps (3 g) and down to where a jump leaves the body (0.03 g), Red
    beyond; the edges are the rows of `protection_limits`, not numbers of the score."""
    edge = {"Blue": limit("antigravity_rec_g"), "Green": limit("antigravity_g"), "Yellow": limit("vehicle_gravity_g")}
    assert (edge["Blue"], edge["Green"], edge["Yellow"]) == (1.25, 1.5, 3.0)
    assert (limit("gravity_blue_low_g"), limit("gravity_green_low_g"), limit("gravity_boots_g"), limit("gravity_tether_g")) == (0.75, 0.37, 0.2, 0.03)
    for gravity, colour in ((1.0, "Blue"), (1.25, "Blue"), (1.26, "Green"), (1.5, "Green"), (1.51, "Yellow"), (3.0, "Yellow"), (3.01, "Red"), (6.0, "Red"),
                            (0.75, "Blue"), (0.74, "Green"), (0.38, "Green"), (0.37, "Green"), (0.36, "Yellow"), (0.17, "Yellow"), (0.03, "Yellow"), (0.029, "Red"), (0.001, "Red")):
        assert hab.tier(hab.pressure_score(_earth_air_at(gravity))) == colour, gravity
    assert hab.pressure_score(_earth_air_at(30.0)) == 0.0 and hab.pressure_score(_earth_air_at(0.003)) == pytest.approx(0.0, abs=1e-9)
    assert hab.pressure_score(_earth_air_at(1.0)) == pytest.approx(hab.pressure_band_score(_earth_air_at(1.0)))


def test_a_world_that_lists_gravity_gear_never_reads_blue_in_pressure_and_one_that_needs_it_never_reads_green():
    for gravity in (0.02, 0.1, 0.3, 0.5, 0.8, 1.0, 1.2, 1.24, 1.26, 1.4, 1.49, 1.51, 1.9, 2.0, 2.9, 3.1, 4.0):
        world = _earth_air_at(gravity)
        mobility = equipment.compute(world)["eq_mobility"]
        colour = hab.tier(hab.pressure_score(world))
        assert not (mobility >= 1 and colour == "Blue"), gravity
        assert not (mobility in (2, 3, 4, 5) and colour in ("Blue", "Green")), gravity


def test_the_gravity_limits_can_be_widened_for_a_species():
    heavy = hab.bands({"antigravity_rec_g": 2.0, "antigravity_g": 2.5, "vehicle_gravity_g": 5.0})
    world = _earth_air_at(1.8)
    assert hab.tier(hab.pressure_score(world)) == "Yellow"
    assert hab.tier(hab.pressure_score(world, heavy)) == "Blue"
    assert hab.gravity_score(world, heavy) == 1.0


def _colours(world):
    got = scores(world)
    return {domain: got[domain][1] for domain in hab.DOMAINS}


def test_a_domain_is_never_better_than_the_gear_it_asks_for_allows():
    """GEN.2082 (Boss, 12-18): Blue means a human needs nothing more. Earth's air with a gas-mix mask, a scrubber's CO2, strong UV and low gravity."""
    from dataclasses import replace
    assert set(_colours(EARTH).values()) == {"Blue"}
    mask = _colours(replace(EARTH, pressure_kpa=40.0, gases={"N2": 0.85, "O2": 0.15}))           # a mask for the thin air
    assert mask["Pressure"] in ("Yellow", "Red") and mask["Air"] != "Blue"
    assert _colours(replace(EARTH, gases={**EARTH.gases, "CO2": 0.03}))["Air"] != "Blue"           # a scrubber
    assert _colours(replace(EARTH, uv_index=5.0))["Radiation"] != "Blue"                          # sun-cover clothing
    assert _colours(replace(EARTH, gravity_ms2=0.3 * constants.EARTH_GRAVITY))["Pressure"] == "Yellow"


def test_the_whole_kit_holds_suitability_under_its_weight():
    """GEN.2082: a world whose whole kit is a sealed suit or heavier has Suitability no better than Red (the human's kit only: a species' own gear rows are not adapted)."""
    from dataclasses import replace
    assert _colours(replace(EARTH, temperature_c=150.0, relative_humidity=0.05))["Suitability"] == "Red"
