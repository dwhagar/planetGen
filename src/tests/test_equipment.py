# tests/test_equipment.py

"""
GEN.655: the survival equipment line (`planetgen.physics.equipment`, docs/design/survival-equipment-fields.md). Named
worlds, the severity bands, the radiation ladder, the name and the code, and the species fit.
"""

import pytest

from planetgen import tuning
from planetgen.physics import equipment
from planetgen.physics.habitability import World
from planetgen.physics.protection_limits import PPM_KPA, RADIATION_STEPS, TOXIC

AIR = {"O2": 0.21}


def _world(pressure=101.3, temperature=15.0, gases=None, dose=0.0024, gravity=1.0, parts=None, uv=0.0, ph=None, dust=None):
    extra = {"dust_mg_m3": dust}
    if parts:
        extra = dict(dose_gcr_sv_yr=parts[0], dose_sep_sv_yr=parts[1], dose_ground_sv_yr=parts[2])
    return World(pressure_kpa=pressure, temperature_c=temperature, gases=AIR if gases is None else gases,
                 surface_dose_sv_yr=dose, gravity_ms2=9.80665 * gravity, relative_humidity=0.5, uv_index=uv, ph=ph,
                 **extra)


def _code(**changes):
    return equipment.code(equipment.compute(_world(**changes)))


def _line(**changes):
    return equipment.line(equipment.compute(_world(**changes)))


NAMED = {
    "Earth": (dict(gases={"O2": 0.21, "CO2": 0.0004}), "", ""),
    "Arctic": (dict(temperature=-35.0), "B2c", "Required: insulated suit."),
    "Everest": (dict(pressure=33.7, temperature=-30.0), "B2c S1", "Required: insulated suit + gas-mix mask."),
    "Mars": (dict(pressure=0.6, temperature=-60.0, gases={"CO2": 0.95}, dose=0.236, parts=(0.236, 0.0, 0.001)),
             "B4p F100 S2 H3 [R2]",
             "Required: hardened pressure suit + dust-tight seals. Recommended: hardened habitat."),
    "Venus": (dict(pressure=9200.0, temperature=462.0, gases={"CO2": 0.965}, dose=0.0001, parts=(0.0001, 0.0, 0.0)),
              "B5h S4", "Required: armored suit."),
    "Titan": (dict(pressure=146.7, temperature=-179.0, gases={"CH4": 0.0}), "B3c S2",
              "Required: heated sealed suit + self-contained air."),
    "10 bar air": (dict(pressure=1000.0, gases={"O2": 0.5}), "B2d S3", "Required: heated diving suit + mixed-gas rig."),
    "UV": (dict(uv=200.0), "B2u", "Required: full-cover suit."),
}


@pytest.mark.parametrize("name", list(NAMED))
def test_the_named_worlds_get_the_line_physics_gives(name):
    changes, code, line = NAMED[name]
    assert _code(**changes) == code and _line(**changes) == line


def test_a_world_that_needs_nothing_lists_nothing():
    levels = equipment.compute(_world())
    assert equipment.items(levels) == [] and equipment.line(levels) == "" and equipment.code(levels) == ""
    assert equipment.required_names(levels) == [] and equipment.recommended_names(levels) == []


def test_a_pressure_below_the_suit_limit_needs_a_pressure_suit_and_a_thin_air_only_recommends_one():
    thin = equipment.compute(_world(pressure=18.0, temperature=10.0))
    assert equipment.required_names(thin) == ["gas-mix mask"] and equipment.recommended_names(thin) == ["pressure suit"]
    vacuum = equipment.compute(_world(pressure=0.0, gases={}))
    assert "pressure suit" in equipment.required_names(vacuum)
    assert vacuum["eq_body"] == 4 and vacuum["eq_supply"] >= 2  # a suit that seals carries its own air


def test_a_toxic_gas_past_its_idlh_asks_for_its_own_air():
    assert _code(gases={"CO": 0.05, "O2": 0.2}, pressure=100.0, temperature=5.0) == "S2"
    assert _code(gases={"H2S": 0.0003, "SO2": 0.0005, "O2": 0.21}, pressure=100.0) == "S2"


NIOSH_IDLH_PPM = {"CO": 1200, "H2S": 100, "SO2": 100, "NH3": 300, "HF": 30, "HCl": 45, "Cl2": 10, "NO2": 13, "HCN": 50, "O3": 5}
"""The IDLH of each toxic row as the NIOSH Pocket Guide prints it (cdc.gov/niosh/npg, opened for GEN.657), HCl from NIOSH
2025-110 and NO2 from NIOSH 2017-202, the newest documents."""


def _levels_with(gas, partial_kpa):
    return equipment.compute(_world(pressure=100.0, gases={"O2": 0.21, gas: partial_kpa / 100.0}))


def test_every_toxic_row_cites_the_niosh_pocket_guide_and_its_idlh_is_the_published_one():
    assert set(TOXIC) == set(NIOSH_IDLH_PPM)
    for gas, row in TOXIC.items():
        assert "NIOSH" in row.source and "recalled" not in row.source.lower(), gas
        assert row.idlh_kpa == pytest.approx(NIOSH_IDLH_PPM[gas] * PPM_KPA, rel=0.03), gas
        assert 0 < row.chronic_kpa < row.idlh_kpa, gas


@pytest.mark.parametrize("gas", sorted(TOXIC))
def test_the_gas_filter_grade_follows_the_gas_and_never_reaches_into_idlh(gas):
    row = TOXIC[gas]
    for ratio in (0.5, 3.0, 20.0, 200.0, 2000.0):
        partial = ratio * row.chronic_kpa
        levels = _levels_with(gas, partial)
        if partial > row.idlh_kpa or ratio > equipment.HAZARD_RATIOS[2]:
            assert levels["eq_supply"] >= 2 and levels["eq_gas_filter"] == 0, (gas, ratio)
        else:
            expected = 0 if ratio <= 1 else 1 if ratio <= equipment.HAZARD_RATIOS[0] else 2 if ratio <= equipment.HAZARD_RATIOS[1] else 3
            assert levels["eq_gas_filter"] == expected, (gas, ratio)
            assert levels["eq_supply"] == 0, (gas, ratio)


@pytest.mark.parametrize("gas", sorted(TOXIC))
def test_a_corrosive_gas_past_its_idlh_asks_for_a_chemical_barrier_suit_and_the_others_do_not(gas):
    row = TOXIC[gas]
    levels = _levels_with(gas, 2.0 * row.idlh_kpa)
    if row.skin:
        assert levels["eq_body"] == 3 and "chemical-barrier suit" in equipment.required_names(levels), gas
    else:
        assert levels["eq_body"] == 0, gas
    assert levels["eq_supply"] == 2, gas


def test_a_world_with_every_toxic_gas_under_its_limit_needs_no_filter():
    gases = {"O2": 0.21, **{gas: 0.5 * row.chronic_kpa / 100.0 for gas, row in TOXIC.items()}}
    assert equipment.compute(_world(pressure=100.0, gases=gases))["eq_gas_filter"] == 0


def test_gravity_asks_for_a_frame_and_then_a_vehicle():
    assert equipment.compute(_world(gravity=1.1))["eq_mobility"] == 0
    assert equipment.compute(_world(gravity=1.3))["eq_mobility"] == 1
    assert equipment.compute(_world(gravity=2.0))["eq_mobility"] == 2
    assert "powered frame" in equipment.required_names(equipment.compute(_world(gravity=2.0)))
    assert equipment.compute(_world(gravity=3.5))["eq_body"] == 6


def test_the_radiation_ladder_runs_garment_vest_hardened_suit_shelter_habitat():
    assert [step.key for step in RADIATION_STEPS] == ["garment", "vest", "hardened", "shelter", "habitat"]
    assert equipment.compute(_world(dose=5.0, parts=(0.2, 4.8, 0.001), pressure=1e-9, gases={}))["eq_rad_suit"] == 3
    heavy = equipment.compute(_world(dose=2000.0, parts=(500.0, 1500.0, 0.001), pressure=1e-9, gases={}))
    assert heavy["eq_shelter"] == 2 and heavy["eq_rad_suit"] == 3
    assert heavy["outside_hours"] is not None and heavy["outside_hours"] < 2000.0
    assert heavy["shelter_column_g_cm2"] > 300.0


def test_a_dose_past_a_hundred_sieverts_needs_a_hardened_habitat():
    assert equipment.compute(_world(dose=50000.0))["eq_shelter"] == 2


def test_a_hardened_suit_is_a_hardened_version_of_the_suit_the_world_asks_for():
    required = equipment.required_names(equipment.compute(
        _world(dose=5.0, parts=(0.2, 4.8, 0.001), pressure=1e-9, gases={})))
    assert "hardened pressure suit" in required and "pressure suit" not in required


def _category_of(levels):
    return {item.name: item.category for item in equipment.items(levels)}


def test_an_item_of_more_than_one_domain_is_of_the_category_any_and_one_of_a_single_domain_is_of_its_own():
    """Boss, 12-18: the seventh category. A pressure suit, a self-contained air supply and a hardened habitat answer several domains; a
    cold-weather garment answers one."""
    mars = _category_of(equipment.compute(_world(pressure=0.6, temperature=-60.0, gases={"CO2": 0.95}, dose=0.236, parts=(0.236, 0.0, 0.001))))
    assert mars["hardened pressure suit"] == equipment.ANY and mars["hardened habitat"] == equipment.ANY
    assert mars["dust-tight seals"] == "Air"
    assert _category_of(equipment.compute(_world(temperature=-35.0))) == {"insulated suit": "Temperature"}
    assert _category_of(equipment.compute(_world(temperature=-5.0))) == {"cold-weather clothing": "Temperature"}
    assert _category_of(equipment.compute(_world(pressure=1000.0, gases={"O2": 0.5}))) == {"heated diving suit": "Pressure", "mixed-gas rig": "Pressure"}


def test_a_hardened_habitat_serves_every_domain_a_pressure_suit_does_and_the_radiation_too():
    habitat = next(item for item in equipment.items(equipment.compute(_world(dose=50000.0))) if item.name == "hardened habitat")
    assert set(habitat.domains) == {"Radiation", "Pressure", "Temperature", "Air"} and habitat.domain == "Radiation"
    shelter = next(item for item in equipment.items({"eq_body": 0, "eq_shelter": 1}) if item.name == "shielded shelter")
    assert shelter.category == "Radiation"


def test_an_item_never_names_a_domain_twice_and_the_summary_carries_the_category():
    item = equipment._item("body", "chemical-barrier suit", "required", "Air", "Air")
    assert item.domains == ("Air",) and item.category == "Air"
    summary = equipment.summary(equipment.compute(_world(pressure=0.6, temperature=-60.0, gases={"CO2": 0.95})))
    assert {entry["item"]: entry["category"] for entry in summary["items"]} == {"pressure suit": equipment.ANY, "dust-tight seals": "Air"}


def test_the_summary_is_none_for_an_unscored_body_and_carries_the_code_and_items():
    assert equipment.summary({}) is None
    summary = equipment.summary(equipment.compute(_world(pressure=33.7, temperature=-30.0)))
    assert summary["code"] == "B2c S1" and summary["required"] == ["insulated suit", "gas-mix mask"]
    assert {item["severity"] for item in summary["items"]} == {"required"}


def test_every_item_the_tables_can_name_has_a_tech_level():
    names = {*equipment.BODY_NAMES.values(), *equipment.BODY_DEFAULT.values(), *equipment.SUPPLY_NAMES.values(),
             *equipment.GAS_FILTER_NAMES.values(), *equipment.SHELTER_NAMES.values(), *equipment.RAD_SUIT_NAMES.values(),
             "powered frame", "dust filter", "dust-tight seals", "CO2 scrubber"}
    for name in names:
        assert name in tuning.SPECIES_EQUIPMENT_TECH, name


def test_the_tech_a_species_needs_is_the_highest_of_its_required_items():
    levels = equipment.compute(_world(pressure=0.6, temperature=-60.0, gases={"CO2": 0.95}, dose=0.236,
                                      parts=(0.236, 0.0, 0.001)))
    assert equipment.tech_needed(levels, tuning.SPECIES_EQUIPMENT_TECH) == 3.5  # the hardened suit
    assert equipment.tech_needed(equipment.compute(_world()), tuning.SPECIES_EQUIPMENT_TECH) == 0.0
    vehicle = equipment.compute(_world(pressure=9200.0, temperature=600.0, gases={"CO2": 0.9}))
    assert equipment.tech_needed(vehicle, tuning.SPECIES_EQUIPMENT_TECH) == 99.0


def test_the_search_ticks_select_what_the_line_lists():
    for value, _label, clause in equipment.TICKS:
        assert equipment.tick_condition("p", [value]).count("p.") >= 1
        assert "{a}" not in equipment.tick_condition("p", [value])
        assert clause.format(a="p") in equipment.tick_condition("p", [value])


def test_where_no_garment_stops_cosmic_rays_the_hardened_suit_is_required_and_the_habitat_recommended():
    """GEN.671 (Boss, 2026-10-23): a hardened suit in the game works against cosmic rays, so Mars and the Moon need it."""
    for changes in (NAMED["Mars"][0], dict(pressure=1e-9, temperature=-20.0, gases={}, dose=0.5, parts=(0.5, 0.0, 0.0005))):
        levels = equipment.compute(_world(**changes))
        assert "hardened pressure suit" in equipment.required_names(levels), changes
        assert equipment.recommended_names(levels) == ["hardened habitat"], changes


def test_the_required_and_recommended_lines_leave_an_empty_list_off():
    nothing = equipment.compute(_world())
    assert equipment.lines(nothing) == ("", "")  # a list with nothing in it is left off, never "none"
    assert equipment.summary(nothing)["required_line"] == "" and equipment.summary(nothing)["recommended_line"] == ""
    mars = equipment.summary(equipment.compute(_world(**NAMED["Mars"][0])))
    assert mars["required_line"] == "Required: hardened pressure suit + dust-tight seals."
    assert mars["recommended_line"] == "Recommended: hardened habitat."


# --- dust (GEN.658) ----------------------------------------------------------------------

def test_dust_loading_follows_the_optical_depth_and_the_scale_height():
    from planetgen.physics import aerosols
    assert aerosols.dust_loading_mg_m3(0.0, 10.0) == 0.0 and aerosols.dust_loading_mg_m3(None, 10.0) == 0.0
    assert aerosols.dust_loading_mg_m3(1.0, None) is None
    # Mars: tau 0.5 to 1 over an 11 km scale height is about the 0.1 mg/m3 of its dust limit
    assert 0.05 < aerosols.dust_loading_mg_m3(0.5, 11.1) < 0.2 and 0.1 < aerosols.dust_loading_mg_m3(1.0, 11.1) < 0.4
    assert aerosols.dust_loading_mg_m3(2.0, 10.0) == pytest.approx(2.0 * aerosols.dust_loading_mg_m3(1.0, 10.0))
    assert aerosols.dust_loading_mg_m3(1.0, 5.0) == pytest.approx(2.0 * aerosols.dust_loading_mg_m3(1.0, 10.0))


def test_airborne_dust_makes_a_dust_filter_recommended_then_required():
    assert _code(dust=0.01) == "" and _code(dust=None) == ""
    assert _code(dust=0.5) == "[F100]" and _line(dust=0.5) == "Recommended: dust filter."
    assert _code(dust=50.0) == "F100" and _line(dust=50.0) == "Required: dust filter."


def test_a_sealed_suit_reads_dust_as_seals_and_a_thin_world_keeps_its_regolith_rule():
    thin = equipment.compute(_world(pressure=0.6, temperature=-60.0, gases={"CO2": 0.95}, dust=0.0))
    assert thin["eq_dust"] == 2 and "dust-tight seals" in equipment.required_names(thin)
    sealed = equipment.compute(_world(pressure=40.0, temperature=-120.0, dust=0.5))
    assert sealed["eq_dust"] == 1 and "dust-tight seals" in equipment.recommended_names(sealed)


# --- Gravity gear (GEN.2083) -----------------------------------------------------------------

@pytest.mark.parametrize("gravity, mobility, line", [
    (1.0, 0, ""), (0.5, 0, ""), (0.378, 0, ""),
    (0.3, 3, "Required: gravity rig."),
    (0.166, 4, "Required: gravity rig + magnetic boots."),
    (1.3, 1, "Recommended: antigravity rig."),
    (1.7, 5, "Required: antigravity rig."),
    (2.5, 2, "Required: powered frame."),
])
def test_gravity_gear_follows_the_rig_and_frame_limits(gravity, mobility, line):
    levels = equipment.compute(_world(gravity=gravity))
    assert levels["eq_mobility"] == mobility and equipment.line(levels) == line


def test_a_body_a_jump_leaves_or_too_heavy_for_any_frame_needs_the_vehicle():
    for gravity in (0.02, 3.5):
        levels = equipment.compute(_world(gravity=gravity))
        assert (levels["eq_body"], equipment.BODY_KINDS[levels["eq_body_kind"]]) == (6, "gravity"), gravity
    assert equipment.compute(_world(gravity=0.02))["eq_mobility"] == equipment.MOBILITY_RIG_BOOTS


def test_the_gravity_gear_codes_and_ticks_are_in_the_line():
    assert "L" in _code(gravity=0.3).split() and "B" not in _code(gravity=0.3).split()
    assert "L B" in _code(gravity=0.166) and "A" in _code(gravity=1.7).split() and "[A]" in _code(gravity=1.3)
    assert {"antigravity_rig", "gravity_rig", "magnetic_boots"} <= equipment.TICK_VALUES
    assert "eq_mobility IN (3, 4)" in equipment.tick_condition("p", {"gravity_rig"})


# --- Equipment sets the colours (GEN.2082) ----------------------------------------------------

def _caps(**changes):
    return equipment.domain_caps(equipment.compute(_world(**changes)))


def test_a_world_that_needs_no_gear_has_no_cap():
    assert set(_caps(gases={"O2": 0.21, "CO2": 0.0004}).values()) == {"Blue"}


def test_pressure_gear_of_any_weight_makes_pressure_yellow_at_best():
    assert _caps(pressure=33.7, temperature=15.0)["Pressure"] == "Yellow"          # a gas-mix mask
    assert _caps(pressure=1000.0, gases={"O2": 0.5})["Pressure"] == "Yellow"        # a diving suit and a mixed-gas rig
    assert _caps(gravity=1.7)["Pressure"] == "Yellow" and _caps(gravity=0.3)["Pressure"] == "Yellow"
    assert _caps(gravity=1.3)["Pressure"] == "Green"                                  # recommended gear is "something more"


def test_temperature_gear_caps_by_the_weight_of_the_suit():
    assert _caps(temperature=-5.0)["Temperature"] == "Blue"                          # cold-weather clothing is what people wear anywhere: it caps nothing (Boss, 12-21)
    assert _caps(temperature=-35.0)["Temperature"] == "Yellow"                       # an insulated suit
    assert _caps(temperature=-80.0)["Temperature"] == "Red"                          # a heated sealed suit


def test_air_gear_caps_air_at_green_and_a_recommended_dust_filter_alone_keeps_blue():
    assert _caps(gases={"O2": 0.21, "CO2": 0.03})["Air"] == "Green"                  # a scrubber
    assert _caps(temperature=-80.0)["Air"] == "Green"                                # self-contained air
    assert _caps(dust=0.5)["Air"] == "Blue"                                          # a recommended dust filter
    assert _caps(dust=20.0)["Air"] == "Green"                                        # required dust seals


def test_radiation_gear_caps_radiation_at_green_or_yellow():
    assert _caps(uv=5.0)["Radiation"] == "Green"                                     # sun-cover clothing
    assert _caps(uv=100.0)["Radiation"] == "Yellow"                                  # a full-cover suit
    assert _caps(dose=0.5)["Radiation"] == "Green"                                   # a recommended habitat or a suit step: more than nothing
    assert _caps(dose=50000.0)["Radiation"] == "Yellow"                              # a habitat


def test_the_kit_ceiling_follows_the_weight_of_the_whole_kit():
    ceiling = lambda **changes: equipment.kit_ceiling(equipment.compute(_world(**changes)))
    assert (ceiling(), ceiling(dust=0.5), ceiling(temperature=-5.0), ceiling(temperature=-35.0), ceiling(temperature=-80.0)) == ("Blue", "Blue", "Green", "Yellow", "Red")
    assert ceiling(dose=50000.0) == "Red" and ceiling(gravity=1.7) == "Yellow"


def test_the_kit_names_the_shared_gear_apart_from_the_gear_of_one_domain():
    levels = equipment.compute(_world(pressure=0.6, temperature=-60.0, gases={"CO2": 0.95}, dose=0.236, parts=(0.236, 0.0, 0.001)))
    kit = equipment.kit(levels)
    assert [item.name for item in kit["shared"]] == ["hardened pressure suit", "hardened habitat"]
    assert {domain: [item.name for item in listed] for domain, listed in kit["by_category"].items()} == {"Air": ["dust-tight seals"]}
    assert kit["ceiling"] == "Red"
    assert equipment.summary(levels)["kit"]["shared"] == ["hardened pressure suit", "hardened habitat"]
