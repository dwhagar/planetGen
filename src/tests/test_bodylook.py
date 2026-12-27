"""MAP.271: the look record `planetgen/web/maps/bodylook.py` builds for each body on the System Map."""

import math
import json

import pytest

from planetgen.physics import atmosphere
from planetgen.web.maps import bodylook as bl

from tests.air_support import fold_air


def _planet(**over):
    row = {"id": 7, "planet_class": "o", "body_type": "t", "atmosphere": "Nitrogen-Oxygen",
           "atmospheric_pressure_pa": 101_325.0, "surface_temperature_k": 288.0, "radius_km": 6371.0,
           "hydrosphere": "surface ocean", "ocean_fraction": 0.71, "land_fraction": 0.29,
           "ocean_class": "neutral", "ocean_depth_km": 3.7, "ice_shell_km": None}
    row.update(over)
    return row


def test_seed_is_stable_and_differs_by_kind_and_id():
    assert bl.seed_for("planet", 7) == bl.seed_for("planet", 7)
    assert bl.seed_for("planet", 7) != bl.seed_for("moon", 7)
    assert bl.seed_for("planet", 7) != bl.seed_for("planet", 8)
    assert 0 <= bl.seed_for("planet", 7) < 2 ** 32


def test_solid_planet_look_carries_the_stored_water_fractions():
    look = bl.planet_look(_planet())
    assert look["body"] == "solid" and look["atm"] is True
    assert look["ocean"] == 0.71 and look["land"] == 0.29 and look["hydro"] == "surface ocean"
    assert look["oceanColor"] == bl.OCEAN_COLORS["neutral"]
    assert look["pkpa"] == 101.325 and look["tempK"] == 288.0
    assert look["quality"] == "estimate"
    assert "iceKm" not in look  # no stored value: left out, not zero


def test_airless_world_has_no_atmosphere_or_glow():
    look = bl.planet_look(_planet(atmosphere="None", atmospheric_pressure_pa=None))
    assert "atm" not in look and "glow" not in look and "pkpa" not in look


def test_gas_giant_look_has_no_surface_fields_and_a_temperature_colour():
    cold = bl.planet_look(_planet(body_type="g", surface_temperature_k=100.0))
    hot = bl.planet_look(_planet(body_type="g", surface_temperature_k=1600.0))
    assert cold["body"] == "gas" and "ocean" not in cold and "hydro" not in cold
    assert cold["color"] != hot["color"]


def test_a_rocky_world_under_a_deep_envelope_is_painted_as_an_envelope_top_not_a_ground():
    for kind in ("transitional", "super-puff", "gas"):
        look = bl.planet_look(_planet(planet_type=kind, surface_temperature_k=1355.0, hydrosphere="dry"))
        assert look["body"] == "gas" and look["color"] == bl.giant_color(1355.0) and look["color"] != bl.land_color(1355.0)
        assert not {"ocean", "hydro", "land", "roundness", "oceanColor", "veil"} & set(look)
        assert bl.colour_account(look).startswith("Cloud-top color")
    ground = bl.planet_look(_planet(planet_type="terrestrial"))
    assert ground["body"] == "solid" and "ocean" in ground
    assert bl.planet_look(_planet())["body"] == "solid"       # no stored type: an older row has a ground


def test_land_colour_follows_temperature_bands():
    assert bl.land_color(100.0) == "#b8c4cc"
    assert bl.land_color(288.0) == "#a39070"
    assert bl.land_color(5000.0) == "#6a2c20"
    assert bl.land_color(None) == "#8a8f9c"


def test_star_look_uses_the_star_colour_and_solar_luminosity():
    star = {"id": 3, "star_type": "G2V", "temperature_k": 5778.0, "luminosity_w": 3.828e26, "radius_km": 696_000}
    look = bl.star_look(star)
    assert look["body"] == "star" and look["lumSolar"] == 1.0 and look["spec"] == "G2V"
    assert look["color"].startswith("#")


def test_look_json_is_compact_and_round_trips():
    look = bl.planet_look(_planet())
    text = bl.look_json(look)
    assert ", " not in text and ": " not in text and json.loads(text) == look
    assert bl.look_json(look) == text


def test_look_is_the_same_for_the_same_row():
    assert bl.look_json(bl.planet_look(_planet())) == bl.look_json(bl.planet_look(_planet()))


def _earth_air(**over):
    row = _planet(gravity_g=1.0, _star_temperature_k=5772.0, p_n2_kpa=79.1, p_o2_kpa=21.2, p_ar_kpa=0.95, p_co2_kpa=0.04)
    row.update(over)
    return fold_air(row)


def _channels(hex_colour):
    return [int(hex_colour[i:i + 2], 16) for i in (1, 3, 5)]


def test_the_glow_is_the_atmosphere_colour_of_the_stored_air_under_its_star():
    """MAP.244: the temperature gesture is gone; the limb colour follows the air and the star."""
    sun = bl.planet_look(_earth_air())["glow"]
    dwarf = bl.planet_look(_earth_air(_star_temperature_k=3300.0))["glow"]
    r, g, b = _channels(sun)
    assert b == 255 and b > g > r and sun != "#bfe3ff"
    assert _channels(dwarf)[2] - _channels(dwarf)[0] < 0.5 * (b - r)  # a red dwarf's air is whiter than the Sun's (GEN.971: its model atmosphere)
    assert bl.planet_look(_earth_air(surface_temperature_k=400.0))["glow"] == sun        # temperature no longer decides it


def test_thick_carbon_dioxide_glows_orange_and_a_row_without_a_star_has_no_glow():
    venus = bl.planet_look(_earth_air(atmosphere="Carbon Dioxide", atmospheric_pressure_pa=9.2e6, gravity_g=0.9, p_co2_kpa=8880.0,
                                      p_n2_kpa=320.0, p_o2_kpa=0.0, p_ar_kpa=0.0))
    r, g, b = _channels(venus["glow"])
    assert r > g > b
    unknown = bl.planet_look(_earth_air(_star_temperature_k=None))
    assert unknown["atm"] is True and "glow" not in unknown


def test_a_giant_glows_with_the_colour_of_the_air_above_its_clouds():
    giant = bl.planet_look(fold_air(_planet(body_type="g", planet_class="j", gravity_g=2.5, atmosphere="Hydrogen-Helium", atmospheric_pressure_pa=1e5,
                                            surface_temperature_k=130.0, _star_temperature_k=5772.0, p_h2_kpa=86.0)))
    assert giant["body"] == "gas" and len(giant["glow"]) == 7


def test_star_colour_is_the_model_atmosphere_colour_of_its_temperature_and_gravity():
    from planetgen.physics import stellar_library
    star = {"id": 3, "star_type": "M3V", "yerkes_class": "V", "temperature_k": 3400.0, "luminosity_w": 1e24}
    look = bl.star_look(star)
    assert look["color"] == stellar_library.star_colour(3400.0).hex
    dense = bl.star_look({**star, "mass_kg": 4.0e29, "radius_km": 3.0e5})
    assert dense["color"] == stellar_library.star_colour(3400.0, stellar_library.surface_logg(4.0e29, 3.0e5)).hex
    assert look["yerkes"] == "V"
    hot = bl.star_look({**star, "temperature_k": 20000.0})
    assert hot["color"] != look["color"]


def test_star_without_a_temperature_falls_back_to_the_spectral_colour():
    star = {"id": 4, "star_type": "K2V", "temperature_k": None, "luminosity_w": 1e26}
    assert bl.star_look(star)["color"].startswith("#")


# --- Phenomena (MAP.278) -----------------------------------------------------

def test_asteroid_grain_colour_follows_the_composition_family():
    assert bl.asteroid_grain_color("B3") == bl.ASTEROID_GRAIN_COLORS["carbonaceous"]
    assert bl.asteroid_grain_color("E2") == bl.ASTEROID_GRAIN_COLORS["stony"]
    assert bl.asteroid_grain_color("H1") == bl.ASTEROID_GRAIN_COLORS["metallic"]
    assert bl.asteroid_grain_color("L4") == bl.ASTEROID_GRAIN_COLORS["icy"]
    assert bl.asteroid_grain_color(None) == "#b89a6e"
    assert bl.asteroid_grain_color("Z9") == "#b89a6e"


def test_rogue_planet_look_is_icy_when_cold_dry_when_warm_and_has_no_sea():
    cold = bl.rogue_planet_look({"id": 1, "planet_type": "t", "surface_temperature_k": 60.0, "radius_km": 5000})
    warm = bl.rogue_planet_look({"id": 1, "planet_type": "t", "surface_temperature_k": 300.0, "radius_km": 5000})
    assert cold["hydro"] == "ice" and warm["hydro"] == "dry"
    assert "ocean" not in cold and "glow" not in cold
    assert cold["kind"] == "rogue_planet" and cold["seed"] == bl.seed_for("rogue_planet", 1)
    buried = bl.rogue_planet_look({"id": 2, "planet_type": "t", "surface_temperature_k": 80.0,
                                   "has_liquid_water": 1, "ice_shell_thickness_km": 30.0})
    assert buried["hydro"] == "ice-covered ocean"


def test_rogue_giant_uses_the_giant_colour_and_falls_back_to_effective_temperature():
    giant = bl.rogue_planet_look({"id": 3, "planet_type": "g", "surface_temperature_k": None,
                                  "effective_temperature_k": 100.0})
    assert giant["body"] == "gas" and giant["color"] == bl.giant_color(100.0)


def test_comet_nucleus_is_pale_when_active_and_dark_when_not():
    assert bl.comet_nucleus_color({"is_active": 1}) != bl.comet_nucleus_color({"is_active": 0})


def test_blackbody_hex_rejects_unusable_temperatures():
    assert bl.blackbody_hex(None) is None and bl.blackbody_hex(0) is None
    assert bl.blackbody_hex(1.5e7).startswith("#")


def test_phenomenon_view_carries_the_painters_data():
    from planetgen.web.maps import phenomenonrender as pr
    params, _ = pr._params("rogue_planet", {"id": 9, "planet_type": "t", "surface_temperature_k": 50.0})
    assert params["look"]["body"] == "solid" and params["seed"] == params["look"]["seed"]
    params, _ = pr._params("interstellar_comet", {"id": 4, "is_active": 1})
    assert params["nucleus"] == bl.comet_nucleus_color({"is_active": 1}) and "seed" in params
    params, _ = pr._params("black_hole", {"id": 5, "has_accretion_disk": 1, "temperature_k": 1e7, "mass_class": "stellar"})
    assert params["diskColor"].startswith("#")
    params, _ = pr._params("black_hole", {"id": 5, "has_accretion_disk": 0, "temperature_k": 1e7})
    assert params["diskColor"] is None
    params, _ = pr._params("neutron_star", {"id": 6, "surface_temperature_k": 1e6, "spin_period_ms": 33})
    assert params["surface"].startswith("#")


# --- MAP.328: the spin a body is drawn turning with ---------------------------------

def test_the_look_carries_the_stored_spin_for_the_page_to_turn_the_body_by():
    look = bl.planet_look(_planet(rotation_period_hours=23.9345, spin_axis_x=0.0, spin_axis_y=3.0, spin_axis_z=4.0,
                                  axial_tilt_deg=23.4392))
    assert look["spinH"] == 23.93
    assert look["axis"] == [0.0, 0.6, 0.8], "a unit vector"
    assert look["tiltDeg"] == 23.44


def test_a_retrograde_body_keeps_its_axis_against_the_normal_and_its_tilt_past_ninety():
    look = bl.planet_look(_planet(rotation_period_hours=5832.0, spin_axis_x=0.0, spin_axis_y=0.0, spin_axis_z=-1.0,
                                  axial_tilt_deg=177.36))
    assert look["axis"] == [0.0, 0.0, -1.0] and look["tiltDeg"] > 90


def test_a_body_with_no_stored_spin_is_left_without_one_not_given_a_made_up_period():
    for row in (_planet(), _planet(rotation_period_hours=None), _planet(rotation_period_hours=0.0),
                _planet(rotation_period_hours=float("nan"), spin_axis_x=None, spin_axis_y=None, spin_axis_z=None)):
        look = bl.planet_look(row)
        assert not {"spinH", "axis", "tiltDeg"} & set(look), look


def test_a_star_look_carries_its_spin_too():
    star = {"id": 3, "star_type": "G2V", "temperature_k": 5772.0, "luminosity_w": 3.828e26, "radius_km": 695_700.0,
            "rotation_period_hours": 609.0, "spin_axis_x": 0.0, "spin_axis_y": 0.0, "spin_axis_z": 1.0,
            "axial_tilt_deg": 7.25}
    look = bl.star_look(star)
    assert look["spinH"] == 609.0 and look["axis"] == [0.0, 0.0, 1.0] and look["tiltDeg"] == 7.25
    assert "spinH" not in bl.star_look(dict(star, rotation_period_hours=None))


def test_a_body_whose_day_is_its_orbit_is_marked_locked_and_the_caption_says_so():
    """UX.244: `locked` is the generator's own lock (`regional_temperature.is_locked`); a free rotator is not marked."""
    locked = bl.planet_look(_planet(rotation_period_hours=24.0 * 365.25 * 0.1, period_years=0.1))
    free = bl.planet_look(_planet(rotation_period_hours=17.0, period_years=0.1))
    unknown = bl.planet_look(_planet(rotation_period_hours=17.0))
    assert locked["locked"] is True and "locked" not in free and "locked" not in unknown
    assert "Tidally locked" in bl.look_note(locked) and "its star" in bl.look_note(locked)
    assert "its planet" in bl.look_note(dict(locked, kind="moon"))
    assert "turning much faster" in bl.look_note(free)
    assert bl.look_note({"quality": "x"}) is None


# --- Land colour from the stored ground types (MAP.274) ---------------------------------------------------------------------

def _ground(**shares):
    return {f"ground_{name}_fraction": share for name, share in shares.items()}


def _ground_channels(hexcolour):
    return tuple(int(hexcolour[i:i + 2], 16) for i in (1, 3, 5))


def test_a_world_with_stored_ground_takes_the_lab_colour_of_its_land_not_the_temperature_band():
    look = bl.planet_look(dict(_planet(), **_ground(ocean=0.71, basaltic=0.29)))
    assert look["quality"] == "composition" and look["landKnown"] == 1.0
    assert look["color"] != bl.land_color(288.0)


def test_sulfur_land_is_yellow_and_the_lighter_rocks_are_lighter():
    colours = {name: _ground_channels(bl.planet_look(dict(_planet(), **_ground(**{name: 1.0})))["color"])
               for name in ("sulfur", "basaltic", "anorthositic", "carbon")}
    red, green, blue = colours["sulfur"]
    assert red > blue and blue < 0.8 * green  # the 450 nm band of sulfur is far below the other two
    assert sum(colours["anorthositic"]) > sum(colours["basaltic"]) > sum(colours["carbon"])


def test_ocean_and_ice_are_not_land_and_do_not_change_the_land_colour():
    dry = bl.planet_look(dict(_planet(), **_ground(felsic=0.4)))
    wet = bl.planet_look(dict(_planet(), **_ground(ocean=0.5, ice=0.1, felsic=0.4)))
    assert dry["color"] == wet["color"]


def test_land_with_no_measured_colour_is_left_out_and_too_little_known_falls_back_to_the_estimate():
    half = bl.planet_look(dict(_planet(), **_ground(basaltic=0.5, metal=0.5)))
    assert half["quality"] == "composition" and half["landKnown"] == 0.5
    assert half["color"] == bl.planet_look(dict(_planet(), **_ground(basaltic=1.0)))["color"]
    mostly_metal = bl.planet_look(dict(_planet(), **_ground(basaltic=0.2, metal=0.8)))
    assert mostly_metal["quality"] == "estimate" and mostly_metal["color"] == bl.land_color(288.0)


def test_a_world_with_no_stored_ground_or_no_land_keeps_the_estimate_and_a_giant_is_untouched():
    assert bl.planet_look(_planet())["quality"] == "estimate"
    assert bl.planet_look(dict(_planet(), **_ground(ocean=1.0)))["quality"] == "estimate"
    giant = bl.planet_look(dict(_planet(), body_type="g", **_ground(basaltic=1.0)))
    assert giant["quality"] == "estimate" and giant["color"] == bl.giant_color(288.0)


def test_the_note_says_where_the_land_colour_came_from_and_what_was_left_out():
    whole = bl.planet_look(dict(_planet(), **_ground(basaltic=1.0)))
    assert "ground types" in bl.look_note(whole)
    partial = bl.planet_look(dict(_planet(), **_ground(basaltic=0.6, metal=0.4)))
    assert "40 percent of the land has no known color" in bl.look_note(partial)


def test_the_colour_account_names_the_inputs_the_picture_used_and_what_it_leaves_out():
    """UX.158, DOC.93: the info panel line says which stored values gave the colour and what the picture leaves out, in the words of the story."""
    earth = bl.look_note(bl.planet_look(_planet()))
    assert earth.startswith("Ground color from its mean surface temperature (288 K); sea color from its ocean class (neutral); ")
    assert earth.endswith("no cloud or haze drawn: none is stored. Left out: surface composition")
    bare = bl.colour_account(bl.planet_look(_planet(surface_temperature_k=None, ocean_class=None, atmosphere="None")))
    assert "Ground color is a typical one: its temperature is not known" in bare
    assert "sea color is a typical one: its ocean class is not known" in bare and "limb" not in bare
    giant = bl.colour_account(bl.planet_look(_planet(body_type="g", surface_temperature_k=165.0)))
    assert giant.startswith("Cloud-top color from its mean cloud-top temperature (165 K)")
    assert giant.endswith("no cloud or haze drawn: none is stored. Left out: chemistry bands") and "sea color" not in giant
    rogue = bl.colour_account(bl.planet_look(_planet(), "rogue_planet"))
    assert "limb" not in rogue


def test_the_colour_account_says_which_of_cloud_and_haze_were_drawn_and_from_what():
    """MAP.422: the info panel names the cloud (stored cover and depth, and its material) and the haze (stored depth, its material, a shell past the limb) that were drawn, or that none is stored."""
    water = bl.colour_account(bl.planet_look(_aerosol_air({"N2": 78000.0, "O2": 21000.0, "H2O": 1500.0}, cloud_cover=0.5, tau_cloud=5.0)))
    assert "cloud drawn from its stored cover and depth (water); no haze drawn: none is stored" in water
    titan = bl.colour_account(bl.planet_look(_aerosol_air({"N2": 100000.0, "CH4": 5000.0}, surface_temperature_k=90.0, tau_haze=5.0)))
    assert "no cloud drawn: none is stored; haze drawn from its stored depth (tholin), with a shell past the limb" in titan
    both = bl.colour_account(bl.planet_look(_aerosol_air({"N2": 100000.0, "CH4": 5000.0}, surface_temperature_k=90.0, tau_haze=1.0, tau_dust=0.5)))
    assert "haze drawn from its stored depth (tholin and dust)" in both and "with a shell" in both
    dusty = bl.colour_account(bl.planet_look(_aerosol_air({"CO2": 600.0, "N2": 20.0}, surface_temperature_k=210.0, tau_dust=0.5)))
    assert "haze drawn from its stored depth (dust)" in dusty and "shell" not in dusty
    acid = bl.colour_account(bl.planet_look(_aerosol_air({"CO2": 8.9e6, "N2": 3.3e5, "SO2": 150.0, "H2O": 30.0}, surface_temperature_k=737.0, gravity_g=0.9, greenhouse_factor=100.0,
                                                          aerosol_draw=0.42, cloud_cover=1.0, tau_cloud=25.0)))
    assert "(sulfuric acid)" in acid
    giant = bl.colour_account(bl.planet_look(_aerosol_air({"H2": 90000.0, "He": 9000.0, "CH4": 2000.0, "NH3": 100.0}, body_type="g", planet_class="G", surface_temperature_k=150.0,
                                                          radius_km=60000.0, cloud_cover=0.6, tau_cloud=4.0, tau_haze=2.0)))
    assert "cloud drawn from its stored cover and depth (" in giant and "haze drawn from its stored depth (tholin)" in giant
    airless = bl.colour_account(bl.planet_look(_planet(atmosphere="None", atmospheric_pressure_pa=None, cloud_cover=0.5, tau_cloud=3.0, tau_haze=1.0)))
    assert "cloud" not in airless and "haze" not in airless


def test_the_colour_account_of_a_star_comes_from_its_temperature_or_its_spectral_class():
    star = {"id": 3, "star_type": "G2V", "temperature_k": 5772.0, "luminosity_w": 3.828e26, "radius_km": 695_700.0}
    assert bl.colour_account(bl.star_look(star)) == "Color from its temperature (5,772 K) and gravity"
    assert bl.colour_account(bl.star_look(dict(star, temperature_k=None))) == "Color from its spectral class"
    assert bl.colour_account({"body": "nebula"}) is None
    # MAP.274: a solid world coloured from its stored ground types no longer lacks the surface composition; MAP.422: the cloud and haze are drawn from what is stored
    composed = bl.colour_account(dict(bl.planet_look(_planet()), quality="composition"))
    assert composed.startswith("Ground color from its ground types")
    assert composed.endswith("no cloud or haze drawn: none is stored") and "Left out" not in composed


def _air_look(pressure_kpa, gravity_g=1.0, **over):
    return bl.planet_look(_earth_air(atmospheric_pressure_pa=pressure_kpa * 1000.0, gravity_g=gravity_g, **over))


def test_the_glow_grows_with_the_column_of_the_air_from_none_to_thick():
    """MAP.277: the Earth's air glows clearly, Mars's (0.6 kPa at 0.38 g) hardly at all, Venus's and Titan's most; no air has no glow fields."""
    earth = _air_look(101.325)
    mars = _air_look(0.6, 0.38)
    venus = _air_look(9200.0, 0.9)
    titan = _air_look(146.7, 0.138)
    assert 0.5 < earth["glowStrength"] < bl.GLOW_STRENGTH_MAX
    assert bl.GLOW_STRENGTH_MIN <= mars["glowStrength"] < 0.05
    assert venus["glowStrength"] > earth["glowStrength"] and titan["glowStrength"] > earth["glowStrength"]
    assert venus["glowStrength"] <= bl.GLOW_STRENGTH_MAX
    airless = bl.planet_look(_planet(atmosphere="None", atmospheric_pressure_pa=0.0))
    assert not {"glow", "glowStrength", "glowWidth", "twilight"} & set(airless)


def test_an_air_too_thin_to_show_has_no_glow_at_all():
    look = _air_look(0.01, 0.38)
    assert look["atm"] is True and not {"glow", "glowStrength", "glowWidth", "twilight"} & set(look)


def test_the_twilight_grows_with_the_glow_and_a_row_with_no_star_keeps_it_and_its_strength():
    assert _air_look(0.6, 0.38)["twilight"] < _air_look(101.325)["twilight"] < _air_look(9200.0, 0.9)["twilight"] <= bl.TWILIGHT_MAX
    unknown = bl.planet_look(_earth_air(_star_temperature_k=None))
    assert "glow" not in unknown and unknown["twilight"] > 0.0 and unknown["glowStrength"] > 0.0      # the air still glows and wraps the light; no star colour to glow in


def test_the_glow_reaches_farther_past_the_limb_for_a_light_hot_air_on_a_small_body():
    earth = _air_look(101.325)["glowWidth"]
    titan = _air_look(146.7, 0.138, radius_km=2575.0, surface_temperature_k=94.0)["glowWidth"]
    assert bl.GLOW_WIDTH_RANGE[0] <= earth <= bl.GLOW_WIDTH_RANGE[1]
    assert titan > earth                                       # a scale height that is a larger part of the radius
    assert _air_look(101.325, surface_temperature_k=400.0)["glowWidth"] > earth      # hotter air is thicker
    # with no gases stored the strength comes from the column, and there is no width to work out
    assert "glowWidth" not in bl.planet_look(_planet(gravity_g=1.0, _star_temperature_k=5772.0))


def test_a_giants_glow_is_the_fixed_strong_one():
    giant = bl.planet_look(fold_air(_planet(body_type="g", planet_class="j", gravity_g=2.5, atmosphere="Hydrogen-Helium", atmospheric_pressure_pa=1e5,
                                            surface_temperature_k=130.0, _star_temperature_k=5772.0, p_h2_kpa=86.0)))
    assert giant["glowStrength"] == bl.GIANT_GLOW_STRENGTH


def test_a_rogue_planet_has_no_glow_or_twilight():
    look = bl.rogue_planet_look({"id": 1, "planet_type": "t", "surface_temperature_k": 300.0, "radius_km": 6000.0, "atmospheric_pressure_pa": 1e5,
                                 "gravity_g": 1.0, "atmosphere": "Nitrogen-Oxygen"})
    assert not {"glow", "glowStrength", "glowWidth", "twilight"} & set(look)


def test_a_solid_body_carries_its_stored_roundness_and_a_giant_does_not():
    assert bl.planet_look(_planet(roundness_ratio=0.31234567))["roundness"] == 0.3123
    assert "roundness" not in bl.planet_look(_planet())
    assert "roundness" not in bl.planet_look(_planet(body_type="g", roundness_ratio=None))


def test_giant_look_carries_the_cloud_gas_fractions_of_its_stored_mixture():
    row = fold_air(_planet(body_type="g", planet_class="j", gravity_g=2.5, atmosphere="Hydrogen-Helium", atmospheric_pressure_pa=1e5,
                           surface_temperature_k=165.0, p_h2_kpa=85.0, p_ch4_kpa=0.5, p_h2s_kpa=0.03))
    row["gas_partials_pa"]["NH3"] = 1.0e3
    row["gas_partials_pa"]["He"] = 13.0e3
    look = bl.planet_look(row)
    assert set(look["gas"]) == {"CH4", "NH3", "H2S"}          # a gas the mixture lacks is left out
    assert abs(look["gas"]["NH3"] - 0.01) < 1e-4
    assert "gas" not in bl.planet_look(_planet())              # a solid world has none
    assert "gas" not in bl.planet_look(_planet(body_type="g"))  # no stored mixture: left out, the painter goes by temperature


def test_the_air_veils_the_ground_by_its_optical_depth_and_stored_haze_and_cloud():
    """MAP.350: a thicker air veils more; haze and cloud fields appear only when stored; an airless or giant body has none."""
    from types import SimpleNamespace
    thin, thick = {}, {}
    bl._put_veil(thin, {}, SimpleNamespace(tau_550=0.1))
    bl._put_veil(thick, {}, SimpleNamespace(tau_550=5.0))
    assert 0.0 < thin["veil"] < thick["veil"] <= 1.0
    assert not {"haze", "cloudCover", "cloudTau"} & set(thin)
    hazy = {}
    bl._put_veil(hazy, {"tau_haze": 1.0, "tau_dust": 0.5, "cloud_cover": 0.6, "tau_cloud": 8.0}, SimpleNamespace(tau_550=0.1))
    assert hazy["haze"] == round(1 - math.exp(-1.5), 3) and hazy["cloudCover"] == 0.6 and hazy["cloudTau"] == 8.0
    airless = bl.planet_look(_planet(atmosphere="None", atmospheric_pressure_pa=None, cloud_cover=0.5, tau_cloud=3.0))
    assert not {"veil", "haze", "cloudCover"} & set(airless)
    assert "veil" not in bl.planet_look(_planet(body_type="g"))
def _aerosol_air(partials, **over):
    row = dict(atmosphere="x", atmospheric_pressure_pa=sum(partials.values()), gravity_g=1.0, greenhouse_factor=0.4, aerosol_draw=0.37, **{atmosphere.GAS_FIELD: partials})
    row.update(over)
    return _planet(**row)


def test_a_cloud_takes_the_colour_of_its_material_and_a_haze_of_its_own():
    """MAP.418: the cloud's material is the one that makes most of it (water, carbon dioxide ice, methane ice, ammonia ice, sulfuric acid), the haze's is tholin and dust blended by their depths; each layer is left out when it is not stored."""
    water = bl.planet_look(_aerosol_air({"N2": 78000.0, "O2": 21000.0, "H2O": 1500.0}, cloud_cover=0.5, tau_cloud=5.0))
    assert water["cloudColor"] == bl.CLOUD_COLOURS["H2O"] and "hazeColor" not in water
    ice = bl.planet_look(_aerosol_air({"CO2": 50000.0, "N2": 500.0}, surface_temperature_k=160.0, cloud_cover=0.5, tau_cloud=3.0))
    assert ice["cloudColor"] == bl.CLOUD_COLOURS["CO2"]
    methane = bl.planet_look(_aerosol_air({"N2": 100000.0, "CH4": 5000.0}, surface_temperature_k=90.0, cloud_cover=0.5, tau_cloud=1.0))
    assert methane["cloudColor"] == bl.CLOUD_COLOURS["CH4"]
    acid = bl.planet_look(_aerosol_air({"CO2": 8.9e6, "N2": 3.3e5, "SO2": 150.0, "H2O": 30.0}, surface_temperature_k=737.0, gravity_g=0.9, greenhouse_factor=100.0, aerosol_draw=0.42,
                                       cloud_cover=1.0, tau_cloud=25.0))
    assert acid["cloudColor"] == bl.CLOUD_COLOURS["H2SO4"]
    hazy = bl.planet_look(_aerosol_air({"N2": 100000.0, "CH4": 5000.0}, surface_temperature_k=90.0, tau_haze=2.0))
    assert hazy["hazeColor"] == bl.HAZE_COLOURS["tholin"] and "cloudColor" not in hazy
    dusty = bl.planet_look(_aerosol_air({"CO2": 600.0, "N2": 20.0}, surface_temperature_k=210.0, tau_dust=0.5))
    assert dusty["hazeColor"] == bl.HAZE_COLOURS["dust"]
    both = bl.planet_look(_aerosol_air({"N2": 100000.0, "CH4": 5000.0}, surface_temperature_k=90.0, tau_haze=1.0, tau_dust=1.0))
    assert both["hazeColor"] == bl._blend_hex([(bl.HAZE_COLOURS["tholin"], 1.0), (bl.HAZE_COLOURS["dust"], 1.0)])
    clear = bl.planet_look(_aerosol_air({"N2": 100000.0}, surface_temperature_k=288.0))
    assert not {"cloudColor", "hazeColor"} & set(clear)
    airless = bl.planet_look(_planet(atmosphere="None", atmospheric_pressure_pa=None, cloud_cover=0.5, tau_cloud=3.0, tau_haze=1.0))
    assert not {"cloudColor", "hazeColor"} & set(airless)


def test_a_giant_carries_its_stored_haze_and_cloud_in_its_look():
    """MAP.421: a giant's look has `haze`, `cloudCover`, `cloudTau` and the layers' colours when the row stores them, none when it stores none (the veil stays a solid world's)."""
    giant = _aerosol_air({"H2": 90000.0, "He": 9000.0, "CH4": 2000.0, "NH3": 100.0}, body_type="g", planet_class="G", surface_temperature_k=150.0, radius_km=60000.0,
                         cloud_cover=0.6, tau_cloud=4.0, tau_haze=2.0)
    look = bl.planet_look(giant)
    assert look["haze"] == round(1 - math.exp(-2.0 / bl.HAZE_TAU_SCALE), 3)
    assert look["cloudCover"] == 0.6 and look["cloudTau"] == 4.0
    assert look["hazeColor"] == bl.HAZE_COLOURS["tholin"] and "veil" not in look
    assert look["cloudColor"] in bl.CLOUD_COLOURS.values()
    bare = bl.planet_look(dict(giant, cloud_cover=None, tau_cloud=None, tau_haze=None))
    assert not {"haze", "cloudCover", "cloudTau", "cloudColor", "hazeColor"} & set(bare)


def test_a_hazy_body_has_a_haze_shell_that_grows_with_its_haze_depth_and_a_clear_or_dusty_one_has_none():
    """MAP.420: `hazeReach` and `hazeStrength` come from the stored `tau_haze` only (tholin), start at `HAZE_SHELL_MIN_TAU`, grow with the depth and stay inside their ranges; dust has no shell of its own."""
    methane = {"N2": 100000.0, "CH4": 5000.0}
    thin = bl.planet_look(_aerosol_air(methane, surface_temperature_k=90.0, tau_haze=bl.HAZE_SHELL_MIN_TAU))
    titan = bl.planet_look(_aerosol_air(methane, surface_temperature_k=90.0, tau_haze=5.0))
    thick = bl.planet_look(_aerosol_air(methane, surface_temperature_k=90.0, tau_haze=60.0))
    low, high = bl.HAZE_SHELL_REACH
    assert low < thin["hazeReach"] < titan["hazeReach"] < thick["hazeReach"] <= high
    weak, strong = bl.HAZE_SHELL_STRENGTH
    assert weak < thin["hazeStrength"] < titan["hazeStrength"] < thick["hazeStrength"] <= strong
    assert titan["hazeColor"] == bl.HAZE_COLOURS["tholin"]
    veiled = bl.planet_look(_aerosol_air(methane, surface_temperature_k=90.0, tau_haze=0.1))
    assert "hazeColor" in veiled and not {"hazeReach", "hazeStrength"} & set(veiled)
    dusty = bl.planet_look(_aerosol_air({"CO2": 600.0, "N2": 20.0}, surface_temperature_k=210.0, tau_dust=5.0))
    assert not {"hazeReach", "hazeStrength"} & set(dusty)
    airless = bl.planet_look(_planet(atmosphere="None", atmospheric_pressure_pa=None, tau_haze=5.0))
    assert not {"hazeReach", "hazeStrength"} & set(airless)


def test_a_body_hotter_than_the_draper_point_glows_in_the_colour_of_its_heat_and_a_cooler_one_does_not():
    """MAP.275: `thermal` is {hex, strength}, 0 at 800 K rising to 1 at 2400 K, the blackbody colour of the temperature."""
    assert bl.thermal_glow(700.0) is None and bl.thermal_glow(800.0) is None and bl.thermal_glow(None) is None
    warm, hot, white = bl.thermal_glow(1200.0), bl.thermal_glow(2000.0), bl.thermal_glow(5000.0)
    assert 0.0 < warm["strength"] < hot["strength"] < white["strength"] == 1.0
    assert hot["hex"].startswith("#") and len(hot["hex"]) == 7
    red = lambda h: int(h[1:3], 16) / max(1, int(h[5:7], 16))
    assert red(warm["hex"]) > red(white["hex"]), (warm, white)
    giant = {"id": 4, "body_type": "g", "planet_class": "G", "surface_temperature_k": 1500.0, "radius_km": 80000.0}
    assert bl.planet_look(giant)["thermal"]["strength"] == pytest.approx(0.438, abs=0.001)
    assert "thermal" not in bl.planet_look(dict(giant, surface_temperature_k=300.0))


# --- A belt member (MAP.412) ------------------------------------------------------------------------------------------------


def _member(**over):
    row = {"id": 7, "taxon": "C", "mass_kg": 1.0e19, "radius_km": 150.0, "density_g_cm3": 1.4, "rock_fraction": 0.9, "metal_fraction": 0.05,
           "water_fraction": 0.05, "ice_fraction": 0.0}
    row.update(over)
    return row


def test_a_belt_member_look_is_a_solid_body_with_a_seed_of_its_own_and_the_stored_size():
    look = bl.member_look(_member())
    assert (look["v"], look["kind"], look["body"], look["quality"]) == (1, "belt_member", "solid", "composition")
    assert look["seed"] == bl.seed_for("belt_member", 7) != bl.seed_for("planet", 7)
    assert (look["taxon"], look["radiusKm"], look["density"]) == ("C", 150.0, 1.4)
    assert look["seed"] != bl.member_look(_member(id=8))["seed"]
    assert bl.member_look(_member(id=None, belt_id=3, member_rank=9))["seed"] == bl.seed_for("belt_member", "3.9")
    json.loads(bl.look_json(look))
    assert "atm" not in look and "glow" not in look and "ocean" not in look


def test_a_belt_members_colour_is_its_taxons_family_mixed_by_the_shares_of_its_mass():
    carbon = bl.member_look(_member(rock_fraction=1.0, metal_fraction=0.0, water_fraction=0.0, ice_fraction=0.0))["color"]
    assert carbon == bl.ASTEROID_GRAIN_COLORS["carbonaceous"]
    stony = bl.member_look(_member(taxon="S", rock_fraction=1.0, metal_fraction=0.0, water_fraction=0.0, ice_fraction=0.0))["color"]
    assert stony == bl.ASTEROID_GRAIN_COLORS["stony"] and bl.member_look(_member(taxon="V", rock_fraction=1.0, metal_fraction=0.0, water_fraction=0.0, ice_fraction=0.0))["color"] == bl.ASTEROID_GRAIN_COLORS["basaltic"]
    icy = bl.member_look(_member(rock_fraction=0.0, metal_fraction=0.0, water_fraction=0.4, ice_fraction=0.6))["color"]
    assert icy == bl.ASTEROID_GRAIN_COLORS["icy"]
    metal = bl.member_look(_member(taxon="M", rock_fraction=0.0, metal_fraction=1.0, water_fraction=0.0, ice_fraction=0.0))["color"]
    assert metal == bl.ASTEROID_GRAIN_COLORS["metallic"]

    def lightness(colour):
        return sum(int(colour[1 + 2 * k:3 + 2 * k], 16) for k in range(3))
    dark = bl.member_look(_member(rock_fraction=1.0, metal_fraction=0.0, water_fraction=0.0, ice_fraction=0.0))["color"]
    half = bl.member_look(_member(rock_fraction=0.5, metal_fraction=0.0, water_fraction=0.0, ice_fraction=0.5))["color"]
    assert lightness(dark) < lightness(half) < lightness(icy)      # ice makes a body paler
    assert bl.member_look(_member(rock_fraction=None, metal_fraction=None, water_fraction=None, ice_fraction=None))["color"] == bl.ASTEROID_GRAIN_COLORS["carbonaceous"]
    assert bl.member_look(_member(taxon="?"))["color"].startswith("#")


def test_a_small_belt_member_is_a_lump_and_a_round_one_is_not():
    small = bl.member_look(_member())
    assert small["lumpy"] is True and small["roundness"] < 1.0
    round_one = bl.member_look(_member(mass_kg=9.4e20, radius_km=470.0, density_g_cm3=2.0))      # a Ceres
    assert round_one["lumpy"] is False and round_one["roundness"] >= 1.0
    assert "lumpy" not in bl.member_look({"id": 1, "taxon": "S"})      # no mass, no claim


def test_the_info_panel_says_where_a_belt_members_colour_came_from():
    assert bl.colour_account(bl.member_look(_member())).startswith("Color from its taxon and the shares of rock, metal, water and ice; drawn as a lump")
    assert "lump" not in bl.colour_account(bl.member_look(_member(mass_kg=9.4e20, radius_km=470.0)))
