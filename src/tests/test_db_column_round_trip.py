# tests/test_db_column_round_trip.py

"""
TEST.11: every column of every content table is written by the code that
saves its rows and read back by the code that loads them. A small galaxy
is built through the real `planetgen` commands (`rich_galaxy_support`),
then every column in information_schema must hold a value in some row
(so a new column the INSERT forgot, left NULL, fails), and must be read
by the loaders and the API's detail endpoints (so a column nothing ever
loads fails). The exceptions below each say why.
"""

import pytest

from planetgen import tuning
from planetgen.physics import regional_temperature, rings, surface_liquid_world
from planetgen.db import store
from tests.column_read_support import columns_read, tracking_reads
from tests.publicids import pid

pytestmark = [pytest.mark.db, pytest.mark.timeout(3600)]  # the first test that takes `rich_galaxy` builds the galaxy (TEST.417), 25 to 40 minutes on a loaded machine since the air history record (GEN.1745 slice 4b), over the 900 s of `pytest.ini`

BOOKKEEPING_TABLES = {
    "schema_migrations", "alembic_version", "generation_run_arguments", "phenomenon_scatter", "phenomenon_scatter_classes", "sector_system_counts", "system_interests", "nebula_field", "galaxy_components", "facility_types", "facility_type_fields", "facility_field_values", "galaxy_block_stats", "galaxy_block_lights", "region_stats", "object_timing_stats", "object_timing_samples", "id_blocks", "id_counters", "system_name_registry", "sector_name_registry", "population_state",
    "orbit_simulation_state", "galaxy_column", "galaxy_layer", "sector_stats", "bright_stars",
    "nearest_systems", "sector_paths", "sector_path_knots", "scatter_members", "scatter_nodes",
    "orbit_nodes", "dark_members", "designations", "object_index", "galaxy_containers", "vessels", "constellations", "request_comments", "request_notifications", "region_density_overrides", "object_locks", "change_plans", "change_plan_ops", "edit_journal", "sector_tree_nodes", "species_limit_values", "galaxy_shape_pins", "nebula_block_stats", "nebula_block_classes", "nebula_block_state",
    "orbital_events", "orbital_event_bodies", "chart_ledger", "system_summary",
    "galaxy_block_light_parts",    # GEN.1476: the parts the block light totals roll up, read by db/block_lights.roll, not by a page's loader
    "galaxy_totals", "sector_facets",    # DB.121: the galaxy's running counts and the stored facet counts, read by db/galaxy_counts and the queries that serve the totals
    "engine_items",        # OPS.215: the job engine's ledger row of a job, written and read by queue/ledger.py, not by an object loader
    "engine_piece_results",    # OPS.219: what the finished pieces of a job returned, written and read by queue/ledger.py, not by an object loader
    "body_numbers",        # DB.75a: the slot numbers a redraw keeps (written on a first redraw only), read by the redraw, not by a page's loader
    "body_history",        # GEN.1497: the numbers a body's history leaves, kept by the system save; the readers follow in the effect-ledger chain
    "fallen_moons",        # GEN.1874: the moons a planet's tide took, read by `store.attach_body_history`, not by an object loader
    "lost_moons",          # GEN.1753: the moons a planet was born with that its history took away, read by `store.attach_body_history`, not by an object loader
    "effect_ledger",       # GEN.1465: kept by the generator beside each system; the readers (the API and the sheet) follow in the effect-ledger chain
}
"""Tables no object loader reads row by row: migration and id bookkeeping,
the name registries, generation progress, and the galaxy skeleton and
bright-star scatter (read in bulk by the Galaxy Map's tile queries,
covered by test_galaxymap3d.py/test_bright_star_scatter.py), the galaxy's components (read by `store.get_galaxy_components`, covered by test_migration_galaxy_components.py) and the saved
sector paths (read by `db/sector_paths.py`, covered by test_sector_paths_db.py) and the orbit tree's nodes (DB.53: the
migration builds them, the generator and the loaders follow in the DB.53 chain; covered by test_migration_orbit_nodes.py) and the dark members of a tree (GEN.1013: few systems have one; covered by test_gen_stored_trees.py) and the nebula totals per block of the Galaxy Map's ladder (MAP.172: the plan keeps them with the field; covered by test_nebula_blocks_db.py)."""

CHANCE = "chance"
"""Reason for a column whose value in this galaxy depends on the draw."""

CONTAINMENT = ("inside_nebula_id", "inside_remnant_id")
SECTOR_PLACEMENT = ("sector_id", "center_x_pc", "center_y_pc", "center_z_pc", "galactic_radius_pc", "quadrant")

SOLVED_AIR_ONLY = (
    "dose_belt_msv_yr", "dose_gcr_msv_yr", "dose_ground_msv_yr", "dose_helio_mult", "dose_sep_msv_yr", "eq_body", "eq_body_kind", "eq_body_rec", "eq_body_rec_kind",
    "eq_co2_scrub", "eq_dust", "eq_gas_filter", "eq_mobility", "eq_rad_suit", "eq_rad_suit_rec", "eq_shelter", "eq_shelter_rec", "eq_supply", "eq_supply_rec",
    "ground_anorthositic_fraction", "ground_basaltic_fraction", "ground_carbon_fraction", "ground_clay_fraction", "ground_evaporite_fraction", "ground_felsic_fraction",
    "ground_grain", "ground_ice_fraction", "ground_intermediate_fraction", "ground_metal_fraction", "ground_ocean_fraction", "ground_oxidized_fraction",
    "ground_sulfur_fraction", "ground_type", "ground_ultramafic_fraction", "groundwater", "hydrosphere", "ice_shell_km", "l_chem", "l_ener", "l_rad", "l_solv",
    "land_fraction", "life_fauna", "life_flora", "life_microbial", "life_sentient", "mantle_delta_iw", "mantle_redox", "ocean_class", "ocean_depth_km", "ocean_fraction",
    "ocean_liquid", "ocean_ph", "ocean_phosphate_umol_l", "outside_hours_day", "outside_hours_limit", "ozone_column_du", "ozone_loss_flag", "phi4", "phi4_air",
    "phi4_pressure", "phi4_radiation", "phi4_suitability", "phi4_temperature", "phi4_water", "phosphorus", "relative_humidity", "roundness_ratio",
    "shelter_column_g_cm2", "surface_dose_msv_yr", "temp_area_always", "temp_area_most", "temp_blue_share", "temp_cold_share", "temp_coldest_day", "temp_coldest_k",
    "temp_coldest_lat_deg", "temp_coldest_lon_deg", "temp_green_share", "temp_hot_share", "temp_hottest_day", "temp_hottest_k", "temp_hottest_lat_deg",
    "temp_hottest_lon_deg", "temp_livable_area", "temp_livable_belt_only", "temp_livable_share", "temp_livable_time", "temp_site_coldest_k", "temp_site_hottest_k",
    "temp_site_lat_deg", "temp_site_livable_time", "temp_site_lon_deg", "temp_site_longest_out_days", "temp_site_mean_k", "tide_range_neap_m", "tide_range_spring_m",
    "tier_air", "tier_pressure", "tier_radiation", "tier_suitability", "tier_temperature", "tier_water", "water_activity", "water_base_pressure_pa", "yield_strength_pa",
)
"""tuple: The columns a rogue planet gets only from the scoring of a world whose air was solved (the habitability score, doses, equipment, ground and ocean): about 1 Earth mass or
less. The other rogue planets hold the placeholder 100 kPa and are not scored (Train 21: main's galaxy holds 2 such of 29 rocky ones, the moved sample none)."""

NULL_IN_THIS_GALAXY = {
    # GEN.1047: the ids of the oddities a body was given; a rare outcome of a rate on a gated population, so a small galaxy may hold none.
    **{(table, "oddities"): CHANCE for table in ("planets", "moons", "rogue_planets")},
    # GEN.1458: the other suns in a planet's sky, kept for a planet of a system with a second sun; a moon is read on its planet's sky (not stored) and a rogue planet has no star
    ("planets", "sky_suns"): CHANCE,
    ("moons", "sky_suns"): "a moon is not given the suns of the sky (GEN.1458)",
    ("rogue_planets", "sky_suns"): "a rogue planet has no star (GEN.1458)",
    # GEN.1745 slice 4b: the record of the air history; a giant and an air under 500 Pa get none, so a small galaxy may hold none, and a rogue planet has no star and so no age to run the history over
    ("planets", "air_history"): CHANCE,
    ("moons", "air_history"): CHANCE,
    ("rogue_planets", "air_history"): "a rogue planet has no star, so no age to run the history over (GEN.1745)",
    **{("rogue_planets", name): "a rogue planet has no star, so no day (GEN.1496)" for name in ("days_per_year", "night_hours", "polar_circle_deg", "solar_day_hours")},
    # GEN.1150: a Trojan region is built only for a giant with a swept outer disk and kept only when its mass reaches the present floor (belt_birth.MIN_PRESENT_MASS_EARTH),
    # so the lagrange point, the libration and the mean-orbit columns of asteroid_belts are written by a rare outcome; a small galaxy may hold no Trojan region (main 8.0.5031 holds none)
    **{("asteroid_belts", name): CHANCE for name in ("lagrange_point", "libration_amplitude_deg", "libration_phase_deg", "mean_eccentricity", "mean_inclination_deg")},
    # GEN.1484: the light a circumbinary planet keeps after its stars eclipse each other; a small galaxy may hold no planet of a close pair, a moon and a rogue planet are given none
    ("planets", "light_factor"): CHANCE,
    ("moons", "light_factor"): "a moon keeps all its planet's light (GEN.1484)",
    ("rogue_planets", "light_factor"): "a rogue planet has no star (GEN.1484)",
    # GEN.1535: the range a free-spinning planet's tilt wanders over, kept only for a planet that has modes (a sibling or a companion) and spins free
    ("planets", "obliquity_min_deg"): CHANCE,
    ("planets", "obliquity_max_deg"): CHANCE,
    ("moons", "obliquity_min_deg"): "a moon's tilt is not worked for a range (GEN.1535)",
    ("moons", "obliquity_max_deg"): "a moon's tilt is not worked for a range (GEN.1535)",
    ("rogue_planets", "obliquity_min_deg"): "a rogue planet has no star (GEN.1535)",
    ("rogue_planets", "obliquity_max_deg"): "a rogue planet has no star (GEN.1535)",
    # The latitude bands are stored only for a rogue planet whose air was solved (about 1 Earth mass or less); the rest hold the placeholder 100 kPa, no star and no bands. The
    # moved sample of the Train 21 galaxy holds 13 rocky rogues, all heavier than 2 Earth masses, so it is chance whether one is light enough (main's holds 2 of 29).
    **{("rogue_planets", name): CHANCE for name in (*regional_temperature.FIELDS, *SOLVED_AIR_ONLY)},
    # GEN.1111: the rogue planets of this small galaxy are dark, lifeless and without a surface liquid, so these are never set on them, and two
    # (GEN.1323: the rocky ones keep an envelope, which leaves the solid-only roundness and strength empty)
    # child tables hold nothing.
    **{(table, column): "no rogue planet of this galaxy has it (GEN.1111)" for table, columns in (
        ("rogue_planet_life_class_scores", ("id", "life_class", "rogue_planet_id", "score")),
        ("rogue_planet_reflection_spectrum", ("id", "position", "rogue_planet_id", "spectrum_type", "value")),
        ("rogue_planets", ("aquifer_depth_km", "aquifer_thickness_km", "evolutionary_pace", "flux_variation", "ice_shell_thickness_km",
                           "induced_moment_a_m2", "life_age_abiogenesis_gyr", "life_age_complex_cells_gyr", "life_age_multicellularity_gyr",
                           "life_age_first_producers_gyr", "life_age_technological_civilization_gyr", "life_animal_grade", "life_class",
                           "life_class_best", "life_class_best_score", "life_class_variant", "life_complexity", "life_milestone_age_gyr",
                           "life_stage", "life_system_age_gyr", "life_traits", "moon_origin", "outside_hours", "parent_shadow_share", "porosity",
                           "surface_liquid_acid_layer", "surface_liquid_acid_wt", "surface_liquid_ammonia_wt", "surface_liquid_salt_wt", "uv_surface_index"))) for column in columns},
    # GEN.1380, GEN.1378, GEN.1381: a body holds a deposit row for each type it was assessed for, and a type is present only where its setting held and its count drew
    # at least one deposit, so a small galaxy may hold no row at all for its few rogue planets, or no present row on its moons.
    **{("rogue_planet_deposit_types", column): CHANCE for column in ("age_window_gyr_end", "age_window_gyr_start", "capped_by_host", "deposit_type", "endowment_kg", "grade", "id", "key_element", "rogue_planet_id", "status")},
    **{(table, column): CHANCE for table in ("planet_deposit_types", "moon_deposit_types") for column in ("age_window_gyr_end", "age_window_gyr_start", "endowment_kg", "grade")},
    # DB.81: the stellar mass a plan pinned, which a galaxy whose seed drew everything leaves NULL (test_shape_pins.py
    # writes and reads it back).
    ("galaxy_shape", "pinned_stellar_mass_solar"): "NULL when the seed drew the mass (DB.81)",
    # DB.44: nothing writes the checksum until DB.9's storage protection does; a sector is saved with `parity_dirty` 1.
    ("sectors", "storage_checksum"): "written by DB.9's storage protection (DB.44 adds the column only)",
    # DB.60: nothing writes the density columns until a sector fill reads the region overrides (MAP.119).
    **{("sectors", column): "written by the sector fill under a density override (DB.60 adds the columns only)"
       for column in ("density_multiplier_used", "override_id")},
    # DB.66: the bar and the thick disk were never stored, so a spiral leaves them NULL ("as the structure draw gives them").
    **{("galaxy_shape", column): "NULL means as the structure draw gives it from the seed (DB.66)" for column in (
        "bar_present", "bar_axis_ratio_b", "bar_axis_ratio_c", "bar_angle_rad", "thick_disk_amplitude")},
    # GEN.1174: the age MIST's tracks put a pre-main-sequence star on the main sequence; None for every other star, so a small galaxy that draws
    # no pre-main-sequence star leaves it NULL (test_pre_main_sequence and test_migration_nuclear_arrival write it and read it back).
    ("stars", "nuclear_arrival_age_gy"): CHANCE,
    # DB.61: nothing writes the cluster link until the cluster membership of a star is generated (GEN.209).
    ("stars", "cluster_id"): "written when a star's cluster is known (DB.61 adds the column only)",
    # GEN.267: only `planetgen system --stars N` stores a forced star count; sector and galaxy runs refuse it.
    ("system_configs", "stars"): "written by a single system run with --stars (sector and galaxy runs refuse it)",
    # Only something sitting inside a nebula or supernova remnant.
    **{(table, column): CHANCE for table in store.CONTAINABLE_TABLES for column in CONTAINMENT},
    # A quasar is placed only at a galaxy's own center, so whether the run
    # wrote a placed one is chance; the CLI's is standalone (TEST.84).
    **{("quasars", column): CHANCE for column in SECTOR_PLACEMENT},
    ("quasars", "jet_length_ly"): CHANCE,
    # The CLI can't place a supernova remnant, and whether it has a core is chance.
    **{("supernova_remnants", column): "standalone remnant" for column in SECTOR_PLACEMENT},
    **{("supernova_remnants", column): CHANCE for column in
       ("compact_remnant_kind", "compact_remnant_black_hole_id", "compact_remnant_neutron_star_id")},
    # `plan --no-bright-stars`: the scatter is slow and tested on its own.
    ("galaxy_shape", "bright_star_min_luminosity_sol"): "no scatter", ("galaxy_shape", "bright_star_seed"): "no scatter",
    ("galaxy_shape", "bright_star_mass_limit_sol"): "no scatter",
    ("galaxy_shape", "phenomenon_scatter_seed"): "no scatter",
    ("galaxy_shape", "phenomenon_min_mass_solar"): "no scatter",
    ("galaxy_shape", "core_min_luminosity_sol"): "follows the galaxy-wide limit until set (DB.54)",
    ("galaxy_shape", "core_mass_limit_sol"): "follows the galaxy-wide limit until set (DB.54)",
    # High-pressure ice lies only under the deepest oceans.
    # GEN.1057: a rogue planet has no moon that fell and no comet that passed, so it has no ring (the columns are stored for a ring set by hand).
    **{("rogue_planets", column): "a rogue planet has no ring (GEN.1057)" for column in rings.BODY_FIELDS},
    **{(table, "hp_ice_km"): CHANCE for table in ("planets", "moons", "rogue_planets")},
    # Only a heap of grains lighter than SMALL_BODY_MASS_KG has a porosity, and a planet that small is a rare draw (a moon's is set by its origin).
    ("planets", "porosity"): CHANCE,
    **{(table, "life_traits"): CHANCE for table in ("planets", "moons")},      # GEN.876: only a world whose life drew a trait has one
    **{(table, "cloud_chemistry"): CHANCE for table in ("planets", "moons", "rogue_planets")},  # GEN.1425: only a body with an air that holds sulfur, an oxidiser or reductant gets a species of the Venus set
    # Whether any moon of this small galaxy holds an ocean is chance.
    **{("moons", column): CHANCE for column in
       ("ocean_class", "ocean_depth_km", "ocean_ph", "phosphorus", "ocean_phosphate_umol_l", "water_activity", "tidal_flux_w_m2")},
    # A moon with a gas envelope (a class I, J or T moon) is rare: the envelope split is stored for every body that has one.
    **{("moons", column): CHANCE for column in ("envelope_helium_fraction", "envelope_z_fraction")},
    # Only a world with no liquid at its surface can hold an aquifer, and whether any of this small galaxy's does is chance.
    **{(table, column): CHANCE for table in ("planets", "moons") for column in ("aquifer_depth_km", "aquifer_thickness_km")},
    # GEN.1035: only a world with a liquid at its surface stores one, and the depth of a lava surface is not known.
    **{(table, column): CHANCE for table in ("planets", "moons") for column in ("surface_liquid", "surface_liquid_fraction", "surface_liquid_depth_km")},
    # GEN.1215: only a body whose air makes liquid sulfuric acid stores its strength and place, and whether any of this small galaxy's does is chance.
    **{(table, column): CHANCE for table in ("planets", "moons") for column in ("surface_liquid_acid_wt", "surface_liquid_acid_layer", "surface_liquid_ammonia_wt")},
    ("rogue_planets", "surface_liquid_ammonia_wt"): CHANCE,    # the same, for a free planet
    # a free planet holds a surface liquid only when it is cold and pressed enough, and whether the seeded galaxy has one is chance (a generation change moves it)
    **{("rogue_planets", column): CHANCE for column in (
        "surface_liquid", "surface_liquid_2", "surface_liquid_2_fraction", "surface_liquid_depth_km", "surface_liquid_ethane_mol", "surface_liquid_fraction",
        "surface_liquid_methane_mol", "surface_liquid_nitrogen_mol")},
    # GEN.1218b: the makeup, salt and second liquid exist only for the liquids that have them, and whether this small galaxy has one is chance.
    **{(table, column): CHANCE for table in ("planets", "moons") for column in (*surface_liquid_world.MIX_FIELDS, surface_liquid_world.SALT_FIELD, *surface_liquid_world.SECOND_FIELDS)},
    ("planets", "moon_origin"): "a planet has no origin as a moon (DB.70)",
    **{("moons", column): "a moon has no circumplanetary disk of its own (DB.70)" for column in (
        "moon_disk_lifetime_myr", "moon_disk_alpha_over_f", "moon_disk_f_inf", "moon_disk_ice_line_km")},
    # Facilities on stars, moons and asteroid fields, and the field's galaxy position.
    **{("facilities", column): "facility hosts used" for column in
       ("star_id", "moon_id", "asteroid_field_id", "sector_id", "center_x_pc", "center_y_pc", "center_z_pc",
        "galactic_radius_pc")},
    # A life-bearing moon (rare) and its paragraphs and spectrum.
    **{("moons", column): CHANCE for column in
       ("atm_density", "atm_molar_density", "scale_height_km", "life_class", "life_class_variant", "life_class_best", "life_class_best_score",
        "life_animal_grade", "life_complexity",
        "life_stage", "evolutionary_pace", "life_milestone_age_gyr", "life_system_age_gyr", *tuning.LIFE_SCHEDULE_FIELDS)},
    # The same for the life rows of a moon (GEN.1209): whether any moon of this small galaxy bears life is chance.
    **{("moon_life", column): CHANCE for column in
       ("id", "moon_id", "life_class", "share", "life_stage", "life_milestone_age_gyr", "life_system_age_gyr", "life_animal_grade", "life_complexity",
        "life_age_abiogenesis_gyr", "life_age_first_producers_gyr", "life_age_complex_cells_gyr", "life_age_multicellularity_gyr",
        "life_age_technological_civilization_gyr", "life_microbial", "life_flora", "life_fauna", "life_sentient")},
    **{("moon_reflection_spectrum", column): CHANCE for column in
       ("id", "moon_id", "spectrum_type", "position", "value")},
    # A giant moon (rare) and its interior (DB.89).
    **{("moons", column): CHANCE for column in (
        "interior_kind", "core_mass_earth", "dilute_core_mass_earth", "metallization_pressure_gpa", "helium_depletion",
        "has_helium_shell")},
    # A moon has a field only when it is over `magnetism.GANYMEDE_MIN_MASS_EARTH` and wins `GANYMEDE_CHANCE`, and only then a magnetopause (GEN.843).
    ("moons", "magnetopause_rp"): CHANCE,
    # A moon has no ring (GEN.732).
    **{("moons", column): CHANCE for column in rings.BODY_FIELDS},
    **{("moon_interior_layers", column): CHANCE for column in (
        "id", "moon_id", "layer_index", "kind", "state", "top_pressure_gpa", "bottom_pressure_gpa", "mass_earth",
        "top_radius_fraction", "bottom_radius_fraction", "hydrogen", "helium", "iron", "rock", "water_liquid", "ice_x",
        "nh3_ice", "ch4_ice")},
    # GEN.1433: a rogue planet shows a flavor line with the planet chance, so a small galaxy may hold none.
    ("rogue_planets", "flavor_key"): CHANCE,
    ("asteroid_belts", "flavor_key"): CHANCE,
    ("asteroid_fields", "flavor_key"): CHANCE,
    ("black_holes", "flavor_key"): CHANCE,
    ("interstellar_comets", "flavor_key"): CHANCE,
    ("nebulae", "flavor_key"): CHANCE,
    ("quasars", "flavor_key"): CHANCE,
    ("supernova_remnants", "flavor_key"): CHANCE,
    ("stars", "flavor_key"): CHANCE,
    ("comets", "flavor_key"): CHANCE,
    ("neutron_stars", "flavor_key"): CHANCE,
    # The same for a planet: whether any planet of this small galaxy bears life is chance.
    **{("planets", column): CHANCE for column in
       ("evolutionary_pace", "flavor_key", "life_class", "life_class_variant", "life_class_best", "life_class_best_score",
        "life_animal_grade", "life_complexity", "life_milestone_age_gyr", "life_stage",
        "life_system_age_gyr")},
    # The ages from complex cells on exist only for a world whose air holds or builds free oxygen (GEN.750), which is
    # chance for the few living worlds of this small galaxy (TEST.402).
    **{("planets", column): CHANCE for column in
       ("life_age_complex_cells_gyr", "life_age_multicellularity_gyr", "life_age_technological_civilization_gyr")},
    # A young star's disk (GEN.787): whether any star of this small galaxy is young enough to have one is chance.
    **{("stars", column): CHANCE for column in ("disk_kind", "disk_mass_solar", "disk_inner_au", "disk_outer_au")},
    **{("planet_reflection_spectrum", column): CHANCE for column in
       ("id", "planet_id", "spectrum_type", "position", "value")},
    # The CLI places an interstellar comet near the galaxy's sectors only sometimes.
    **{("interstellar_comets", column): CHANCE for column in SECTOR_PLACEMENT},
    # Only a lit class (C to G) has host stars (GEN.150), and the seeded galaxy's few nebulae may all be dark.
    **{("nebulae", column): CHANCE for column in ("age_myr", "q_total", "hosts", "progenitor_mass_sol")},          # a progenitor: only a planetary nebula (GEN.1276)
    # The cell key is derived from the center, so it is NULL wherever the center is.
    ("facilities", "cell_key"): "facility hosts used", ("quasars", "cell_key"): CHANCE,
    ("supernova_remnants", "cell_key"): "standalone remnant",
    ("interstellar_comets", "cell_key"): CHANCE,
    ("star_systems", "system_flavor_text"): CHANCE,
    ("star_systems", "runaway_class"): CHANCE, ("star_systems", "runaway_speed_kms"): CHANCE,
    ("system_configs", "age"): "only with --age",
    # GEN.178, GEN.981: a moon and a rocky planet have an induced field; a giant has none.
    ("planets", "induced_moment_a_m2"): CHANCE,
    # v89 (DB.28): the facility type, affiliation and ratings the POP.10 pass and admin pages set.
    **{("facilities", column): "not set yet" for column in (
        "type_id", "affiliation_polity_id", "affiliation_name", "rating_crime", "rating_housing",
        "rating_resources", "rating_maintenance", "rating_health", "ratings_source", "ratings_note",
        "ratings_set_at")},
    # DB.55 and DB.53 added these; the code items that fill them follow (the chain of GEN.294).
    **{("asteroid_belts", column): "a ring about its star: no motion or clock of its own (GEN.337)"
       for column in ("epoch_unix", "next_update_due")},
    **{("quasars", column): CHANCE for column in ("epoch_unix", "next_update_due")},
    # GEN.1069: the sentences of what shaped a belt (none for a belt only the giants' gaps made) and the scatter shares of an outer disk (only an outer disk has them);
    # test_belt_origin_stored.py writes and reads both back. GEN.1070: the scatter tag of a member waits for the scatter step (GEN.1092).
    **{("asteroid_belts", column): CHANCE for column in ("origin_history", "scatter_fates")},
    ("belt_members", "scatter_tag"): CHANCE,       # GEN.1092: only the members of an outer disk a giant swept are tagged
    **{("belt_members", column): CHANCE for column in ("pair_rank", "pair_separation_m", "pair_period_s", "pair_eccentricity", "pair_offset_m")},      # GEN.2004: only a cold member that has a partner; test_belt_member_pairs_stored.py writes and reads them back
    # GEN.1084: only a giant of a star with an outer disk keeps irregular moons (test_irregular_moons_stored.py writes and reads them back)
    **{("irregular_sets", column): CHANCE for column in ("id", "planet_id", "remainder_kg", "above_floor", "lost", "temporary")},
    **{("irregular_moons", column): CHANCE for column in (
        "id", "planet_id", "moon_rank", "capture_window", "mass_kg", "radius_km", "density_g_cm3", "taxon", "source_distance_km", "ice_loss", "rock_fraction", "metal_fraction", "water_fraction",
        "ice_fraction", "distance_km", "eccentricity", "inclination_deg", "ascending_node_deg", "arg_periapsis_deg", "mean_anomaly_deg", "belt_order", "belt_rank")},
    **{("asteroid_fields", column): "formed by an event, which has no table yet (GEN.110, DB.56)"
       for column in ("formed_at", "origin_event_id")},
    # GEN.1103: a field made by hand has no parent, so no origin sentence, history or largest piece; the Rogues top-up writes them (test_asteroid_field_age.py).
    **{("asteroid_fields", column): "only a top-up field has a parent to tell (GEN.1103)" for column in ("origin", "history", "largest_body_kg")},
    # GEN.1105: only a supernova remnant hosts a field with a ledger, and only such a field keeps members (test_field_members.py writes and reads them back).
    **{("field_members", column): CHANCE for column in (
        "id", "field_id", "member_rank", "mass_kg", "radius_km", "density_g_cm3", "rock_fraction", "metal_fraction", "water_fraction", "ice_fraction", "status",
        "roundness_ratio", "yield_strength_pa", "binding_energy_j")},       # GEN.1159: the strength of a member is stored with it
    ("moons", "runner_up_class"): CHANCE,   # a moon has a runner-up class only when two classes pass the gates
    **{(table, "class_fudge_values"): CHANCE for table in ("planets", "moons", "rogue_planets")},   # GEN.1314: written only for a body the class fit had to move (class Q left fewer planets to move, GEN.1618)
    **{("sectors", column): "worked out by GEN.109" for column in ("max_mass_id", "max_mass_kg")},
    **{("stars", column): "a member of a built multi-star system, filled by the DB.53 chain" for column in (
        "epoch_unix", "velocity_x_kms", "velocity_y_kms", "velocity_z_kms")},
    # DB.73: a free planet or comet is always `free`, so its parent_id stays NULL; only a moon of a free planet names one.
    **{(table, "parent_id"): "a free object has no parent row" for table in ("interstellar_comets", "rogue_planets")},
    # A moon of a free planet names its rogue planet; whether this galaxy's rogue planets (the ones its donors threw out, which depend on the
    # draws of the build) hold a moon is chance, so the column is either written or NULL here (TEST.645; test_parent_link and test_rogue_body_storage
    # write and read it back).
    ("moons", "rogue_planet_id"): CHANCE,
    # GEN.332, slice D: a rogue stays a bound pair only when it is young (`physics/rogue_pairs.bound_share`: 9 percent of a fresh ejection, a fiftieth of that every 10 Myr), and the
    # donors of this galaxy threw their planets out long ago, so no pair is made here; test_rogue_pair_storage writes and reads the three columns back.
    **{("rogue_planets", column): CHANCE for column in ("pair_event_index", "pair_separation_au", "pair_period_yr")},
    # GEN.764: the seeded galaxy runs no scatter, and its population pass finds no civilization.
    **{("scatter_epochs", column): "no scatter in this galaxy (GEN.764)" for column in
       ("kind", "generator_epoch", "run_id", "recorded_at")},
    ("species", "generator_epoch"): "no species in this galaxy (GEN.764)",
    # VIEW.25: the sky charting step writes the draws of a sky tier, and the seeded galaxy has not run it.
    **{("sky_tier_draws", column): "no sky charting in this galaxy (VIEW.25)" for column in
       ("id", "kind", "band_low", "band_high", "center_x_pc", "center_y_pc", "center_z_pc", "radius_pc", "limit_mag", "stars", "seconds", "generator_epoch", "batches_done", "complete", "drawn_at", "part_index", "part_count")},
    ("planets", "parent_shadow_share"): "only a moon is in its planet's shadow (GEN.767)",
    # GEN.179: a sector keeps a record only when it was drawn under a `--directive`; the seeded galaxy is drawn with none, so both tables are empty
    # here (tests/test_sector_directive_record.py writes a record and reads it back through the sector API).
    **{(table, column): "no sector of this galaxy was drawn under a --directive (GEN.179)" for table, columns in (
        ("sector_directives", ("sector_id", "directive_digest", "status", "attempts")),
        ("sector_directive_minimums", ("sector_id", "minimum_key", "wanted", "got"))) for column in columns},
}
"""`(table, column)` allowed to be NULL in every row of the seeded galaxy,
with why: each is set only by something this small galaxy doesn't
contain (the cases are exercised in their own tests)."""

NEVER_READ = {
    # GEN.1105 part 1: the members of a field are stored; the field page and API list them in part 2.
    **{("field_members", column): "listed by the field page and API in GEN.1105 part 2" for column in (
        "density_g_cm3", "ice_fraction", "mass_kg", "member_rank", "metal_fraction", "radius_km", "rock_fraction", "status", "water_fraction",
        "roundness_ratio", "yield_strength_pa", "binding_energy_j")},
    # GEN.1111: the child rows of a rogue planet are written with the planet; its page and API do not load them yet.
    **{(table, column): "a rogue planet's children are not loaded yet (GEN.1111 follow-up)" for table, columns in (
        ("rogue_planet_gases", ("gas", "id", "partial_pa", "rogue_planet_id")),
        ("rogue_planet_interior_layers", ("bottom_pressure_gpa", "bottom_radius_fraction", "ch4_ice", "helium", "hydrogen", "ice_x", "id", "iron",
                                          "kind", "layer_index", "mass_earth", "nh3_ice", "rock", "rogue_planet_id", "state", "top_pressure_gpa",
                                          "top_radius_fraction", "water_liquid")),
        ("rogue_planet_life_class_scores", ("id", "life_class", "rogue_planet_id", "score")),
        ("rogue_planet_deposit_types", ("age_window_gyr_end", "age_window_gyr_start", "capped_by_host", "deposit_type", "endowment_kg", "grade", "id", "key_element", "rogue_planet_id", "status")),
        ("rogue_planet_isotopes", ("element", "fraction", "id", "initial_ratio", "isotope", "origin", "rogue_planet_id")),
        ("rogue_planet_reflection_spectrum", ("id", "position", "rogue_planet_id", "spectrum_type", "value"))) for column in columns},
    # Row order in a child table: the loaders read them ORDER BY position.
    **{(table, "position"): "sort key" for table in (
        "asteroid_belt_composition", "asteroid_field_composition", "comet_composition",
        "interstellar_comet_composition", "comet_coma", "interstellar_comet_coma", "planet_reflection_spectrum", "moon_reflection_spectrum")},
    # GEN.1809: the adaptations of a body are read ORDER BY entry_number, which the SELECT does not list.
    **{(table, "entry_number"): "sort key" for table in ("planet_adaptations", "moon_adaptations", "planet_exosphere", "moon_exosphere")},
    # Child tables' own ids and parent keys: matched in the WHERE clause.
    **{(table, "id"): "child row id" for table in (
        "asteroid_belt_composition", "asteroid_field_composition", "comet_composition",
        "interstellar_comet_composition", "comet_coma", "interstellar_comet_coma", "planet_reflection_spectrum", "moon_reflection_spectrum",
        "planet_interior_layers", "moon_interior_layers", "planet_deposit_types", "moon_deposit_types", "planet_isotopes", "moon_isotopes", "planet_gases", "moon_gases", "planet_life_class_scores", "moon_life_class_scores", "planet_life", "moon_life", "planet_life_ages", "moon_life_ages", "planet_adaptations", "moon_adaptations", "planet_exosphere", "moon_exosphere", "system_config_slots", "system_configs", "belt_members", "irregular_moons", "field_members")},
    **{(table, parent): "parent key" for table, parent in (
        ("comet_composition", "comet_id"), ("interstellar_comet_composition", "comet_id"),
        ("comet_coma", "comet_id"), ("interstellar_comet_coma", "comet_id"),
        ("asteroid_field_composition", "field_id"), ("field_members", "field_id"), ("belt_members", "belt_id"), ("irregular_sets", "planet_id"),
        ("planet_reflection_spectrum", "planet_id"),
        ("moon_reflection_spectrum", "moon_id"), ("system_config_slots", "config_id"),
        ("planet_interior_layers", "planet_id"), ("moon_interior_layers", "moon_id"), ("planet_deposit_types", "planet_id"), ("moon_deposit_types", "moon_id"), ("planet_isotopes", "planet_id"), ("moon_isotopes", "moon_id"),
        ("system_owners", "star_system_id"))},
    ("star_systems", "schema_version"): "the version that wrote the row, for diagnosis",
    # GEN.179: the sector API reads a sector's directive record (`query.sector_directive`), but the seeded galaxy holds none (no --directive), so no row is read.
    **{(table, column): "no sector of this galaxy was drawn under a --directive (GEN.179); tests/test_sector_directive_record.py reads the record back" for table, columns in (
        ("sector_directives", ("sector_id", "directive_digest", "status", "attempts")),
        ("sector_directive_minimums", ("sector_id", "minimum_key", "wanted", "got"))) for column in columns},
    # GEN.1084: the irregular moons are stored and read back by `store.load_star_system` (test_irregular_moons_stored.py), and whether the seeded galaxy has a giant that caught any is chance; no page or API line shows them yet.
    **{("irregular_moons", column): CHANCE for column in (
        "planet_id", "moon_rank", "capture_window", "mass_kg", "radius_km", "density_g_cm3", "taxon", "source_distance_km", "ice_loss", "rock_fraction", "metal_fraction", "water_fraction",
        "ice_fraction", "distance_km", "eccentricity", "inclination_deg", "ascending_node_deg", "arg_periapsis_deg", "mean_anomaly_deg", "belt_order", "belt_rank")},
    # GEN.1209: the life rows of a moon are read back by `store.body_living` for every moon that bears life, and whether any moon of the seeded galaxy does is chance
    # (a generation change moves it), so a galaxy without one leaves every column unread.
    **{("moon_life", column): CHANCE for column in (
        "moon_id", "life_class", "share", "life_stage", "life_milestone_age_gyr", "life_system_age_gyr", "life_animal_grade", "life_complexity",
        "life_age_abiogenesis_gyr", "life_age_first_producers_gyr", "life_age_complex_cells_gyr", "life_age_multicellularity_gyr",
        "life_age_technological_civilization_gyr", "life_microbial", "life_flora", "life_fauna", "life_sentient")},
    ("irregular_sets", "id"): "child row id",
    **{("sectors", column): "read by DB.9's storage protection (DB.44 adds the columns only)"
       for column in ("storage_checksum", "parity_dirty")},
    ("stars", "cluster_id"): "read when a star's cluster is shown (DB.61 adds the column only)",
    **{("stars", column): "stored by GEN.1162; the page and the API line for it follow" for column in ("density_g_cm3", "binding_energy_j")},
    **{("sectors", column): "read by the rebuild of a density override (DB.60 adds the columns only)"
       for column in ("density_multiplier_used", "override_id")},
    ("sectors", "leaf_digest"): "read by the fingerprint tree (GEN.305)",
    ("sectors", "content_leaf"): "read by fingerprint_tree.store_residents, which joins it to the rogues filed in the sector (TEST.602)",
    ("sectors", "run_id"): "read in a query by the version check, not by a loader (DB.16)",
    # GEN.764: the stage epochs are read by `galaxy/epoch_record.py` and `bring_to_epoch`, not by a page's loader.
    **{("scatter_epochs", column): "read by galaxy/epoch_record (GEN.764)" for column in
       ("kind", "generator_epoch", "run_id", "recorded_at")},
    ("species", "generator_epoch"): "read by galaxy/epoch_record (GEN.764)",
    # VIEW.25: the ledger of the sky tiers is read by `db/sky_tier_ledger.read` and the charting step, not by a page's loader.
    **{("sky_tier_draws", column): "read by db/sky_tier_ledger (VIEW.25)" for column in
       ("id", "kind", "band_low", "band_high", "center_x_pc", "center_y_pc", "center_z_pc", "radius_pc", "limit_mag", "stars", "seconds", "generator_epoch", "batches_done", "complete", "drawn_at", "part_index", "part_count")},
    ("galaxy_shape", "id"): "singleton key", ("galaxy_shape", "bright_star_seed"): "only to repeat a scatter",
    ("galaxy_shape", "phenomenon_scatter_seed"): "only to repeat a scatter",
    ("galaxy_shape", "phenomenon_min_mass_solar"): "read by a sector fill, not a loader",
    ("facilities", "galactic_radius_pc"): "an index column; pages place a facility by its center",
    ("facilities", "cell_key"): "an index column MySQL fills; the region query reads it (NAV.43)",
    **{("star_systems", column): "the point a system sits at in the galaxy frame; the region query and the orbit update read it"
       for column in ("cell_key", "galaxy_x_pc", "galaxy_y_pc", "galaxy_z_pc")},
    # GEN.106: the orbit update's own clock, read only by planetgen.cli.orbits.
    **{(table, column): "the orbit update's clock" for table, column in (
        ("star_systems", "epoch_unix"), ("star_systems", "next_update_due"),
        ("facilities", "epoch_unix"), ("facilities", "next_update_due"))},
    ("moon_reflection_spectrum", "spectrum_type"): CHANCE, ("moon_reflection_spectrum", "value"): CHANCE,
    **{(table, "layer_index"): "sort key" for table in ("planet_interior_layers", "moon_interior_layers")},
    # No moon of this small galaxy is a giant (DB.89): its layers are read only when one is.
    **{("moon_interior_layers", column): CHANCE for column in (
        "kind", "state", "top_pressure_gpa", "bottom_pressure_gpa", "mass_earth", "top_radius_fraction", "bottom_radius_fraction",
        "hydrogen", "helium", "iron", "rock", "water_liquid", "ice_x", "nh3_ice", "ch4_ice")},
    ("planet_reflection_spectrum", "spectrum_type"): CHANCE, ("planet_reflection_spectrum", "value"): CHANCE,
    **{(table, stamp): "row timestamps (the Galaxy Map's change feed reads modified_at in bulk)"
       for table in ("star_systems", "facilities") for stamp in ("created_at", "modified_at")},
    ("polities", "created_at"): "row timestamp", ("species", "created_at"): "row timestamp",
    # DB.6: what made the galaxy and its runs, for a rebuild (OPS.12) and the update history (OPS.13). The
    # galaxy's own record is read back by the version check (ADM.50), so it is not listed here.
    # PERF.11: galaxy-wide stats, read by `store.galaxy_density_ratio`, not by an object loader.
    ("galaxy_shape", "density_ratio_avg"): "density stats (PERF.11)",
    ("galaxy_shape", "density_ratio_samples"): "density stats (PERF.11)",
    **{("generation_runs", column): "run history (DB.6)" for column in
       ("id", "command", "run_seed", "galaxy_seed", "started_at", "finished_at", "outcome")},
    # DB.55 and DB.53 columns nothing loads yet (the gravity sum, GEN.109 and the DB.53 chain read them).
    ("facilities", "mass_kg"): "read by the gravity sum (GEN.294 chain)",
    **{("sectors", column): "read by GEN.109" for column in ("max_mass_id", "max_mass_kg")},
    **{("stars", column): "read by the DB.53 chain" for column in ("epoch_unix",)},
    **{("stars", column): CHANCE for column in ("parent_node_id", "slot")},    # read back for a system of 3 stars or more
    # DB.73: the link is stored for the readers of 8.4 (the unified object); a system loader rebuilds the tree from parent_node_id.
    **{("stars", column): "stored for the parent-link readers (DB.73)" for column in ("parent_type", "parent_id")},
    # GEN.329: read back only for a system saved as a runaway, which this galaxy may not hold.
    ("stars", "flags"): CHANCE,
}
"""`(table, column)` the loaders and detail endpoints don't read, with why."""


def _client(config):
    from planetgen.web.app import create_app
    from planetgen.api.config import Config

    class TestConfig(Config):
        MYSQL_CONFIG = config
        WRITE_MYSQL_CONFIG = config
        CONTROL_MYSQL_CONFIG = config
        RATELIMIT_ENABLED = False

    app = create_app(TestConfig)
    app.testing = True
    return app.test_client()


def _content_columns(conn):
    rows = conn.execute(
        "SELECT c.TABLE_NAME AS t, c.COLUMN_NAME AS c FROM information_schema.COLUMNS c"
        " JOIN information_schema.TABLES t ON t.TABLE_SCHEMA = c.TABLE_SCHEMA AND t.TABLE_NAME = c.TABLE_NAME"
        " WHERE c.TABLE_SCHEMA = DATABASE() AND t.TABLE_TYPE = 'BASE TABLE'"
        " ORDER BY c.TABLE_NAME, c.ORDINAL_POSITION"
    ).fetchall()
    return [(row["t"], row["c"]) for row in rows if row["t"] not in BOOKKEEPING_TABLES]


def test_every_column_is_written(rich_galaxy):
    conn = store.get_connection(rich_galaxy)
    try:
        always_null = [
            (table, column) for table, column in _content_columns(conn)
            if conn.execute(f"SELECT 1 FROM `{table}` WHERE `{column}` IS NOT NULL LIMIT 1").fetchone() is None
        ]
    finally:
        conn.close()
    unexpected = sorted(set(always_null) - set(NULL_IN_THIS_GALAXY))
    assert not unexpected, f"NULL in every row (never written?): {unexpected}"
    stale = sorted(key for key, why in NULL_IN_THIS_GALAXY.items() if why != CHANCE and key not in always_null)
    assert not stale, f"written after all; drop from NULL_IN_THIS_GALAXY: {stale}"


def test_every_column_is_read_back(rich_galaxy, monkeypatch):
    client = _client(rich_galaxy)
    conn = store.get_connection(rich_galaxy)
    try:
        def ids(table):
            return [row["id"] for row in conn.execute(f"SELECT id FROM {table} ORDER BY id").fetchall()]

        from planetgen.db import query

        with tracking_reads(monkeypatch) as reads:
            pages = [f"/api/sectors/{pid('sector', i, conn)}" for i in ids("sectors")]
            pages += [f"/api/systems/{pid('system', i, conn)}{part}" for i in ids("star_systems")
                      for part in ("", "/owner", "/facilities")]
            pages += [f"/api/phenomena/{label}/{pid(label, i, conn)}" for table, label, *_ in query._PHENOMENON_TABLES
                      for i in ids(table)]
            pages += [f"/api/nebulae/{pid('nebula', i, conn)}/volume" for i in ids("nebulae")]
            pages += [f"/api/facilities/{pid('facility', i, conn)}" for i in ids("facilities")]
            pages += [f"/api/species/{i}" for i in ids("species")]
            pages += [f"/api/polities/{i}" for i in ids("polities")]
            pages += ["/api/galaxy/shape", "/api/population", "/api/territories"]
            for page in pages:
                assert client.get(page).status_code == 200, page
            for sector_id in ids("sectors"):
                store.load_sector(conn, sector_id)
            for system_id in ids("star_systems"):
                store.load_star_system(conn, system_id)
            columns = _content_columns(conn)
            read = columns_read(reads, {table for table, _column in columns})
    finally:
        conn.close()
    unread = sorted((table, column) for table, column in columns if column not in read[table])
    unexpected = sorted(set(unread) - set(NEVER_READ))
    assert not unexpected, f"never read back: {unexpected}"
    stale = sorted(key for key, why in NEVER_READ.items() if why != CHANCE and key not in unread)
    assert not stale, f"read after all; drop from NEVER_READ: {stale}"
