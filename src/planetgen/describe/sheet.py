# planetgen/describe/sheet.py

"""
The property sheet (UX.168): one registry of the stored properties each kind of body shows on its own page and
through `GET /api/objects/<ref>/sheet`, so the website, the API and the tests read one list.

A `PropertySpec` is a stored column, its label, the group it sits in and how it is shown. A star, planet, moon, belt,
comet or standalone phenomenon (UX.175) has an ordered tuple of them in `SPECS`. Every value goes through the site's one unit formatter: a
quantity with a ladder (a length, a mass, a time, a temperature, a pressure, a speed, a power, a gravity, a flux) is a
Document quantity (`describe.model.qty`), so the page shows it in the reader's unit system exactly as the description
does; any other number is written with its stored unit's symbol, never as a bare float. A column with no stored value
is a row that says "not stored", so an empty section means no data and not a bug.

The registry is held complete by `tests/test_property_sheet.py`: every column of a kind's table is either in `SPECS`
or in `NOT_SHOWN` with the reason, so a column a later change adds cannot be forgotten. A numeric column also has its
unit in `db/column_units.py`, and the unit decides how the sheet shows it.

Reads only: no generation code and no description text is touched.
"""

import dataclasses

from planetgen import tuning
from planetgen.datasets import fetch
from planetgen.db import column_units, models
from planetgen.describe import clock_rows, day_rows, deck_rows, heavy_rows, influx_row, model, sky_size_rows
from planetgen.describe.quantity import inline_text
from planetgen.describe.sheet_sources import source_of
from planetgen.galaxy import object_uid, scales
from planetgen.physics import (adaptation_traits, planet_classes, agb_carbon, belt_history, binding_energy, chemically_peculiar, magnetic_geometry, compaction, constants, daylight, gases, habitability_world, hydrosphere, isotope_record, latitude_bands, life_classes, nebula_columns, outside_hours, phosphorus_budget, planet_type, regional_temperature, roundness, spin,
                               life_classes, stellar_abundances, stellar_composition, sulfur_cloud_set, surface_composition, surface_liquid_world, trojans, unit_registry, units, variability, water_layer, white_dwarf_core)
from planetgen.population import facility_ratings
from planetgen.util.format import format_number, scientific_text

TABLES = {"star": "stars", "planet": "planets", "moon": "moons", "belt": "asteroid_belts", "comet": "comets",
          "nebula": "nebulae", "asteroid_field": "asteroid_fields", "black_hole": "black_holes",
          "neutron_star": "neutron_stars", "supernova_remnant": "supernova_remnants", "rogue_planet": "rogue_planets",
          "interstellar_comet": "interstellar_comets", "quasar": "quasars", "facility": "facilities",
          "globular_cluster": "galaxy_containers", "superbubble": "galaxy_containers"}
"""dict: The table each kind of the sheet is stored in: a body of a system, a phenomenon (UX.175), a facility (UX.183)
or a galaxy container (UX.184; a cluster and a superbubble share a table)."""

GROUPS = {
    "identity": "Identity", "orbit": "Orbit", "physical": "Physical", "rotation": "Rotation",
    "composition": "Composition", "atmosphere": "Atmosphere", "climate": "Climate", "water": "Water",
    "magnetism": "Magnetic field", "radiation": "Radiation", "habitability": "Habitability", "life": "Life",
    "zones": "Zones and limits", "stellar": "Stellar activity", "galactic": "Galactic orbit", "disk": "Disk",
    "radiogenic": "Radiogenic heat", "gas": "Gas and light", "dust": "Dust", "compact": "Compact object", "activity": "Activity",
    "ratings": "Ratings",
}
"""dict: Every group key of a sheet and its heading, in the order the page shows them."""

SHOW_GROUPS = frozenset({"identity", "habitability", "life", "ratings"})
"""frozenset: The groups whose rows are listed on a page even when the value is none or 0 (UX.188): a world with no life
or a facility with no ratings set is itself the answer."""

_PLANET_ABSENT = frozenset({
    "atmospheric_pressure_pa", "outside_hours_day", "hydrosphere", "ocean_fraction", "water_mass_fraction",
    "dipole_class", "magnetic_moment_a_m2",
})
"""frozenset: The row keys of a planet or a moon that `SHOW_WHEN_ABSENT` lists: its air, the hours a person can be outside in a day, its water and its magnetic field."""

SHOW_WHEN_ABSENT = {
    "planet": _PLANET_ABSENT, "moon": _PLANET_ABSENT,
    "star": frozenset({"flare_n33_per_yr", "lethal_event_rate_per_gyr"}),
}
"""dict: For each kind, the row keys a page lists even when the value is none or 0, because the absence matters to a
captain (no air, no magnetic field, a quiet star); every other row is left out of a page when it holds nothing. The
API sheet always returns every row and says which are `absent` and which are `show_absent`."""

GLANCE = {
    "planet": ("planet_class", "zone", "surface_temperature_k", "flux_variation", "atmospheric_pressure_pa", "gravity_g",
               "surface_dose_msv_yr", "outside_hours_day", "rotation_period_hours", "daylight_hours", "day_share_equator", "distance_km", "period_years"),
    "moon": ("planet_class", "zone", "surface_temperature_k", "flux_variation", "atmospheric_pressure_pa", "gravity_g",
             "surface_dose_msv_yr", "outside_hours_day", "rotation_period_hours", "daylight_hours", "day_share_equator", "distance_km", "period_years"),
    "star": ("role", "star_type", "yerkes_class", "state", "mass_kg", "luminosity_w", "temperature_k",
             "habitable_zone_inner_km", "habitable_zone_outer_km", "snow_line_km", "flare_n33_per_yr",
             "lethal_event_rate_per_gyr", "heliosphere_radius_km", "system_perimeter_km"),
    "black_hole": ("mass_class", "mass_solar", "event_horizon_radius_km", "spin", "has_accretion_disk", "luminosity_w"),
    "neutron_star": ("pulsar_type", "mass_solar", "radius_km", "magnetic_field_gauss", "spin_period_ms"),
    "nebula": ("nebula_class", "nebula_type", "radius_ly", "mass_kg", "temperature_k", "density_cm3",
               "mass_fraction_h", "mass_fraction_he", "mass_fraction_z", "dust_to_gas"),
    "supernova_remnant": ("remnant_class", "age_years", "radius_ly", "compact_remnant_kind", "temperature_k",
                          "mass_fraction_h", "mass_fraction_he", "mass_fraction_z", "dust_to_gas"),
    "rogue_planet": ("planet_class", "mass_kg", "radius_km", "surface_temperature_k", "surface_pressure_pa",
                     "has_liquid_water"),
    "asteroid_field": ("field_class", "radius_ly", "density", "mass_kg", "composition_summary"),
    "interstellar_comet": ("is_active", "nucleus_diameter_km", "velocity_kms", "composition_summary"),
    "quasar": ("luminosity_w", "black_hole_mass_solar", "jet_length_ly", "is_radio_loud", "event_horizon_radius_km"),
    "belt": ("distance_km", "density", "mass_kg", "composition_summary"),
    "comet": ("orbit_type", "is_active", "nucleus_diameter_km", "perihelion_distance_km", "orbital_period_years",
              "composition_summary"),
    "facility": ("kind", "placement", "host_type", "affiliation_name", "rating_crime", "rating_housing",
                 "rating_resources", "rating_maintenance", "rating_health"),
    "globular_cluster": ("extent_pc",),
    "superbubble": ("extent_pc",),
}
"""dict: For each kind, the row keys of its "At a glance" panel (UX.188), in a captain's order: what it is, can I
survive there, how long is a day and how far is it. Each is a row of the same sheet."""

SWING_FLAG_MIN = 0.75
"""float: The peak-to-peak swing of a body's starlight (`flux_variation`, about 4 times its orbit's eccentricity) from which the "At a glance"
panel flags it as very high (GEN.1135, which retired Class Q: a class that was only an orbit). 4 percent of bodies; 0.5 would flag 12 percent and the
old class line of 0.25 would flag 36 percent. A default until Boss gives a line."""

SWING_FLAG_LABEL = "Seasonal swing of starlight"
"""str: What the panel calls the flag row (the sheet's own row for the number is "Seasonal variation of that energy, peak to peak")."""

NOT_STORED = "not stored"
"""str: What a row with no stored value says."""

REGISTRY_QUANTITIES = {
    "length": "length", "mass": "mass", "duration": "time", "temperature": "temperature", "pressure": "pressure",
    "speed": "speed", "delta_temperature": "temperature difference", "fraction": "fraction", "power": "power", "acceleration": "gravity", "flux": "flux", "ratio": "ratio",
    "dose_rate": "dose rate", "magnetic_field": "magnetic field",
}
"""dict: A unit registry kind, to the Document quantity kind that shows it with its ladder. Any other kind is written
as a number and the unit's symbol."""

RATE_UNITS = ("1/yr", "1/Gy")
"""tuple: The column units of how often something happens; they go on the rate ladder (UX.304). Another frequency, such as the photons a second of a nebula, stays a plain number."""

TEXT, FLAG, TIER, RATING, LIMIT, AUTO = "text", "flag", "tier", "rating", "limit", "auto"
"""str: How a column is shown besides a ladder quantity: as stored text, as Yes or No, as a PHI-6 colour, as a facility
rating (1 Green to 3 Red, `population/facility_ratings.py`), as what limits the hours a person can be outside (`LIMIT`, GEN.768), or from
its unit (`AUTO`)."""


@dataclasses.dataclass(frozen=True)
class PropertySpec:
    """
    One row of a sheet.

    Attributes:
        key (str): The stable name of the row in the API; the column's own name.
        label (str): What the page calls it.
        group (str): A key of `GROUPS`.
        quantity (str): `AUTO` (from the column's unit), `TEXT`, `FLAG`, `TIER`, or a Document quantity kind that
            overrides the unit's own (`radius` for a body's radius, `luminosity` with its ratio to the Sun).
        column (str): The stored column the value is read from.
        solar (bool): The row also carries its ratio to the Sun (a star's mass and luminosity).
    """

    key: str
    label: str
    group: str
    quantity: str = AUTO
    column: str = ""
    solar: bool = False

    def stored_column(self):
        """The column the value comes from."""
        return self.column or self.key


def _rows(group, *rows):
    """The specs of one group: each row is `(column, label)`, `(column, label, quantity)` or with `solar` as a fourth
    item."""
    return tuple(PropertySpec(row[0], row[1], group, row[2] if len(row) > 2 else AUTO, solar=len(row) > 3 and row[3])
                 for row in rows)


_STAR = (
    *_rows("identity", ("role", "Role", TEXT), ("star_type", "Spectral type", TEXT),
           ("yerkes_class", "Luminosity class", TEXT), ("state", "State", TEXT)),
    *_rows("physical", ("mass_kg", "Mass", AUTO, True), ("radius_km", "Radius", "radius"),
           ("temperature_k", "Temperature"), ("luminosity_w", "Luminosity", "luminosity", True),
           ("age_gy", "Age"), ("lifespan_gy", "Main-sequence lifetime"), ("metallicity_fe_h", "Metallicity [Fe/H]"),
           ("decay_age_yr", "Age since it stopped burning"), ("density_g_cm3", "Mean density"),
           ("binding_energy_j", "Binding energy"),
           ("nuclear_arrival_age_gy", "Age it reaches hydrogen burning")),
    *_rows("zones", ("habitable_zone_inner_km", "Habitable zone, inner edge"),
           ("habitable_zone_outer_km", "Habitable zone, outer edge"), ("snow_line_km", "Snow line"),
           ("heliosphere_radius_km", "Heliosphere radius"), ("system_perimeter_km", "System perimeter"),
           ("wide_binary_a_crit_km", "Widest stable orbit around a pair")),
    *_rows("rotation", ("rotation_period_hours", "Rotation period"), ("axial_tilt_deg", "Axial tilt")),
    *_rows("stellar", ("log_lx_lbol", "X-ray to bolometric luminosity, log"), ("l_xuv_w", "X-ray and ultraviolet power"),
           ("xuv_saturated", "X-ray output saturated", FLAG), ("xuv_fluence_j", "X-ray and ultraviolet energy emitted"),
           ("uv_c_share", "UV-C power against its blackbody's"),
           ("flare_n33_per_yr", "Large flares a year"), ("flare_alpha", "Flare size distribution slope"),
           ("lethal_event_rate_per_gyr", "Lethal events per billion years"),
           ("surface_dipole_field_gauss", "Polar field of the dipole")),
    *_rows("galactic", ("galactic_orbital_period_gy", "Galactic orbital period"),
           ("galactic_orbital_phase_deg", "Galactic orbital phase")),
    *_rows("disk", ("disk_kind", "Kind", TEXT), ("disk_mass_solar", "Mass"), ("disk_inner_au", "Inner edge"),
           ("disk_outer_au", "Outer edge")),
    *_rows("orbit", ("offset_x_au", "Offset from the system's center, x"), ("offset_y_au", "Offset, y"),
           ("offset_z_au", "Offset, z")),
)
"""tuple: The specs of a star's sheet."""

_BODY_GROUPS = (
    *_rows("identity", ("planet_class", "Class", TEXT), ("class_variant", "Class variant (the digit of the class code; 0 is the ideal of the class, 9 a world limited by its gravity or air amount)"),
           ("class_match", "Class match (how well the class fits the body; 0 when no class fits it and this is the nearest)"),
           ("runner_up_class", "Runner-up class", TEXT), ("runner_up_match", "Runner-up class match"),
           ("class_fudge_values", "Values fudged to fit the class (the quantities the class needed moved, comma separated; the temperatures as temperature_k; empty for a full fit)", TEXT),
           ("class_fudge_amount", "Class fudge (the total move of those values in widths of the fudge table; 0 for a full fit, about 1 for the edge of fitting)"),
           ("planet_type", "Body type (terrestrial, transitional, super-puff or gas, by the share of its mass that is a hydrogen-helium envelope; a super-puff is a transitional planet under 0.1 g/cc in the period range of the Kepler super-puffs)", TEXT), ("zone", "Zone", TEXT)),
    *_rows("orbit", ("distance_km", "Distance from its star"), ("period_years", "Orbital period"),
           ("orbital_speed_kms", "Orbital speed"), ("eccentricity", "Eccentricity"), ("orbital_inclination_deg", "Inclination"),
           ("orbital_ascending_node_deg", "Longitude of the ascending node"), ("hill_radius_km", "Hill radius"),
           ("min_orbit_distance_km", "Closest stable orbit for a moon"), ("dynamical_state", "Dynamical state", TEXT),
           ("habitable_zone_inner_km", "Habitable zone, inner edge"),
           ("habitable_zone_outer_km", "Habitable zone, outer edge"),
           ("moon_origin", "How a moon came to orbit its planet", TEXT)),
    *_rows("disk", ("moon_disk_lifetime_myr", "Moon-forming disk lifetime"),
           ("moon_disk_alpha_over_f", "Moon-forming disk turbulence over infall (alpha/f)"),
           ("moon_disk_f_inf", "Moon-forming disk ice fraction far past its ice line"),
           ("moon_disk_ice_line_km", "Moon-forming disk ice line")),
    *_rows("physical", ("radius_km", "Radius", "radius"), ("mass_kg", "Mass"), ("volume_km3", "Volume"),
           ("density_g_cm3", "Density"), ("gravity_g", "Surface gravity"),
           ("roundness_ratio", "Roundness ratio (radius over the radius at which its own weight beats its strength; 1 or more is round)"),
           ("yield_strength_pa", "Strength of its material"), ("binding_energy_j", "Binding energy")),
    *_rows("rotation", ("rotation_period_hours", "Rotation period"), ("axial_tilt_deg", "Axial tilt"),
           ("obliquity_min_deg", "Lowest tilt over the star's age"), ("obliquity_max_deg", "Highest tilt over the star's age"),
           ("outside_hours", "Hours a person can work outside per year (dose limit)"),
           ("outside_hours_day", "Hours a person can be outside in a day"), ("outside_hours_limit", "What limits those hours", LIMIT),
           ("solar_day_hours", "Length of the solar day"),
           ("day_night_state", "State of its day and night", TEXT), ("days_per_year", "Solar days in one year"),
           ("night_hours", "Hours of night in a solar day, equator"),
           ("daylight_hours", "Hours of daylight at the equator"), ("day_share_equator", "Share of the time the star is up, equator"),
           ("day_share_mean", "Share of the time the star is up, whole surface"),
           ("parent_shadow_share", "Share of the time in the planet's shadow"),
           ("polar_circle_deg", "Latitude of the polar circle")),
    *_rows("composition", ("mantle_redox", "Mantle oxidation", TEXT), ("mantle_delta_iw", "Mantle oxidation, log below iron-wüstite"),
           ("phosphorus", "Phosphorus supply", TEXT), ("ocean_phosphate_umol_l", "Ocean phosphate"),
           ("crust_p2o5_wt", "Crust P2O5"), ("crust_apatite_share", "Crust phosphorus in apatite"), ("crust_merrillite_share", "Crust phosphorus in merrillite"),
           ("crust_schreibersite_share", "Crust phosphorus in schreibersite"), ("crust_thickness_km", "Crust thickness"), ("craton_fraction", "Share of the crust that is old craton"),
           ("crust_sulfur_index", "Sulfur the crust offers a rising magma"), ("born_beyond_snow_line", "Formed beyond the snow line", FLAG),
           ("metal_mass_fraction", "Metal (iron) mass fraction"), ("rock_mass_fraction", "Rock mass fraction"),
           ("ice_mass_fraction", "Ice mass fraction"), ("ice_co2_mass_fraction", "Carbon dioxide ice mass fraction"),
           ("ice_ch4_mass_fraction", "Methane ice mass fraction"), ("ice_nh3_mass_fraction", "Ammonia ice mass fraction"),
           ("ice_n2_mass_fraction", "Nitrogen ice mass fraction"), ("ice_so2_mass_fraction", "Sulfur dioxide ice mass fraction"),
           ("ice_co_mass_fraction", "Carbon monoxide ice mass fraction"), ("ice_hcn_mass_fraction", "Hydrogen cyanide ice mass fraction"),
           ("ice_other_mass_fraction", "Other ices mass fraction"), ("envelope_mass_fraction", "Gas envelope mass fraction"),
           ("envelope_helium_fraction", "Helium share of the envelope"), ("envelope_z_fraction", "Heavy-element share of the envelope"),
           ("rock_feo_fraction", "Iron oxide share of the rock"), ("rock_al2o3_fraction", "Alumina share of the rock"),
           ("rock_mg_si_ratio", "Magnesium to silicon ratio of the rock"),
           ("rock_na2o_fraction", "Sodium oxide share of the rock"), ("rock_k2o_fraction", "Potassium oxide share of the rock"),
           ("rock_tio2_fraction", "Titanium dioxide share of the rock"), ("rock_cr2o3_fraction", "Chromium oxide share of the rock"),
           ("rock_mno_fraction", "Manganese oxide share of the rock"), ("rock_nio_fraction", "Nickel oxide share of the rock"),
           ("rock_p2o5_fraction", "Phosphorus oxide share of the rock"), ("porosity", "Porosity"),
           ("core_ni_fraction", "Core: nickel share"), ("core_s_fraction", "Core: sulfur share"), ("core_si_fraction", "Core: silicon share"),
           ("core_o_fraction", "Core: oxygen share"), ("core_c_fraction", "Core: carbon share"), ("core_h_fraction", "Core: hydrogen share"),
           ("core_light_fraction", "Core: light elements together"),
           ("carbon_rock", "Carbon-rich rock", FLAG),
           ("ground_type", "Ground type with the largest share", TEXT), ("ground_grain", "Ground grain", TEXT),
           ("ground_ocean_fraction", "Ground share: ocean"), ("ground_ice_fraction", "Ground share: ice"),
           ("ground_ultramafic_fraction", "Ground share: ultramafic rock"), ("ground_anorthositic_fraction", "Ground share: anorthositic rock"),
           ("ground_basaltic_fraction", "Ground share: basalt"), ("ground_felsic_fraction", "Ground share: granitoid rock"),
           ("ground_intermediate_fraction", "Ground share: intermediate rock"), ("ground_clay_fraction", "Ground share: clay"),
           ("ground_oxidized_fraction", "Ground share: iron-oxidized ground"), ("ground_metal_fraction", "Ground share: metal"),
           ("ground_carbon_fraction", "Ground share: carbon"), ("ground_evaporite_fraction", "Ground share: evaporite salts"),
           ("ground_sulfur_fraction", "Ground share: sulfur")),
    *_rows("atmosphere", ("atmospheric_pressure_pa", "Surface pressure"), ("atm_density", "Air density"),
           ("atm_molar_density", "Mean molar mass of the air"), ("scale_height_km", "Scale height"),
           ("tau_haze", "Haze optical depth"), ("tau_dust", "Dust optical depth"), ("tau_cloud", "Cloud optical depth"),
           ("cloud_cover", "Cloud cover"), ("cloud_chemistry", "Sulfur-cloud chemistry (the Venus set the air, light and ground allow)", TEXT), ("ozone_column_du", "Ozone column"),
           ("ozone_loss_flag", "Ozone layer lost", FLAG)),
    *_rows("climate", ("bond_albedo", "Bond albedo"), ("greenhouse_factor", "Greenhouse factor"),
           ("climate_heat_flux_w_m2", "Own heat in the surface temperature (interior and tides)"),
           ("surface_temperature_k", "Mean surface temperature"),
           ("temp_mean_swing_k", "Day and night swing, whole surface (hottest to coldest)"),
           ("temp_livable_share", "Livable share of the surface and the year (no suit needed)"), ("temp_livable_area", "Surface livable at least half of the year"),
           ("temp_site_coldest_k", "Best site, coldest hour"), ("temp_site_hottest_k", "Best site, hottest hour"),
           ("temp_coldest_k", "Coldest place and hour anywhere"), ("temp_hottest_k", "Hottest place and hour anywhere"),
           ("energy_flux_w_m2", "Stellar energy received"),
           ("flux_variation", "Seasonal variation of that energy, peak to peak")),
    *_rows("water", ("hydrosphere", "Hydrosphere", TEXT), ("water_mass_fraction", "Water share of the mass"),
           ("relative_humidity", "Relative humidity of the surface air"), ("groundwater", "Groundwater (liquid water underground)", TEXT),
           ("ocean_fraction", "Surface under liquid ocean"), ("ice_cover_fraction", "Surface under ice"), ("land_fraction", "Surface above sea level"),
           ("ocean_depth_km", "Ocean depth"), ("ice_shell_km", "Ice shell thickness"),
           ("surface_liquid", "Surface liquid", TEXT), ("surface_liquid_fraction", "Surface under that liquid"),
           ("surface_liquid_depth_km", "Depth of that liquid"),
           ("surface_liquid_acid_wt", "Sulfuric acid strength (liquid acid)"), ("surface_liquid_acid_layer", "Where the liquid acid is", TEXT),
           ("surface_liquid_ammonia_wt", "Ammonia in the ocean (share of the liquid)"),
           ("surface_liquid_methane_mol", "Methane in the sea (mole fraction)"), ("surface_liquid_ethane_mol", "Ethane in the sea (mole fraction)"),
           ("surface_liquid_nitrogen_mol", "Nitrogen in the sea (mole fraction)"), ("surface_liquid_salt_wt", "Salt of the water sea (as sodium chloride, share of the liquid)"),
           ("surface_liquid_2", "Second surface liquid", TEXT), ("surface_liquid_2_fraction", "Surface under the second liquid"),
           ("hp_ice_km", "High-pressure ice thickness"), ("ocean_class", "Ocean chemistry", TEXT),
           ("ocean_ph", "Ocean pH"), ("water_activity", "Water activity"),
           ("water_base_pressure_pa", "Pressure at the bottom of the water layer"),
           ("ocean_liquid", "Ocean liquid", TEXT),
           ("tide_range_spring_m", "Open-ocean spring tide range (equilibrium value; a coast can differ many times)"),
           ("tide_range_neap_m", "Open-ocean neap tide range (equilibrium value)"),
           ("tidal_flux_w_m2", "Tidal heat flow"), ("aquifer_depth_km", "Depth to underground water"),
           ("aquifer_thickness_km", "Thickness of the underground water")),
    *_rows("magnetism", ("dipole_class", "Dipole field", TEXT), ("magnetic_moment_a_m2", "Magnetic moment"),
           ("dipole_tilt_deg", "Dipole tilt from the spin axis"), ("dipole_offset_class", "Dipole centering", TEXT),
           ("induced_moment_a_m2", "Induced magnetic moment"), ("magnetopause_rp", "Magnetopause distance")),
    *_rows("radiation", ("surface_dose_msv_yr", "Surface dose"), ("dose_gcr_msv_yr", "Dose from cosmic rays"),
           ("dose_sep_msv_yr", "Dose from stellar particles"), ("dose_ground_msv_yr", "Dose from the ground"),
           ("dose_belt_msv_yr", "Dose from the parent planet's radiation belts"),
           ("dose_helio_mult", "Cosmic-ray boost from a squeezed heliosphere"), ("xuv_flux_earth", "X-ray and ultraviolet flux"),
           ("xuv_exposure_index", "X-ray and ultraviolet exposure index"),
           ("flare_irradiation_index", "Flare irradiation index"), ("uv_surface_index", "Surface ultraviolet index"),
           ("shelter_column_g_cm2", "Shelter column")),
    *_rows("habitability", ("phi4", "Habitability score (PHI-6)"), ("phi4_pressure", "Pressure score"),
           ("phi4_temperature", "Temperature score"), ("phi4_air", "Air score"), ("phi4_water", "Water score"),
           ("phi4_suitability", "Suitability score"), ("phi4_radiation", "Radiation score"),
           ("tier_pressure", "Pressure rating", TIER), ("tier_temperature", "Temperature rating", TIER),
           ("tier_air", "Air rating", TIER), ("tier_water", "Water rating", TIER),
           ("tier_suitability", "Suitability rating", TIER), ("tier_radiation", "Radiation rating", TIER)),
    *_rows("life", ("life_class", "Life class number", TEXT), ("life_class_variant", "Life class letter", TEXT),
           ("life_class_best", "Best-supported life class", TEXT), ("life_class_best_score", "Best-supported class score"),
           ("life_animal_grade", "Animal grade"), ("life_complexity", "Complexity index"), ("life_traits", "Adapted to", TEXT), ("evolutionary_pace", "Evolutionary pace", TEXT), ("life_stage", "Life stage", TEXT),
           ("life_milestone_age_gyr", "Age of that stage"), ("life_system_age_gyr", "Age of the system when it was written"),
           ("life_age_abiogenesis_gyr", "Age of abiogenesis"), ("life_age_first_producers_gyr", "Age of first producers"),
           ("life_age_complex_cells_gyr", "Age of complex cells"), ("life_age_multicellularity_gyr", "Age of multicellularity"),
           ("life_age_technological_civilization_gyr", "Age of technological civilization"),
           ("life_microbial", "Microbial life score"), ("life_flora", "Flora score"), ("life_fauna", "Fauna score"),
           ("life_sentient", "Sentient life score"),
           ("l_solv", "Solvent suitability"), ("l_chem", "Chemistry suitability"), ("l_ener", "Energy suitability"),
           ("l_rad", "Radiation tolerance")),
    *_rows("radiogenic", ("c_k0_ppm", "Potassium at formation"), ("c_th0_ppm", "Thorium at formation"),
           ("c_u0_ppm", "Uranium at formation"), ("al26_ratio", "Aluminum-26 at formation"), ("urey_ratio", "Share of the interior heat that is radiogenic (Urey ratio)"),
           ("internal_heat_flux_w_m2", "Heat flowing out of the interior"), ("mantle_eta0_pa_s", "Mantle viscosity prefactor"),
           ("mantle_activation_kj_mol", "Mantle viscosity activation energy"), ("lid_regime", "Tectonic regime", TEXT)),
    *_rows("composition", ("interior_kind", "Kind of interior", TEXT), ("core_mass_earth", "Compact core mass"),
           ("dilute_core_mass_earth", "Dilute core mass"), ("metallization_pressure_gpa", "Pressure where hydrogen turns metallic"),
           ("helium_depletion", "Helium left in the molecular envelope, against its natal share"), ("has_helium_shell", "Helium-rich shell", FLAG)),
    *_rows("composition", ("ring_kind", "Kind of ring system", TEXT), ("ring_origin", "Where the ring came from", TEXT),
           ("ring_inner_km", "Ring inner edge"), ("ring_outer_km", "Ring outer edge"), ("ring_mass_kg", "Ring mass"),
           ("ring_optical_depth", "Ring optical depth"), ("ring_ice_fraction", "Ring ice share"), ("ring_age_yr", "Ring age")),
)
"""tuple: The specs a planet and a moon share. A group may be named more than once (`composition` is, three times): a sheet lists the rows of a group in the order they stand here, whichever block they
come from. A rogue planet takes the rows its own table also holds (`_rogue_rows`)."""

_PLANET = _MOON = _BODY_GROUPS
"""tuple: The specs of a planet's sheet and of a moon's: the same rows, of which `APPLIES` names the ones only a planet or only a moon has."""

_BELT = (
    *_rows("identity", ("history_text", "What the star did to it", TEXT)),
    *_rows("orbit", ("distance_km", "Distance from its star"), ("lower_limit_km", "Inner edge"),
           ("upper_limit_km", "Outer edge")),
    *_rows("physical", ("density", "Density", TEXT), ("mass_kg", "Mass"), ("density_g_cm3", "Mean bulk density of its members"), ("largest_body_km", "Largest body", "radius"),
           ("primordial_mass_earth", "Mass it formed with"), ("cleared_mass_earth", "Mass the giants cleared"), ("scattered_mass_earth", "Mass an instability scattered"),
           ("thrown_inward_kg", "Mass its star's mass loss threw inward"),
           ("stirred", "Stirred by a giant", FLAG)),
    *_rows("composition", ("composition_summary", "Composition", TEXT), ("ice_mass_fraction", "Mean ice share of the mass of its members"),
           ("chondrite_group", "Nearest meteorite group", TEXT)),
    *_rows("identity", ("origin_cause", "Formed as", TEXT), ("origin_sentence", "Where it came from", TEXT), ("formation_snow_line_au", "Snow line when it formed")),
)
"""tuple: The specs of a belt's sheet."""

_COMA = _rows("activity", ("water_production_1au_per_s", "Water its coma loses a second at 1 AU lit distance"),
              ("coma_active_area_fraction", "Share of its surface that is active"), ("coma_outflow_1au_kms", "Speed of the gas leaving it at 1 AU lit distance"),
              ("nucleus_albedo", "Bond albedo of its nucleus"))
"""tuple: The rows of the coma, which a comet and an interstellar comet share."""

_COMET = (
    *_rows("identity", ("orbit_type", "Orbit", TEXT), ("period_class", "Period class", TEXT),
           ("is_active", "Active", FLAG)),
    *_rows("orbit", ("perihelion_distance_km", "Closest approach to its star"), ("distance_km", "Distance from its star"),
           ("eccentricity", "Eccentricity"), ("inclination_deg", "Inclination"),
           ("arg_periapsis_deg", "Argument of periapsis"), ("ascending_node_deg", "Longitude of the ascending node"),
           ("mean_anomaly_deg", "Mean anomaly"), ("orbital_period_years", "Orbital period"),
           ("orbital_speed_kms", "Orbital speed"), ("primary_mass_solar", "Mass of the star it orbits")),
    *_rows("physical", ("nucleus_diameter_km", "Nucleus diameter"), ("mass_kg", "Mass"), ("density_g_cm3", "Density"),
           ("roundness_ratio", "Roundness ratio (radius over the radius at which its own weight beats its strength; 1 or more is round)"),
           ("yield_strength_pa", "Strength of its material"), ("binding_energy_j", "Binding energy")),
    *_rows("rotation", ("rotation_period_hours", "Rotation period"), ("axial_tilt_deg", "Axial tilt")),
    *_rows("composition", ("composition_summary", "Composition", TEXT), ("ice_mass_fraction", "Ice share of its mass")),
    *_COMA,
)
"""tuple: The specs of a comet's sheet."""

_GALACTIC_ORBIT = _rows("galactic", ("galactic_orbital_period_gy", "Galactic orbital period"),
                        ("galactic_orbital_phase_deg", "Galactic orbital phase"))
"""tuple: The galactic orbit rows the phenomena share: the period and the phase."""
_DISTANCE = _rows("galactic", ("galactic_radius_pc", "Distance from the galactic center"))
"""tuple: The distance from the galactic center, a row of every phenomenon and of a facility."""

_COMPOSITION_ROWS = (
    *_rows("composition", ("mass_fraction_h", "Hydrogen share of its mass (gas and dust)"), ("mass_fraction_he", "Helium share of its mass (gas and dust)"),
           ("mass_fraction_z", "Heavy-element share of its mass (gas and dust)"),
           ("mass_fraction_c", "Carbon share of its mass (gas and dust)"),
           ("mass_fraction_n", "Nitrogen share of its mass (gas and dust)"),
           ("mass_fraction_o", "Oxygen share of its mass (gas and dust)"),
           ("mass_fraction_ne", "Neon share of its mass (gas and dust)"),
           ("mass_fraction_s", "Sulfur share of its mass (gas and dust)"),
           ("mass_fraction_ar", "Argon share of its mass (gas and dust)"),
           ("mass_fraction_fe", "Iron share of its mass (gas and dust)")),
    *_rows("gas", ("gas_oh_dex", "Oxygen of its gas, relative to the Sun (log)"), ("ionized_share", "Hydrogen that is ionized"), ("atomic_share", "Hydrogen that is atomic"),
           ("molecular_share", "Hydrogen that is molecular"),
           ("abundance_c", "Carbon in the gas, 12 + log(n/nH)"),
           ("abundance_n", "Nitrogen in the gas, 12 + log(n/nH)"),
           ("abundance_o", "Oxygen in the gas, 12 + log(n/nH)"),
           ("abundance_ne", "Neon in the gas, 12 + log(n/nH)"),
           ("abundance_s", "Sulfur in the gas, 12 + log(n/nH)"),
           ("abundance_ar", "Argon in the gas, 12 + log(n/nH)"),
           ("abundance_fe", "Iron in the gas, 12 + log(n/nH)")),
    *_rows("dust", ("dust_to_gas", "Dust mass over gas mass"), ("dust_to_metals", "Dust mass over metal mass"),
           ("grain_amorphous_olivine", "Share of the dust that is amorphous olivine"),
           ("grain_amorphous_pyroxene", "Share of the dust that is amorphous pyroxene"),
           ("grain_crystalline_silicate", "Share of the dust that is crystalline silicate"),
           ("grain_iron", "Share of the dust that is iron"),
           ("grain_amorphous_carbon", "Share of the dust that is amorphous carbon"),
           ("grain_graphite", "Share of the dust that is graphite"),
           ("grain_pah", "Share of the dust that is PAH molecules"),
           ("grain_sic", "Share of the dust that is silicon carbide"),
           ("grain_ice", "Share of the dust that is ice mantles")),
)
"""tuple: The rows of the stored composition (GEN.1268, GEN.1272), the same for a nebula and a remnant; a remnant adds `_REMNANT_PARTS`."""

_REMNANT_PARTS = (
    *_rows("dust", ("progenitor_mass_sol", "Mass of the star that exploded"), ("ejecta_mass_sol", "Mass thrown out by the explosion"),
           ("swept_mass_sol", "Interstellar mass inside the blast wave"),
           ("ejecta_mass_fraction_h", "Hydrogen share of the ejecta"), ("ejecta_mass_fraction_he", "Helium share of the ejecta"),
           ("ejecta_mass_fraction_z", "Heavy-element share of the ejecta"), ("swept_mass_fraction_h", "Hydrogen share of the swept-up gas"),
           ("swept_mass_fraction_he", "Helium share of the swept-up gas"), ("swept_mass_fraction_z", "Heavy-element share of the swept-up gas")),
)
"""tuple: The rows only a supernova remnant adds to `_COMPOSITION_ROWS`: the star that exploded, and the mass and the makeup of what it threw out and of the gas its blast wave swept up."""

_NEBULA = (
    *_rows("identity", ("nebula_class", "Class", TEXT), ("nebula_type", "Type", TEXT),
           ("formation_cause", "Formation", TEXT)),
    *_rows("physical", ("radius_ly", "Radius"), ("mass_kg", "Mass")),
    *_rows("composition", ("composition", "Composition", TEXT), ("dominant_species", "Dominant gas", TEXT),
           ("hosts", "Stars it hosts", TEXT), ("age_myr", "Age of the stars"), ("q_total", "Ionizing photons")),
    *_rows("gas", ("density_cm3", "Density"), ("temperature_k", "Gas temperature"), ("extinction_av", "Extinction")),
    *_rows("dust", ("progenitor_mass_sol", "Mass of the star that made it")),
    *_COMPOSITION_ROWS,
    *_GALACTIC_ORBIT, *_DISTANCE,
)
"""tuple: The specs of a nebula's sheet."""

_ASTEROID_FIELD = (
    *_rows("identity", ("field_class", "Class", TEXT), ("density", "Density", TEXT)),
    *_rows("physical", ("radius_ly", "Radius"), ("mass_kg", "Mass"), ("density_g_cm3", "Mean bulk density of its members"), ("largest_body_kg", "Mass of its largest piece"),
           ("rms_speed_kms", "Speed its pieces spread at"), ("birth_age_yr", "Age"), ("age_gy", "Age of its material"), ("shape", "Made as", TEXT),
           ("origin", "Where it came from", TEXT), ("history", "History", TEXT)),
    *_rows("composition", ("composition_family", "Composition family", TEXT),
           ("composition_summary", "Composition", TEXT), ("ice_mass_fraction", "Mean ice share of the mass of its members"),
           ("chondrite_group", "Nearest meteorite group", TEXT)),
    *_GALACTIC_ORBIT, *_DISTANCE,
)
"""tuple: The specs of an asteroid field's sheet."""

_BLACK_HOLE = (
    *_rows("identity", ("mass_class", "Class", TEXT)),
    *_rows("compact", ("mass_solar", "Mass"), ("event_horizon_radius_km", "Event horizon radius"), ("spin", "Spin"),
           ("has_accretion_disk", "Accretion disk", FLAG), ("temperature_k", "Temperature"),
           ("luminosity_w", "Luminosity"), ("age_gy", "Age"), ("density_g_cm3", "Mean density inside the event horizon"),
           ("binding_energy_j", "Binding energy")),
    *_rows("rotation", ("axial_tilt_deg", "Axial tilt")),
    *_GALACTIC_ORBIT, *_DISTANCE,
)
"""tuple: The specs of the sheet of a black hole stored on its own (the `black_holes` table)."""

_NEUTRON_STAR = (
    *_rows("identity", ("pulsar_type", "Pulsar type", TEXT)),
    *_rows("compact", ("mass_solar", "Mass"), ("radius_km", "Radius"), ("magnetic_field_gauss", "Magnetic field"),
           ("magnetic_inclination_deg", "Magnetic axis tilt from the spin axis"),
           ("surface_temperature_k", "Surface temperature"), ("luminosity_w", "Luminosity"), ("age_gy", "Age"),
           ("density_g_cm3", "Mean density"), ("binding_energy_j", "Binding energy")),
    *_rows("rotation", ("spin_period_ms", "Spin period"), ("axial_tilt_deg", "Axial tilt")),
    *_GALACTIC_ORBIT, *_DISTANCE,
)
"""tuple: The specs of the sheet of a neutron star stored on its own (the `neutron_stars` table)."""

_SUPERNOVA_REMNANT = (
    *_rows("identity", ("remnant_class", "Class", TEXT), ("morphology", "Morphology", TEXT),
           ("progenitor_type", "Progenitor", TEXT), ("compact_remnant_kind", "Compact remnant left behind", TEXT)),
    *_rows("physical", ("age_years", "Age"), ("radius_ly", "Radius"), ("mass_kg", "Mass")),
    *_rows("gas", ("dominant_species", "Dominant gas", TEXT), ("density_cm3", "Density"),
           ("temperature_k", "Gas temperature"), ("extinction_av", "Extinction")),
    *_COMPOSITION_ROWS, *_REMNANT_PARTS,
    *_GALACTIC_ORBIT, *_DISTANCE,
)
"""tuple: The specs of a supernova remnant's sheet."""

_ROGUE_OWN = (
    *_rows("identity", ("planet_type", "Type", TEXT), ("planet_class", "Class", TEXT),
           ("mass_bin", "Mass class", TEXT)),
    *_rows("physical", ("mass_kg", "Mass"), ("radius_km", "Radius", "radius"), ("age_gy", "Age"),
           ("density_g_cm3", "Mean density"),
           ("roundness_ratio", "Roundness ratio (radius over the radius at which its own weight beats its strength; 1 or more is round)"),
           ("yield_strength_pa", "Strength of its material"), ("binding_energy_j", "Binding energy")),
    *_rows("composition", ("composition", "Composition", TEXT)),
    *_rows("climate", ("has_internal_heat", "Geologically active", FLAG),
           ("internal_heat_flux_w_m2", "Internal heat flow"), ("effective_temperature_k", "Effective temperature"),
           ("surface_regime", "Surface", TEXT), ("surface_temperature_k", "Surface temperature"),
           ("surface_pressure_pa", "Surface pressure")),
    *_rows("water", ("has_liquid_water", "Liquid water", FLAG), ("ice_shell_thickness_km", "Ice shell thickness"),
           ("ocean_depth_km", "Ocean depth"), ("hp_ice_km", "High-pressure ice thickness")),
    *_rows("habitability", ("phi4", "Habitability score (PHI-6)"), ("phi4_pressure", "Pressure score"),
           ("phi4_temperature", "Temperature score"), ("phi4_air", "Air score"), ("phi4_water", "Water score"),
           ("phi4_suitability", "Suitability score"), ("phi4_radiation", "Radiation score"),
           ("tier_pressure", "Pressure rating", TIER), ("tier_temperature", "Temperature rating", TIER),
           ("tier_air", "Air rating", TIER), ("tier_water", "Water rating", TIER),
           ("tier_suitability", "Suitability rating", TIER), ("tier_radiation", "Radiation rating", TIER),
           ("energy_flux_w_m2", "Chemical energy from its own heat")),
    *_rows("life", ("life_microbial", "Microbial life score"), ("life_flora", "Flora score"),
           ("life_fauna", "Fauna score"), ("life_sentient", "Sentient life score"),
           ("l_solv", "Solvent suitability"), ("l_chem", "Chemistry suitability"), ("l_ener", "Energy suitability"),
           ("l_rad", "Radiation tolerance")),
    *_rows("radiation", ("shelter_column_g_cm2", "Shelter column")),
    *_rows("composition", ("ring_kind", "Kind of ring system", TEXT), ("ring_origin", "Where the ring came from", TEXT),
           ("ring_inner_km", "Ring inner edge"), ("ring_outer_km", "Ring outer edge"), ("ring_mass_kg", "Ring mass"),
           ("ring_optical_depth", "Ring optical depth"), ("ring_ice_fraction", "Ring ice share"), ("ring_age_yr", "Ring age")),
    *_rows("rotation", ("rotation_period_hours", "Rotation period"), ("axial_tilt_deg", "Axial tilt")),
    *_GALACTIC_ORBIT, *_DISTANCE,
)
"""tuple: A rogue planet's own rows, the ones a free-floating brown dwarf shows too. Where one has the key of a row of `_BODY_GROUPS`, the sheet takes this one (`_rogue_rows`)."""

_ROGUE_ORIGIN = (
    *_rows("identity", ("rogue_note", "Where it came from", TEXT)),
    *_rows("orbit", ("since_ejection_gy", "Time since the system threw it out"),
           ("ejection_delay_gy", "Time from its birth to the throw"), ("ejection_speed_kms", "Speed it left at"),
           ("pair_separation_au", "Distance to its companion"), ("pair_period_yr", "Period round its companion")),
)
"""tuple: The rows of where a rogue planet came from: the note, its ejection from its system and its companion."""


def _rogue_rows():
    """GEN.1111: a rogue planet is built by the planet chain, so its sheet is the body's rows that its table holds, with the rows of its own
    (what a brown dwarf shows, and where it came from) first."""
    columns = models.metadata.tables["rogue_planets"].columns
    own = (*_ROGUE_ORIGIN, *_ROGUE_OWN)
    taken = {spec.key for spec in own}
    return (*own, *(spec for spec in _BODY_GROUPS if spec.key not in taken and spec.stored_column() in columns))


_ROGUE_PLANET = _rogue_rows()
"""tuple: The specs of a rogue planet's sheet."""

_INTERSTELLAR_COMET = (
    *_rows("identity", ("is_active", "Active", FLAG)),
    *_rows("physical", ("nucleus_diameter_km", "Nucleus diameter"), ("mass_kg", "Mass"),
           ("velocity_kms", "Speed"), ("age_gy", "Age of its material"), ("density_g_cm3", "Density"),
           ("roundness_ratio", "Roundness ratio (radius over the radius at which its own weight beats its strength; 1 or more is round)"),
           ("yield_strength_pa", "Strength of its material"), ("binding_energy_j", "Binding energy")),
    *_rows("composition", ("composition_summary", "Composition", TEXT), ("ice_mass_fraction", "Ice share of its mass"),
           ("carbon_chain_depleted", "Depleted in carbon chains (little CN and C2, so no green coma)", FLAG)),
    *_rows("rotation", ("rotation_period_hours", "Rotation period"), ("axial_tilt_deg", "Axial tilt")),
    *_COMA,
    *_GALACTIC_ORBIT, *_DISTANCE,
)
"""tuple: The specs of an interstellar comet's sheet."""

_QUASAR = (
    *_rows("compact", ("black_hole_mass_solar", "Black hole mass"),
           ("event_horizon_radius_km", "Event horizon radius")),
    *_rows("activity", ("luminosity_w", "Luminosity"), ("eddington_ratio", "Share of the Eddington limit"),
           ("accretion_rate_solar_per_year", "Gas swallowed"),
           ("broad_line_region_light_days", "Broad-line region radius"),
           ("is_radio_loud", "Radio-loud", FLAG), ("jet_length_ly", "Jet length"),
           ("active_age_years", "Active for")),
    *_DISTANCE,
)
"""tuple: The specs of a quasar's sheet."""

_FACILITY = (
    *_rows("identity", ("kind", "Kind", TEXT), ("placement", "Placement", TEXT), ("host_type", "Built on", TEXT),
           ("affiliation_name", "Affiliation", TEXT)),
    *_rows("physical", ("mass_kg", "Mass")),
    *_rows("orbit", ("orbit_distance_km", "Orbit distance"), ("orbit_period_years", "Orbital period"),
           ("orbital_speed_kms", "Orbital speed"), ("orbit_phase_deg", "Orbital phase")),
    *_rows("ratings", ("rating_crime", "Crime", RATING), ("rating_housing", "Housing", RATING),
           ("rating_resources", "Resources", RATING), ("rating_maintenance", "Maintenance", RATING),
           ("rating_health", "Health", RATING), ("ratings_source", "Rated by", TEXT), ("ratings_note", "Rating note", TEXT)),
    *_DISTANCE,
)
"""tuple: The specs of a facility's sheet."""

_CONTAINER = (
    *_rows("physical", ("extent_pc", "Radius of its sphere")),
    *_rows("identity", ("shell_index", "Birth shell"), ("band_index", "Birth band"), ("wedge_index", "Birth wedge")),
)
"""tuple: The specs a globular cluster's sheet and a superbubble's share."""

SPECS = {"globular_cluster": _CONTAINER, "superbubble": _CONTAINER, "facility": _FACILITY, "star": _STAR, "planet": _PLANET, "moon": _MOON, "belt": _BELT, "comet": _COMET, "nebula": _NEBULA,
         "asteroid_field": _ASTEROID_FIELD, "black_hole": _BLACK_HOLE, "neutron_star": _NEUTRON_STAR,
         "supernova_remnant": _SUPERNOVA_REMNANT, "rogue_planet": _ROGUE_PLANET,
         "interstellar_comet": _INTERSTELLAR_COMET, "quasar": _QUASAR}
"""dict: Each kind's ordered specs."""

_BOOKKEEPING = {
    "id": "the row key; the Object ID in the header is its public form",
    "uid": "the Object ID, shown in the header",
    "star_system_id": "the system, a link in the Location chain",
    "star_id": "the star it orbits, a link in the Location chain",
    "parent_type": "the parent kind; the Location chain is built from it",
    "parent_id": "the parent, a link in the Location chain",
    "epoch_unix": "the instant the orbit state was last updated; not a property of the body",
    "next_update_due": "when the orbit is next worked out; bookkeeping",
    "min_update_interval_years": "how often the orbit is worked out; bookkeeping",
    "galactic_min_update_interval_years": "how often the galactic orbit is worked out; bookkeeping",
    "name": "the page title",
    "orbital_index": "the order out from the star; the page's neighbors show it",
}
"""dict: Why each bookkeeping column of a system body's table is not a row of its sheet, by column; `_excuse` reads it."""
_VECTORS = "a component of the orbit state vector (position, velocity or spin axis); the Orbit and Rotation rows summarize it"
"""str: Why a component of a state vector is not a row."""
_EQUIPMENT = "a survival equipment level; the Required and Recommended lines of the description say it in words"
"""str: Why a level of the survival equipment is not a row."""


def _excuse(names, reason=None):
    """`{column: reason}` for each name, the reason given or the one `_BOOKKEEPING` holds."""
    return {name: reason or _BOOKKEEPING[name] for name in names}


_PHENOMENON_BOOKKEEPING = {
    "id": "the row key; the Object ID in the header is its public form",
    "uid": "the Object ID, shown in the header",
    "name": "the page title",
    "sector_id": "the sector, a link in the Location chain",
    "star_id": "the star of the system it belongs to, a link in the Location chain",
    "parent_type": "the parent kind; the Location chain is built from it",
    "parent_id": "the parent, a link in the Location chain",
    "inside_nebula_id": "the nebula it lies inside, a link in the Location chain",
    "inside_remnant_id": "the supernova remnant it lies inside, a link in the Location chain",
    "quadrant": "the octant, a badge in the page header",
    "cell_key": "the index cell it is filed under; bookkeeping",
    "created_at": "when the row was written; bookkeeping",
    "modified_at": "when the row last changed; bookkeeping",
    "epoch_unix": "the instant the galactic orbit was last updated; not a property of the object",
    "next_update_due": "when the galactic orbit is next worked out; bookkeeping",
    "galactic_min_update_interval_years": "how often the galactic orbit is worked out; bookkeeping",
    **{f"center_{axis}_pc": "its position in the galaxy frame; the Location block and the maps show it" for axis in "xyz"},
    **{f"velocity_{axis}_kms": "a component of its galactic motion; the galactic orbit rows summarize it" for axis in "xyz"},
    **{f"spin_axis_{axis}": _VECTORS for axis in "xyz"},
}
"""dict: Why each bookkeeping column of a phenomenon's table is not a row of its sheet, by column; `_phenomenon_not_shown` keeps the ones the kind's table holds."""


def _phenomenon_not_shown(kind, **extra):
    """The bookkeeping columns of a phenomenon's table, each with why it is not a row, and the kind's own `extra`."""
    columns = models.metadata.tables[TABLES[kind]].columns
    return {**{name: reason for name, reason in _PHENOMENON_BOOKKEEPING.items() if name in columns}, **extra}


_BODY_NOT_SHOWN = {
    "sky_suns": "the other suns of the sky as stored text; the light, seasons and temperatures it shapes are shown, not the text",
    "shape_temperature_k": "the temperature the body took its shape at; the roundness it sets is shown, not the temperature",
    "light_factor": "the share of its host's light a circumbinary planet keeps after its stars' eclipses; the temperatures and the energy it shapes are shown, not the factor",
    "air_history": "the record of the air's history (the steps with the gases of each, and the life ages) as stored text; the body page shows it as a chart, not as text",
    **_excuse(("id", "uid", "star_system_id", "star_id", "parent_type", "parent_id", "epoch_unix", "next_update_due",
               "min_update_interval_years", "name", "orbital_index")),
    "body_type": "terrestrial or giant, which the class says",
    "composition_origin": "how the generator found the composition; bookkeeping, not a fact about the world",
    "atmosphere": "described in the paragraph text and the Atmosphere rows",
    "composition": "described in the paragraph text",
    "flavor_text_count": "how many flavor lines exist; bookkeeping",
    "flavor_key": "which flavor line the text uses; bookkeeping",
    "aerosol_draw": "the random draw behind the haze and dust depths; bookkeeping",
    "collision_count": "the mergers the planet architecture recorded in making the body; the oddity table reads it and the object page prints the oddity it earns, not the count",
    "oddities": "the ids of the oddity rows the body has; the object page prints them as its Odd line",
    "atmosphere_colour": "shown as the Atmosphere color swatch by the description builder, a color rather than a number",
    "albedo_basis": "how the albedo and greenhouse draws were obtained (recorded, inverted or class draw); bookkeeping",
    **_excuse(regional_temperature.BAND_COLUMNS,
              "the seven bands of latitude (the rings of a world that turns once an orbit), side by side in the table of the bands: the annual mean, the day and night swing, "
              "the hours of day and night, the longest unbroken day and night and the state of each"),
    **_excuse(("temp_livable_time", "temp_blue_share", "temp_green_share", "temp_cold_share", "temp_hot_share", "temp_area_always", "temp_area_most", "temp_livable_belt_only",
               "temp_coldest_lat_deg", "temp_coldest_lon_deg", "temp_coldest_day", "temp_hottest_lat_deg", "temp_hottest_lon_deg", "temp_hottest_day",
               "temp_site_lat_deg", "temp_site_lon_deg", "temp_site_livable_time", "temp_site_mean_k", "temp_site_longest_out_days"),
              "what is read off the temperature of every place through the year: the shares in each band, where and when the extremes are and the best site; the "
              "livable share, the best site's extremes and the world's own are rows of the climate table, the rest is in the text of the Temperature row and the API"),
    **_excuse(("position_x_km", "position_y_km", "position_z_km", "velocity_x_kms", "velocity_y_kms", "velocity_z_kms",
               "spin_axis_x", "spin_axis_y", "spin_axis_z"), _VECTORS),
    **_excuse(("eq_body", "eq_body_kind", "eq_body_rec", "eq_body_rec_kind", "eq_rad_suit", "eq_rad_suit_rec", "eq_mobility",
               "eq_dust", "eq_gas_filter", "eq_co2_scrub", "eq_supply", "eq_supply_rec", "eq_shelter", "eq_shelter_rec"),
              _EQUIPMENT),
}
"""dict: The columns of a planet's or a moon's table the sheet does not show, each with why. `NOT_SHOWN` adds the ones only one of the two tables has, and a rogue planet takes the ones its own table holds."""


def _container_not_shown():
    """The columns of `galaxy_containers` a cluster's or a superbubble's sheet leaves out."""
    return {
        **_excuse(("id", "uid", "name")),
        "kind": "the kind of the page; the header and the About text name it",
        "component_id": "the cluster's galaxy component; the About text gives its mass, age and metallicity",
        "bubble_col": "the superbubble's cell in the bubble grid; bookkeeping",
        "bubble_row": "the superbubble's cell in the bubble grid; bookkeeping",
        "bubble_n": "the superbubble's number in its cell; bookkeeping",
        "created_at": "when the row was written; bookkeeping",
        **{f"center_{axis}_pc": "its position in the galaxy frame; the Location block shows it" for axis in "xyz"},
    }


NOT_SHOWN = {
    "star": {
        **_excuse(("id", "uid", "star_system_id", "parent_type", "parent_id", "epoch_unix",
                   "galactic_min_update_interval_years", "name")),
        "parent_node_id": "the orbit tree node; bookkeeping",
        "slot": "the star's slot in its system; bookkeeping",
        "flags": "bit flags the generator keeps; each one is shown by the row it stands for",
        "cluster_id": "the cluster it belongs to, shown by the Location block",
        "initial_mass_sol": "the mass the population model gave the star at birth, kept so a restored star starts from it; the mass it has now is shown",
        "phase_end_age_gy": "the age the star leaves the phase it was drawn in, kept so a restored star starts from it; the age and the class it has now are shown",
        **_excuse(("reflex_offset_x_km", "reflex_offset_y_km", "reflex_offset_z_km", "spin_axis_x", "spin_axis_y",
                   "spin_axis_z", "velocity_x_kms", "velocity_y_kms", "velocity_z_kms"), _VECTORS),
    },
    "planet": {**_BODY_NOT_SHOWN, "host_node_id": "the orbit tree node; bookkeeping",
               "cloud_decks": "a giant's cloud decks and trace-gas ceilings as stored text; the rows of each cloud and gas are shown (`describe/deck_rows.py`), not the text",
               "belt_order": "the number of the belt a promoted planet came from, which its designation carries; bookkeeping",
               "belt_rank": "the rank a promoted planet had among its belt's members, which its designation carries; bookkeeping",
               "lagrange_point": "read by the row that names the giant a planet shares its orbit with (`_trojan_planet_provider`)",
               "lagrange_host_id": "the giant's row, read by the same row",
               **_excuse(("reflex_offset_x_km", "reflex_offset_y_km", "reflex_offset_z_km"), _VECTORS)},
    "moon": {**_BODY_NOT_SHOWN, "planet_id": "the planet it circles, a link in the Location chain",
             "rogue_planet_id": "the free planet it circles, a link in the Location chain"},
    "belt": {
        **_excuse(("id", "uid", "star_system_id", "star_id", "parent_type", "parent_id", "epoch_unix", "next_update_due",
                   "orbital_index")),
        **_excuse(("position_x_km", "position_y_km", "position_z_km", "velocity_x_kms", "velocity_y_kms",
                   "velocity_z_kms"), _VECTORS),
        "host_node_id": "the orbit tree node; bookkeeping",
        **{column: "of a trojan region of a giant: its page prints them under the belt's rows (`describe/build.py` `_belt_section`: the point, the libration, the mean eccentricity and inclination)"
           for column in ("lagrange_point", "libration_amplitude_deg", "libration_phase_deg", "mean_eccentricity", "mean_inclination_deg")},
        "event_age_yr": "the years since the collision or event that made a belt (GEN.2143); it sets the belt's age and is read by `belt.belt_age_gy`, and the origin sentence names the event, so the sheet does not repeat it",
        "co_causes": "the other formation causes that coincide with the first; the origin sentence names them",
        "origin_history": "the sentences of what shaped the belt, a list; the belt page prints them whole under the origin sentence",
        "scatter_fates": "the share of an outer disk in each population after the scatter step, a mapping; the belt's information page lists the shares (`belt_page.fates_list`)",
        "makeup": "the drawn composition as one JSON object (the shares of the materials, porosity, densities, albedo), kept so a loaded belt reads as it was drawn; the words and the density beside it are what the page shows",
    },
    "comet": {
        **_excuse(("id", "uid", "star_system_id", "star_id", "parent_type", "parent_id", "epoch_unix", "next_update_due",
                   "min_update_interval_years", "name")),
        "parabolic_mean_anomaly": "the anomaly of an unbound orbit, which the Orbit rows summarize",
        "makeup": "the drawn composition as one JSON object (the shares of the materials, porosity, densities, albedo), kept so a loaded comet reads as it was drawn; the words beside it are what the page shows",
        **_excuse(("position_x_km", "position_y_km", "position_z_km", "velocity_x_kms", "velocity_y_kms", "velocity_z_kms",
                   "spin_axis_x", "spin_axis_y", "spin_axis_z"), _VECTORS),
    },
    "nebula": _phenomenon_not_shown("nebula"),
    "asteroid_field": _phenomenon_not_shown(
        "asteroid_field", formed_at="when the field formed, as a timestamp; bookkeeping",
        origin_event_id="the event that made it; bookkeeping"),
    "black_hole": _phenomenon_not_shown("black_hole"),
    "neutron_star": _phenomenon_not_shown("neutron_star"),
    "supernova_remnant": _phenomenon_not_shown(
        "supernova_remnant", compact_remnant_black_hole_id="the black hole it left behind, a link in its contents",
        compact_remnant_neutron_star_id="the neutron star it left behind, a link in its contents"),
    "rogue_planet": {
        **{name: reason for name, reason in _BODY_NOT_SHOWN.items()
           if name in models.metadata.tables["rogue_planets"].columns and name not in {spec.key for spec in _ROGUE_PLANET}},
        **_phenomenon_not_shown("rogue_planet"),
        "donor_uid": "the system that threw it out, a link in the Location chain and the Where it came from row",
        "event_index": "which of the donor's ejections it is; bookkeeping",
        "pair_event_index": "which ejection of the same donor is its companion; bookkeeping, the companion is a link in its contents",
    },
    "interstellar_comet": _phenomenon_not_shown("interstellar_comet"),
    "quasar": _phenomenon_not_shown("quasar"),
    "globular_cluster": _container_not_shown(),
    "superbubble": _container_not_shown(),
    "facility": {
        **_excuse(("id", "uid", "name", "star_system_id", "star_id", "epoch_unix", "next_update_due")),
        "planet_id": "the planet it stands on, a link in the Location chain",
        "moon_id": "the moon it stands on, a link in the Location chain",
        "asteroid_belt_id": "the belt it is built in, a link in the Location chain",
        "asteroid_field_id": "the asteroid field it is built in, a link in the Location chain",
        "sector_id": "the sector, a link in the Location chain",
        "type_id": "the facility type, named in the page's About text",
        "affiliation_polity_id": "the polity it belongs to; the Affiliation row names it",
        "description": "the page's paragraph text",
        "ratings_set_at": "when the ratings were set; bookkeeping",
        "cell_key": "the index cell it is filed under; bookkeeping",
        "created_at": "when the row was written; bookkeeping",
        "modified_at": "when the row last changed; bookkeeping",
        **{f"center_{axis}_pc": "its position in the galaxy frame; the Location block and the maps show it" for axis in "xyz"},
        **{f"velocity_{axis}_kms": "a component of its galactic motion; the orbit rows summarize it" for axis in "xyz"},
    },
}
"""dict: For each kind, the columns of its table the sheet does not show, each with why."""

# The kinds whose page prints a flavor line of their own (a planet and a moon have theirs in `_BODY_NOT_SHOWN`): the id of the line is not a row.
for _kind in ("star", "belt", "comet", "nebula", "asteroid_field", "black_hole", "neutron_star", "supernova_remnant", "interstellar_comet", "quasar"):
    NOT_SHOWN[_kind]["flavor_key"] = "which flavor line the page says after \"Sensors show\"; the page prints the line, so the id is bookkeeping"


def specs_for(kind):
    """The ordered specs of a kind; `ValueError` for a kind with no sheet."""
    if kind not in SPECS:
        raise ValueError(f"no property sheet for kind {kind!r}")
    return SPECS[kind]


_SYMBOLS = {
    "A*m2": " A·m²", "R_planet": " planet radii", "xuv-earth": "× Earth's", "1/yr": " a year", "1/Gy": " per billion years",
    "kg/mol": " kg/mol", "DU": " DU", "ppm": " ppm", "dex": " dex", "rad": " rad",
}
"""dict: How a unit the ladders do not cover is written after its number (with its own space, or none)."""


BARE_UNITS = ("ratio", "unit-vector", "index", "count", "id", "key", "seed", "row-defined", "flag")
"""tuple: Column units that say nothing about what a number is: a sheet row declared in one of them is a bug (GEN.771),
so `_plain_number` refuses it."""


def _plain_number(value, unit):
    """A number the ladders do not cover, as text with its unit's symbol, or the scale or noun a plain number's unit
    declares in `column_units.LOCAL_UNITS` (`prefix`, `suffix`; GEN.770)."""
    local = column_units.LOCAL_UNITS.get(unit)
    if local is not None and (local.prefix or local.suffix):
        number = scientific_text(value) if value and abs(value) < 1e-3 else format_number(value, ".4g")
        return f"{local.prefix}{number}{local.suffix}"
    if unit in BARE_UNITS:
        raise ValueError(f"a column of unit {unit!r} would print a bare number; declare it in a unit that says what it is "
                         f"(a share, a score of n, a scale or a noun) in db/column_units.py")
    if unit in _SYMBOLS:
        symbol = _SYMBOLS[unit]
    else:
        symbol = unit_registry.UNITS[unit].symbol if unit in unit_registry.UNITS else unit
        symbol = symbol if symbol == "°" else f" {symbol}"
    return f"{format_number(value, '.4g')}{symbol}"


NO_DAY = "the same through the day: a world that turns once an orbit has no day and night"
"""str: What the temperature row of a tidally locked world says (GEN.848): its places are fixed and their swing is 0."""


def _plus_minus(swing):
    """The swing as a clear range: the half of it either side, and the whole of it from the coldest hour to the hottest
    (GEN.795). A difference in kelvin, so it is written as one and never converted as a temperature."""
    return ["\u00b1", model.qty("temperature difference", swing / 2.0, "dK", companions=False), ", ",
            model.qty("temperature difference", swing, "dK", companions=False),
            " in all from the coldest hour to the hottest"]


def _range_value(spec, table, stored, row):
    """`_value`, with the day and night range of the whole surface (GEN.795, GEN.796): the mean swing as plus or minus, and on the mean
    temperature the coldest and the hottest hour with the stored mean exactly between them (a locked world says it has no day).
    `row` holds the stored columns of the body; the places are the bands, in the table of the bands."""
    value = _value(spec, table, stored)
    if stored is None or table not in ("planets", "moons"):
        return value
    column = spec.stored_column()
    if column == "temp_mean_swing_k":
        return _plus_minus(stored) if stored else value
    if column != "surface_temperature_k":
        return value
    swing = row.get("temp_mean_swing_k")
    span = regional_temperature.daily_range(stored, swing)
    if span is None:
        return value + [f" ({NO_DAY})"] if swing == 0 else value
    return value + [", from ", model.qty("temperature", span[0], "K", companions=False), " to ",
                    model.qty("temperature", span[1], "K", companions=False), " over a day"]


def _solar_ratio(kind, si):
    """A star's ratio to the Sun for its mass or luminosity."""
    return si / (constants.SOLAR_MASS_TO_KG if kind == "mass" else constants.SOLAR_LUMINOSITY)


INFINITE_ENERGY = "Infinite (nothing can be pulled away from a black hole)"
"""str: What the sheet says for a binding energy stored as `binding_energy.INFINITE` (-1)."""


def _value(spec, table, stored):
    """The row's value as an inline list (`describe.model`): a quantity, a number with its unit, or text."""
    if stored is None:
        return [NOT_STORED]
    quantity = spec.quantity
    if spec.stored_column() == "life_traits":
        return [adaptation_traits.sentence(stored)]      # GEN.876: "radiation (tolerant), sulfide (extreme)"
    if spec.stored_column() == sulfur_cloud_set.COLUMN:
        return [sulfur_cloud_set.sentence(stored)]       # GEN.1425: the species of the Venus set, as words
    if quantity == TEXT:
        text = str(stored).replace("_", " ")    # a stored key such as technological_civilization reads as words
        text = text[:1].upper() + text[1:]
        return model.chem_text(text) or [text]  # UX.149: a gas the text names ("H+, e-, O2+") is written out
    if quantity == FLAG:
        return ["Yes" if stored else "No"]
    if quantity == RATING:
        return [facility_ratings.COLORS[int(stored) - 1].capitalize()] if 1 <= int(stored) <= 3 else [str(stored)]
    if quantity == LIMIT:
        return [outside_hours.LIMIT_WORDS.get(stored, str(stored))]
    if quantity == TIER:
        names = habitability_world.TIER_NAMES
        return [names[int(stored)]] if 0 <= int(stored) < len(names) else [str(stored)]
    column = spec.stored_column()
    if column == "binding_energy_j" and binding_energy.is_infinite(stored):
        return [INFINITE_ENERGY]    # GEN.1162: a black hole stores -1 for an infinite binding energy
    unit = column_units.COLUMNS[(table, column)]
    info = column_units.unit_info(unit)
    # The kind the quantity is shown as: the spec's own, else the rate ladder for a frequency, else the one that shows the unit's registry kind. A unit with no such kind,
    # one with no SI form (no factor) and, unless the spec names the kind, one the registry does not hold is written as a number with its symbol.
    kind = quantity if quantity != AUTO else ("rate" if unit in RATE_UNITS else REGISTRY_QUANTITIES.get(info.kind))
    if kind is None or info.factor is None or (quantity == AUTO and unit not in unit_registry.UNITS):
        return [_plain_number(stored, unit)]
    value = float(stored)
    if spec.solar:
        si = value * info.factor + getattr(info, "offset", 0.0)
        return [model.qty(kind, value, unit, sol=_solar_ratio(kind, si))]
    return [model.qty(kind, value, unit)]


VACUUM_LIMIT_PA = 1e-3
"""float: A surface pressure below this is no atmosphere for a page: it says "None" and lists no gases (UX.203)."""

NO_WATER_MASS_FRACTION = 1e-6
"""float: A dry body holding less water than this share of its mass has no water for a page (UX.203)."""

NO_OCEAN_FRACTION = 1e-4
"""float: A dry body with less of its surface under ocean than this has no water for a page (UX.203)."""

LIFE_SCORES = ("life_microbial", "life_flora", "life_fauna", "life_sentient")
"""tuple: The four life scores of a body (0 to 9); a body with all four stored and 0 has no life."""

MISSING_SENTENCES = {
    "life": "No life has been found here.",
    "atmosphere": "It has no atmosphere.",
    "water": "It has effectively no water.",
}
"""dict: The sentence a page says for each section it leaves out (`missing`), in the order the page says them."""


def missing(kind, stored):
    """
    The sections of a body's page that hold only zeros (UX.203), as a list of keys of `MISSING_SENTENCES`: `life` (all
    four life scores stored and 0), `atmosphere` (a stored surface pressure under `VACUUM_LIMIT_PA`) and `water` (a
    dry hydrosphere with under `NO_WATER_MASS_FRACTION` of water by mass and under `NO_OCEAN_FRACTION` of the surface
    under ocean). A value that is not stored never counts as none. Only planets and moons have these sections.

    Args:
        kind (str): The kind of the sheet.
        stored (dict): The stored column values by sheet key.
    """
    if kind not in GAS_TABLES:
        return []
    found = []
    scores = [stored.get(key) for key in LIFE_SCORES]
    if all(score is not None for score in scores) and not any(scores):
        found.append("life")
    pressure = stored.get("atmospheric_pressure_pa")
    if pressure is not None and pressure < VACUUM_LIMIT_PA:
        found.append("atmosphere")
    if (stored.get("hydrosphere") == "dry" and (stored.get("water_mass_fraction") or 0) < NO_WATER_MASS_FRACTION
            and (stored.get("ocean_fraction") or 0) < NO_OCEAN_FRACTION):
        found.append("water")
    return found


GIANT_CLASSES = frozenset("IJT")
"""frozenset: The planet classes that are giants (ice giant, gas giant, rocky giant): no surface, a deep envelope."""

NEGLIGIBLE_TIDE_ECCENTRICITY = 1e-12
"""float: The eccentricity below which a body's tide heat is taken as nil and is not stored (`interior_heat.update_heat`): the heat goes as the
square of it, so at 1e-12 it is 1e-24 of the heat at an eccentricity of 1, and the circularised orbits the generator draws are far smaller still (1e-170)."""
HP_ICE_MIN_BASE_PA = water_layer.melting_pressure_mpa(constants.WATER_MELTING_K) * 1e6
"""float: The pressure at the base of a body's water, Pa, from which high-pressure ice (the ice V, VI and VII that `water_layer.column` counts in `hp_ice_km`) forms under an ocean
whose bottom is at the melting point of water: 629 MPa, the melting pressure of the ice V line at 273.15 K (`water_layer.melting_pressure_mpa`, [R4585]; the V, VI and liquid triple
point, 632.4 MPa, lies 0.16 K above it, so a base between the two holds a thin layer of ice V)."""
POROSITY_MAX_MASS_KG = compaction.TAPER_END_KG
"""float: The mass, kg, below which a body keeps voids (1e21, the end of the compaction taper): `bulk_draw` stores a porosity for every body lighter than this and
none for a heavier one."""
AIRLESS_CLASSES = frozenset("CDS")
"""frozenset: The classes with no air (dead world, small icy body, airless super-Earth): no air column to describe."""

CORE_FRACTIONS = ("core_ni_fraction", "core_s_fraction", "core_si_fraction", "core_o_fraction", "core_c_fraction", "core_h_fraction", "core_light_fraction")
"""tuple: The core's make-up columns (GEN.1364): stored for a rocky body with metal."""
_GIANT_ONLY = ("interior_kind", "core_mass_earth", "dilute_core_mass_earth", "metallization_pressure_gpa",
               "helium_depletion", "has_helium_shell", "envelope_helium_fraction", "envelope_z_fraction")
"""tuple: The columns of a giant's deep interior and of the makeup of its envelope; they apply to a giant alone, and not to one of class T that is a rocky body under a hydrogen air."""
_MEAN_SWING = ("temp_mean_swing_k",)
"""tuple: The column of the day and night swing of the whole surface, one of `_SURFACE`."""
_COVERAGE_ROWS = ("temp_livable_share", "temp_livable_area", "temp_site_coldest_k", "temp_site_hottest_k", "temp_coldest_k", "temp_hottest_k")
"""tuple: The columns of what is read off the temperature of every place that the climate table shows (GEN.1265); a giant has none."""
_SURFACE = (
    "hydrosphere", "ocean_fraction", "ice_cover_fraction", "land_fraction", "ocean_depth_km", "ocean_class", "ocean_ph", "water_activity", "relative_humidity", "groundwater",
    "water_base_pressure_pa", "ice_shell_km", "hp_ice_km", "surface_liquid", "surface_liquid_fraction", "surface_liquid_depth_km", *surface_liquid_world.SOLUTE_FIELDS, *surface_liquid_world.MIX_FIELDS, surface_liquid_world.SALT_FIELD, *surface_liquid_world.SECOND_FIELDS, "ocean_liquid", "tide_range_spring_m", "tide_range_neap_m",
    "ground_type", "ground_grain", *surface_composition.FRACTION_FIELDS,
    "mantle_redox", "mantle_delta_iw", "rock_feo_fraction", "rock_al2o3_fraction", "rock_mg_si_ratio", *CORE_FRACTIONS, "rock_na2o_fraction", "rock_k2o_fraction", "rock_tio2_fraction", "rock_cr2o3_fraction", "rock_mno_fraction", "rock_nio_fraction", "rock_p2o5_fraction",
    "ozone_column_du", "ozone_loss_flag", "surface_dose_msv_yr", "dose_gcr_msv_yr", "dose_sep_msv_yr",
    "dose_ground_msv_yr", "dose_belt_msv_yr", "dose_helio_mult", "uv_surface_index", "shelter_column_g_cm2", "outside_hours", "outside_hours_day", "outside_hours_limit",
    "phi4", "phi4_pressure", "phi4_temperature", "phi4_air", "phi4_water", "phi4_suitability", "phi4_radiation",
    "tier_pressure", "tier_temperature", "tier_air", "tier_water", "tier_suitability", "tier_radiation",
    "life_microbial", "life_flora", "life_fauna", "life_sentient", "l_solv", "l_chem", "l_ener", "l_rad",
    "c_k0_ppm", "c_th0_ppm", "c_u0_ppm", "al26_ratio", "urey_ratio", "internal_heat_flux_w_m2", "mantle_eta0_pa_s",
    "mantle_activation_kj_mol", *_MEAN_SWING, *_COVERAGE_ROWS,
    "life_class", "life_class_variant", "life_class_best", "life_class_best_score", "life_animal_grade", "life_complexity", "life_traits",
    "evolutionary_pace", "life_stage", "life_milestone_age_gyr", "life_system_age_gyr",
    "life_age_abiogenesis_gyr", "life_age_first_producers_gyr", "life_age_complex_cells_gyr",
    "life_age_multicellularity_gyr", "life_age_technological_civilization_gyr", *phosphorus_budget.COLUMN_FIELDS, "magnetopause_rp",
)
"""tuple: The columns a rule of `_BODY_RULES` gives to a body with a surface alone: its water and ground, the chemistry of its rock and core, the ozone and the doses, the hours outside, the habitability and
life scores, the interior heat, what is read off the surface temperatures, the phosphorus and the magnetopause distance. They do not apply to a giant."""
_OCEAN = ("ocean_depth_km", "ocean_class", "ocean_ph", "water_activity", "phosphorus", "ocean_phosphate_umol_l", "water_base_pressure_pa")
"""tuple: The columns that describe a liquid ocean; a body has them where its hydrosphere is one of `OCEAN_STATES`."""
_TIDE_COLUMNS = ("ocean_liquid", "tide_range_spring_m", "tide_range_neap_m")
"""tuple: The columns of the ocean tide: the liquid of the sea, and its spring and neap ranges."""
OCEAN_STATES = ("surface ocean", "brine seep", "ice-covered ocean", "hycean")
"""tuple: The hydrospheres that hold a liquid ocean, the ones the ocean columns describe."""
_LIFE_DETAIL = ("life_class", "life_class_variant", "life_class_best", "life_class_best_score", "life_animal_grade", "life_complexity",
                "evolutionary_pace", "life_stage", "life_milestone_age_gyr", "life_system_age_gyr",
                "life_age_abiogenesis_gyr", "life_age_first_producers_gyr", "life_age_complex_cells_gyr",
                "life_age_multicellularity_gyr", "life_age_technological_civilization_gyr")
"""tuple: The columns that describe the life of a living world (its class, pace, stage and ages); a body has them when one of its `LIFE_SCORES` is above 0."""
_CLASSES_WITH_VARIANTS = frozenset(row.number for row in life_classes.CLASSES if row.variant)
"""frozenset: The numbers of the life classes that come in lettered variants (`life_classes.CLASSES`)."""
_LIFE_AFTER_OXYGEN = ("life_age_complex_cells_gyr", "life_age_multicellularity_gyr", "life_age_technological_civilization_gyr")
"""tuple: The ages of the stages from complex cells on, the stages that need free oxygen."""
_STAGES_AFTER_OXYGEN = tuple(tuning.LIFE_MILESTONES[tuning.LIFE_MILESTONES.index("complex_cells"):])
"""tuple: The life stages from complex cells on (`tuning.LIFE_MILESTONES`); a world whose stage is one of them has the ages of `_LIFE_AFTER_OXYGEN`."""
_DAYLIGHT = ("day_share_equator", "solar_day_hours", "daylight_hours", "night_hours", "days_per_year")
"""tuple: The columns of the solar day; a world that turns once an orbit has none."""
_RING_COLUMNS = ("ring_kind", "ring_origin", "ring_inner_km", "ring_outer_km", "ring_mass_kg", "ring_optical_depth", "ring_ice_fraction")
"""tuple: The columns a body with a ring system stores (the ring's age has a rule of its own)."""
_AQUIFER_COLUMNS = ("aquifer_depth_km", "aquifer_thickness_km")
"""tuple: The columns of the water underground."""
_SURFACE_LIQUID_COLUMNS = ("surface_liquid", "surface_liquid_fraction", "surface_liquid_depth_km")
"""tuple: The columns of the main surface liquid: what it is, the share of the surface under it and its depth."""
ICE_SHELL_STATES = ("ice", "ice-covered ocean")
"""tuple: The hydrospheres with an ice shell (`ice_shell_km`)."""
_AIR = ("atm_density", "atm_molar_density", "scale_height_km", "tau_haze", "tau_dust", "tau_cloud", "cloud_cover")
"""tuple: The columns of the air column: its density, molar mass and scale height, and its haze, dust and cloud."""


def _locked(row):
    """Whether a body's star stands still in its sky (the regional temperatures are then three zones, and it has no daylight hours): its stored rotation period is the year its star is seen through, which for a moon is its planet's year and not its own orbit of the planet (GEN.1966); `None` for no row, or one that lacks either period."""
    if row is None or row.get("rotation_period_hours") is None or row.get("period_years") is None:
        return None
    return regional_temperature.star_stands_still(row)


_DISK_COLUMNS = ("moon_disk_lifetime_myr", "moon_disk_alpha_over_f", "moon_disk_f_inf", "moon_disk_ice_line_km")
"""tuple: The columns of the disk a giant planet's moons formed in."""
_BODY_RULES = [
    (("planet_class", "class_variant", "class_match", "runner_up_class", "runner_up_match", "class_fudge_values", "class_fudge_amount"), lambda klass, row: row is None or row.get("roundness_ratio") is None or roundness.is_round(row["roundness_ratio"]) or planet_classes.holds_air_liquid_or_life(row),
     "a body under a roundness ratio of 1 that holds no air, no surface liquid and no life is an Asteroid and has no class letter, digit or match (one that holds any of them is classed by the fit)"),
    (("runner_up_class",), lambda klass, row: row is None or (row.get("runner_up_match") or 0.0) > 0.0,
     "a runner-up is a second class that fits the body at more than 0 percent; where only one class fits (a class that matches 0 percent is no runner-up, `class_fit.classify`) the column is empty and the match is 0"),
    (("class_fudge_values",), lambda klass, row: row is None or (row.get("class_fudge_amount") or 0.0) > 0.0,
     "a body that fits its class with no value moved (the fit is full, `class_fudge.fit`) has nothing fudged, so the list of values is empty and the amount is 0 or empty"),
    (_GIANT_ONLY, lambda klass, row: klass in GIANT_CLASSES and (row is None or row.get("body_type") != "t"),
     "only a giant has a deep envelope over a core, so these describe nothing on a rocky or icy world, nor on a gas dwarf that is a rocky body "
     "under a hydrogen air (class T)"),
    (_SURFACE, lambda klass, row: klass not in GIANT_CLASSES,
     "a giant has no surface: no ocean, rock chemistry, ground dose, habitability score, life, or surface temperature"),
    (_AIR, lambda klass, row: klass not in AIRLESS_CLASSES and (row is None or (row.get("atmospheric_pressure_pa") or 0) > 0),
     "a dead world, a small icy body, and an airless super-Earth, and any body whose air has gone to nothing, have no air column to give a density, scale height, or haze"),
    (("energy_flux_w_m2", "flux_variation"), lambda klass, row: klass not in GIANT_CLASSES,
     "a giant is not scored for habitability, so it keeps no starlight or seasonal swing of its own (`insolation` and `habitability_world` leave them none); "
     "its moons, which are scored in its light, store the flux they receive and the swing"),
    (("roundness_ratio", "yield_strength_pa"), lambda klass, row: klass not in GIANT_CLASSES,
     "a giant is a fluid held up by its own pressure, so it has no strength to measure against its weight and no round radius"),
    (("lid_regime", "crust_thickness_km", "craton_fraction", "crust_sulfur_index"), lambda klass, row: klass not in GIANT_CLASSES,
     "a giant has no lid and no solid crust: only a rocky or icy body has a crust over a mantle"),
    (("tidal_flux_w_m2",), lambda klass, row: klass not in GIANT_CLASSES,
     "the tide's heat is worked out for the interior of a rocky or icy body; a giant's own heat is the heat it radiates, which has its own row"),
    (("tidal_flux_w_m2",), lambda klass, row: row is None or (row.get("eccentricity") or 0.0) >= NEGLIGIBLE_TIDE_ECCENTRICITY,
     "a body on a circular orbit is not flexed, so the tide gives it no heat: the flow is stored only for an orbit with an eccentricity"),
    (("induced_moment_a_m2",), lambda klass, row: klass not in GIANT_CLASSES,
     "a giant has no induced moment: the model answers for a metal core and an ocean, not for a metallic envelope"),
    (_DAYLIGHT, lambda klass, row: _locked(row) is not True,
     "a tidally locked world keeps one face to its star, so it has no solar day, equatorial daylight, or day share to give"),
    (("shelter_column_g_cm2",), lambda klass, row: row is None or (row.get("eq_shelter") or 0) > 0 or (row.get("eq_shelter_rec") or 0) > 0,
     "a shelter column is given only for a body whose radiation calls for a shelter, required, or recommended"),
    (("outside_hours",), lambda klass, row: row is None or row.get("outside_hours") is not None,
     "the hours a person can work outside in a year are limited by dose only where the dose is a limit; a suit that allows a full working year outside has none"),
    (("ice_shell_km",), lambda klass, row: row is None or row.get("hydrosphere") in ICE_SHELL_STATES,
     "an ice shell covers a body whose water is ice or an ocean frozen over; a dry body, an open ocean and a vapor world have none"),
    (_RING_COLUMNS, lambda klass, row: row is None or any(row.get(key) is not None for key in _RING_COLUMNS),
     "only a body with a ring system has ring columns; a body without rings stores none"),
    (("ring_age_yr",), lambda klass, row: row is None or row.get("ring_age_yr") is not None,
     "a ring has an age only when a moon that fell or a comet that passed made it; the narrow ring of a small body's spin-orbit resonance has none"),
    (_SURFACE_LIQUID_COLUMNS, lambda klass, row: row is None or any(row.get(key) is not None for key in _SURFACE_LIQUID_COLUMNS),
     "only a body with a liquid at its surface (an ocean, a lava sea, a sea of a volatile) stores one; a dry, frozen, or airless body has none"),
    (("surface_liquid_acid_wt", "surface_liquid_acid_layer"), lambda klass, row: row is None or row.get("surface_liquid_acid_wt") is not None,
     "only a body whose air holds sulfur dioxide, an oxidiser and some water makes liquid sulfuric acid, as a cloud layer or a pool; a body without that air has none"),
    (("cloud_chemistry",), lambda klass, row: row is None or row.get("cloud_chemistry") is not None,
     "only a rocky body whose air, light and ground open at least one gate of the Venus sulfur-cloud set stores its species; a body with no air, or an air with none of the sulfur, chlorine, carbon monoxide or carbonyl sulfide the gates need, stores none"),
    (("surface_liquid_ammonia_wt",), lambda klass, row: row is None or row.get("surface_liquid_ammonia_wt") is not None,
     "only a body with a liquid water ocean and ice besides water holds ammonia in it; a dry or frozen body, or one with no other ice, has none"),
    (surface_liquid_world.MIX_FIELDS, lambda klass, row: row is None or row.get("surface_liquid") in surface_liquid_world.HYDROCARBON_SEAS,
     "only a methane, ethane or nitrogen sea has a makeup of the three: any other liquid, or none, stores none"),
    ((surface_liquid_world.SALT_FIELD,), lambda klass, row: row is None or (row.get("surface_liquid") == surface_liquid_world.WATER_ID
                                         and (row.get("water_activity") or 0.0) >= hydrosphere.NACL_SATURATION_ACTIVITY),
     "only a water sea at or above the activity of saturated sodium chloride (0.753) has a salt expressed as sodium chloride: a brine of other salts, a sea of another liquid, a lava surface, a frozen or dry body has none"),
    (surface_liquid_world.SECOND_FIELDS, lambda klass, row: row is None or row.get("surface_liquid_2") is not None,
     "a body holds a second surface liquid only when two are stable and supplied, and the main one leaves room for it"),
    (("surface_liquid_depth_km",), lambda klass, row: row is None or row.get("surface_liquid") not in surface_liquid_world.LAVA_IDS,
     "the depth of a lava sea is not known: the rules that give a molten surface say nothing of how deep it goes"),
    (_AQUIFER_COLUMNS, lambda klass, row: row is None or any(row.get(key) is not None for key in _AQUIFER_COLUMNS),
     "underground water needs a layer between the freezing and the boiling line of water under the crust, which a body either has or lacks; a body without one stores none"),
    (("hp_ice_km",), lambda klass, row: row is None or (row.get("hydrosphere") in ICE_SHELL_STATES
                                                         and (row.get("water_base_pressure_pa") or 0.0) >= HP_ICE_MIN_BASE_PA),
     "high-pressure ice (ice V, VI and VII) forms only where the water's weight reaches 629 MPa: a dry body, an open ocean, a vapor world and a "
     "body whose ice or ocean is too shallow for that pressure have none"),
    (CORE_FRACTIONS, lambda klass, row: row is None or (row.get("metal_mass_fraction") or 0.0) > 0.0 or row.get("core_light_fraction") is not None,
     "a body with no metal has no core to make up"),
    (("porosity",), lambda klass, row: row is None or (row.get("mass_kg") or 0.0) < POROSITY_MAX_MASS_KG,
     "only a body lighter than 1e21 kg is a heap with voids; above it gravity has closed them, so a planet or a large moon stores no porosity"),
    (_OCEAN, lambda klass, row: row is None or row.get("hydrosphere") in OCEAN_STATES,
     "an ocean's depth, chemistry, pH, and water activity exist only where there is a liquid ocean"),
    (_TIDE_COLUMNS, lambda klass, row: row is None or row.get("hydrosphere") in ("surface ocean", "ice-covered ocean")
     or (row.get("surface_liquid") not in (None, "water") and row.get("surface_liquid") not in surface_liquid_world.LAVA_IDS and bool(row.get("surface_liquid_fraction"))),
     "an ocean tide is worked out for a sea with a free surface (water, or another liquid such as methane or ammonia-water) or one frozen over (zero); a brine seep, a deep hycean sea, a lava sea and a dry, ice, or vapor world store none"),
    (_LIFE_DETAIL, lambda klass, row: row is None or any((row.get(key) or 0) > 0 for key in LIFE_SCORES),
     "the life chemistry, stage and milestone ages describe a living world; a lifeless one has none"),
    (("life_traits",), lambda klass, row: row is None or bool(row.get("life_traits")),
     "a trait is shown only for a world whose life drew one: its radiation, hydrogen sulfide or carbon dioxide is more than the ordinary limits of life allow"),
    (("life_class_variant",), lambda klass, row: row is None or row.get("life_class") in _CLASSES_WITH_VARIANTS,
     "only some life classes come in variants, a letter for the pigment or habitat; the others have one form and no letter"),
    (("life_class_variant",), lambda klass, row: row is None or row.get("life_class") is None or any(
        identifier != str(row["life_class"]) and identifier.startswith(str(row["life_class"])) for identifier in life_classes.IDS),
     "a life class with no pigment or metabolism variants (2, 6, 7, 8 and 9) has no letter"),
    (_LIFE_AFTER_OXYGEN, lambda klass, row: row is None or row.get("life_stage") in _STAGES_AFTER_OXYGEN,
     "complex cells need free oxygen, which a world has only if its air holds it or its photosynthesis builds it; a world that never does has no age for the stages from complex cells on, and its stage stops before them"),
    (("magnetopause_rp",), lambda klass, row: row is None or (row.get("magnetic_moment_a_m2") or 0) > 0,
     "a world with no magnetic field has no magnetopause"),
    (("dipole_tilt_deg", "dipole_offset_class"), lambda klass, row: row is None or (row.get("magnetic_moment_a_m2") or 0) > 0,
     "a world with no magnetic field has no dipole to point or to center"),
    (_DISK_COLUMNS, lambda klass, row: row is None or any(row.get(key) is not None for key in _DISK_COLUMNS),
     "only a giant planet whose moons formed in a disk keeps that disk; a rocky body, a moon and a giant with no disk-born moons store none"),
]
"""list: The rules of `APPLIES` a planet and a moon share: `(keys, test, reason)` each, where `test(class, row)` is true where the columns apply."""

_PLANET_RULES = [
    (("obliquity_min_deg", "obliquity_max_deg"), lambda klass, row: row is None or (
        spin.spin_state(row.get("rotation_period_hours"), row.get("period_years"))[0] in (None, "free")),
     "the range a tilt wanders over is worked out (`settle_obliquity`) for a planet that spins freely, a belt member made a planet among them: a locked or resonant planet sits at the Cassini state "
     "of its spin and does not wander"),
    (("moon_origin",), lambda klass, row: False,
     "only a moon has an origin (disk, impact, captured, ring, binary or exchange); a planet orbits its star alone"),
    (("parent_shadow_share",), lambda klass, row: False,
     "only a moon sits in the shadow of its planet; a planet orbits its star alone"),
]
"""list: The rules of a planet alone: which planets have a range of tilt, and the two rows only a moon has."""

_MOON_RULES = [
    (("obliquity_min_deg", "obliquity_max_deg"), lambda klass, row: False,
     "the range a tilt wanders over is worked out for a planet from the nodal modes of the other planets' pull on its orbit; a moon's tilt is held by its planet's pull or its own tide "
     "(a locked moon takes the Cassini state) and it has no range"),
]
"""list: The rule of a moon alone: its tilt has no range."""

_STAR_RULES = [
    (("surface_dipole_field_gauss",), lambda klass, row: row is None or row.get("surface_dipole_field_gauss") is not None or (
        magnetic_geometry.covered_cool_dwarf(row.get("yerkes_class"), None if row.get("mass_kg") is None else _kg_to_msun(row["mass_kg"]),
                                              row.get("temperature_k"), row.get("rotation_period_hours"))),
     "only a cool dwarf with a convective envelope, whose field follows its Rossby number, and an Ap or Bp dwarf have a dipole field stored; a hot star, a giant and a remnant have none"),
    (("flare_alpha", "uv_c_share", "log_lx_lbol", "lifespan_gy"), lambda klass, row: row is None or row.get("yerkes_class") != "VII",
     "a white dwarf has no corona and no flares, so no X-ray share, flare law or UV-C draw, and it does not leave the stage it is in, "
     "so its lifespan has no end"),
    (("decay_age_yr",), lambda klass, row: row is None or row.get("yerkes_class") == "VII",
     "a star that is still burning has not stopped, so it has no age since it did; only a white dwarf, which cooled from the end of its "
     "progenitor's life, has one"),
    (("nuclear_arrival_age_gy",), lambda klass, row: row is None or row.get("nuclear_arrival_age_gy") is not None,
     "only a star still contracting toward the main sequence has an age at which hydrogen burning arrives; every other star is past it, or never had one"),
    (("disk_kind", "disk_inner_au", "disk_outer_au"), lambda klass, row: row is None or row.get("disk_kind") is not None,
     "most stars hold no disk: only a young star (class 0 to II), a main-sequence star with a cold debris belt (about one in seven "
     "to one in four) and the pair inside a planetary nebula do"),
    (("disk_mass_solar",), lambda klass, row: row is None or row.get("disk_kind") not in (None, "debris"),
     "the mass of a debris disk is not measured, only the light of its dust, so a star with a debris belt has no mass for it"),
    (("wide_binary_a_crit_km",), lambda klass, row: row is None or row.get("role") == "member" or row.get("binary_configuration") == "wide",
     "the widest stable orbit around a star is set by a companion that orbits beyond it: the two stars of a wide pair and every further member of a "
     "system have one, but a single star has no companion, and the stars of a close pair are orbited as one body with nothing outside them to set a limit"),
]
"""list: The rules of a star: which stars have a dipole field, a corona, flares and an end to their lifespan, an age since they stopped burning, an age at which hydrogen burning arrives, a disk, a
disk mass and a widest stable orbit."""

_COMET_RULES = [
    (("mean_anomaly_deg", "orbital_period_years", "period_class"), lambda klass, row: row is None or row.get("orbit_type") == "elliptical",
     "a comet on a parabolic path comes by once, so it has no period, period class, or place on an orbit to give"),
]
"""list: The rule of a comet: only an elliptical orbit has a period, a period class and a mean anomaly."""

_BELT_RULES = [
    (("history_text",), lambda klass, row: row is None or row.get("history_text") is not None,
     "only a belt the star's evolution acted on (the giant branch engulfed part of it, or the mass loss threw some of it inward) has a history to tell; a belt it left alone has none"),
    (("thrown_inward_kg",), lambda klass, row: row is None or row.get("thrown_inward_kg") is not None,
     "only a belt of a white dwarf's system has a mass its star's mass loss threw inward; the belt of a star that has not lost its envelope has none to count"),
]
"""list: The rules of a belt: only one that stores a history, or a mass thrown inward, has that row."""

_ROGUE_RULES = [
    (("roundness_ratio", "yield_strength_pa"), lambda klass, row: row is None or row.get("planet_type") != "g",
     "a giant or a brown dwarf is a fluid held up by its own pressure, so it has no strength to measure against its weight and no round radius"),
]

APPLIES = {"planet": _BODY_RULES + _PLANET_RULES, "moon": _BODY_RULES + _MOON_RULES, "star": _STAR_RULES, "comet": _COMET_RULES, "rogue_planet": _ROGUE_RULES, "belt": _BELT_RULES}
"""dict: Where a sheet column does not apply (UX.208), `{kind: [(keys, test, reason)]}`: each rule names the column keys, a
function `(class, row) -> bool` that is true where the columns apply, and the sentence that says why they do not
apply elsewhere. `row` is the body's stored columns, or `None` when only the class is asked about: a test that reads the
body then goes by the class alone. A column no rule names applies to every class of its kind, so one that is empty there
is a gap in the generation pathway, not a rule."""


OPEN_GAPS = {}
"""dict: The columns known to be empty where they apply (UX.208), `{(kind, key): item id}`: each is a gap in the generation
pathway, filed as the item named, and excused until that item is done. The fill audit (`tests/test_sheet_fill.py`) fails
for an empty applicable column that is not here, and the item's owner removes its entry when the column is filled."""


def applies(kind, klass, key, row=None):
    """Whether the column `key` applies to a body of `kind` and class `klass`: true unless a rule of `APPLIES` names it
    and rejects the class, or (for a rule that reads the body) the stored `row` (a mapping of its columns)."""
    for keys, test, _reason in APPLIES.get(kind, ()):
        if key in keys and not test(klass, row):
            return False
    return True


GAS_TABLES = {"planet": ("planet_gases", "planet_id"), "moon": ("moon_gases", "moon_id")}
"""dict: The child table and owner column that keep the air of a planet or a moon, one row per gas (DB.71)."""


ISOTOPE_TABLES = {"planet": ("planet_isotopes", "planet_id"), "moon": ("moon_isotopes", "moon_id")}
"""dict: The child table and owner column that keep the isotope record of a planet or a moon (GEN.1377, GEN.1420)."""
ISOTOPE_KEYS = tuple(f"isotope_{short}" for short, *_ in isotope_record.SHEET_RATIOS) + ("isotope_count",) + isotope_record.MANTLE_SHEET_KEYS
"""tuple: The keys of the rows worked out from the isotope record; derived rows, not specs."""


def _gas_rows(conn, kind, object_id):
    """The rows of a body's air, one per gas it holds, the most abundant first: each is `(spec, partial pressure Pa)` with a spec
    whose value is read from the gas table."""
    table, owner = GAS_TABLES[kind]
    held = conn.execute(f"SELECT gas, partial_pa FROM {table} WHERE {owner} = ? ORDER BY partial_pa DESC, gas",
                        (object_id,)).fetchall()
    return [(PropertySpec(f"p_{row['gas']}", f"{gases.gas(row['gas']).name.capitalize()} partial pressure", "atmosphere", column="partial_pa"),
             row["partial_pa"]) for row in held]


ZONE_NAMES = {"h": "Hot Zone", "e": "Ecosphere / Habitable Zone", "c": "Cold Zone"}
"""dict: What a body's stored zone letter (`h`, `e`, `c`) is called on a page (UX.217)."""


def _zone_value(letter, by_key, specs, table):
    """The zone row of a planet or moon as an inline list (UX.217): the zone's name and the range of orbit distances it
    covers, from the star's habitable zone edges the body row stores: the Hot Zone lies inside the inner edge, the
    Ecosphere / Habitable Zone between the two, the Cold Zone beyond the outer edge."""
    name = ZONE_NAMES.get(str(letter).lower())
    if name is None:
        return None
    edge = {spec.key: spec for spec in specs}
    inner, outer = by_key.get("habitable_zone_inner_km"), by_key.get("habitable_zone_outer_km")
    if inner is None or outer is None:
        return [name]
    near, far = (_value(edge["habitable_zone_inner_km"], table, inner)[0], _value(edge["habitable_zone_outer_km"], table, outer)[0])
    letter = str(letter).lower()
    if letter == "h":
        return [f"{name}, closer than ", near]
    if letter == "c":
        return [f"{name}, farther than ", far]
    return [f"{name}, ", near, " to ", far, " from its star"]


_yr_to_h = unit_registry.converter("yr", "h")
"""Years to hours."""
_kg_to_msun = unit_registry.converter("kg", "Msun")
"""Kilograms to solar masses."""

VARIABILITY_KEY = "variability"
"""str: The key of the star's derived row for the kind of variable it is (GEN.944, `physics.variability`); it is worked out from the stored
state, class, temperature, and mass when the sheet is made and is not a column."""

CARBON_KEY = "carbon_star_kind"
"""str: The key of the star's derived row for a carbon star or an S star (GEN.1026, `physics.agb_carbon`); it is worked out from the stored state,
lifespan (which gives the initial mass), mass, [Fe/H], and age when the sheet is made and is not a column."""

PECULIAR_KEY = "chemically_peculiar_kind"
"""str: The key of the star's derived row for an Ap or Am star (GEN.1027, `physics.chemically_peculiar`); it is worked out from the stored class, mass,
radius, temperature, and age when the sheet is made and is not a column."""

PECULIAR_FIELD_KEY = "chemically_peculiar_polar_field"
"""str: The key of an Ap star's derived row for its polar magnetic field (GEN.1027); an Am star has none."""

CHEMISTRY_ROWS = {
    "chemistry_branch": ("Disk population", "words"),
    "chemistry_alpha_fe": ("Alpha enhancement [alpha/Fe]", "dex"),
    "chemistry_metal_fraction": ("Metal mass fraction", "mass fraction"),
    "chemistry_dredge_up_helium": ("Helium added by the first dredge-up", "mass fraction"),
    "chemistry_core_oxygen": ("Central oxygen", "mass fraction"),
    "chemistry_core_carbon": ("Central carbon", "mass fraction"),
    "chemistry_core_neon22": ("Central neon-22", "mass fraction"),
    "chemistry_pollutant_class": ("Accreted body", "words"),
    "chemistry_pollutant_ratios": ("Accreted body element ratios to magnesium", "words"),
    "chemistry_pollution_rate": ("Rock falling on the star", "words"),
}
"""dict: The star's derived chemistry rows (UX.254, `physics.stellar_composition.star_makeup`) -> `(label, the unit the properties help page names)`: the
disk population, [alpha/Fe], the metal mass fraction and, for a red giant, the helium the first dredge-up added; for a carbon-oxygen white dwarf
the central oxygen, carbon and neon-22 and, for a polluted one with a belt, the class and element ratios of the belt body it accreted (GEN.1370). They are worked out from the stored
class, mass, [Fe/H], and age when the sheet is made and are not columns."""

CHEMISTRY_KEYS = tuple(CHEMISTRY_ROWS)
"""tuple: The keys of `CHEMISTRY_ROWS`."""

_BRANCH_WORDS = {stellar_abundances.BRANCH_THIN: "Thin disk", stellar_abundances.BRANCH_HIGH_ALPHA: "Thick disk or halo (alpha-rich)"}
"""dict: What the sheet calls each disk population a star's abundances are drawn from (`stellar_abundances`)."""


def _star_distance_ly(conn, system_id):
    """The distance from the galactic center, light-years, the star's abundance draws are keyed on (its sector's, as the generator was given it),
    or the galaxy's default for a star in no placed sector."""
    found = None if system_id is None else conn.execute(
        "SELECT sectors.galactic_radius_pc FROM star_systems JOIN sectors ON sectors.id = star_systems.sector_id WHERE star_systems.id = ?",
        (system_id,)).fetchone()
    return scales.default_galactocentric_ly() if found is None or found["galactic_radius_pc"] is None else units.pc_to_ly(found["galactic_radius_pc"])


def _star_makeup(conn, row):
    """
    The composition of a star (`stellar_composition.star_makeup`) from its stored class, mass, [Fe/H], and age, with the draws keyed as the generator keys its planets' host ratios (mass and the sector's distance from
    the center, not the age), so nothing is stored. `None` for a star with no [Fe/H], one the composition does not cover or one whose downloaded data are missing.
    """
    if row["metallicity_fe_h"] is None or row["mass_kg"] is None or row["age_gy"] is None:
        return None
    mass_sol = _kg_to_msun(row["mass_kg"])
    key = stellar_composition.abundance_key(mass=row["mass_kg"], distance_ly=_star_distance_ly(conn, row["star_system_id"]))
    try:
        kind = stellar_composition.kind_of(row["yerkes_class"], mass_sol, row["state"], None)
        if kind not in stellar_composition.WITH_BIRTH_COMPOSITION:
            return None
        return stellar_composition.star_makeup(kind, row["metallicity_fe_h"], row["age_gy"], mass_sol, key, wolf_rayet_subtype=row["star_type"], teff_k=row["temperature_k"])
    except (stellar_composition.StarMakeupError, fetch.DataMissing):
        return None


def _chemistry_row(key, value, raw):
    """One derived chemistry row of a star, in the shape of `_sheet_row`: its label from `CHEMISTRY_ROWS` and its source from `source_of`."""
    return {"key": key, "label": CHEMISTRY_ROWS[key][0], "value": value, "text": inline_text(value), "raw": raw, "stored": True, "absent": False,
            "source": source_of("star", key), "show_absent": False}


def _chemistry_rows(makeup):
    """
    The chemistry rows of a star (UX.254, from `_star_makeup`): its disk population, [alpha/Fe], the metal mass fraction it formed with, for a red giant the helium the first dredge-up added and for a carbon-oxygen
    white dwarf the central oxygen, carbon and neon-22 (GEN.1370).
    """
    if makeup is None:
        return []
    alpha = stellar_abundances.alpha_enhancement(makeup.birth)
    items = [("chemistry_branch", [_BRANCH_WORDS[makeup.branch]], None),
             ("chemistry_alpha_fe", [_plain_number(alpha, "dex")], alpha),
             ("chemistry_metal_fraction", [model.qty("fraction", makeup.birth.z)], makeup.birth.z)]
    if "dredge_up" in makeup.detail:
        rise = makeup.detail["dredge_up"].delta_y
        items.append(("chemistry_dredge_up_helium", [model.qty("fraction", rise)], rise))
    core = makeup.detail.get("core_fractions")
    if core is not None:
        items += [("chemistry_core_oxygen", [model.qty("fraction", core.oxygen)], core.oxygen),
                  ("chemistry_core_carbon", [model.qty("fraction", core.carbon)], core.carbon),
                  ("chemistry_core_neon22", [model.qty("fraction", core.neon22)], core.neon22)]
    return [_chemistry_row(key, value, raw) for key, value, raw in items]


_POLLUTANT_WORDS = {white_dwarf_core.PRIMITIVE: "Primitive rock", white_dwarf_core.CORE_RICH: "Core-rich (iron and nickel)",
                    white_dwarf_core.CRUST_RICH: "Crust-rich (calcium and aluminum)", white_dwarf_core.VOLATILE_RICH: "Volatile-rich (water and other ice)"}
"""dict: What the class of a polluting body is called on the sheet (`white_dwarf_core.CLASSES`)."""


def _pollutant_rows(conn, row, makeup):
    """
    The class and element ratios of the belt body a polluted white dwarf accreted (GEN.1370): one stored member of the belts of its system, picked in proportion to its mass by the star's own
    draw (`white_dwarf_core.accreted_taxon`), read as its taxon's mix of materials. None for a star that is not a polluted white dwarf or whose system stores no belt member.
    """
    if makeup is None or not makeup.detail.get("polluted") or row["star_system_id"] is None:
        return []
    members = [(found["mass_kg"], found["taxon"]) for found in conn.execute(
        "SELECT belt_members.mass_kg, belt_members.taxon FROM belt_members JOIN asteroid_belts ON asteroid_belts.id = belt_members.belt_id "
        "WHERE asteroid_belts.star_system_id = ? ORDER BY asteroid_belts.id, belt_members.member_rank", (row["star_system_id"],)).fetchall()]
    taxon = white_dwarf_core.accreted_taxon(members, makeup.draws.u_pollutant)
    if taxon is None:
        return []
    found = white_dwarf_core.pollutant_of_taxon(taxon)
    ratios = ", ".join(f"{symbol}/Mg {value:.3g}" for symbol, value in found.ratios_to_mg.items() if symbol != "Mg")
    rows = [_chemistry_row("chemistry_pollutant_class", [_POLLUTANT_WORDS[found.kind]], None)]
    if ratios:
        rows.append(_chemistry_row("chemistry_pollutant_ratios", [ratios], None))
    return rows


def _pollution_rate_rows(conn, row, makeup):
    """
    The rate at which rock falls on a polluted white dwarf (GEN.1231): the rate of the mass the star's mass loss threw inward from the belts of its system when that is enough to pollute it,
    else the typical rate of a polluted white dwarf (`belt_history.rate_on_white_dwarf`). None for a star that is not a polluted white dwarf.
    """
    if makeup is None or not makeup.detail.get("polluted"):
        return []
    thrown = None
    if row["star_system_id"] is not None:
        found = conn.execute("SELECT SUM(thrown_inward_kg) AS thrown FROM asteroid_belts WHERE star_system_id = ?", (row["star_system_id"],)).fetchone()
        thrown = found["thrown"] if found else None
    rate = belt_history.rate_on_white_dwarf(thrown)
    where = "from its belt" if rate != belt_history.TYPICAL_POLLUTION_RATE_G_S else "typical of a polluted white dwarf"
    return [_chemistry_row("chemistry_pollution_rate", [f"{scientific_text(rate)} g/s, {where}"], rate)]


def _star_isotope_rows(makeup, row):
    """The isotope lines of a star's surface (GEN.1488, `isotope_record.star_surface_record`) from its surface composition (`_star_makeup`) and its [Fe/H] and age; none for a star with no composition."""
    if makeup is None or makeup.surface is None:
        return []
    record = isotope_record.star_surface_record(makeup.surface.elements, row["metallicity_fe_h"], row["age_gy"],
                                                deuterium_burned=makeup.kind != stellar_composition.PROTOSTAR, dredged_up=makeup.kind == stellar_composition.RED_GIANT)
    return isotope_record.sheet_rows(record)


SMALL_BODY_SHEET_KINDS = ("belt", "comet", "interstellar_comet", "asteroid_field")
"""tuple: The kinds whose isotope record the sheet works out from their stored values (GEN.1487: `isotope_record.small_body_record`), since no table holds one."""


def _small_body_rows(conn, kind, object_id, row):
    """
    The isotope lines of a belt, a comet, an interstellar comet or an interstellar field (`isotope_record.small_body_record`, the planet's laws) from the values the row stores: its ice fraction, its
    host star's [Fe/H] and age and the distance the ice formed at; an interstellar body (no host) takes the gas [Fe/H] of its galactic radius. None for a body with no ice or, where it has a host, no star.
    """
    if not row["ice_mass_fraction"] or row["ice_mass_fraction"] <= 0.0:
        return []
    if kind in ("interstellar_comet", "asteroid_field"):
        if row["galactic_radius_pc"] is None:
            return []
        if row["age_gy"] is None:
            return []
        return isotope_record.sheet_rows(isotope_record.small_body_record(kind, isotope_record.galactic_gas_metallicity(row["galactic_radius_pc"]), row["age_gy"], row["ice_mass_fraction"], seed=object_id))   # GEN.2046: the age of its own material, drawn when it was made; a row made before v291 has none, and no age is taken for it
    star = conn.execute("SELECT metallicity_fe_h, age_gy FROM stars WHERE id = ?", (row["star_id"],)).fetchone() if row["star_id"] else None
    if star is None:
        star = conn.execute("SELECT metallicity_fe_h, age_gy FROM stars WHERE star_system_id = ? ORDER BY id LIMIT 1", (row["star_system_id"],)).fetchone()
    if star is None or star["metallicity_fe_h"] is None or star["age_gy"] is None:
        return []
    distance = row["distance_km"] if kind == "belt" else row["perihelion_distance_km"]
    snow_line = row["formation_snow_line_au"] if kind == "belt" else None
    return isotope_record.sheet_rows(isotope_record.small_body_record(kind, star["metallicity_fe_h"], star["age_gy"], row["ice_mass_fraction"], distance, snow_line, f"{row['star_system_id']}:{distance!r}"))


ECLIPSE_KEY = "longest_eclipse_hours"
"""str: The key of the moon's derived row for the longest eclipse in its planet's shadow (UX.205); it is worked out from the stored
orbit and the planet's radius when the sheet is made and is not a column."""


def _longest_eclipse(conn, kind, object_id):
    """The longest time a moon is in its planet's shadow in one pass, hours (`daylight.longest_eclipse_hours`), or `None` for a moon that
    orbits no planet, is never in the shadow or lacks the orbit."""
    moon = conn.execute("SELECT parent_type, parent_id, distance_km, period_years, parent_shadow_share FROM moons WHERE id = ?",
                        (object_id,)).fetchone()
    if moon is None or moon["parent_type"] != "planet" or not moon["parent_shadow_share"]:
        return None
    parent = conn.execute("SELECT radius_km FROM planets WHERE id = ?", (moon["parent_id"],)).fetchone()
    if parent is None or not moon["distance_km"] or not moon["period_years"]:
        return None
    hours = daylight.longest_eclipse_hours(moon["distance_km"], parent["radius_km"], _yr_to_h(moon["period_years"]))
    return hours or None


BAND_ROW_LABELS = (("mean_k", "Annual mean temperature"), ("swing_k", "Day and night swing (hottest to coldest)"), ("day_hours", "Mean day"),
                   ("night_hours", "Mean night"), ("longest_day_days", "Longest unbroken day"),
                   ("longest_night_days", "Longest unbroken night"), ("state", "State"))
"""tuple: The rows of the table of the bands (GEN.1108), `regional_temperature.BAND_FIELDS` in order, each with its label."""

BAND_LABELS = {"north_polar": "North polar", "north_middle": "North middle", "north_tropic": "North tropics", "equator": "Equator",
               "south_tropic": "South tropics", "south_middle": "South middle", "south_polar": "South polar",
               "day_center": "Day center", "day_middle": "Day side", "day_edge": "Day edge", "terminator": "Terminator",
               "night_edge": "Night edge", "night_middle": "Night side", "night_center": "Night center"}
"""dict: What the table of the bands calls each band or ring (`latitude_bands.NAMES`, `RING_NAMES`)."""


def _band_cell(field, value):
    """One cell of the table of the bands as an inline list: the quantity, or the state word; a band with no such figure (a locked world has no hours) is empty."""
    if value is None:
        return []
    if field == "mean_k":
        return [model.qty("temperature", value, "K", companions=False)]
    if field == "swing_k":
        return ["no swing"] if not value else ["\u00b1", model.qty("temperature difference", value / 2.0, "dK", companions=False)]
    if field in ("day_hours", "night_hours"):
        return [model.qty("time", value, "h")]
    if field in ("longest_day_days", "longest_night_days"):
        return [model.qty("time", value, "d")]
    return [str(value).capitalize()]


def bands_table(row):
    """
    The seven bands of a body side by side (GEN.1108): `{"locked", "bands": [{"key", "label"}], "rows": [{"key", "label", "cells"}]}`, one row for each of
    `BAND_ROW_LABELS` that any band holds, one cell (an inline list, empty where the band has none) for each band from the north pole to the south pole (the day center
    to the night center for a world that turns once an orbit). `None` for a body that stores no bands.
    """
    if row is None or row.get(regional_temperature.column(1, "mean_k")) is None:
        return None
    locked = row.get(regional_temperature.column(1, "state")) in latitude_bands.RING_STATES
    names = latitude_bands.RING_NAMES if locked else latitude_bands.NAMES
    bands = [{"key": name, "label": BAND_LABELS[name]} for name in names]
    rows = []
    for field, label in BAND_ROW_LABELS:
        cells = [_band_cell(field, row.get(regional_temperature.column(number, field))) for number in range(1, regional_temperature.BAND_COUNT + 1)]
        if any(cells):
            rows.append({"key": field, "label": label, "cells": cells})
    return {"locked": locked, "bands": bands, "rows": rows}


PRESSURE_KEYS = ("atmospheric_pressure_pa", "surface_pressure_pa")
"""tuple: The rows whose label follows the body's ground (`planet_type.pressure_label`, UX.297)."""


EXTRA_COLUMNS = {
    # table -> the columns the sheet reads beyond its specs' (the row providers below read them)
    "planets": (*regional_temperature.BAND_COLUMNS, "temp_mean_swing_k", "star_system_id", "star_id", "belt_order", "belt_rank", "lagrange_point", "lagrange_host_id"),      # GEN.1108: the table of the bands; the range on the mean temperature row. GEN.1511: the belt a promoted planet came from
    "moons": (*regional_temperature.BAND_COLUMNS, "temp_mean_swing_k"),
    "asteroid_belts": ("star_system_id", "star_id", "ice_mass_fraction", "distance_km", "formation_snow_line_au"),      # GEN.1420, GEN.1487: the isotope lines of the ices
    "comets": ("star_system_id", "star_id", "ice_mass_fraction", "perihelion_distance_km"),
    "interstellar_comets": ("ice_mass_fraction", "galactic_radius_pc", "age_gy"),      # GEN.1487: no host star, so the gas of the galaxy at its radius; GEN.2046: and the age of its material
    "asteroid_fields": ("ice_mass_fraction", "galactic_radius_pc", "age_gy"),
    "stars": ("lifespan_gy", "metallicity_fe_h", "age_gy", "star_system_id", "star_type"),    # GEN.1026: the carbon or S star row, UX.254: the chemistry rows
}
"""dict: The columns `sheet` reads of each table beyond the stored columns of its specs."""


def _sheet_row(key, label, value, raw=None, stored=True, absent=False, source=None, show_absent=False):
    """One row of the sheet (the shape `sheet` documents): `value` is the inline list, `text` is it as plain text."""
    return {"key": key, "label": label, "value": value, "text": inline_text(value), "raw": raw, "stored": stored,
            "absent": absent, "source": source, "show_absent": show_absent}


def _text_row(key, label, text, ratio):
    """A composition row whose value is one line of text (an isotope line)."""
    return _sheet_row(key, label, [text], raw=ratio)


def _gas_provider(conn, kind, object_id, row):
    """The partial pressure of each gas of a planet's or a moon's air (`_gas_rows`), the most abundant first."""
    for spec, pascals in _gas_rows(conn, kind, object_id):
        yield spec.group, _sheet_row(spec.key, spec.label, _value(spec, GAS_TABLES[kind][0], pascals), raw=pascals,
                                     absent=not pascals, show_absent=spec.key in SHOW_WHEN_ABSENT.get(kind, ()))


def _isotope_provider(conn, kind, object_id, row):
    """The isotope lines of a planet or a moon, from the record its isotope table keeps: the lines of `isotope_record.sheet_rows`, then those of the mantle (`mantle_sheet_rows`)."""
    recorded = conn.execute(f"SELECT isotope, fraction, initial_ratio FROM {ISOTOPE_TABLES[kind][0]} WHERE {ISOTOPE_TABLES[kind][1]} = ? ORDER BY id", (object_id,)).fetchall()
    for key, label, text, ratio in isotope_record.sheet_rows(recorded) + isotope_record.mantle_sheet_rows(recorded):
        yield "composition", _text_row(key, label, text, ratio)


def _small_body_provider(conn, kind, object_id, row):
    """The isotope lines of a belt, a comet, an interstellar comet or an asteroid field, worked out from its stored values (`_small_body_rows`)."""
    for key, label, text, ratio in _small_body_rows(conn, kind, object_id, row):
        yield "composition", _text_row(key, label, text, ratio)


def _eclipse_provider(conn, kind, object_id, row):
    """A moon's longest eclipse in its planet's shadow (`_longest_eclipse`); no row for a moon that has none."""
    eclipse = _longest_eclipse(conn, kind, object_id)
    if eclipse:
        yield "rotation", _sheet_row(ECLIPSE_KEY, "Longest eclipse in the planet's shadow", [model.qty("time", eclipse, "h")], raw=eclipse)


ICE_CAPPED_KEY = "ice_capped"
"""str: The key of the derived row that says a body is ice-capped (GEN.1572, `hydrosphere.ice_capped`); it is worked out from the stored hydrosphere, ice cover and mean surface temperature when the sheet is made, is not a column, and appears only for a body that is."""


def _ice_capped_provider(conn, kind, object_id, row):
    """The row that says a planet or a moon is ice-capped: one whose share of the surface under ice (`hydrosphere.ice_cover_share`) is above `hydrosphere.ICE_CAPPED_MIN_COVER`. No row for any other, nor for
    a row without the three columns that share is read from."""
    columns = row.keys()
    if not {"hydrosphere", "ice_cover_fraction", "surface_temperature_k"} <= set(columns):
        return
    share = hydrosphere.ice_cover_share(row["hydrosphere"], row["ice_cover_fraction"], row["surface_temperature_k"])
    if share > hydrosphere.ICE_CAPPED_MIN_COVER:
        yield "water", _sheet_row(ICE_CAPPED_KEY, "Ice-capped (ice over more than a quarter of the surface)", ["Yes"], raw=share)


def _module_rows_provider(conn, kind, object_id, row):
    """The derived rows the row modules work out, in this order: `clock_rows`, `heavy_rows`, `day_rows`, `sky_size_rows` and `deck_rows`. It is asked for every kind; each module gives rows for the
    kinds it serves and none for the rest."""
    for group, key, label, value, raw in (*clock_rows.rows(conn, kind, object_id), *heavy_rows.rows(conn, kind, object_id),
                                            *day_rows.rows(conn, kind, object_id), *sky_size_rows.rows(conn, kind, object_id), *deck_rows.rows(conn, kind, object_id)):
        yield group, _sheet_row(key, label, value, raw=raw)


def _influx_provider(conn, kind, object_id, row):
    """The mass of belt dust and comets that reaches a planet in a year (`influx_row.influx_kg_per_yr`); no row when none arrives."""
    arriving = influx_row.influx_kg_per_yr(conn, object_id)
    if arriving:
        yield "dust", _sheet_row(influx_row.INFLUX_KEY, "Belt dust and comets reaching it, a year", [model.qty("mass", arriving, "kg")], raw=arriving)


BELT_ORIGIN_KEY = "belt_origin"
"""str: The key of the derived row that names the belt a planet was made from (`_belt_origin_provider`); not a column."""


def _belt_origin_provider(conn, kind, object_id, row):
    """GEN.1511: the belt a planet was made from (GEN.1510) and its rank there, the parent a promoted planet keeps. The belt is the `belt_order`-th of its star's belts, as `query` counts them."""
    if row["belt_rank"] is None or row["belt_order"] is None:
        return
    belts = conn.execute("SELECT uid FROM asteroid_belts WHERE star_system_id = ? AND star_id <=> ? AND lagrange_point IS NULL ORDER BY orbital_index, id", (row["star_system_id"], row["star_id"])).fetchall()
    if row["belt_order"] >= len(belts) or belts[row["belt_order"]]["uid"] is None:
        return
    belt_id = object_uid.from_bytes(belts[row["belt_order"]]["uid"])
    yield "identity", _sheet_row(BELT_ORIGIN_KEY, "Made from a belt", [f"Belt {object_uid.format_id(belt_id)}, where it was body {object_uid.designation(belt_id, row['belt_rank'])}"])


TROJAN_PLANET_KEY = "trojan_planet"
"""str: The key of the derived row that names the giant a planet shares its orbit with (`_trojan_planet_provider`); not a column."""


def _trojan_planet_provider(conn, kind, object_id, row):
    """GEN.1151, GEN.1820: the giant a planet shares its orbit with and the point it stands at (`planets.lagrange_point`, `lagrange_host_id`), worded by `trojans.pair_text` (`L4 of Sun and Jupiter`)."""
    if row["lagrange_point"] is None or row["lagrange_host_id"] is None:
        return
    host = conn.execute("SELECT name FROM planets WHERE id = ?", (row["lagrange_host_id"],)).fetchone()
    star = conn.execute("SELECT name FROM stars WHERE id = ?", (row["star_id"],)).fetchone() if row["star_id"] else None
    if host is None or star is None:
        return
    side = "ahead of it" if row["lagrange_point"] == "L4" else "behind it"
    yield "identity", _sheet_row(TROJAN_PLANET_KEY, "Shares an orbit with", [f"{trojans.pair_text(star['name'], host['name'], row['lagrange_point'])}, 60 degrees {side} on the orbit"])


def _star_identity_provider(conn, kind, object_id, row):
    """The derived rows that say what kind of star it is, each only for a star that is one: the kind of variable (`VARIABILITY_KEY`), a carbon or S star among the asymptotic giants (`CARBON_KEY`), a
    chemically peculiar star (`PECULIAR_KEY`) and, in the physical group, the polar field of one that has a field (`PECULIAR_FIELD_KEY`)."""
    variable = variability.kind_of(row["state"], row["yerkes_class"], row["temperature_k"],
                                   None if row["mass_kg"] is None else _kg_to_msun(row["mass_kg"]))
    if variable:
        yield "identity", _sheet_row(VARIABILITY_KEY, "Variability", [variable])
    carbon = None
    if row["state"] == "asymptotic-giant" and row["metallicity_fe_h"] is not None:
        initial = agb_carbon.initial_mass_from_lifespan_sol(row["lifespan_gy"], row["metallicity_fe_h"])
        carbon = agb_carbon.kind_of(row["state"], initial, _kg_to_msun(row["mass_kg"]), row["metallicity_fe_h"], row["age_gy"])
    if carbon:
        yield "identity", _sheet_row(CARBON_KEY, "Carbon or S star", [carbon])
    peculiar = chemically_peculiar.of_star(row["yerkes_class"], row["mass_kg"], row["radius_km"], row["temperature_k"], row["age_gy"])
    if peculiar:
        yield "identity", _sheet_row(PECULIAR_KEY, "Chemically peculiar star", [peculiar.kind])
        if peculiar.field_gauss is not None:
            yield "physical", _sheet_row(PECULIAR_FIELD_KEY, "Polar magnetic field", [model.qty("magnetic field", peculiar.field_gauss, "G")],
                                         raw=peculiar.field_gauss)


def _star_composition_provider(conn, kind, object_id, row):
    """The derived composition rows of a star, all from one `_star_makeup`: its chemistry (`_chemistry_rows`), the body a polluted white dwarf accreted and the rate rock falls on it, then the isotope
    lines of its surface."""
    makeup = _star_makeup(conn, row)
    for sheet_row in _chemistry_rows(makeup):
        yield "composition", sheet_row
    for sheet_row in _pollutant_rows(conn, row, makeup):
        yield "composition", sheet_row
    for sheet_row in _pollution_rate_rows(conn, row, makeup):
        yield "composition", sheet_row
    for key, label, text, ratio in _star_isotope_rows(makeup, row):
        yield "composition", _text_row(key, label, text, ratio)


ROW_PROVIDERS = (
    # (applies(kind), provide(conn, kind, object_id, row) -> (group, row) pairs), in the order the sheet lists them
    (lambda kind: kind in GAS_TABLES, _gas_provider),
    (lambda kind: kind in ISOTOPE_TABLES, _isotope_provider),
    (lambda kind: kind in SMALL_BODY_SHEET_KINDS, _small_body_provider),
    (lambda kind: kind == "moon", _eclipse_provider),
    (lambda kind: kind in ("planet", "moon"), _ice_capped_provider),
    (lambda kind: True, _module_rows_provider),
    (lambda kind: kind == "planet", _influx_provider),
    (lambda kind: kind == "planet", _belt_origin_provider),
    (lambda kind: kind == "planet", _trojan_planet_provider),
    (lambda kind: kind == "star", _star_identity_provider),
    (lambda kind: kind == "star", _star_composition_provider),
)
"""tuple: The rows of a sheet beyond its specs (GEN.1666): each provider says which kinds it serves and yields `(group,
row)` pairs. A new kind of row is one provider here, not another block in `sheet`."""


def sheet(conn, kind, object_id):
    """
    The property sheet of one body.

    Args:
        conn: An open, read-only connection.
        kind (str): A key of `SPECS`: `star`, `planet`, `moon`, `belt`, `comet` or a phenomenon kind.
        object_id (int): The row id.

    Returns:
        dict: `kind`, `groups`: the non-empty groups in `GROUPS` order, each `{"key", "label", "rows"}`; a row is
            `{"key", "label", "value" (the inline list), "text" (it as plain text), "raw" (the stored number, `None` for text), "stored" (whether the column held a
            value), "absent" (none or 0), "source" (a one-line source for a physics row, UX.187, else `None`), "show_absent" (a page lists it even then)}`.
            Also `missing`: the sections of a planet's or a moon's page that hold only zeros (`missing`; empty for any other kind), and for a planet or a moon `bands`: the table of
            its bands (`bands_table`), `None` when it stores none.

    Raises:
        ValueError: For a kind with no sheet or a missing row.
    """
    specs = specs_for(kind)
    table = TABLES[kind]
    wanted = {spec.stored_column() for spec in specs}
    wanted.update(EXTRA_COLUMNS.get(table, ()))
    columns = ", ".join(sorted(wanted))
    row = conn.execute(f"SELECT {columns} FROM {table} WHERE id = ?", (object_id,)).fetchone()
    if row is None:
        raise ValueError(f"no {table} row with id {object_id}")
    by_group = {key: [] for key in GROUPS}
    pressure_label = planet_type.pressure_label(row["planet_type"]) if "planet_type" in row.keys() else None      # UX.297: a body with no ground shows its reference-level pressure under that name
    for spec in specs:
        stored = row[spec.stored_column()]
        value = _range_value(spec, table, stored, row)
        if spec.key == "zone" and kind in ("planet", "moon") and stored:
            value = _zone_value(stored, {s.key: row[s.stored_column()] for s in specs}, specs, table) or value
        label = pressure_label if pressure_label and spec.key in PRESSURE_KEYS else spec.label
        by_group[spec.group].append(_sheet_row(
            spec.key, label, value, raw=stored if isinstance(stored, (int, float)) else None, stored=stored is not None,
            absent=stored is None or stored == 0 or stored == "", source=source_of(kind, spec.key),
            show_absent=spec.group in SHOW_GROUPS or spec.key in SHOW_WHEN_ABSENT.get(kind, ())))
    # GEN.1666: every other row of the sheet comes from a provider in `ROW_PROVIDERS`, in that order.
    for applies, provide in ROW_PROVIDERS:
        if applies(kind):
            for group, sheet_row in provide(conn, kind, object_id, row):
                by_group[group].append(sheet_row)
    # The air by gas: a gas row's key is `p_<gas>`.
    air = {spec.key[2:]: pascals or 0.0 for spec, pascals in _gas_rows(conn, kind, object_id)} if kind in GAS_TABLES else {}
    if air:      # UX.309: the Venus-set gas line names only the gases the air holds above their floors
        for group_rows in by_group.values():
            for entry in group_rows:
                if entry["key"] == sulfur_cloud_set.COLUMN and entry["raw"] is None and row[sulfur_cloud_set.COLUMN]:
                    entry["value"] = [sulfur_cloud_set.sentence(row[sulfur_cloud_set.COLUMN], air)]
                    entry["text"] = inline_text(entry["value"])
    groups = [{"key": key, "label": GROUPS[key], "rows": rows} for key, rows in by_group.items() if rows]
    stored = {spec.key: row[spec.stored_column()] for spec in specs}
    result = {"kind": kind, "groups": groups, "missing": missing(kind, stored)}
    if table in ("planets", "moons"):
        result["bands"] = bands_table(row)
    return result
