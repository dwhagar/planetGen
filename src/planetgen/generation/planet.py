# planetgen/generation/planet.py

"""
Planet Generation
==================

This module defines the `Planet` class, the representation of a single
planet or moon within a star system. `Planet` itself holds the object's
state and its presentation (`to_paragraph_list`); the logic that determines
what a planet physically *is* lives in `planetPhysics`, and the logic that
determines whether/how life arises on it lives in `life` — both
operate on `Planet` instances passed in as arguments, rather than as
methods on the class, to keep generation concerns separate from the object
itself.

A `Planet` is constructed *without* life data (see `planetPhysics`'s module
docstring); `StarSystem` applies `life.apply_life_data` to every
planet and moon once the whole system has been generated.

The `AsteroidBelt` class, a simpler representation of an asteroid belt, is
defined separately in `asteroidData`.
"""

import math

from planetgen import tuning
from planetgen.generation import bodybeat
from planetgen.generation import abundance_tier, habitable_request, irregular_moons, prevalence
from planetgen.generation.config import SystemConfig
from planetgen.physics import isotope_record, ore_deposits
from planetgen.physics import adaptation_record, aerosols, exosphere, atmosphere, body_colour, body_strength, bulk_composition, class_code, climate_draws, constants, core_composition, daylight, giant_disk, giant_interior, habitability_world, hydrosphere, interior_heat, life_ages, life_classes, magnetism, moon_composition, ocean_tides, phosphorus_budget, planet_type, planets as planetPhysics, radiation, radiogenic, rings, surface_composition
from planetgen.physics.position import axis_property, velocity_axis_property
from planetgen.util import draw
from planetgen.generation.planetary_object import PlanetaryObject
from planetgen.util.format import (
    format_number, format_pressure_pa, format_temperature_k,
)


DEFER_MOONS = "defer"
"""str: A `moon_count` that builds the planet bare; the caller adds its moons later with `Planet.add_moons` (a request that draws
the planet again until it is the one wanted does not generate moons for the ones it throws away)."""


class Planet(PlanetaryObject):
    """
    A class representing a single planet or moon and all of its properties.

    This class encapsulates the physical characteristics, orbital data, and
    atmospheric conditions of a celestial body. It can represent both
    planets and moons, and includes a list of any moons it has.

    The generation process is flexible, allowing for fully random creation or
    generation based on specified parameters like radius, mass, or class;
    this generation work is delegated to `planetPhysics.generate_planet_properties`
    and related functions in that module, called from `__init__`. Life
    chemistry and evolutionary data are NOT set during construction — see
    `life.apply_life_data`, applied later by `StarSystem`.

    A planet reads whichever of the host star's own properties it needs
    (luminosity, mass, spectral type) directly off the `star` object it
    holds a reference to, rather than duplicating them into separate
    `Planet` attributes -- `star` is the single source of truth for
    everything star-related.

    `body_type` (values `'t'`/`'g'`) is this class's half of a lightweight
    discriminator shared with `AsteroidBelt` (whose `body_type` is always
    `'a'`): `StarSystem` holds `Planet` and `AsteroidBelt` instances
    together in one `planets` list and switches on `.body_type` to tell
    them apart. `Star.type`/`PairHost.type` is an unrelated,
    differently-shaped attribute (a full descriptive string like
    `"G2V Yellow Main Sequence Star"`, not a single-character code) that
    happens to share the same name on a different class.

    Attributes:
        system_config (SystemConfig): The shared SystemConfig object for the system.
        is_moon (bool): True if the object is a moon, False otherwise.
        moons (list): A list of `Planet` objects representing the moons of this planet.
        zone (str): The orbital zone of the planet ('h' for hot, 'e' for ecosphere, 'c' for cold).
        atm_molar_density (float): The molar density of the atmosphere.
        gravity (float): The surface gravity of the planet in g's.
        atm_density (float): The density of the atmosphere.
        surface_temperature (float): The surface temperature of the planet in Kelvin.
        density (float): The overall density of the planet in g/cm³.
        atmospheric_pressure (float): The atmospheric pressure at the surface in Pascals.
        mass (float): The mass of the planet in kilograms.
        atmosphere (str): The atmospheric composition.
        composition (str): The chemical composition of the planet, as a
                           descriptive string (contrast `AsteroidBelt.composition`,
                           a list of (component, concentration) tuples -- same
                           name, unrelated shape, on the two classes).
        radius (float): The radius of the planet in kilometers.
        planet_class (str): The classification of the planet (e.g., 'M', 'N').
        distance (float): The distance from the star in AU.
        body_type (str): 't' for terrestrial, 'g' for gas giant -- see the
                        class docstring for how this relates to `AsteroidBelt.body_type`
                        and the unrelated `Star.type`.
        scale_height (float): The atmospheric scale height in kilometers.
        hill_radius (float): The Hill radius of the planet in kilometers.
        min_orbit_distance (float): This body's own individual Hill
                                   radius x 5, in AU -- the outer bound
                                   for a *satellite*'s orbit around it
                                   (`planetPhysics.generate_moons`), and
                                   `StarSystem`'s own initial spacing
                                   estimate/belt-adjacent-planet spacing.
                                   Two real planets' minimum separation
                                   from each other uses their *mutual*
                                   Hill radius instead -- see
                                   `validation.min_distance_after_au`
                                   -- not this single-body value.
        name (str): The generated name of the planet or moon.
        life_class, life_class_variant (int, str or None): The life class that lives on the body, its number and its pigment or
                             habitat letter (`physics.life_classes`; set by `life.apply_life_data`, None until then or with none).
        life_class_best, life_class_best_score (str, int or None): The best-supported class and its score, 0 to 9.
        life_class_scores (dict or None): `{class id: score}` for every class the body supports (a score of 1 or more).
        life_living (list or None): The life classes that live on the body (GEN.1209): the dominant class first, each a dict (`physics.life_classes.LIVING_FIELD`).
        life_ages (list or None): The life ages of the body, the stretches of its life between mass extinctions, each a dict (`physics.life_ages.entries_of`, GEN.1746 slice 3); `None` for a body with no life.
        exosphere (list or None): What an airless body's exosphere holds, each species a dict of its column, its main source and its scale height (`physics.exosphere`, GEN.455 part B); `None` for a body with any air, a giant, a belt or one with no star's light.
        life_adaptations (list or None): What the life of the body had to become to live where it does, each a dict (`physics.adaptation_record.entries_of`, GEN.1808 and GEN.1809); `None` for a body whose life needs none or is of a class with no record.
        life_animal_grade (int or None): The grade of its animals, 0 none to 3 large and active (`physics.life_complexity`).
        life_complexity (float or None): The complexity index of its life class (`physics.life_complexity`).
        reflection_spectrum_visible (list): Visible-light reflection descriptors
                                            for any life present (set by
                                            `life.apply_life_data`, None until then).
        reflection_spectrum_non_visible (list): Non-visible-spectrum reflection
                                                descriptors for any life present
                                                (set by `life.apply_life_data`,
                                                None until then).
        habitable_zone (tuple): The inner and outer bounds of the host star's
                                habitable zone in AU (same value as `Star.habitable_zone`,
                                threaded down at construction time).
        star (Star): The Star object this planet orbits.
        volume (float): The planet's volume in km^3.
        period (float): The planet's orbital period in years.
        orbital_inclination_deg (float): The tilt of this body's orbital
                                         plane, in degrees, relative to its
                                         primary's reference plane: a
                                         planet's, the star's; a moon's, the
                                         plane its orbit is held to (GEN.1352,
                                         GEN.2045): its local Laplace plane for
                                         a regular moon, which is its planet's
                                         equator close in and its planet's
                                         orbit plane far out, the equator for
                                         a captured one (`planets.orient_moons`
                                         sets its position and velocity in the
                                         system's frame by it).
        orbital_ascending_node_deg (float): The longitude of the ascending
                                            node, in degrees -- together
                                            with `orbital_inclination_deg`,
                                            fully orients the orbital
                                            plane in 3D.
        eccentricity (float): The eccentricity of the orbit it was generated on (GEN.727); `distance` is its semi-major axis.
                              The light it gets goes by the orbit's mean flux, `1 / sqrt(1 - e^2)` times that of a circle.
        velocity_x_kms, velocity_y_kms, velocity_z_kms (float): This body's
                                   velocity, km/s, relative to its orbital
                                   anchor (the same one `position_x/y/z`
                                   is measured from): the tangent of its
                                   orbit where it is,
                                   `orbital_speed_kms` long. Set with the
                                   position (`planetPhysics.
                                   update_orbital_position`). With the
                                   position, the mass and the epoch it is
                                   the body's state; the nightly update
                                   moves it (`physics.body_state`, GEN.289),
                                   and there is no stored phase.
        position_x, position_y, position_z (float): This body's current
                                   Cartesian position, in AU, relative to
                                   its orbital anchor -- the star (or, for
                                   a binary system, the `PairHost`
                                   standing in for the system's combined
                                   center) for a planet, the parent planet
                                   for a moon. Made from `distance` and
                                   the orbital elements above (see
                                   `planetPhysics.update_orbital_position`);
                                   moved by the nightly update.
        orbital_speed_kms (float): This body's orbital speed where it was
                                   put, in km/s (the length of its
                                   velocity then; constant for a circle,
                                   and changed if `distance`/`period` are
                                   (see `StarSystem.validate_system`)).
        min_update_interval_years (float): The shortest `elapsed_years`
                                   worth calling `store.advance_orbital_phases`
                                   for (see
                                   `orbits.minimum_update_interval_years`).
                                   Not a narrative stat -- a guard value for
                                   the update path, derived purely from
                                   `period`.
        rotation_period_hours (float): This body's axial rotation period
                                       ("day length"), in hours.
        spin_axis_x/y/z (float): Unit spin axis in the orbit's frame (GEN.104,
                                 `physics.spin`); the spin vector is this
                                 times 2 pi / the rotation period.
        axial_tilt_deg (float): The angle, degrees, between that axis and the
                                orbit normal.
        mantle_redox (str or None): 'reduced', 'intermediate' or 'oxidized'
                                    (GEN.85, `physics.atmosphere`); `None`
                                    for a gas giant.
        mantle_delta_iw (float or None): The upper mantle's oxygen fugacity,
                                         log units above the iron-wustite buffer.
        gas_partials_pa (dict): The air: gas-table formula to partial pressure, Pa, only the gases above zero (stored in
                                the child tables `planet_gases` and `moon_gases`, DB.71; `physics.atmosphere`).
        life_stage (str or None): The latest `evolution.MILESTONE_KEYS` milestone the timeline reached (set by
                                  `life.apply_life_data`; `None` before any, or with no timeline).
        evolutionary_pace (str or None): How fast life evolves here, a `tuning.EVOLUTIONARY_TIMELINES` key (`fast`,
                                         `normal`, `slow`), drawn once by `life.apply_life_data`; `None` when the
                                         body has no life chemistry. Every sentence about the pace reads it.
        life_milestone_age_gyr, life_system_age_gyr (float or None): The milestone's age and the system's, Gy.
        life_age_abiogenesis_gyr ... life_age_technological_civilization_gyr (float or None): The age at which the
                                  world's pace reaches each milestone (`tuning.LIFE_SCHEDULE_FIELDS`, Gy; set by
                                  `life.apply_life_data` with the pace, `None` without one).
        flavor_key (str or None): The id of the flavor line `life.decide_flavor_text` drew from the tree
                                  `physics/flavor_tree.py` (`flavor_text` reads it).
        flavor_text_count (int): The number of flavor texts added to this planet.
    """

    _motion_done = False

    SERIALIZABLE_FIELDS = [
        "is_moon", "zone", "atm_molar_density", "gravity",
        "atm_density", "surface_temperature", "density", "atmospheric_pressure",
        "mass", "atmosphere", "composition", "radius", "planet_class", "distance",
        "body_type", "scale_height", "hill_radius", "min_orbit_distance", "name",
        *life_classes.BODY_FIELDS, life_classes.SCORES_FIELD, life_classes.LIVING_FIELD, life_ages.FIELD, adaptation_record.FIELD, exosphere.FIELD, "reflection_spectrum_visible",
        "reflection_spectrum_non_visible", "life_stage", "evolutionary_pace",
        "life_milestone_age_gyr", "life_system_age_gyr", *tuning.LIFE_SCHEDULE_FIELDS, "flavor_key",
        "flavor_text_count", "habitable_zone", "volume", "period",
        "orbital_inclination_deg", "orbital_ascending_node_deg", "eccentricity",
        "position_x", "position_y", "position_z", "orbital_speed_kms",
        "velocity_x_kms", "velocity_y_kms", "velocity_z_kms",
        "min_update_interval_years",
        "rotation_period_hours", "spin_axis_x", "spin_axis_y", "spin_axis_z", "axial_tilt_deg",
        *atmosphere.ATMOSPHERE_FIELDS,
        atmosphere.GAS_FIELD,
        *climate_draws.CLIMATE_FIELDS,
        *magnetism.BODY_FIELDS,
        *hydrosphere.HYDROSPHERE_FIELDS,
        *phosphorus_budget.COLUMN_FIELDS,
        *radiogenic.BODY_FIELDS,
        *interior_heat.BODY_FIELDS,
        *interior_heat.OUTPUT_FIELDS,
        *interior_heat.REGIME_FIELDS,
        *daylight.FIELDS,
        *ocean_tides.FIELDS,
        *bulk_composition.NEW_FIELDS,
        *core_composition.BODY_FIELDS,
        *giant_interior.BODY_FIELDS,
        giant_interior.LAYERS_ATTRIBUTE,
        *ore_deposits.COLUMN_FIELDS,
        ore_deposits.ATTRIBUTE,
        isotope_record.ATTRIBUTE,
        *surface_composition.COLUMN_FIELDS,
        *moon_composition.BODY_FIELDS,
        *rings.BODY_FIELDS,
        *radiation.BODY_FIELDS,
        *habitability_world.BODY_FIELDS,
        *aerosols.BODY_FIELDS,
        *body_colour.BODY_FIELDS,
        *body_strength.BODY_FIELDS,
        *planet_type.FIELDS, *class_code.FIELDS,
        "reflex_offset_x", "reflex_offset_y", "reflex_offset_z",
        "born_beyond_snow_line", "host_eccentricity", "oddities", "sky_suns", "cloud_decks", "air_history", "light_factor", "obliquity_min_deg", "obliquity_max_deg", "collision_count", "belt_order", "belt_rank", "lagrange_point",
    ]
    """
    Every attribute set by `__init__` (directly, or by the `planetPhysics`
    helpers it calls), excluding `star`/`system_config` (shared
    back-references, threaded into `from_dict` rather than serialized
    redundantly on every planet/moon) and `moons` (a nested list of further
    `Planet` dicts, handled separately in `to_dict`/`from_dict`). Covers
    moons too -- a moon is just a `Planet` with `is_moon=True`, and nesting
    is exactly 2 levels (a moon's own `moons` is always empty).
    """

    position_x = axis_property(0)
    position_y = axis_property(1)
    position_z = axis_property(2)
    velocity_x_kms = velocity_axis_property(0)
    velocity_y_kms = velocity_axis_property(1)
    velocity_z_kms = velocity_axis_property(2)
    """
    float: This body's offset from its orbital anchor, AU (the star, or a
    moon's parent planet): the "system" frame of `spatial`, its
    `SpatialPosition3D` (GEN.74), which `set_position_au` moves.
    """

    eccentricity = 0.0
    host_eccentricity = 0.0
    """float: The eccentricity of the orbit the body was generated on (GEN.727, `physics.orbit_elements`), beside `distance` and `period`; the
    orbit it is on now is whatever its state vector says (`orbit_from_vector`). A moon's `host_eccentricity` is its parent's, which the light
    it gets goes by. A circle by default: a body made without them is on one."""

    collision_count = 0
    """int: The mergers the planet architecture recorded for this planet (see `__init__`); 0 for a body made without them."""

    plan_slot = None
    """int or None: The slot of the star's planet plan the planet was made in (`StarSystem._generate_planets`, `physics.planet_architecture.Plan.seed`), which a trim of the planets (an
    instability, a merger, a planet over the orbit ceiling) leaves alone, so it names the planet's place in the star's orbits as the plan drew it (DB.75b). Stored as the planet's `body_history.born_index`;
    `None` for a planet made outside a plan (a pulsar's) and for one stored before the number was kept."""

    plan_core_kg = None
    """float or None: The core the planet's architecture seed grew it from, kg (GEN.1925: a giant's heavy-element budget, `physics/planetesimal_ejection`); `None` for a planet no seed made and for one loaded from the store (not stored)."""

    belt_member = None
    """dict or None: While a belt member promoted to a planet is being made, the member's record (`AsteroidBelt.members`); never stored (the planet keeps `belt_order` and `belt_rank`)."""

    belt_order = belt_rank = None
    """int or None: For a belt member promoted to a planet (GEN.1510), the belt's place among its star's belts and the member's rank in it, the pair `irregular_moons` names a body caught from a belt by;
    `None` for every other body. The member's designation, `<belt ID>.<rank in hex>`, and its page still resolve by them."""


    lagrange_point = None
    """str or None: `"L4"` or `"L5"` for a planet that shares its giant's orbit, 60 degrees ahead of it or behind it (GEN.1151, `generation/trojan_planet.py`); `None` for every other planet. Stored."""

    lagrange_host = None
    lagrange_host_db_id = None
    """The giant a trojan planet librates about (the object while generating, then the loader's link) and the `planets.id` a planet read back names as its host until the loader gives it the object. Not serialized: the row's host link names it."""

    light_factor = None
    """float or None: The share of its host's light a planet keeps after the eclipses of its sky (`physics/eclipses.py`, GEN.1484): below 1 for a circumbinary planet, `None` (all of it) for every other body."""
    obliquity_min_deg = None
    """float or None: The lowest tilt a free-spinning planet's axis reaches over the age of its star (`physics/obliquity_variation.py`, GEN.1535), degrees; `None` for a body that was not worked (`planets.settle_obliquity`)."""
    obliquity_max_deg = None
    """float or None: The highest tilt it reaches, degrees; `None` as `obliquity_min_deg`."""
    sky_suns = None
    """str or None: The other suns in a planet's sky as JSON text (`physics/sky_suns.py`, GEN.1458); `None` for a lone star, a moon, and a body not yet placed."""
    cloud_decks = None
    """str or None: Where a giant's hot-condensate clouds sit and the most each trace gas can hold, as JSON text (`physics/hot_cloud_deck.py`, GEN.1577); `None` for a body that is not a giant of a star."""
    air_history = None
    life_adaptations = None
    exosphere = None
    """str or None: The record of the body's air history as the short JSON text `physics/air_record.pack` makes (GEN.1745 slice 4b); `None` for a body that gets none (`air_record.eligible`) and for a body not yet through the life pass."""
    oddities = ()
    """tuple[str]: The ids of the oddities the body has (`physics/oddities.py`, GEN.1047), in table order; empty for none. Stored as comma separated text."""

    moon_origin = None
    moon_disk_system = None
    """str or None, DiskSystem or None: A moon's origin (`moon_composition.ORIGINS`, stored: DB.70) and its parent's circumplanetary disk while
    the moon is being generated (not stored itself; the giant keeps its numbers in `moon_composition.DISK_FIELDS`)."""

    reflex_offset_x = reflex_offset_y = reflex_offset_z = 0.0
    """
    float: Class-level defaults (schema v20) so a `Planet` reconstructed
    via `from_dict`'s `object.__new__`+`fields_from_dict` path still reads
    back `0.0` for a system saved before this field existed, rather than
    raising `AttributeError` -- same reasoning as `Star.a_crit_au`'s own
    class-level default. See this class's `__init__` for the full
    explanation of what this field means.
    """

    def __copy__(self):
        clone = object.__new__(type(self))
        clone.__dict__.update(self.__dict__)
        self._copy_build_record(clone)
        return clone

    def __deepcopy__(self, memo):
        import copy
        clone = object.__new__(type(self))
        memo[id(self)] = clone
        for name, value in self.__dict__.items():
            clone.__dict__[name] = copy.deepcopy(value, memo)
        return clone

    def __init__(self, system_config: SystemConfig, star, habitable_zone, distance,
                 radius=None, mass=None, zone_override=None, distance_override=None,
                 is_moon=False, moon_count=None, primary_mass_kg=None, moon_origin=None, moon_disk_system=None,
                 planned_objects=None, host_eccentricity=0.0, formation_distance_au=None, defer_climate=False, late_core=False, collision_count=0,
                 belt_member=None, belt_order=None, plan_eccentricity=None, trojan_of=None):
        """
        Initializes a Planet object with its physical and orbital properties.

        Life chemistry and evolutionary data are intentionally not set here;
        call `life.apply_life_data(planet)` separately once the whole
        system's planets and moons have been generated (this is done
        automatically by `StarSystem.__init__`).

        Args:
            system_config (SystemConfig): The shared SystemConfig object for the system.
            star (Star): The Star object this planet orbits. Its luminosity,
                        mass, and spectral type are read directly off this
                        reference wherever needed, rather than being passed
                        in and duplicated as separate `Planet` attributes.
            habitable_zone (tuple): A tuple containing the inner and outer bounds
                              of the habitable zone in AU.
            distance (float): The planet's distance from its star in AU.
            radius (float, optional): The radius of the planet in kilometers.
            mass (float, optional): The mass of the planet in kilograms.
            zone_override (str, optional): A single character ('h', 'c', 'e') to
                                           override the planet's calculated zone.
            distance_override (float, optional): An override for the planet's
                                                 distance, used in specific calculations.
            is_moon (bool, optional): Flag indicating if the object is a moon.
            moon_count (int, optional): An exact number of moons to generate
                                        for this planet (0 for none). Ignored
                                        if `is_moon` is True. If None, moon
                                        generation falls back to
                                        `system_config.MOONS`/random chance.
                                        `DEFER_MOONS` builds none yet (`add_moons`).
            primary_mass_kg (float, optional): The mass (in kg) of the body
                                               this one actually orbits, for
                                               Kepler's third law. Defaults to
                                               `star.mass` -- correct for an
                                               ordinary planet, but a moon
                                               orbits its parent planet, not
                                               the star (`generate_moons`
                                               passes the parent planet's own
                                               `mass` here).
            formation_distance_au (float, optional): Where the planet formed, AU, when that is not where it orbits (a pulsar's disk planet
                                         formed in the volatile-poor debris of a disrupted star, so inside any snow line); it sets
                                         whether the planet is ice-rich or dry (`bulk_draw.origin_of`). Defaults to the distance.
            collision_count (int, optional): How many mergers the planet architecture recorded in making this planet (the oligarchs
                                         that collided into it, `planet_architecture.Seed.merged` less its own); the gate of the
                                         impact oddities (`physics/oddities.py`, W10). Defaults to none.
            plan_eccentricity (float, optional): The eccentricity the planet architecture drew for this planet's slot and held to its neighbours (`planet_architecture.Seed.eccentricity`, GEN.1797);
                                         the planet takes it as its birth eccentricity (cut at its star's Roche limit) instead of drawing one. Defaults to a draw.
            trojan_of (tuple, optional): `(giant, point)` for a planet made at L4 or L5 of `giant` (GEN.1151): it takes the giant's orbit, its plane, node, periapsis and eccentricity, and stands 60 degrees ahead (`"L4"`) or behind (`"L5"`) in mean anomaly. Defaults to none.
            moon_origin (str, optional): For a moon, how it came to orbit its parent (`moon_composition.ORIGINS`), drawn by
                                         `generate_moons`: the orbit's inclination follows from it (GEN.714). A moon built
                                         without one keeps the old regular orbit.
            planned_objects (int, optional): How many planets and belts the system planned for this star: one means a single planet,
                                             whose eccentricity follows the broader law (GEN.727); `None` is taken as several.
            host_eccentricity (float, optional): For a moon, its parent planet's eccentricity (the light a moon gets goes by its
                                                 parent's orbit).
            late_core (bool, optional): Draw the planet as a core that finished growing after the gas disk was gone, so it captured no envelope
                                        (`envelope_capture`, GEN.1323). Only a request for a class that no planet with an envelope can be
                                        (a dense rocky world, V) asks for it (`StarSystem.build_planet`).
            belt_member (dict, optional): A member of an asteroid belt (`AsteroidBelt.members`) promoted to a planet (GEN.1510, `generation.belt_planets`): its mass, orbit (the eccentricity, plane,
                                          node, periapsis and place on it) and its rock, metal, water and ice shares are the member's, not drawn; everything else is the planet generator's, unchanged.
            belt_order (int, optional): With `belt_member`, the belt's place among its star's belts (`irregular_moons.belts_of`), kept with the member's rank (`belt_rank`) as the body's link to its belt.
            moon_disk_system (DiskSystem, optional): For a disk moon, its giant parent's circumplanetary disk
                                                     (`moon_composition.draw_disk_system`), shared by that parent's moons.
            defer_climate (bool, optional): Builds the body and its orbit's shape only (GEN.1282); the air, the class, the motion and the moons
                                            come with `finish_climate`, which `StarSystem.validate_system` calls once the spacing has
                                            settled the distance, so a planet the spacing pushes outward is not made twice. Ignored where
                                            `HABITABLE_WORLD` is False (that body is drawn again until its conditions are not a habitable
                                            request's).
        """
        self.system_config = system_config # Store SystemConfig
        self.is_moon = is_moon
        self.moon_origin = moon_origin
        self.moon_disk_system = moon_disk_system
        self.build.late_core = late_core or belt_member is not None       # GEN.1510: a belt member was built from solids and captured no envelope
        self.belt_member = belt_member
        self.belt_order = belt_order
        self.belt_rank = None if belt_member is None else belt_member["rank"]
        self.moons = []
        self.irregulars = irregular_moons.NO_IRREGULARS    # the small bodies the planet caught (GEN.1083); `StarSystem` fills them in once the system's belts stand
        # This planet's own reflex-offset "wobble" (schema v20) from its
        # moons' combined pull -- 0.0 by default (no moons yet), recomputed
        # by `planetPhysics.generate_moons` once `self.moons` is populated
        # below. Always 0.0 for a moon itself (moons never generate their
        # own moons). See `Star.reflex_offset_x`'s docstring for the same
        # concept on the star side.
        self.reflex_offset_x = self.reflex_offset_y = self.reflex_offset_z = 0.0
        self.zone = None
        # GEN.458: whether it formed beyond its star's snow line; `StarSystem` sets it once the orbits are final
        # (a moon takes its planet's), and it stays None for a planet whose host has no snow line to compare.
        self.born_beyond_snow_line = None
        self.oddities = ()      # the oddities the body is given (`oddities.apply`, GEN.1047)
        self.light_factor = None     # the share of its light it keeps after the eclipses of its sky (`eclipses.light_factor_of`, set with its air, GEN.1484)
        self.obliquity_min_deg = self.obliquity_max_deg = None     # the range the tilt wanders over (`planets.settle_obliquity`, GEN.1535)
        self.sky_suns = None    # the other suns of its sky (`sky_suns.suns_of`, set with the spin, GEN.1458)
        self.cloud_decks = None     # a giant's cloud decks and trace-gas ceilings (`hot_cloud_deck.generate`, set with its air, GEN.1577)
        self.air_history = None     # the record of its air history (`air_record.pack`, set at the end of the life pass, GEN.1745)
        self.exosphere = None        # an airless body's exosphere (`exosphere.generate`, GEN.455 part B; stored in `planet_exosphere` and `moon_exosphere`)
        self.life_adaptations = None        # what its life had to become to live where it does (`adaptation_record`, set at the end of the life pass, GEN.1808; stored by GEN.1809)
        self.collision_count = collision_count
        self.build.plan_eccentricity = plan_eccentricity      # GEN.1797: runtime build state, never stored
        self.build.trojan_of = trojan_of                      # GEN.1151: runtime build state, never stored
        if trojan_of is not None:
            self.lagrange_host, self.lagrange_point = trojan_of
        self.atm_molar_density = None
        self.gravity = None
        self.atm_density = None
        self.surface_temperature = None
        self.density = None
        self.atmospheric_pressure = None
        self.mass = mass
        self.atmosphere = None
        self.composition = None
        self.radius = radius
        self.planet_class = None    # derived from the finished body (`planetPhysics.apply_class`)
        self.distance = distance
        # Where the body formed, in AU (a moon's is its planet's), which decides whether its water is ice (`bulk_draw.origin_of`).
        self.formation_distance_au = (formation_distance_au if formation_distance_au is not None
                                      else distance_override if distance_override is not None else distance)
        self.body_type = None
        self.scale_height = None
        self.hill_radius = None
        self.min_orbit_distance = None
        self.name = None # Set by the owning StarSystem (names.bodies.name_bodies) once orbits are final.
        for field in life_classes.BODY_FIELDS:
            setattr(self, field, None)
        setattr(self, life_classes.SCORES_FIELD, None)
        setattr(self, life_classes.LIVING_FIELD, None)
        setattr(self, life_ages.FIELD, None)       # the life ages of the world (`life_ages.entries_of`, set at the end of the life pass, GEN.1746 slice 3)
        self.reflection_spectrum_visible = None
        self.reflection_spectrum_non_visible = None
        self.life_stage = None # Set later by life.apply_life_data, with the next three
        self.evolutionary_pace = None
        self.life_milestone_age_gyr = None
        self.life_system_age_gyr = None
        for field in tuning.LIFE_SCHEDULE_FIELDS:
            setattr(self, field, None) # The pace's milestone ages, set with the pace
        self.flavor_key = None # Set later by life.decide_flavor_text
        self.flavor_text_count = 0 # Initialize flavor text count for this planet
        self.orbital_inclination_deg = None
        self.orbital_ascending_node_deg = None
        self.eccentricity = 0.0
        self.host_eccentricity = host_eccentricity
        self.position_x = None
        self.position_y = None
        self.position_z = None
        self.velocity_x_kms = None
        self.velocity_y_kms = None
        self.velocity_z_kms = None
        self.orbital_speed_kms = None
        self.min_update_interval_years = None
        self.rotation_period_hours = None
        self.spin_axis_x = None
        self.spin_axis_y = None
        self.spin_axis_z = None
        self.axial_tilt_deg = None
        for field in atmosphere.ATMOSPHERE_FIELDS + magnetism.BODY_FIELDS + hydrosphere.HYDROSPHERE_FIELDS + core_composition.BODY_FIELDS + phosphorus_budget.COLUMN_FIELDS + radiogenic.BODY_FIELDS + interior_heat.BODY_FIELDS + interior_heat.OUTPUT_FIELDS + interior_heat.REGIME_FIELDS + daylight.FIELDS + ocean_tides.FIELDS + bulk_composition.NEW_FIELDS + rings.BODY_FIELDS + surface_composition.COLUMN_FIELDS + moon_composition.DISK_FIELDS + giant_interior.BODY_FIELDS + (giant_interior.LAYERS_ATTRIBUTE,) + ore_deposits.COLUMN_FIELDS + (ore_deposits.ATTRIBUTE,) + radiation.BODY_FIELDS + habitability_world.BODY_FIELDS + aerosols.BODY_FIELDS + body_colour.BODY_FIELDS + body_strength.BODY_FIELDS + planet_type.FIELDS + class_code.FIELDS:
            setattr(self, field, None)
        setattr(self, atmosphere.GAS_FIELD, {})

        # From the star, should not be changed.
        self.habitable_zone = habitable_zone
        self.star = star # Store the Star object

        # The primary is the star for an ordinary planet, but a moon orbits
        # its parent planet -- primary_mass_kg (defaulted to star.mass)
        # carries that distinction in from generate_moons below. Its Hill
        # sphere (set inside generate_planet_properties) uses it (GEN.138).
        primary_mass_kg = primary_mass_kg if primary_mass_kg is not None else star.mass
        self.primary_mass_kg = primary_mass_kg
        # Calculate physical/orbital properties (no life data yet). A system that bars habitable worlds does not draw the body again: the finished body
        # is judged on its conditions at the end of the system and dropped if it is one (GEN.1397).
        self.build.deferred_climate = None
        if defer_climate and system_config.HABITABLE_WORLD is not False:
            self._draw_body(zone_override, primary_mass_kg, planned_objects, distance_override)
            self.build.deferred_climate = (moon_count, distance_override)
            return
        self._draw_body(zone_override, primary_mass_kg, planned_objects, distance_override)
        planetPhysics.calculate_atmospheric_conditions(self, distance_override)
        planetPhysics.prepare_class(self)
        self._finish_motion_and_moons(primary_mass_kg, moon_count)
        self.belt_member = None       # made: the planet keeps `belt_order` and `belt_rank`, not the member's record

    def _draw_body(self, zone_override, primary_mass_kg, planned_objects, distance_override):
        """The body itself and the shape of its orbit, before any climate (what `__init__` does ahead of the air)."""
        planetPhysics.generate_planet_properties(self, zone_override)  # sets self.volume (km^3) and self.mass
        self.period = planetPhysics.calculate_orbital_period_years(self.distance, primary_mass_kg, self.mass)      # GEN.1934: the two masses together
        if self.build.trojan_of is not None:
            self.period = self.build.trojan_of[0].period      # a planet at L4 or L5 turns at its giant's own rate (the 1:1 lock that holds it 60 degrees away); the two-body period at the same distance (GEN.1934) would drift it off the point
        planetPhysics.calculate_surface_gravity(self)
        # Class M tiers, envelope dial: under a tier a share of the ecosphere's rocky planets is a late core (GEN.1323), one draw, made here once. `build.late_core` is a stored
        # plain attribute, so the settle at the final age (`refresh_at_final_age`) reads the decision and neither draws again nor brings the envelope back. Science: no draw.
        # The zone is the one held now: a planet moved across a zone edge later (`validate_system`, `reconcile_zone`) keeps this decision.
        share = abundance_tier.bare_share(self)
        if share > 0.0 and not self.build.late_core and draw.random() < share:
            self.build.late_core = True
        # Class M tiers, quiet interior (GEN.1721): under a tier a share of the candidates has volcanic gases that take less oxygen; one draw, made here once, and the
        # attribute is set only when the draw says so (a planet on `science`, or not drawn quiet, holds no such field: the golden digests list every field).
        quiet = abundance_tier.quiet_share(self)
        if quiet > 0.0 and draw.random() < quiet:
            self._quiet_interior = True
        # GEN.1323: the envelope the planet kept at the star's age now, on a circular orbit (settled again when the age and the orbit are final); before the orbit is
        # shaped, since the tide that wears an eccentricity down reads the radius
        planetPhysics.apply_envelope(self)
        # GEN.727: the eccentricity first, since the light a planet gets goes by its orbit's mean flux
        planetPhysics.generate_orbit_shape(self, primary_mass_kg, planned_objects, distance_override)

    def _finish_motion_and_moons(self, primary_mass_kg, moon_count, bare_moons=False):
        """What `__init__` does after the air and the prepared class (`planets.prepare_class`): the motion, whose spin makes the latitude bands, the class (GEN.1587: judged on the bands, which M, O, H, P and R
        read, so a request for one of them can be met), the age the body was made at and the moons."""
        if self._motion_done:       # GEN.1548: the orbit state was made earlier (`finish_motion`); the spin, which reads the air, is made now
            planetPhysics.generate_spin(self, primary_mass_kg)
        else:
            planetPhysics.generate_orbital_motion_properties(self, primary_mass_kg)
        planetPhysics.classify(self)
        self.build.age_drawn = self.star.age  # the age this body was made at; the star's rises once the planets are in (`planets.refinish_rocky`, GEN.992)

        if moon_count != DEFER_MOONS:
            self.add_moons(moon_count, bare=bare_moons)
        bodybeat.made()      # OPS.266: the sector's unit counts the body (a moon is a body of its own)

    def finish_motion(self):
        """
        Gives a body built with `defer_climate` its orbit's orientation, position and velocity (`planets.generate_orbit_state`, GEN.1548), which need only its mass and orbit, so the planets' own
        orbit work (secular exchange, resonant chains) can run before any air is made. A body that is not deferred, or is done, does nothing.
        """
        if self.build.deferred_climate is None or self._motion_done:
            return
        self._motion_done = True
        planetPhysics.generate_orbit_state(self, self.primary_mass_kg)

    def finish_climate(self, bare_moons=None):
        """
        Makes the air, the class and the moons of a body built with `defer_climate` (GEN.1282), at the distance it has now (and its motion first, if
        `finish_motion` has not). Called by `StarSystem._settle_to_final_age` once the planets' orbit work is done; a body that is not deferred does nothing. The moons of a planet are made bare (`finish_moons` takes their air once their orbits are settled) unless `bare_moons` is `False`: a belt planet's are made whole (`belt_planets.finish_planet`, PERF.290), as they were.
        """
        if self.build.deferred_climate is None:
            return
        self.finish_motion()
        moon_count, distance_override = self.build.deferred_climate
        self.build.deferred_climate = None
        planetPhysics.calculate_atmospheric_conditions(self, distance_override)
        planetPhysics.prepare_class(self)
        self._finish_motion_and_moons(self.primary_mass_kg, moon_count, bare_moons=(not self.is_moon) if bare_moons is None else bare_moons)
        self.belt_member = None       # made: a belt member promoted to a planet keeps `belt_order` and `belt_rank`, not the member's record (as `__init__` leaves a body built whole)
        bodybeat.settled()

    def finish_moons(self):
        """
        Makes the air, class and spin of the moons `add_moons(bare=True)` left bare (GEN.1548), each on the orbit it has now: the Kozai pumping and the tide have worn it by the time this
        is called, so the air is made once. Then what follows the moons' spin (no draws): their day and night shares and the tides of the seas. Moons that were made whole are left.
        """
        bare = [moon for moon in self.moons if planetPhysics.is_bare(moon)]
        if not bare:
            return
        for moon in bare:
            moon.finish_climate()
        for moon in self.moons:
            daylight.generate(moon, self)
        ocean_tides.generate(self)
        for moon in self.moons:
            ocean_tides.generate(moon, self)

    def add_moons(self, moon_count=None, bare=False):
        """
        Generates this planet's moons: an exact `moon_count` (0 for none) or, with `None`, whatever `system_config.MOONS` and the
        satellite draw allow. Called by `__init__`, and by a request that drew the planet bare (`DEFER_MOONS`) and keeps it.
        Never for a moon. With `bare` the moons are built without their air (GEN.1548: `finish_moons` makes it once their orbits are settled).
        """
        if self.is_moon:
            return
        if moon_count is not None:
            planetPhysics.generate_moons(self, moon_count=moon_count, bare=bare)
        elif self.system_config.MOONS is not False and (
                self.system_config.MOONS is True
                or self._draw_moons()):
            planetPhysics.generate_moons(self, bare=bare)
        elif self.system_config.MOONS is not False and self.body_type == "g" and prevalence.percent(self.system_config, "moons") > -100.0:
            planetPhysics.generate_moons(self, bare=bare, regular=False)      # GEN.1977: a giant that formed no disk has no regular moons, and its captured moon of planet size (GEN.1157) needs none
        # GEN.959: the moons' history with the planet's spin (outward drift, the fall of a moon into a ring, the planet's day), from its birth spin
        if self.moons and self.build.birth_spin is not None:
            planetPhysics.generate_spin(self, self.star.mass, birth=self.build.birth_spin)
        # GEN.767: the day and night shares, the moons' with their parent's shadow (no draws)
        daylight.generate(self)
        for moon in self.moons:
            if not planetPhysics.is_bare(moon):
                daylight.generate(moon, self)
        # GEN.1034: the open-ocean equilibrium tide of a world with a sea, from its star and its moons (no draws)
        ocean_tides.generate(self)
        for moon in self.moons:
            if not planetPhysics.is_bare(moon):
                ocean_tides.generate(moon, self)

    @property
    def giant_kind(self):
        return self.body_type

    @property
    def parent_kind(self):
        return "planet" if self.is_moon else "star"

    def orbit_mu_au3_per_year2(self):
        """AU^3/yr^2 of what the planet or moon orbits, from its circular
        orbit's radius and period (Kepler's third law), so it agrees with
        the velocity `update_orbital_position` gives it."""
        return (2.0 * math.pi / self.period) ** 2 * self.distance ** 3

    def _draw_moons(self):
        """Whether a planet left to chance gets moons: for a giant the chance that it formed a disk of its own (`giant_disk`, GEN.1977), for a small body the share of the hosting gate's
        `satellite-share` table for its population and size (GEN.761), for a rocky planet the impact moon's chance (GEN.962), moved by the run's moons prevalence (GEN.52)."""
        chance = planetPhysics.satellite_share(self)
        if chance is None and self.body_type != "g":
            chance = planetPhysics.impact_moon_chances(self)[0]    # GEN.962: a rocky planet's massive moon comes from a giant impact; GEN.2049: a large trans-Neptunian body's from the measured rate
        elif chance is None:
            chance = giant_disk.regular_system_chance(self)      # GEN.1977: a giant has a regular system when it formed a disk of its own, which its mass against the disk's thermal mass allows
        if prevalence.percent(self.system_config, "moons"):
            return draw.random() < prevalence.scaled_chance(self.system_config, "moons", chance)
        return draw.random() < chance

    def _encode(self, data):
        """`habitable_zone` is stored as a list (JSON has no tuple type); `moons` are serialized the same way,
        recursively."""
        data["habitable_zone"] = list(self.habitable_zone)
        data["moons"] = [moon.to_dict() for moon in self.moons]
        data["irregulars"] = self.irregulars.to_dict()

    @classmethod
    def from_dict(cls, data, star, system_config):
        """
        Reconstructs a `Planet` (or moon) from a dict in the shape
        `to_dict()` produces, without re-running generation. Recurses into
        `moons`, threading the same `star`/`system_config` into each one.

        Args:
            data (dict): A dict in the shape `to_dict()` produces.
            star (Star or PairHost): The system's star, threaded in
                                            rather than stored per-planet
                                            (see `StarSystem.from_dict`).
            system_config (SystemConfig): The system's shared config.

        Returns:
            Planet: The reconstructed planet or moon.
        """
        planet = cls._rebuild(data, system_config, star=star)
        planet.moons = [cls.from_dict(moon_data, star, system_config) for moon_data in data.get("moons", [])]
        return planet

    def _decode(self, data):
        # a rogue planet (GEN.1111) has no host and so no habitable zone of one's own
        self.habitable_zone = tuple(data["habitable_zone"]) if data.get("habitable_zone") is not None else None
        self.irregulars = irregular_moons.IrregularSet.from_dict(data.get("irregulars"))
        self.oddities = tuple(data.get("oddities") or ())

    @property
    def life_class_id(self):
        """The id of the life class that lives on the body (`"1a"`, `"4c"`, `"6"` ...), `None` for none."""
        return life_classes.class_id(self.life_class, self.life_class_variant)

    @property
    def has_timeline(self):
        """Whether the body has an evolutionary timeline (the system's age at which `life_stage` was reached), as
        against a class that only has a pace."""
        return self.life_system_age_gyr is not None

    @property
    def flavor_text(self):
        """The flavor line `flavor_key` names (`life.flavor_line`), or `None`."""
        from planetgen.generation import life
        return life.flavor_line(self.flavor_key)

    def gas_giant_depth(self):
        """
        The numbers behind a gas giant's depth sentences, from its already-computed reference-level pressure
        (`self.atmospheric_pressure`): the depth relative to the standard 1-atmosphere level from the isothermal
        barometric law used to derive that pressure (see planetPhysics.calculate_atmospheric_conditions), which holds
        over the fraction of a scale height that separates the two levels; the depth at which rising pressure turns
        the hydrogen from a molecular fluid into a liquid metal, and the temperature there (`_metallic_level`); and
        the pressure at the center.

        The deep numbers are the body's own (GEN.1935): the metallic level and the central pressure are read from its
        stored interior (`giant_interior.interior_of`, the layers its structure model placed), so the sentences agree
        with the layers the same page lists. Only a body that stores no interior falls back on the two closed forms:
        the ideal-gas dry adiabat down to `constants.HYDROGEN_METALLIZATION_PRESSURE_PA` and the central pressure of
        the analytic n=1 polytrope (Lane-Emden), `pi G M^2 / (8 R^4)`, which leaves a core out and so reads several
        times low for a giant that has one.

        Returns:
            dict: `depth_km` (below the 1 atmosphere level; negative above it), `doubling_km` (the depth over
                which pressure doubles), `transition_depth_km`, `transition_temperature_k` (both `None` for a giant
                whose hydrogen never turns metallic) and `core_pressure_pa`; or `None` if the scale height, pressure
                or temperature aren't available.
        """
        if not self.scale_height or not self.atmospheric_pressure or not self.surface_temperature:
            return None

        reference_pressure_pa = constants.STANDARD_ATMOSPHERE_PA
        adiabatic_exponent = (constants.ADIABATIC_INDEX_H2_HE - 1) / constants.ADIABATIC_INDEX_H2_HE
        radius_m = self.radius * 1000
        interior = giant_interior.interior_of(self)
        transition_depth_km, transition_pressure_pa = self._metallic_level(interior, adiabatic_exponent)
        return {
            "depth_km": self.scale_height * math.log(self.atmospheric_pressure / reference_pressure_pa),
            "doubling_km": self.scale_height * math.log(2),
            "transition_depth_km": transition_depth_km,
            "transition_temperature_k": None if transition_pressure_pa is None else self.surface_temperature
            * (transition_pressure_pa / self.atmospheric_pressure) ** adiabatic_exponent,
            "core_pressure_pa": (math.pi * constants.G * self.mass ** 2 / (8 * radius_m ** 4) if interior is None
                                 else interior.layers[-1].bottom_pressure_gpa * 1e9),
        }

    def _metallic_level(self, interior, adiabatic_exponent):
        """
        `(depth_km, pressure_pa)` of the level where a giant's hydrogen turns from a molecular fluid into a liquid metal (GEN.1935), `(None, None)` for a giant
        that has none. `interior` is the body's stored `GiantInterior`, or `None`.

        The level is the body's own: the bottom of the molecular layer of its interior, which the structure model placed at the body's drawn
        `metallization_pressure_gpa`, where the layer under it is a metallic fluid. An ice giant's envelope ends on its mantle well short of that pressure, and
        a small giant's center never reaches it, so neither has the level. A body that stores no interior falls back on the dry adiabat of an ideal gas from
        the reference level down to `constants.HYDROGEN_METALLIZATION_PRESSURE_PA`: with `T = T_0 (P / P_0)^k` the scale height grows with depth and
        `z = (H_0 / k) ((P_t / P_0)^k - 1)`. The depth used to be the isothermal `H_0 ln(P_t / P_0)` beside the adiabat's temperature for every giant: tens of
        times too shallow for a Jupiter (300 km where its own interior has 12,000), and a level of liquid metal stated for ice giants that have none. The
        temperature stated at the level is the ideal-gas adiabat's from the stored temperature in every case; the structure model's adiabat is not stored.
        """
        if interior is None:
            pressure_pa = constants.HYDROGEN_METALLIZATION_PRESSURE_PA
            ratio = pressure_pa / self.atmospheric_pressure
            return self.scale_height / adiabatic_exponent * (ratio ** adiabatic_exponent - 1.0), pressure_pa
        for upper, lower in zip(interior.layers, interior.layers[1:]):
            if upper.state == "molecular_fluid" and lower.state == "metallic_fluid":
                return self.radius * (1.0 - upper.bottom_radius_fraction), upper.bottom_pressure_gpa * 1e9
        return None, None

    def _gas_giant_pressure_depth_text(self):
        """
        Short sentences putting the gas giant's reference-level pressure into physical context (see
        `gas_giant_depth` for what each figure is and where it holds).

        Returns:
            list[str]: Descriptive sentences, or an empty list if `gas_giant_depth` has nothing.
        """
        depth = self.gas_giant_depth()
        if depth is None:
            return []
        depth_km = depth["depth_km"]
        doubling_km = depth["doubling_km"]
        if depth_km > 0:
            depth_sentence = f"That's about {format_number(depth_km)} km below the 1 atmosphere level, where pressure roughly doubles every {format_number(doubling_km)} km."
        else:
            depth_sentence = f"That's about {format_number(abs(depth_km))} km above the 1 atmosphere level, where pressure roughly doubles every {format_number(doubling_km)} km with depth."

        sentences = [depth_sentence]
        if depth["transition_depth_km"] is not None:        # GEN.1935: only a giant whose hydrogen turns metallic has the level
            sentences.append(f"Around {format_number(depth['transition_depth_km'])} km down, rising pressure would compress the atmosphere into a liquid metallic state near {format_temperature_k(depth['transition_temperature_k'])}.")
        sentences.append(f"Deep in the interior, the pressure at the center is on the order of {format_pressure_pa(depth['core_pressure_pa'])}.")
        return sentences

    def habitability_world(self):
        """
        The `habitability.World` of a scored rocky body and the compact-object host it was rated against
        (`None` for an ordinary star), or `None` for a gas giant or a body saved without scores. A planet
        of a pulsar, neutron star or black hole is rated as a lethal dose, as its stored score was.
        """
        if self.body_type != "t" or getattr(self, "eq_body", None) is None:
            return None
        values = habitability_world.values_from_body(self)
        if values.get("surface_temperature_k") is None:
            return None
        host = habitability_world.compact_host_name(getattr(self, "star", None))
        return habitability_world.world_from(values, lethal_host=host), host

from planetgen.generation import object_timing  # noqa: E402 -- registers the generators below (PERF.92)
object_timing.track(Planet, "planet", kind_after=lambda planet: "moon" if planet.is_moon else "planet")
