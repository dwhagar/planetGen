# planetgen/generation/system.py

"""
Star System Generation
======================

This module contains the `StarSystem` class, which is used to generate and
represent a full star system: its tree of stars (a lone star, a close or wide
pair, or more stars and dark members hung in orbit nodes) and each host's
planets, belts and comets. The `StarSystem` class orchestrates the creation of
the stars and their bodies, applying a set of procedural generation rules to
create a diverse and scientifically grounded star system.

The generation process can be customized through a variety of parameters
(`config.SystemConfig`), allowing for the creation of specific types of
systems, such as those with habitable worlds, asteroid belts, or a particular
star type. The class also includes methods for validating the system's orbital
mechanics, counting the number of celestial objects, and turning the system
into a JSON-ready dict and back (`to_dict`, `from_dict`); the pages and the
text descriptions are written from it by `planetgen.describe`.
"""

import dataclasses
import math
import re

from planetgen.generation import bodybeat, irregular_moons
from planetgen.generation.belt import AsteroidBelt, star_al26_ratio
from planetgen.names import tree_names
from planetgen.names.bodies import generate_star_word, name_bodies, wide_pair_first_word
from planetgen.generation.comet import Comet
from planetgen.generation import condition_request
from planetgen.generation.config import SystemConfig
from planetgen.generation.hosts import MEMBER, NODE, PRIMARY, SECONDARY, Host
from planetgen.generation.pair_host import PairHost
from planetgen.generation import (
    cloud as cloudContext, life as planetLife, mass_ratio, member_record, multistar, place_terms, prevalence, stored_trees, validation,
)
from planetgen.physics import stellar_evolution as evolution
from planetgen.physics import class_outcome, flavor_tree, habitability, insolation, interior_heat, magnetism, mass_loss, ocean_tides, pre_main_sequence, radiation, rings, wolf_rayet
from planetgen.physics import planets as planetPhysics
from planetgen import tuning
from planetgen.util import alive, detmath, draw, request_odds
from planetgen.util import log
from planetgen.generation import trojan_region
from planetgen.generation import trojan_planet, belt_birth, belt_planets, comet_abundance, disk_ejection, abundance_tier, habitable_request, cosmic_dust, late_accretion, pulsar_planets, remnant_orbits
from planetgen.generation.planet import DEFER_MOONS, Planet
from planetgen.generation.star import Star
from planetgen.physics import activity, bulk_draw, cai_zone, capture_windows, clearance_ledger, cluster_unbinding, comet_control, comet_supply, dark_light, debris_dust, disk_size, disk_truncation, effect_ledger, kozai_bodies, light_ledger, moon_resonances, planet_architecture, planet_mass, planet_zones, radiation_field, resonant_chains, spin, star_pair_tides, tide_sources
from planetgen.physics import system_tree
from planetgen.physics.system_tree import OrbitNode, TreeMember
from planetgen.physics.orbits import calculate_reflex_offset
from planetgen.generation import pair_orbit
from planetgen.physics import constants
from planetgen.physics import unit_registry as units
from planetgen.util.format import format_duration_seconds, format_period_years

_km_to_au = units.converter("km", "au")       # kilometers to AU, looked up once when the module loads

HELIOSPHERE_COMPRESSION_NOTED = 0.95
"""float: The system text mentions the surrounding cloud's squeeze only when
it leaves the heliosphere below this share of its open-space size."""

# Tracks the shape of `StarSystem.to_dict()`'s output (the serialized
# object graph), independent of
# `planetgen.db.store.SCHEMA_VERSION`, which tracks the *database's* DDL
# structure instead. A JSON export carries this number so `from_dict` can
# raise a clear error if a file's shape is newer than the code understands,
# rather than a confusing `KeyError`/`AttributeError` partway through
# reconstruction.
#
# Bumped 1 -> 2 to add S-type (wide) binary support: `binary_type`
# (None | "close" | "wide", the authoritative discriminator; the stored
# `is_binary` column means "this system has two stars", true for either
# configuration), `secondary_star` and
# `wide_binary` (both null unless `binary_type == "wide"`), and
# `secondary_planets` (the wide binary secondary's own independently
# generated planet list; empty otherwise).
#
# Bumped 2 -> 3 to add native star-bound comets (`comet.Comet`, see
# `_generate_comets`): `comets` and `secondary_comets`, the same
# "primary's own list" / "wide binary secondary's own independently
# generated list" split `planets`/`secondary_planets` already uses, kept
# as their own top-level keys rather than folded into `planets` (a
# `Comet`'s `distance_au` is a continuously-varying current position, not
# a fixed orbital-slot `distance` the way a `Planet`'s/`AsteroidBelt`'s
# is; see `_generate_comets`'s own docstring). A pre-v3 save has neither
# key: `from_dict` treats a missing key as `[]`, the same fallback
# `secondary_planets` already gets for a pre-wide-binary save.
#
# Bumped 3 -> 4 to add `orbit_nodes` (GEN.311): the stored tree of orbits the stars hang in, a list of dicts, one per node
# (`physics.system_tree.OrbitNode`); `[]` for a single star or a system that was never saved. A pre-v4 save has no key and
# reads as no nodes.
#
# Bumped 4 -> 5 to add `runaway_origin` (GEN.329): how a runaway star came to move so fast, `"supernova"` or `"dynamical"`
# (`None` for a system that is not a runaway). A pre-v5 save has no key and reads as `None`.
#
# Bumped 5 -> 6 to add `member_stars` and `star_slots` (GEN.630): the stars beyond the pair of a system of more than two stars
# and where each star hangs in the tree (`None`/`[]` for a single star and a pair). A pre-v6 save has neither key and reads
# as no members.
#
# Bumped 6 -> 7 to add `member_planets` (GEN.332): the planets and belts of each of `member_stars`, a list of lists in the
# members' order. A pre-v7 save has no key and reads as no planets of the members.
#
# Bumped 7 -> 8 to add `dark_members` (GEN.1013): the brown dwarfs, neutron stars and black holes that hang in the tree but
# are not stars of `stars`, a list of dicts (`stored_trees.DarkMember`). A pre-v8 save has no key and reads as none.
#
# Bumped 8 -> 9 to add `node_planets` (GEN.332, slice A): the circumbinary planets of the inner pair nodes of a tree, a list of
# `{"node_no", "planets"}` dicts. A pre-v9 save has no key and reads as none.
#
# Bumped 9 -> 10 to drop `wide_binary` (GEN.640, slice b): a wide pair's orbit is its node's (`pair_orbit`), already in `orbit_nodes`, so the key is no longer
# written or read.
# Bumped 10 -> 11 to drop the mutual orbit from a close pair's host (GEN.640, slice c): `PairHost` reads the pair's orbit from its node in `orbit_nodes`, so its dict
# holds no `binary_mutual_*`, `binary_primary_position_*`, `binary_secondary_position_*`, `binary_secondary_mass_fraction` or `_binary_separation_au`.
SERIALIZATION_SCHEMA_VERSION = 11


def _exceeds_orbit_ceiling(obj, orbit_ceiling_au):
    """
    True if `obj`'s own outer edge (`validation.reach_au`: `upper_limit` for
    an `AsteroidBelt`, or its apoapsis plus `min_orbit_distance`, 5x its own
    Hill radius, for a `Planet`) extends past `orbit_ceiling_au`.

    Used by `StarSystem._generate_planets` to enforce that a newly placed
    body's own sphere of influence, not just its central distance, stays
    inside a star's stability ceiling (see `StarSystem._orbit_ceiling_au`),
    mirroring the same `min_orbit_distance` idiom already
    used to space successive planets around one star (see
    `physics/planets.py`'s `min_orbit_distance`, `5 * hill_radius`). Without
    this, a candidate's *center* could sit just inside a tight,
    companion-driven S-type limit while its own Hill sphere still reached
    past it.

    Args:
        obj (Planet or AsteroidBelt): The most recently placed body.
        orbit_ceiling_au (float): The boundary to check against, in AU.

    Returns:
        bool: True if `obj` extends past `orbit_ceiling_au`.
    """
    return validation.exceeds_orbit_ceiling(obj, orbit_ceiling_au)


class StarSystem:
    """
    A class representing a star system, containing a central star and a list of planets.

    The `StarSystem` class is the main entry point for generating a complete star
    system. It initializes a central star and then procedurally generates a list
    of planets and other celestial objects orbiting it. The generation process
    can be influenced by a variety of flags, allowing for fine-tuned control over
    the final system's characteristics.

    The class handles the complex logic of placing planets in stable orbits,
    ensuring that the system is physically plausible. It also includes methods
    for counting the number of different types of objects in the system and
    generating a detailed, human-readable summary of the system's properties.

    Attributes:
        star (Star): The central star of the system.
        hosts (list): The stars that hold planets, each a `Host` whose `orbiters` are its `Planet` and
            `AsteroidBelt` objects (`primary.orbiters` for the system's own star; `all_planets` for every one).
        comets (list): A list of native `comet.Comet` objects bound to
            this star, kept separate from the orbiters since a comet's
            `distance_au` is a continuously-varying current position, not
            a fixed orbital-slot `distance` (see `_generate_comets`).
        planet_count (int): The total number of planets in the system.
        belt_count (int): The total number of asteroid belts in the system.
        comet_count (int): The total number of comets in the system.
        moon_count (int): The total number of moons in the system.
        hab_count (int): The total number of habitable worlds (overall PHI-6 Blue or Green, `habitability.is_habitable`).
        habitable_class_count (int): The planets and moons of a class that can carry life (`count_habitable_class_worlds`).
        habitable_request (str or None): How the system answers `system_config.HABITABLE_WORLD` (`habitable_request_status`): `"aim"` when a body meets the request's conditions and has life on it, else `"unmet"`.
        m_count (int): The total number of Class M worlds.
        system_flavor_text (str or None): The system-level flavor text sentence,
            decided once at generation time (or None if the roll didn't select one).
    """

    orbit_nodes = ()
    """tuple of `physics.system_tree.OrbitNode`: The tree of orbits the stars hang in (GEN.311). Empty until the system is
    saved (a generated binary's one node is made from its pair then, `db.orbit_trees.binary_nodes`) or for a single star;
    a loaded system has the tree that was stored. A system built from a tree (drawn, GEN.631, or a stored row's,
    `member_tree`) has its nodes from the start, a drawn tree's at `stored_trees.GENERATED_EPOCH_UNIX` until the save."""

    _ledger = None
    """Ledger or None: The clearance ledger of the stars as they are now (`ledger`); reset whenever the companions change."""

    placed_star = None
    """Star: The star the system was built around, the one a pre-placed row or a sector's draw made first (the tree's member 0).
    It is `stars[0]` unless a companion outweighs it, when the heavier takes the primary's place (GEN.631) and the placed star
    is a secondary or a member; what the place says of the star (its natal nebula, GEN.530) is said of this one (GEN.710).
    Set when the system is built, None for one loaded from the database."""

    member_stars = ()
    """tuple of Star: The stars beyond the pair (`stars[2:]`) of a system of more than two stars (GEN.630); empty for a
    single star and a pair. Each is stored as a `member` row of
    `stars`; its planets are the orbiters of its `Host` in `hosts` (GEN.332): bodies in the S-type window round the member
    (`physics.planet_zones`), drawn like a wide pair's secondary's and never under a `SLOTS` list or a forced habitable world.
    Members have no comets yet."""

    hosts = ()
    """list of Host: The stars that hold planets and the planets and belts of each (GEN.1664), in the order every pass over
    the system's bodies keeps: the system's star (a single star, or a close pair's host), a wide pair's secondary, each of
    `member_stars`, then each of `node_hosts`. `_sync_hosts` makes the list again whenever the tree changes (`build_ledger`)."""

    node_hosts = ()
    """tuple of PairHost: The inner pair nodes of the tree that hold circumbinary planets (GEN.332, slice A), each a host of the
    pair's two stars with `host_node_no` the node's number (`_make_node_hosts`): a `close` node other than the system's own pair whose
    two children are both stars and whose P-type window exists. Derived from the tree and the stars, made again by `build_ledger`."""

    # The planets of each of `node_hosts` are the orbiters of their hosts (GEN.332, slice A): bodies in the P-type window of the node
    # (`physics.planet_zones`), drawn from a stream of the node's own so no other draw of the system moves, never under a `SLOTS` list
    # or a forced habitable world. Planets only: a belt at a node needs `asteroid_belts.host_node_id`.

    star_slots = None
    """tuple or None: Where each star of `stars` hangs in `orbit_nodes`, as `(node_no, slot)` in `stars` order (slot 0 or
    1: the child of that node); `None` for a single star and for a pair on the one root node (the primary in slot 0, the
    secondary in slot 1). A system with `member_stars` or `dark_members` says it."""

    dark_members = ()
    """tuple of `stored_trees.DarkMember`: The members of the tree that are not stars of `stars` (GEN.1013): a brown dwarf, a
    neutron star, a black hole, hung in `orbit_nodes` with the mass and radius the tree drew, so the orbits, the node masses
    and the gravity are the drawn tree's. They have no planets and give no light here. Their `member_no` is the number in the
    plan, which `star_slots` does not use; the tree places them by `(parent_node_no, slot)`."""

    tree_built = False
    """bool: The system was built from the tree its scatter row stored and holds every member of it (GEN.315): the
    save deletes the row's stored members and nodes. False for a system generated whole and for a stored tree the
    build could not hold (a compact or brown-dwarf member)."""

    runaway_class = None
    """str or None: `"runaway"` or `"hypervelocity"` when the system moves
    unusually fast through the galaxy (`run_sector.flag_fast_stars`, schema
    v37); `None` for an ordinary one."""

    runaway_speed_kms = None
    """float or None: That speed, km/s; `None` unless `runaway_class`."""

    planetesimals_ejected_kg = 0.0
    """float: The planetesimals the system's giants and its disks threw out of it, kg (GEN.1918): what the giants' chaotic zones lost (`planetesimal_ejection`) and the share of each outer disk its giants
    ejected (`swept_hand_on`), less the bodies of rogue mass the rogue builders take (`disk_ejection`). Stored on the star system's row, where the light fields read it (`topup_stage.field_budget_kg`)."""

    runaway_decided = False
    """bool: A pre-placed O or B star whose seed already decided whether it is a runaway (GEN.329): the fill's field roll
    (`run_sector.flag_fast_stars`) leaves it alone."""

    runaway_origin = None
    """str or None: How a `"runaway"` star came to move so fast (GEN.329): `"supernova"` (its companion exploded) or
    `"dynamical"` (an encounter in a young group), recorded in the flags of its `stars` row. `None` for any other system;
    a hypervelocity star has none (the Hills mechanism)."""

    runaway_direction = None
    """tuple or None: The unit vector, galactic axes, it moves along beyond
    the galaxy's rotation (`galaxy.system_position.peculiar_velocity_ms`);
    `None` unless `runaway_class`."""

    unmet_requirements = ()
    """list of str: What `system_config` forced (a habitable world, an
    asteroid belt) that every placement attempt failed to give this
    system, e.g. a habitable world around a hot O star; empty when nothing
    was missed. A single-system run draws the system again, then saves its
    last try with a warning, or refuses it under `--strict`
    (`run_system.run_system`, GEN.49, GEN.81)."""

    def __init__(self, system_config: SystemConfig, galactic_center_dist_ly=None, compact_remnant=None,
                 primary_star_params=None, member_tree=None):
        """
        Initializes a StarSystem object, generating a star and its planets.

        This constructor orchestrates the entire star system generation process.
        It begins by creating a `Star` instance, which can be customized with
        flags to control its size and type. It then estimates the number of
        celestial objects the system can support and proceeds to generate them,
        placing them in orbit around the star.

        The generation logic can be influenced by several parameters, allowing for
        fine-tuned control over the final system's characteristics. For example,
        `config.HABITABLE_WORLD = True` raises the odds that a habitable planet
        is generated (it never forces one, GEN.1130), while `config.PLANETS = False` can be used to create a star
        with no orbiting bodies. `config.NUM_ORBITS` and `config.SLOTS` allow the
        number of orbits and the exact contents of specific orbital slots to be
        specified explicitly, overriding the random placement logic for those
        slots. The placement of planets is done sequentially, with each new
        planet's orbit being determined based on the position of the previous one
        to ensure a degree of realism in orbital spacing.

        If `config.NAME` is provided, it will be used as the name for the star
        system, overriding the default random name generation.

        Every `Planet` (and moon) is generated without life data (see
        `physics.planets`'s module docstring). Once all planets/moons exist,
        orbits are validated, and the star's age is the one it was made with (GEN.1546), this constructor makes one pass over
        every planet and moon and applies `planetLife.apply_life_data` and
        `planetLife.decide_flavor_text` to each, so evolutionary timelines
        reflect the star's final age and flavor text is a fixed fact by the
        time anything is ever rendered. The system-level flavor text
        (`self.system_flavor_text`) is decided the same way, once, right
        before this pass.

        Args:
            galactic_center_dist_ly (float, optional): This system's actual
                distance from the galactic center, in light-years, passed
                straight through to every `Star`/`PairHost` this
                system creates (see `Star.calculate_system_perimeter`'s
                docstring). `None` (the default) leaves every constituent
                star's Hill-sphere calculation on the radius that holds half of the
                galaxy's disk stars (`galaxy.scales`),
                the correct behavior for a system with no galaxy placement
                (e.g. a single `planetgen system` run).
            compact_remnant (BlackHole or NeutronStar, optional): A
                pre-built compact stellar remnant (see
                `generation/phenomena/compact_remnant.py`'s module docstring) to anchor this
                system in place of generating a normal `Star`. `None` (the
                default) generates an ordinary `Star` as usual. When given,
                the system draws no companions of its own: without a
                `member_tree` it is the remnant alone (`self.binary_type`
                stays `None` and `self.star` is exactly `compact_remnant`,
                unwrapped); with one, its companion stars are the stored
                tree's (GEN.1893). Used by `planetgen phenomenon
                --anchor-system` (`run_phenomenon.py`) and by a sector's
                pass over its stored remnants (`system_pass.py`).
            primary_star_params (dict, optional): A
                `stellar_evolution.star_params` dict to build the primary
                from with `Star.from_params`, rolling nothing about it: a
                pre-placed bright star, or a star drawn for its position's
                stellar population (`star_population`). Everything else
                (companion, planets, moons, belts, comets) is generated as
                usual around it.
            member_tree (stored_trees.StoredPlan, optional): The tree a scattered row stored (GEN.315), with
                `primary_star_params`: the system takes its other stars and the orbits between them from the tree and
                draws none of its own (`BINARY_SYSTEM` and `WIDE_BINARY` are not read). Each star is built from its
                stored seed, birth mass and the primary's age; a member that is not a star (a brown dwarf, a neutron star, a black
                hole) hangs in the tree as a `dark_members` entry (GEN.1013). A plan that is not `complete` (a tree with a
                member of a kind nothing builds) builds the primary alone. `None`: the system draws its own tree of stars
                (`_drawn_plan`, GEN.631).
        """
        self.system_config = system_config # Assign the passed SystemConfig instance
        self.lost_reservoirs = {}       # GEN.1493 slice 2: `{id(star): [late_supply.Early]}`, the stretches of a star no belt is left of (runtime only, not stored)
        # A bad CONDITIONS request or slot is refused here, before any draw: a check made after the star was drawn never ran for the stars that return early (a pulsar's planets, a post-AGB pair, a diskless black hole).
        if system_config.CONDITIONS and system_config.SLOTS:
            raise ValueError("CONDITIONS cannot be combined with SLOTS: a slot already names its conditions.")
        if system_config.CONDITIONS:
            try:
                condition_request.checked(system_config.CONDITIONS)
            except condition_request.ConditionError as error:
                raise ValueError(f"CONDITIONS: {error}.") from None
        for slot in system_config.SLOTS or ():
            condition_request.slot_conditions(slot)        # a slot that asks wrongly (an old class letter, a quantity that is not one) is refused before any draw
        # A run's prevalences (GEN.52) decide the measured features' flags
        # for this system before anything is drawn.
        prevalence.resolve(self.system_config)
        # Rolled once here (not left for each Star/PairHost to roll
        # its own) and passed identically to every constituent star below:
        # a binary pair's AU-scale separation is negligible next to its
        # light-year-scale galactic orbit radius, so both stars (and the
        # proxy standing in for the pair) move around the galaxy together,
        # sharing one phase, not three independent ones. See
        # `Star.__init__`'s `galactic_orbital_phase_deg` docstring.
        galactic_orbital_phase_deg = draw.uniform(0, 360)
        if compact_remnant is not None:
            self.star = compact_remnant
        elif primary_star_params is not None:
            self.star = Star.from_params(primary_star_params, self.system_config, name=self.system_config.NAME,
                                         galactic_center_dist_ly=galactic_center_dist_ly,
                                         galactic_orbital_phase_deg=galactic_orbital_phase_deg)
        else:
            with log.timed_phase("primary star generation"):
                self.star = Star(self.system_config, name=self.system_config.NAME,
                                  galactic_center_dist_ly=galactic_center_dist_ly,
                                  galactic_orbital_phase_deg=galactic_orbital_phase_deg) # Pass system_config and use its NAME
        self.primary_star = self.star # For single star systems, the primary is the star
        self.placed_star = self.star
        self.hosts = [Host(self.star, PRIMARY)]
        self.effect_ledger = effect_ledger.EffectLedger()  # GEN.1465: what each effect's code computed per body and source; written by `store.insert_star_system`, not read back
        self.architectures = []  # GEN.1111: `[(star, Architecture)]` of the plan each star's planets were built from, one per star in the order they were first planned; not stored (see `ejected_losses`). A list and not a dict keyed by `id(star)`: an address in a key made the sector differ from run to run (TEST.569)
        self.binary_type = None # None | "close" (P-type/circumbinary) | "wide" (S-type)
        # The nebula or supernova remnant around the system (the dict of `generation.cloud`): set by
        # `store.load_star_system`, and by `apply_cloud` when generation placed the system inside one (GEN.357).
        self.surrounding_cloud = None
        self.cloud_effects = None  # the `cloud.CloudEffects` of that cloud, set by `apply_cloud`; derived, not stored
        self.stars = [self.primary_star] # Keep track of individual stars

        self.tree_built = member_tree is not None and member_tree.complete
        placed_star = self.primary_star
        drawn = member_tree is None and compact_remnant is None
        plan = stored_trees.SINGLE if member_tree is None else member_tree
        wanted_kind = self._wanted_pair_kind() if drawn else None
        attempts = tuning.COMPANION_DRAW_ATTEMPTS if drawn else 1
        for attempt in range(attempts):
            if drawn:
                plan = self._drawn_plan()
            self._add_companions(plan, galactic_center_dist_ly, galactic_orbital_phase_deg)
            if not drawn or self._companions_fit(wanted_kind):
                break
            if attempt + 1 < attempts:
                self._remove_companions(placed_star)
        else:
            # No draw fit what the directives and the place asked: a forced pair is kept as the last draw made it (of the
            # kind `WIDE_BINARY` asks for, whatever its axis), any other system is the star alone.
            if (self._forced_star_count() or 1) < 2:
                self._remove_companions(placed_star)
            elif self.system_config.WIDE_BINARY is not None and self.binary_type != wanted_kind:
                self._remove_companions(placed_star)
                self._add_companions(plan, galactic_center_dist_ly, galactic_orbital_phase_deg, kind=wanted_kind)

        # The planets of every host are drawn again (same stars, fresh
        # positions) while what `system_config` asks of the primary is not
        # there: a habitable world under a request that does not stand
        # (`_habitable_request_stands`, GEN.1130), a requested asteroid belt
        # (`_belt_found`) or a planet that meets the forced conditions
        # (`_conditions_present`). After `MAX_SYSTEM_GENERATION_ATTEMPTS`
        # tries the last one stands, and `unmet_requirements` names what it
        # lacks. See `_generate_planets`.
        #
        # For an S-type binary, the primary and secondary are each generated
        # independently via their own `_build_host` (`_generate_planets`) call: the
        # secondary always gets `apply_guarantees=False` (see that method's
        # docstring), so a HABITABLE_WORLD request/ASTEROID_BELT guarantee or an
        # explicit SLOTS spec unambiguously describes the primary's own
        # list only. `_validate_cross_star_clearance` then prunes a body of
        # either list where the two stars' own disks would otherwise
        # gravitationally encroach on each other (every pair, GEN.1460; see
        # that method's docstring).
        self.build_ledger()
        if self._draw_tier_request():      # set only when given: a system on science holds no field of it (the golden digests list every field an object holds)
            self._tier_request = True
        self._request_draws_left = tuning.REQUEST_PLANET_DRAW_BUDGET
        for _attempt in range(tuning.MAX_SYSTEM_GENERATION_ATTEMPTS):
            with log.timed_phase(f"planet generation attempt {_attempt + 1}"):
                self.primary.orbiters = (self._build_host(self.star, apply_guarantees=True, circumbinary_floor=True)
                                         if self.system_config.PRIMARY_HOLDS_BODIES else [])

                if self.binary_type == "wide":
                    self.secondary.orbiters = self._build_host(self.secondary_star, apply_guarantees=False)
                    # Runs last, once both lists reflect their own truly final
                    # (post-validate_system, post-trim) positions (see that
                    # method's own docstring).
                    self._validate_cross_star_clearance()

                for host in self.hosts_of(MEMBER):
                    host.orbiters = self._generate_member_planets(host.star)
                for host in self.hosts_of(NODE):
                    host.orbiters = self._generate_node_planets(host.star)

                habitable_stands = self._habitable_request_stands()      # draws once under a request, so it runs on every attempt
            if habitable_stands and self._belt_found() and self._conditions_present():
                log.debug(f"Planet generation attempt {_attempt + 1}: kept ({len(self.primary.orbiters)} primary + "
                          f"{len(self.secondary.orbiters) if self.secondary else 0} secondary bodies; HABITABLE_WORLD="
                          f"{self.system_config.HABITABLE_WORLD}, ASTEROID_BELT={self.system_config.ASTEROID_BELT}).")
                break
            draw.redrawn("system.planets_regenerated")
            log.debug(f"Planet generation attempt {_attempt + 1}/{tuning.MAX_SYSTEM_GENERATION_ATTEMPTS}: "
                      f"retrying (habitable world required and found: {self._habitable_found()}, asteroid belt "
                      f"required and found: {self._belt_found()}).")

        if remnant_orbits.is_post_agb_pair(self.star):
            remnant_orbits.post_agb_disk(self.primary_star, self._orbit_floor_au(self.star))

        tide_sources.register(self.all_planets)  # GEN.1502: who else pulls on each body, for the spin history run again at the final age
        self._settle_to_final_age()

        self._promote_belt_members()

        self._add_trojan_planets()

        self._add_irregular_moons()

        self._add_trojan_regions()

        # Comets don't participate in the planet-slot retry loop above (see
        # _generate_comets' own docstring for why), so they're rolled once
        # here, after that loop has settled on a final planet/belt layout,
        # rather than inside it.
        with log.timed_phase("comet generation"):
            wide = self.binary_type == "wide"
            self.comets = self._generate_comets(
                self.star, validation.orbit_ceiling_au(self.primary_star) if wide else None, self.primary.orbiters)
            self.secondary_comets = self._generate_comets(
                self.secondary_star, validation.orbit_ceiling_au(self.secondary_star), self.secondary.orbiters) if wide else []

        # Each hosting star's own reflex-offset "wobble" (schema v20): see
        # `Star.reflex_offset_x`'s own docstring and
        # `orbits.calculate_reflex_offset`. Positions are now final (planet
        # placement/validation above is done), so this is computed once,
        # here, same as everything else in this pass.
        self._refresh_wobble()

        # Decided once, here, at generation time: the pages read this (`describe`)
        # rather than rolling again, so `system_flavor_count` counts it once.
        self.system_flavor_text = None
        if draw.random() < tuning.FLAVOR_CHANCE_SYSTEM and self.system_config.system_flavor_count < tuning.MAX_FLAVOR_TOTAL:
            option = flavor_tree.draw_line("system", None, star=self.primary_star)     # GEN.1430: the system scope of the flavor tree, drawn on the system's own stream
            if option is not None:
                self.system_flavor_text = option.text
                self.system_config.system_flavor_count += 1
                log.choice("System flavor text", option.text,
                           f"line {option.id}; roll passed FLAVOR_CHANCE_SYSTEM ({tuning.FLAVOR_CHANCE_SYSTEM}) and "
                           f"system_flavor_count ({self.system_config.system_flavor_count - 1}) was under "
                           f"MAX_FLAVOR_TOTAL ({tuning.MAX_FLAVOR_TOTAL})")
        else:
            log.debug("System flavor text: none (roll failed FLAVOR_CHANCE_SYSTEM or MAX_FLAVOR_TOTAL reached).")

        # All planets and moons are generated without life data (see physics.planets's
        # module docstring). The life data pass below applies it, in one pass over the
        # finished system, so evolutionary timelines are computed against the star's
        # final age (the one it was made with, GEN.1546). Flavor text is decided
        # in the same pass (after life data, since it reads life_stage) so it
        # too is a fixed fact before anything is rendered.
        with log.timed_phase("late accretion pass"):
            late_accretion.apply(self.all_planets, self.lost_reservoirs)      # GEN.1493: the belts are final, so the air of a rocky planet reads them for its late accretion
            cosmic_dust.apply(self.all_planets, [(self.star, self.comets), (getattr(self, "secondary_star", None), self.secondary_comets)])      # GEN.1542: the dust each takes in decides V8 of its sulfur cloud (with the hypotheses on)

        with log.timed_phase("snow line pass"):
            for obj in self.all_planets:
                if obj.body_type == 'a':  # A belt is not a body; GEN.442 gives it the stored line to read.
                    continue
                line = getattr(obj.star, "snow_line_au", None)
                obj.born_beyond_snow_line = None if line is None else planetPhysics.formed_beyond_snow_line(obj)      # GEN.1596: where it formed (the make-up reads that), not where it orbits now; none for a star with no line
                for moon in obj.moons:
                    moon.born_beyond_snow_line = obj.born_beyond_snow_line

        with log.timed_phase("ring pass"):
            for obj in self.all_planets:
                rings.apply(obj)  # GEN.732, GEN.1057: after the moons and the snow line are final
                planetPhysics.apply_ring_oddities(obj)  # GEN.1050: W9 names a ring that came from a fallen moon
                for moon in getattr(obj, "moons", ()):  # a belt has none
                    rings.apply(moon, obj)  # GEN.836

        with log.timed_phase("life data pass"):
            insolation.refresh_system(self)  # GEN.148: the light each planet sums over the stars, from their final orbits
            for obj in self.all_planets:
                if obj.body_type == 'a': # An asteroid belt carries no life data; it shows a line of the tree's belt scope (GEN.1433).
                    planetLife.decide_flavor_text_alone(obj, "belt")
                    continue
                self._finish_planet(obj)
                for moon in obj.moons:
                    self._finish_moon(moon, obj)
            for star in self.stars:
                planetLife.decide_flavor_text_alone(star, "star")      # GEN.1433: a star and a comet show a line of their own scopes, like a belt
            for comet in (*self.comets, *getattr(self, "secondary_comets", ())):
                planetLife.decide_flavor_text_alone(comet, "comet")
            if self._drop_barred_bodies():    # GEN.1275; GEN.1604: before the tides, so no tide or ledger row of a survivor counts a body that is not in the system
                self._refresh_wobble()
            self._tide_pass()  # GEN.1034: the final pass made the water again (a brine seep can end as an ice-covered ocean), and the tides follow it
            # The final pass can change a class, so what the config asked for is judged once, on the finished bodies.
            self.unmet_requirements = self._unmet_requirements()
            if self.unmet_requirements:
                log.debug(f"Planet generation gave up after {tuning.MAX_SYSTEM_GENERATION_ATTEMPTS} attempts "
                          f"without {' or '.join(self.unmet_requirements)}")
        self._fill_light_ledger()      # GEN.1465: the light and ultraviolet each body gets from each star, on the final bodies
        # The system takes the name the star was generated (or configured)
        # with; every star, planet and moon inside it is named from that
        # (see names/bodies.py).
        self._name = self.star.name
        self.star_words = None
        self.assign_names()

        self.planet_count, self.belt_count, self.moon_count = self.count_objects()
        self.hab_count, self.m_count = self.count_habitable()
        self.habitable_class_count = self.count_habitable_class_worlds()
        self.habitable_request = self.habitable_request_status()
        self.comet_count = self.count_comets()
        if log.debug_log_active():
            log.debug(f"System {self.name!r} finished: binary={self.binary_type or 'no'}, "
                      f"{self.planet_count} planets, {self.belt_count} belts, {self.moon_count} moons, "
                      f"{self.comet_count} comets, {self.hab_count} habitable.")

    @property
    def name(self):
        """The system's own name. A single star (or a close pair's host)
        carries it, so it's read from `star`; a wide pair's `star` is its
        primary, whose name adds its own word (see `names/bodies.py`), so
        that system keeps its name separately."""
        if self.binary_type == "wide" and getattr(self, "_name", None):
            return self._name
        return self.star.name

    @name.setter
    def name(self, value):
        """Renames the system: a wide pair's system keeps the name itself; any other system's star carries it."""
        self._name = value
        if self.binary_type != "wide":
            self.star.name = value

    def _tide_pass(self):
        """
        The ocean tide of every planet and moon from every body that pulls on it (GEN.1446, `tide_sources`): its host and companion stars, the other planets of
        its host, its own moons or its planet, and the other moons of its planet. Each pull is also noted in the effect ledger (GEN.1465) as a tide-raising
        acceleration, whatever its size.
        """
        planets = [obj for obj in self.all_planets if obj.body_type != 'a']
        for obj in planets:
            siblings = [other for other in planets if other is not obj and other.star is obj.star]
            for body, parent in ((obj, None), *((moon, obj) for moon in obj.moons)):
                sources = tide_sources.sources_of(body, parent, siblings)
                ocean_tides.generate(body, parent, tide_sources.raisers_of(sources, tide_sources.counted_by_ocean_tides(body, parent)))
                for source in sources:
                    self.effect_ledger.add("tide", body, source.body, tide_sources.acceleration_m_s2(body, source))
                primary = body.star if parent is None else parent
                for source_body, power in tide_sources.heating_by_source(body, sources, primary):
                    if power > 0.0:
                        self.effect_ledger.add("heating", body, source_body, power)

    def _fill_light_ledger(self):
        """
        Notes in the effect ledger (GEN.1465) what each star puts on each planet and moon as light and as far ultraviolet: the parts of the field at the
        distance the body's light was made on (`radiation_field.field_at`, GEN.1441), by source. It draws nothing and changes no value; a body with no
        air-solved distance (a belt) has none.
        """
        light_ledger.fill(self.effect_ledger, self.all_planets, lambda body, planet: None if body.body_type == "a" else body.build.air_light_au)

    @property
    def all_planets(self):
        """list: Every planet and belt of the system: the primary's (or a close pair's), the wide secondary's, then each
        member star's, then each inner pair node's."""
        return [body for host in self.hosts for body in host.orbiters]

    @property
    def primary(self):
        """Host: The host of the system's own star (a single star, or a close pair's host): `hosts[0]`."""
        return self.hosts[0]

    @property
    def secondary(self):
        """Host or None: The host of a wide pair's secondary star, `None` when the pair is not wide."""
        return next(iter(self.hosts_of(SECONDARY)), None)

    def hosts_of(self, role):
        """list of Host: The hosts of one `role` of `generation.hosts` (`PRIMARY`, `SECONDARY`, `MEMBER` or `NODE`), in order."""
        return [host for host in self.hosts if host.role == role]

    def _sync_hosts(self):
        """Makes `hosts` again from the stars and the tree (GEN.1664): the system's star, the wide secondary, each member, each node. A host in the same place with the same role keeps its orbiters."""
        wanted = [(PRIMARY, self.star)]
        if self.binary_type == "wide":
            wanted.append((SECONDARY, self.secondary_star))
        wanted += [(MEMBER, star) for star in self.member_stars]
        wanted += [(NODE, proxy) for proxy in self.node_hosts]
        old = self.hosts
        self.hosts = [Host(star, role, old[index].orbiters if index < len(old) and old[index].role == role else None)
                      for index, (role, star) in enumerate(wanted)]

    def apply_cloud(self, cloud, point_pc, rng=draw):
        """
        Puts the system inside `cloud` (GEN.357): the cloud becomes `surrounding_cloud` and its effects at `point_pc`, the
        system's position in the galaxy frame (parsecs), become `cloud_effects` (`cloud.effects_of`: the G0 of the cloud's
        hosts, the radiation tier and the 26Al enrichment). Called once the position is chosen, by `cloud.apply_in_sector`
        while a sector is generated and by GEN.99's regenerate in place. It leaves the planets as drawn: the rules that
        change them are GEN.358's, and nothing here is stored.

        Args:
            cloud (dict): As `generation.cloud` describes it.
            point_pc (tuple): The system's `(x, y, z)` in the galaxy frame, parsecs.
            rng: Where the enrichment is drawn from (`cloud.apply_in_sector` gives it a stream of its own).

        Returns:
            cloud.CloudEffects: The effects, also on `cloud_effects`.
        """
        self.surrounding_cloud = cloud
        self.cloud_effects = cloudContext.effects_of(cloud, point_pc, rng)
        return self.cloud_effects

    def node_label(self, host):
        """The name of the pair of an inner pair node `host` (GEN.332, slice A): the name its place in the tree gives it (`names.tree_names`, GEN.312): the system's
        name and the node's path code (`Voranthis B`, the pair of the stars `Voranthis Ba` and `Voranthis Bb`), the branch word and the code under a wide split."""
        return self._tree_names().nodes[host.host_node_no]

    def _tree_members(self):
        """The `TreeMember`s of the system's tree: each star of `stars` (the member number is its index there), then each of
        `dark_members` (numbered on from the stars), which weigh in the tree and give no light."""
        if not self.orbit_nodes:
            return [TreeMember(0, None, 0, _kg_to_msun(self.star.mass))]
        slots = self.star_slots or ((0, 0), (0, 1))
        members = [TreeMember(number, node_no, slot, _kg_to_msun(star.mass))
                   for number, (star, (node_no, slot)) in enumerate(zip(self.stars, slots))]
        members += [TreeMember(len(self.stars) + index, dark.parent_node_no, dark.slot, dark.mass_solar)
                    for index, dark in enumerate(self.dark_members)]
        return members

    @property
    def ledger(self):
        """
        The clearance ledger of the stars as they are now (`clearance_ledger.Ledger`, GEN.1014): the window of every host (each star
        of a wide pair or a further member, and a close pair's merged proxy), from the engulfment floor and the Holman and Wiegert
        limits of the tree to the tightest S-type limit above it. It is the one place the floor and the ceiling of a star's planets
        come from; derived from the tree and the stars, never stored. Built when first read after the companions change.
        """
        if self._ledger is None:
            explicit = self._explicit_request()
            self._ledger = clearance_ledger.Ledger(
                self.orbit_nodes, self._tree_members(),
                {number: self._engulfment_radius_au(star, explicit) for number, star in enumerate(self.stars)})
        return self._ledger

    def _ledger_host(self, star):
        """The `(kind, number)` of the ledger host that is `star`: a close pair's host is its pair node, any other star its number."""
        if getattr(star, "host_node_no", None) is not None:
            return planet_zones.P_TYPE, star.host_node_no       # the proxy of an inner pair node (`_make_node_hosts`)
        if self.binary_type == "close" and star is self.star:
            return planet_zones.P_TYPE, self.pair_node_no()
        return planet_zones.S_TYPE, next((number for number, other in enumerate(self.stars) if other is star), 0)

    def _planet_zones(self):
        """The windows of the ledger: the S-type window of every star in `stars` order and the P-type window of every node, each a
        `planet_zones.Zone`. A dark member has a window too (`Zone.host_no` from `len(stars)` on), which holds no planets."""
        return self.ledger.zones()

    def sibling_stars(self, number):
        """`(node, star numbers)`: the node star `number` of `stars` hangs from and the stars of the subtree beside it (a
        dark member beside it gives no light and is not listed)."""
        node, beside = planet_zones.sibling_of(self.orbit_nodes, self._tree_members(), number)
        return node, sorted(index for index in beside if index < len(self.stars))

    def build_ledger(self):
        """
        Builds the clearance ledger again and gives each star that has a companion above it, and a close pair's host, the outer limit
        of its window (GEN.332, GEN.1014): a member's S-type window against what hangs beside it, and a close pair's P-type window up
        to the S-type limit of the pair against the stars beside it, each held by every level above. Both are `a_crit_au`, which
        `validation.orbit_ceiling_au` reads for a wide pair's stars as well; the ledger is the only place that works it out. A lone
        star has none.
        """
        self._ledger = None
        radiation_field.attach(self.star, ())
        self.node_hosts = ()
        if not self.orbit_nodes or (len(self.stars) < 2 and not self.dark_members):
            self._sync_hosts()
            return
        ledger = self.ledger
        self.node_hosts = self._make_node_hosts(ledger)
        self._sync_hosts()
        hosts = [(planet_zones.S_TYPE, number, star) for number, star in enumerate(self.stars)
                 if self.binary_type != "close" or number >= 2]
        if self.binary_type == "close":
            hosts.append((planet_zones.P_TYPE, self.pair_node_no(), self.star))
        hosts.extend((planet_zones.P_TYPE, proxy.host_node_no, proxy) for proxy in self.node_hosts)
        for kind, number, star in hosts:
            limit = ledger.stability_limit_au((kind, number))
            if limit is not None:
                star.a_crit_au = limit
            self._attach_sources(ledger, kind, number, star)
        self._lose_disks_to_close_companions()

    def _lose_disks_to_close_companions(self):
        """
        A young star with a companion inside `disk_truncation.CLOSE_COMPANION_AXIS_AU` loses its disk sooner (GEN.1551, [R5225]: two thirds of such disks are gone within 1 Myr): the star was built before its companions were
        attached, with the time of a lone star, so a class II disk (`pre_main_sequence.draw_disk`) that the shorter time of the same draw has already ended is taken off it here. Nothing is drawn, so no stream moves; the
        embedded classes 0 and I are by age and stay.
        """
        for star in self.stars:
            if star.disk_kind != "class-ii" or not disk_truncation.has_close_companion(star):
                continue
            mass_sol = getattr(star, "initial_mass_sol", None) or _kg_to_msun(star.mass)
            if pre_main_sequence.disk_class(star.age * 1.0e9, pre_main_sequence.dispersal_yr(mass_sol, True)) == "III":
                star.disk_kind = star.disk_mass_solar = star.disk_inner_au = star.disk_outer_au = None

    def _make_node_hosts(self, ledger):
        """
        The proxies of the inner pair nodes that hold circumbinary planets (GEN.332, slice A): every `close` node of the tree other than
        the system's own pair (the proxy `star` serves that one) whose subtree holds stars only (no dark member and no `group` or `wide`
        node below it) and whose P-type window exists. Each is a `PairHost` of the node's two sides on the node's stored orbit, with
        `host_node_no` the node's number; a side that is a node is the host of that node (the system's own host where it is the system's
        pair), so a pair of pairs is a host of two hosts. It merges their mass and light as the system's own pair does. The proxy draws
        nothing the stream bound here does not settle. A node with a dark member or a wide pair below it has no planets yet.
        """
        if self.star_slots is None:
            return ()
        own = self.pair_node_no()
        nodes = {node.node_no: node for node in self.orbit_nodes}
        sub_nodes = {number: [node.node_no for node in self.orbit_nodes if node.parent_node_no == number] for number in nodes}
        star_children = {number: [index for index, (parent, _slot) in enumerate(self.star_slots) if parent == number] for number in nodes}
        dark_nodes = {dark.parent_node_no for dark in self.dark_members}

        def clean(number):
            """Whether node `number` can hold planets of its own: a `close` node with no dark member under it, two children
            (stars or nodes) and every node below it clean as well."""
            return (nodes[number].kind == "close" and number not in dark_nodes and len(star_children[number]) + len(sub_nodes[number]) == 2
                    and all(clean(sub) for sub in sub_nodes[number]))

        proxies = {}

        def proxy_of(number):
            """The host of node `number`: the system's own `star` for the system's close pair, else a `PairHost` of the node's
            two sides (a side that is a node is that node's host), made once and kept in `proxies`."""
            if number == own and self.binary_type == "close":
                return self.star
            if number not in proxies:
                sides = [(self.stars[index], self.star_slots[index][1]) for index in star_children[number]]
                sides += [(proxy_of(sub), nodes[sub].slot) for sub in sub_nodes[number]]
                (first, first_slot), (second, _second_slot) = sorted(sides, key=lambda side: side[0].mass, reverse=True)      # the heavier first (a stable sort: a tie keeps the tree's order)
                lead = self.primary_star
                with draw.bound(draw.Stream(f"node-host:{number}:{first.mass!r}:{second.mass!r}:{nodes[number].separation_km!r}")):
                    # (a star loaded from the database has no galactic distance: it takes the default, which only the Hill ceiling reads)
                    proxy = PairHost(self.system_config, first, second, nodes[number], galactic_center_dist_ly=getattr(lead, "galactic_center_dist_ly", None),
                                     galactic_orbital_phase_deg=lead.galactic_orbital_phase_deg, turned=first_slot == 1)
                proxy.host_node_no = number
                proxies[number] = proxy
            return proxies[number]

        return tuple(proxy_of(node.node_no) for node in self.orbit_nodes
                     if node.node_no != own and clean(node.node_no) and ledger.zone((planet_zones.P_TYPE, node.node_no)).exists)

    def _attach_sources(self, ledger, kind, number, star):
        """Gives `star` the other radiating objects its bodies see, each with the orbit it moves in against the host (GEN.1441, `radiation_field`): the
        stars of `stars` that hang elsewhere in the orbit tree. A dark member that glows (GEN.1501, `dark_light`) is one of them, and a `group` node has no orbit to average over, so a young
        system that is not hierarchical has none."""
        try:
            orbits = planet_zones.companion_orbits(ledger.zone((kind, number)), ledger.nodes, ledger.members)
        except ValueError:
            orbits = []
        offsets = self._offsets_from_host(ledger, kind, number)
        dark = self._dark_sources(ledger)
        normals = {}
        if offsets is not None:
            for member_no, axis, _eccentricity in orbits:
                if member_no < len(self.stars):
                    normals[member_no] = self._orbit_normal_about_host(ledger, kind, number, star, member_no, axis, offsets[member_no])
        radiation_field.attach(star, [radiation_field.Companion(self.stars[member_no] if member_no < len(self.stars) else dark[member_no], member_no, axis, eccentricity,
                                                                None if offsets is None else offsets.get(member_no), normals.get(member_no), dark=member_no >= len(self.stars))
                                      for member_no, axis, eccentricity in orbits if member_no < len(self.stars) or member_no in dark])

    def _dark_sources(self, ledger):
        """
        `{member_no: dark_light.DarkSource}` of the dark members of the tree that glow (GEN.1501), numbered on from the stars as the ledger numbers them: a brown dwarf and a neutron star by their
        age, a black hole by the winds of the stars beside it at their separations from it at the orbit nodes' epoch. A member that gives no light is left out.
        """
        if not self.dark_members:
            return {}
        age = getattr(self.primary_star, "age", None)
        try:
            places = system_tree.member_offsets_au(ledger.members, ledger.nodes, ledger.nodes[0].epoch_unix)
        except (ValueError, KeyError, IndexError):
            places = {}
        found = {}
        for index, member in enumerate(self.dark_members):
            number = len(self.stars) + index
            separations = []
            if number in places:
                separations = [detmath.dist(places[number], places[other]) if other in places else None for other in range(len(self.stars))]
            source = dark_light.source_of(member, age, dark_light.feeders_of(self.stars, separations))
            if source is not None:
                source.member_no = number
                found[number] = source
        return found

    ORBIT_NORMAL_FRACTION = 0.1
    """float: The share of a companion's period between the two places its orbit normal is worked from (GEN.1535); 0.1 keeps the two apart by a tenth of an orbit, which an eccentric orbit still crosses in its plane."""

    def _orbit_normal_about_host(self, ledger, kind, number, host, member_no, axis_au, first_offset):
        """
        The unit normal `(x, y, z)` of the plane that member `member_no` moves in about `host` (the star of the zone `(kind, number)`), in the system's frame, from its place now (`first_offset`) and a tenth of its period later
        (`_offsets_from_host` again at that time): the cross product of the two places, taken in the direction of the motion. `None` when the tree gives no places, the period is not known or the two are in line.
        """
        total_solar = _kg_to_msun(self.stars[member_no].mass + host.mass)
        if not (axis_au > 0.0 and total_solar > 0.0):
            return None
        period_s = math.sqrt(axis_au ** 3 / total_solar) * constants.SECONDS_PER_YEAR
        later = self._offsets_from_host(ledger, kind, number, epoch_shift_s=self.ORBIT_NORMAL_FRACTION * period_s)
        if later is None or member_no not in later:
            return None
        a, b = first_offset, later[member_no]
        cross = (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])
        length = math.sqrt(sum(c * c for c in cross))
        scale = math.sqrt(sum(c * c for c in a)) * math.sqrt(sum(c * c for c in b))
        if not scale > 0.0 or length < 1.0e-6 * scale:
            return None
        return tuple(c / length for c in cross)

    def _offsets_from_host(self, ledger, kind, number, epoch_shift_s=0.0):
        """`{member_no: (x, y, z)}`, each member's place from the host of the zone `(kind, number)` at the orbit nodes' epoch (shifted by `epoch_shift_s` seconds), AU, in the system's frame (GEN.1458);
        the host of a P-type zone is the center of mass of the pair of its node. `None` when the tree cannot give positions."""
        try:
            places = system_tree.member_offsets_au(ledger.members, ledger.nodes, ledger.nodes[0].epoch_unix + epoch_shift_s)
            if kind == planet_zones.P_TYPE:
                below = set(planet_zones.host_members(ledger.zone((kind, number)), ledger.nodes, ledger.members))
                pair = [member for member in ledger.members if member.member_no in below]
                total = sum(member.mass_solar for member in pair)
                origin = tuple(sum(member.mass_solar * places[member.member_no][axis] for member in pair) / total for axis in range(3))
            else:
                origin = places[number]
        except (ValueError, KeyError, ZeroDivisionError, IndexError):
            return None
        return {member_no: tuple(place[axis] - origin[axis] for axis in range(3)) for member_no, place in places.items()}

    def pair_node_no(self):
        """The node of the pair (`primary_star` and `secondary_star`): the root of a plain pair, else the lowest node above both
        (the node they hang from, unless a dark member or a sub-pair is between them), `None` for a single star."""
        if self.binary_type is None:
            return None
        if self.star_slots is None:
            return self.orbit_nodes[0].node_no
        parent = {node.node_no: node.parent_node_no for node in self.orbit_nodes}
        above = set()
        node_no = self.star_slots[0][0]
        while node_no is not None:
            above.add(node_no)
            node_no = parent[node_no]
        node_no = self.star_slots[1][0]
        while node_no not in above:
            node_no = parent[node_no]
        return node_no

    def _pair_node_and_turn(self):
        """`(node, turned)` of the pair: its `OrbitNode`, and whether the primary hangs under slot 1 of it, which turns the node's orbit half way round (`pair_orbit.pair_orbit`); `(None, False)` for a single star."""
        node_no = self.pair_node_no()
        if node_no is None:
            return None, False
        node = next(node for node in self.orbit_nodes if node.node_no == node_no)
        turned = False
        if self.star_slots is not None:
            parent = {n.node_no: (n.parent_node_no, n.slot) for n in self.orbit_nodes}
            at, slot = self.star_slots[0]
            while at != node_no:
                at, slot = parent[at]
            turned = slot == 1
        return node, turned

    @property
    def pair_orbit(self):
        """The orbit of the system's own pair (`pair_orbit.PairOrbit`), read from its node (GEN.640 slice b), `None` for a single star."""
        node, turned = self._pair_node_and_turn()
        if node is None:
            return None
        return pair_orbit.pair_orbit(node, self.primary_star.mass, self.secondary_star.mass, turned)

    @staticmethod
    def _draw_star_words(first_word, slots):
        """The branch words of a tree with wide splits (GEN.312): one for each child of each wide node, `slots` in order (`tree_names.word_slots`). The slot-0 child, the
        heavier, takes its word from the star name lists and the slot-1 child from the small/little/child ones (GEN.62), each distinct from the others and from the
        shared first word. A wide pair's two words are drawn the same way, the primary's first."""
        words = []
        for _node_no, slot in slots:
            words.append(generate_star_word(exclude=(first_word, *words), companion=slot == 1))
        return tuple(words)

    def _name_inputs(self):
        """`(nodes, members)` as `tree_names` takes them: the orbit nodes, and `(parent_node_no, slot)` of each star in `stars` order and then of each dark member."""
        nodes = self.orbit_nodes
        if not nodes:
            return (), []
        slots = self.star_slots or tuple((nodes[0].node_no, index) for index in range(len(self.stars)))
        return nodes, [*slots, *((dark.parent_node_no, dark.slot) for dark in self.dark_members)]

    def _tree_names(self):
        """The `tree_names.TreeNames` of this system's tree, drawing its branch words (`star_words`) if it has wide splits and none yet."""
        nodes, members = self._name_inputs()
        slots = tree_names.word_slots(nodes, members)
        if not slots:
            self.star_words = None
        elif getattr(self, "star_words", None) is None or len(self.star_words) != len(slots):
            self.star_words = self._draw_star_words(wide_pair_first_word(self.name), slots)
        return tree_names.name_tree(self.name, nodes, members, self.star_words or ())

    def dark_member_names(self):
        """The names of the dark members of the tree (`dark_members`, GEN.1013) in their order, from their place in it (GEN.312): `Voranthis B`."""
        return self._tree_names().members[len(self.stars):]

    def assign_names(self, name=None):
        """
        Names every star, planet and moon in this system from the system
        name (see `names/tree_names.py` and `names/bodies.py` for the scheme).

        Args:
            name (str, optional): A new system name to adopt first:
                `store.insert_star_system` and `store._set_reserved_name`
                pass the name the uniqueness reservation settled on, which
                may carry a decoration the generated name didn't.
        """
        if name is not None:
            self.name = name
        system_name = self.name
        tree = self._tree_names()
        if len(self.stars) == 1:
            # A star alone (with or without a dark member in its tree) is the system: it has the system's name.
            self.star.name = system_name
            hosts = [(system_name, self.primary.orbiters)]
        else:
            for star, star_name in zip(self.stars, tree.members):
                star.name = star_name
            if self.binary_type == "close":
                # The pair's one host is the proxy of its node, and it stands for the whole system (GEN.62).
                self.star.name = system_name
                hosts = [(tree.node_stems[self.pair_node_no()], self.primary.orbiters)]
            else:
                hosts = [(tree.member_stems[0], self.primary.orbiters)]
                if self.binary_type == "wide":
                    hosts.append((tree.member_stems[1], self.secondary.orbiters))
        for host in self.hosts_of(MEMBER):    # the stars beyond the pair (GEN.631)
            hosts.append((tree.member_stems[self.stars.index(host.star)], host.orbiters))    # GEN.332
        for host in self.hosts_of(NODE):    # GEN.332, slice A: a pair node's planets take the node's stem (`Voranthis B I`)
            hosts.append((tree.node_stems[host.star.host_node_no], host.orbiters))
        for prefix, bodies in hosts:
            name_bodies(prefix, bodies)

    def _generate_comets(self, star, ceiling_au=None, planets=()):
        """
        Rolls this star's own native comet population (see `comet.Comet`;
        the unbound `phenomena.rogue.InterstellarComet`, which always
        stands alone, is never made here).

        Comets deliberately don't participate in the planet-slot
        generation/retry loop above (`_generate_planets`/
        `validate_system`/`_orbit_ceiling_au`): a `Comet`'s `distance_au`
        is its current, continuously-varying position along a highly
        eccentric/arbitrarily inclined orbit, not a fixed slot in the
        orderly, Hill-sphere-spaced sequence a `Planet`'s/`AsteroidBelt`'s
        own `distance` occupies, so there's no orbital-overlap invariant
        for a comet to satisfy there. Instead this rolls independently,
        once per star, honoring `SystemConfig.COMETS`'s tri-state contract
        the same way `ASTEROID_BELT`/`HABITABLE_WORLD` do elsewhere:
        `True` always draws a count from `tuning.SYSTEM_COMET_COUNT_RANGE`
        (a star with a `ceiling_au` can keep fewer, see below), `False`
        forces none, `None` rolls the chance of
        `comet_abundance.presence_chance` (GEN.1775): certain for a star with
        an outer disk a giant scattered, else `tuning.SYSTEM_COMET_CHANCE`
        times the galaxy's comet abundance tier (none on `science`), then
        scaled by the `comets` prevalence (`prevalence.scaled_chance`).

        Args:
            star: The `Star` or `PairHost` this comet population is
                 bound to. Its `.mass` (the pair's own combined mass for
                 a close/P-type binary proxy, via `PairHost.mass`)
                 drives each comet's own orbital period, the same
                 `star.mass` a `Planet`'s own period calculation reads.
            ceiling_au (float, optional): For a star of a wide binary, its
                 stable limit (`validation.orbit_ceiling_au`): every comet
                 is an elliptical one whose whole orbit stays inside it
                 (GEN.228), re-rolled up to
                 `tuning.COMET_CEILING_ATTEMPTS` times and dropped when
                 none fits, so no comet's path crosses the companion. Without
                 it (a single star or a close pair) an elliptical comet's
                 orbit stays inside the star's own Hill sphere
                 (`validation.orbit_ceiling_au`, GEN.591) and a parabolic
                 comet leaves it by design.
            planets (list, optional): This star's planets and belts as they are final (GEN.1457). The most massive giant among them
                 (`comet_control.controlling_giant_au`) is the planet the Jupiter-family comets belong to: their orbits are drawn
                 about it (`Comet`'s `giant_au`). A star with no giant draws its comets as before.

        Returns:
            list: Newly generated `Comet` objects, zero or more.
        """
        if self.system_config.COMETS is False:
            return []

        belts = [body for body in planets if body.body_type == 'a']
        family_weights = comet_supply.family_weights(belts)
        # GEN.1775: a star holds comets where its own outer disk was scattered (the physics); the tier of the galaxy (`comet_abundance`) gives the others the registered stand-in chance times its multiplier, none on science
        chance = comet_abundance.presence_chance(self.system_config, family_weights is not None)
        has_comets = self.system_config.COMETS is True or draw.random() < prevalence.scaled_chance(self.system_config, "comets", chance)
        if not has_comets:
            return []

        count = draw.randint(*tuning.SYSTEM_COMET_COUNT_RANGE)
        primary_mass_solar = _kg_to_msun(star.mass)
        giant_au = comet_control.controlling_giant_au(planets)
        supply = {"family_weights": family_weights, "nucleus_top_km": comet_supply.nucleus_top_km(belts)}       # GEN.1765: read from the star's outer disks where it has them
        cloud_au = self._cloud_aphelion_limit_au(star, primary_mass_solar)
        if ceiling_au is None:
            # A closed orbit stays inside the star's own Hill sphere (GEN.591) and the cloud the passing stars leave it (GEN.1466); a parabolic comet leaves it by design.
            hill_au = min(validation.orbit_ceiling_au(star), cloud_au)
            return [Comet(self.system_config, primary_mass_solar, ceiling_au=hill_au, star=star, giant_au=giant_au, **supply) for _ in range(count)]
        ceiling_au = min(ceiling_au, cloud_au)
        comets = []
        for _ in range(count):
            for _attempt in range(tuning.COMET_CEILING_ATTEMPTS):
                comet = Comet(self.system_config, primary_mass_solar, orbit_type="elliptical", ceiling_au=ceiling_au, star=star, giant_au=giant_au, **supply)
                if validation.comet_fits_ceiling(comet, ceiling_au):
                    comets.append(comet)
                    break
                draw.redrawn("comet.ceiling")
        return comets

    def _cloud_aphelion_limit_au(self, star, primary_mass_solar):
        """
        The farthest, in AU, a comet of `star` may reach from it, from the passing stars of its place (GEN.1466): the cloud's edge as a semi-major axis (`place_terms.cloud_limit_au`, for the star's mass and age) doubled to the
        aphelion of a comet of long period, whose eccentricity is near 1 (aphelion `a (1 + e)`). Infinite where nothing passes or the star has no age.
        """
        terms = getattr(self.system_config, "PLACE_TERMS", None) or place_terms.SOLAR_NEIGHBOURHOOD
        return 2.0 * place_terms.cloud_limit_au(terms, primary_mass_solar, getattr(star, "age", None) or 0.0)

    @staticmethod
    def _reflex_children(planets):
        """
        Builds the `(mass_kg, x_au, y_au, z_au)` list
        `orbits.calculate_reflex_offset` expects, out of a `planets`-shaped
        list (the orbiters of `self.hosts`). It leaves out the
        `AsteroidBelt` entries (`body_type == 'a'`): a belt is spread all
        round its orbit and has no one position to pull the star toward.
        `store.advance_orbital_phases` leaves them out the same way, since
        it sums the `planets` table and belts are stored in a table of
        their own.

        Args:
            planets (list): `Planet`/`AsteroidBelt` objects.

        Returns:
            list: `(mass_kg, x_au, y_au, z_au)` tuples, one per real planet.
        """
        return [(p.mass, p.position_x, p.position_y, p.position_z) for p in planets if p.body_type != 'a']

    def _special_companion_chance(self):
        """
        The chance of a companion the primary's own kind sets in place of the star-count table's (`None`: the table's):
        a protostar has the multiplicity of Perseus' Class 0 and Class I protostars (GEN.242), a Wolf-Rayet star a companion
        in 52% (WN) or 90% (WC and WO) of cases (GEN.243).
        """
        primary = self.primary_star
        initial_mass = getattr(primary, "initial_mass_sol", None)
        protostar_chance = (None if initial_mass is None or primary.age is None else
                            pre_main_sequence.companion_chance(initial_mass, primary.age * 1.0e9))
        if protostar_chance is not None:
            return protostar_chance
        if getattr(primary, "yerkes_class", None) == wolf_rayet.CLASS:
            return wolf_rayet.companion_chance(primary.type)
        return None

    def _wanted_pair_kind(self):
        """
        The kind of pair (`close` or `wide`) this system's directives ask for, `None` for whatever the tree draws:
        `WIDE_BINARY` forces it, and a `wide_binary` prevalence (ADM.45) moves the share of wide pairs among the pairs.
        """
        config = self.system_config
        if config.WIDE_BINARY is not None:
            return "wide" if config.WIDE_BINARY else "close"
        if prevalence.percent(config, "wide_binary"):
            chance = prevalence.scaled_chance(config, "wide_binary", prevalence.USUAL_SHARES["wide_binary"])
            return "wide" if draw.random() < chance else "close"
        return None

    def _drawn_plan(self):
        """
        The tree of stars around the primary this system draws for itself (`multistar.draw_member_tree`, at the odds of the
        `star-count` table), as a `stored_trees.StoredPlan`, every member in it: the ones a build cannot make from a birth mass
        and an age (a brown dwarf, a neutron star, a black hole) stay as dark members (GEN.1013). `BINARY_SYSTEM` forces no companion
        (`False`) or a pair (`True`); a protostar's or Wolf-Rayet star's own chance of a companion (`_special_companion_chance`)
        and a `binary_system` prevalence move how many systems have one.
        """
        config = self.system_config
        primary = self.primary_star
        if config.BINARY_SYSTEM is False or primary.age is None:
            return stored_trees.SINGLE
        count = self._forced_star_count()
        at_least_two = False
        special = self._special_companion_chance()
        percent = prevalence.percent(config, "binary_system")
        placed = multistar.Placed("star", _kg_to_msun(primary.mass), place_terms.born_mass_solar(primary),
                                  fe_h=getattr(primary, "metallicity_fe_h", None), record=member_record.of_star(primary))
        if count is not None:
            pass
        elif special is not None:
            if draw.random() < special:
                at_least_two = True
            else:
                count = 1
        elif percent < 0.0:
            if draw.random() < -percent / 100.0:
                count = 1
        elif percent > 0.0:
            weights = multistar.star_count_weights(placed.birth_mass_solar)
            share = 1.0 - weights[0] / sum(weights)     # this star's usual chance of a companion
            at_least_two = draw.random() < min(1.0, (percent / 100.0) * share / max(1.0 - share, 1.0e-9))
        age_yr = primary.age * 1.0e9

        # The widest axis the place keeps (GEN.103), for a pair of the primary and a companion of the mean mass ratio.
        terms = getattr(config, "PLACE_TERMS", None) or place_terms.SOLAR_NEIGHBOURHOOD
        limit_au = place_terms.wide_axis_limit_au(
            terms, placed.birth_mass_solar * (1.0 + mass_ratio.mean_ratio(placed.birth_mass_solar)), primary.age)

        # A star of a type the directives named can be older than the model's lifetime for its mass: the tree is drawn at
        # the end of that lifetime, the star itself keeps its age.
        draw_age_yr = min(age_yr, 0.95 * evolution.main_sequence_lifetime_gy(placed.birth_mass_solar) * 1.0e9)

        def tree(n_stars):
            for tree_age_yr in (age_yr, draw_age_yr):
                try:
                    return multistar.draw_member_tree(
                        placed, tree_age_yr, max_stars=config.MAX_STARS, n_stars=n_stars,
                        prevalence=prevalence.multi_star_scale(config), max_axis_au=limit_au, pair_placed=True)
                except ValueError:    # the placed star has collapsed by this age
                    draw.redrawn("tree.drawn_at_earlier_age")
                    continue
            return multistar.draw_member_tree(placed, 0.0, n_stars=1)

        drawn = stored_trees.drawn(tree(count))
        if at_least_two and len(drawn.lit_members) < 2:
            draw.redrawn("tree.second_star_forced")
            drawn = stored_trees.drawn(tree(2))
        return drawn

    def _forced_star_count(self):
        """The number of stars the directives force (`STARS`, else two for `BINARY_SYSTEM`), `None` to leave it to the table."""
        config = self.system_config
        if config.STARS is not None:
            return config.STARS
        return 2 if config.BINARY_SYSTEM is True else None

    def _companions_fit(self, wanted_kind):
        """Whether the companions just added are what the directives and the place need (see `__init__`'s loop)."""
        config = self.system_config
        forced = self._forced_star_count()
        if forced is not None and len(self.stars) != forced:
            draw.redrawn("companions.star_count")
            return False
        if self.binary_type is None and not self.dark_members:
            return True
        if wanted_kind is not None and self.binary_type != wanted_kind:
            draw.redrawn("companions.pair_kind")
            return False
        # A close pair whose whole habitable zone lies inside its circumbinary stability limit can't host a habitable world.
        # (a request for a habitable world keeps such a pair one time in `tuning.REQUEST_ODDS`, GEN.1130).
        if (self.binary_type == "close" and config.HABITABLE_WORLD is True and config.WIDE_BINARY is None
                and self._orbit_floor_au(self.star) >= self.star.habitable_zone[1] and not request_odds.keeps(False)):
            draw.redrawn("companions.circumbinary_floor")
            return False
        return True

    def _remove_companions(self, placed_star):
        """Takes the companions back out: the system is `placed_star` alone again."""
        self.primary_star = self.star = placed_star
        self.stars = [placed_star]
        self.__dict__.pop("secondary_star", None)
        self.binary_type = None
        self._ledger = None
        self.member_stars = ()
        self.dark_members = ()
        self.star_slots = None
        self.orbit_nodes = ()

    def _add_companions(self, plan, galactic_center_dist_ly, galactic_orbital_phase_deg, kind=None):
        """
        Builds the other stars of `plan` around the primary (member 0 of the tree, already built) and hangs them all in the
        plan's nodes (GEN.315, GEN.631): each from its own seed, birth mass and the primary's age and [Fe/H]. The pair is
        the two built stars of the plan's pair node (`StoredPlan.pair_members`), the heavier the primary; every other built
        star is one of `member_stars`. A member that is not a star (a brown dwarf, a neutron star, a black hole) hangs in
        the nodes as one of `dark_members` (GEN.1013), so the orbits and the mass of every node are the tree's. Sets
        `orbit_nodes` and, for a tree of more than two members or fewer than two stars, `star_slots`.

        Each star is made from its member record (`member_record.make`, GEN.1009) without evolving it again: the tree drew the
        orbits from the same record, so the star is the member the orbits were drawn for. A plan whose built star is not the
        member (its mass or radius differs: the tree records a change a birth mass and an age do not give) leaves the primary
        alone and the plan unspent (`tree_built` false). A plan with no members builds nothing. `kind` forces the kind of the
        pair (`close` or `wide`) whatever its axis.
        """
        if not plan.members:
            return
        config = self.system_config
        placed = self.primary_star
        built = {0: placed}
        compact_primary = not plan.members[0].built
        fe_h = plan.fe_h if plan.fe_h is not None else placed.metallicity_fe_h        # a phenomenon row's tree kept the [Fe/H] its place gave it (GEN.1893)
        for member in (member for member in plan.lit_members if member.member_no != 0):
            record = member_record.make(member.seed, member.initial_mass_solar,
                                        member.age_yr or placed.age * 1.0e9, fe_h,
                                        white_dwarf_mass_sol=stored_trees.helium_core_mass_sol(member))
            with log.timed_phase("companion star generation"), draw.bound(member.seed):
                built[member.member_no] = Star.from_record(
                    record, config, name=placed.name, galactic_center_dist_ly=galactic_center_dist_ly,
                    galactic_orbital_phase_deg=galactic_orbital_phase_deg)
            if not stored_trees.matches(built[member.member_no], member):
                log.choice("Stored companion", "left out", f"a star of its birth mass {member.initial_mass_solar:.4g}"
                           f" Msun at {placed.age:.4g} Gy is not the stored {member.mass_solar:.4g} Msun")
                self.tree_built = False
                return
        nodes = list(plan.nodes)
        slots = {member.member_no: (member.parent_node_no, member.slot) for member in plan.members}
        if compact_primary:
            self._hang_about_compact_primary(plan, built, nodes, slots)
            return
        self.dark_members = plan.dark_members
        pair = plan.pair_members()
        if pair is None:
            # Fewer than two built stars: the star hangs in the tree with the dark members about it, and is a single star.
            self.orbit_nodes = tuple(nodes)
            self.star_slots = (slots[0],)
            log.choice("Binary type", "none", f"a single star with {len(plan.dark_members)} dark members in its tree")
            return
        pair_no = plan.pair_node_no()
        low, high = pair
        first, second = low, high
        if built[second].mass > built[first].mass:
            # The primary is by definition the heavier star, so the pair's roles swap: the heavier takes slot 0, and the
            # orbit of the slot-1 star about it is the old one turned half way round.
            log.choice("Binary primary", "swapped",
                       f"secondary {_kg_to_msun(built[second].mass):.3g} Msun "
                       f"outweighs primary {_kg_to_msun(built[first].mass):.3g} Msun")
            first, second = second, first
            if slots[low][0] == slots[high][0] == pair_no:
                slots[low], slots[high] = slots[high], slots[low]
                nodes[pair_no] = dataclasses.replace(
                    nodes[pair_no], arg_periapsis_deg=(nodes[pair_no].arg_periapsis_deg + 180.0) % 360.0)
        # The pair is a P-type pair (`close`) where its axis is under the least a wide pair has, else an S-type one (`wide`);
        # its node says which, the other nodes of the tree keep the kind the tree drew them with.
        # A P-type pair is tracked on a circle (its node holds one).
        pair_node = nodes[pair_no]
        if kind is None:
            kind = "close" if _km_to_au(pair_node.separation_km) < tuning.WIDE_BINARY_SEPARATION_MIN_AU else "wide"
        if kind == "close":
            # (a circle has no periapsis: the angle from the ascending node is the argument of periapsis plus the anomaly,
            # which is the phase the pair is tracked by)
            pair_node = dataclasses.replace(
                pair_node, kind="close", eccentricity=0.0, arg_periapsis_deg=0.0,
                mean_anomaly_deg=(pair_node.mean_anomaly_deg + pair_node.arg_periapsis_deg) % 360.0)
        else:
            # (the wide pair holds eccentricities under `WIDE_BINARY_ECCENTRICITY_MAX`, where its stability limit is good)
            pair_node = dataclasses.replace(pair_node, kind="wide", eccentricity=min(
                pair_node.eccentricity, tuning.WIDE_BINARY_ECCENTRICITY_MAX * (1.0 - 1.0e-9)))
        nodes[pair_no] = pair_node
        others = [member for member in plan.lit_members if member.member_no not in (first, second)]
        direct = slots[first][0] == slots[second][0] == pair_no
        primary, secondary = built[first], built[second]
        self.primary_star, self.secondary_star = primary, secondary
        self.star = primary
        self.member_stars = tuple(built[member.member_no] for member in others)
        self.stars = [primary, secondary, *self.member_stars]
        for star in (secondary, *self.member_stars):
            star.age = primary.age      # the stars of a tree share one age (GEN.53), the heavier star's, set here and no longer by the planets (GEN.1546)
        self.orbit_nodes = tuple(nodes)
        self._ledger = None
        if others or self.dark_members or not direct:
            self.star_slots = tuple(slots[member_no] for member_no in (first, second, *(m.member_no for m in others)))
        # Which of the two real binary configurations the pair is was drawn with its node.
        self.binary_type = pair_node.kind
        log.choice("Binary type", self.binary_type, f"the {pair_node.kind} node of a tree of {len(plan.members)} stars")
        # (the pair is the orbit of the second star about the first: a pair that is not the two children of its node, with the first
        # under the node's slot 1, has the node's orbit turned half way round, `pair_orbit.pair_orbit`)
        turned = not direct and plan.slot_under(next(m for m in plan.members if m.member_no == first), pair_no) == 1
        self._tidal_spin_of_stars(nodes, slots, [(first, primary), (second, secondary), *((member.member_no, built[member.member_no]) for member in others)])
        if self.binary_type == "close":
            self.star = PairHost(config, primary, secondary, pair_node, galactic_center_dist_ly=galactic_center_dist_ly,
                                 galactic_orbital_phase_deg=galactic_orbital_phase_deg, turned=turned)
        # (An S-type pair never merges into one effective star: self.star stays the primary Star itself, and the pair's orbit is `pair_orbit`, read from its node.)

    def _hang_about_compact_primary(self, plan, built, nodes, slots):
        """
        A tree whose placed object (member 0) is the compact remnant that anchors this system (`compact_remnant`, GEN.1893): the remnant
        stays the primary, `self.star`, with its own page and fields, and every star built from the plan is one of `member_stars`
        hanging in the tree's nodes (no pair: the pair classes hold two ordinary stars, and the remnant is not one). A dark member
        other than the remnant (a second remnant, a brown dwarf) is one of `dark_members` as in any tree (GEN.1013). `star_slots`
        names the node and slot of the remnant first and then of each member star, `orbit_nodes` is the tree's, and the tide a
        companion's partners raise on it is the same as for any lit star of a tree (`_tidal_spin_of_stars`).
        """
        companions = [member for member in plan.lit_members if member.member_no != 0]
        self.dark_members = tuple(member for member in plan.dark_members if member.member_no != 0)
        self.member_stars = tuple(built[member.member_no] for member in companions)
        self.stars = [self.primary_star, *self.member_stars]
        for star in self.member_stars:
            star.age = self.primary_star.age      # the stars of a tree share one age (GEN.53), the remnant's here (`age_gy` of its build)
        self.orbit_nodes = tuple(nodes)
        self._ledger = None
        self.star_slots = tuple(slots[member_no] for member_no in (0, *(member.member_no for member in companions)))
        log.choice("Binary type", "none", f"a compact {self.primary_star.yerkes_class} with {len(companions)} companion stars in a tree of {len(plan.members)} members")
        self._tidal_spin_of_stars(nodes, slots, [(member.member_no, built[member.member_no]) for member in companions])

    def _tidal_spin_of_stars(self, nodes, slots, stars):
        """
        GEN.1467: the tide a star's partner raises on it. For every lit star of the tree, `star_pair_tides.spin_state` takes its spin toward the pair's orbit over the star's age:
        a star close enough to its partner has its rotation period set to the pseudo-synchronous one and its spin axis turned toward the orbit normal, and its activity (which reads the
        spin) is made again from a stream of the star's own, so no draw of the run moves. A star whose partner is far, a lone star, a white dwarf, a neutron star or a black hole
        keeps what it was drawn with. The pair's apsidal precession (relativity, both tidal bulges, both rotational bulges) is noted in the effect ledger (effect 6) for the two stars of a
        pair node whose children are both of the `stars`. It runs before the planets and the close pair's merged proxy are made, so both read the finished stars.

        Args:
            nodes (list): The tree's orbits after the pair's node was set.
            slots (dict): `member_no -> (parent_node_no, slot)`.
            stars (list): `(member_no, Star)` of every lit star.
        """
        by_no = {node.node_no: node for node in nodes}
        pole = spin.GALACTIC_POLE
        under = {}
        for member_no, star in stars:
            slot = slots.get(member_no)
            node = by_no.get(slot[0]) if slot else None
            if node is None:
                continue
            under.setdefault(node.node_no, []).append(star)
            partner_kg = _msun_to_kg(node.mass_solar - _kg_to_msun(star.mass))
            if partner_kg <= 0.0 or not star.age:
                continue
            result = star_pair_tides.spin_state(star, partner_kg, _km_to_au(node.separation_km), node.eccentricity, star.age * 1.0e9)
            if not result.changed:
                continue
            star.rotation_period_hours = result.rotation_period_hours
            axis = spin.spin_axis_of(star)
            if axis is not None:
                normal = spin.orbit_normal(node.inclination_deg, node.ascending_node_deg)
                star.spin_axis_x, star.spin_axis_y, star.spin_axis_z = star_pair_tides.aligned_axis(axis, normal, result.obliquity_factor)
                star.axial_tilt_deg = spin.obliquity_between((star.spin_axis_x, star.spin_axis_y, star.spin_axis_z), pole)
            with draw.bound(draw.Stream(f"pair-activity:{star.mass!r}:{star.age!r}:{partner_kg!r}:{_km_to_au(node.separation_km)!r}")):
                activity.generate_activity(star)
            if log.debug_log_active():
                log.debug(f"{star.name}: spin set by its partner's tide to {format_duration_seconds(result.rotation_period_hours * 3600.0)} (synchronization time {format_period_years(result.sync_time_yr)}).")
        for node_no, pair in under.items():
            if len(pair) == 2:
                node = by_no[node_no]
                rate = star_pair_tides.apsidal_precession(pair[0], pair[1], _km_to_au(node.separation_km), node.eccentricity).total / constants.SECONDS_PER_YEAR
                for receiver, source in ((pair[0], pair[1]), (pair[1], pair[0])):
                    self.effect_ledger.add("precession", receiver, source, rate)

    def _disk_outer_edge_au(self, star):
        """
        How far out `_generate_planets` places random slots around `star`:
        its protoplanetary disk's outer edge, the gas disk's cut-off radius
        `disk_size.edge_au` draws from the star's mass at formation (GEN.1520),
        the same edge `_plan_architecture` builds its oligarch chain out to (GEN.37).
        Without this edge the slots would run planets far past the disk (a red dwarf's
        out to hundreds of times its habitable zone). An evolved star or
        remnant whose present light puts that edge inside its orbit floor
        (`_orbit_floor_au`) no longer describes its disk, so it gets no
        edge.
        """
        edge_au = disk_size.edge_au(star)
        return edge_au if edge_au > self._orbit_floor_au(star) else math.inf

    def _orbit_floor_au(self, star):
        """
        The innermost stable orbit around `star`, in AU, from the ledger's window of it: for a P-type (close) binary's merged proxy,
        Holman & Wiegert's circumbinary critical semi-major axis (about 2-2.4 times the pair's separation), since anything closer is
        inside, or torn apart by, the two stars' own orbit; at least `_engulfment_radius_au` for any star, since a giant (or a white
        dwarf's progenitor) has removed everything inside that.
        """
        return self.ledger.zone(self._ledger_host(star)).inner_au

    def _clear_circumbinary_floor(self, planets):
        """
        Pushes the innermost body of `planets` out past `_orbit_floor_au`
        when an explicit slot or a forced habitable-zone placement put it
        inside a close binary's stable limit; `validate_system`, which runs
        next, then re-spaces everything beyond it. A planet moved this way
        is reconciled to its new zone like any `validate_system` move.
        """
        if not planets:
            return
        floor_au = self._orbit_floor_au(self.star)
        body = planets[0]
        if body.body_type == 'a':
            shift = floor_au - body.lower_limit
            if shift > 0:
                body.distance += shift
                body.lower_limit += shift
                body.upper_limit += shift
        elif body.distance < floor_au:
            body.distance = floor_au
            validation.reconcile_moved_planet(body)
        else:
            return
        draw.redrawn("planet.circumbinary_floor_push")
        if log.debug_log_active():
            log.debug(f"Innermost body moved out to the circumbinary stability limit ({floor_au:.4g} AU).")

    def _generate_planets(self, star, habitable_zone, orbit_ceiling_au, apply_guarantees=True):
        """
        Builds a fresh, sequentially-placed list of planets around `star`
        (and the belts a `SLOTS` list names; the belts of the chain come
        afterwards, in `_add_belts`). It is a method of its own so
        `__init__`'s retry loop can run it again wholesale (same star, fresh
        positions) when the system doesn't satisfy a requested
        `ASTEROID_BELT`, habitable world or `CONDITIONS`, and so it can be
        called on its own for each host of the system (`_build_host`).

        Args:
            star (Star): The star to generate this list around: `self.star`
                for a single star or a P-type (close) binary's merged
                proxy, `self.primary_star`/`self.secondary_star`
                individually for an S-type (wide) binary, a member star of
                the tree, or an inner pair node's proxy.
            habitable_zone (tuple): `(inner_au, outer_au)`: `star`'s own
                habitable zone, passed explicitly rather than re-read from
                `star.habitable_zone` inline so every call site is
                self-documenting about which zone this list is placed
                against.
            orbit_ceiling_au (float): The AU distance beyond which no
                further slot is placed (see `_orbit_ceiling_au`, which
                every caller uses to compute this: a star's own
                `system_perimeter`, or the tighter of that and the
                companion-driven `a_crit_au` the clearance ledger gives a
                star with a companion, then the place's own limit). This
                method itself doesn't need to know binaries exist at all.
            apply_guarantees (bool): Whether the request for a habitable
                world (`_habitable_requested`), `system_config.CONDITIONS`
                and `system_config.SLOTS`'s explicit per-orbit spec apply
                to this call. True only for the system's own host (a single
                star, a P-type proxy, or an S-type binary's primary). False
                for every other host (a wide pair's secondary, a member
                star, a node's proxy): its list is always fully,
                independently random, never a `SLOTS` override, a request
                or forced conditions, since otherwise a hand-authored
                `SLOTS` scenario or a request would be ambiguous between
                "the primary's Nth slot" and another star's.

        Returns:
            list: Newly generated `Planet`/`AsteroidBelt` objects, in
                 orbital order. Does not touch the orbiters of `self.hosts` or
                 the hosts' lists: the caller assigns the result
                 to whichever one applies.
        """
        if pulsar_planets.applies(star):
            return pulsar_planets.generate(self.system_config, star, habitable_zone, orbit_ceiling_au)
        if remnant_orbits.is_post_agb_pair(star):
            return []  # a planetary nebula's close pair holds a circumbinary disk and no planets (GEN.318)
        if remnant_orbits.is_diskless_black_hole(star) and self.system_config.PLANETS is not True:
            return []  # GEN.1648: no disk survives the progenitor and no planet of a black hole is known; the generic path put some at 0.1 to 0.6 AU from the mass alone

        planets = []
        plan, system_objects = self._plan_architecture(star, orbit_ceiling_au)
        for position, (planned, _old) in enumerate(self.architectures):     # the last attempt's plan is the one the kept planets came from
            if planned is star:
                self.architectures[position] = (star, plan.architecture)
                break
        else:
            self.architectures.append((star, plan.architecture))

        forced_conditions = self.system_config.CONDITIONS if apply_guarantees else None
        if forced_conditions:
            system_objects = max(system_objects, 1)
        slots = (self.system_config.SLOTS or []) if apply_guarantees else []
        if forced_conditions and not slots:
            slots = [{"type": "planet", "conditions": forced_conditions}]
        disk_edge_au = self._disk_outer_edge_au(star)

        if system_objects > 0:
            i = -1

            while i < system_objects - 1:
                i += 1
                slot_spec = slots[i] if i < len(slots) else None

                seed = plan.seed(i)
                if i > 0:
                    last_planet = planets[i - 1]
                    # The planet architecture (GEN.728, GEN.729, GEN.730) gives each slot its distance and mass: oligarchs
                    # spaced in mutual Hill radii and thinned by instability, so the gaps are what the disk built
                    # (`validate_system` keeps the stable spacing of the whole). The belts are added afterwards, in the
                    # gaps the planets leave (`_add_belts`, GEN.1068).
                    if last_planet.body_type == 'a':
                        estimated_distance = max(seed.distance_au,
                                                 last_planet.upper_limit * tuning.ASTEROID_BELT_MAX_DISTANCE_FACTOR_MIN)
                    else:
                        estimated_distance = max(last_planet.distance, seed.distance_au)

                    # Each successive slot's minimum spacing scales with the
                    # previous object's own Hill radius, which itself scales
                    # with its distance; for a system with many objects
                    # (especially several giant planets around a massive
                    # star), that compounds geometrically. `orbit_ceiling_au`
                    # (the star's own Hill sphere relative to the galaxy, or
                    # the tighter of that and a companion-driven stability
                    # limit, see `_orbit_ceiling_au`) is the real physical
                    # boundary past which nothing is gravitationally bound to
                    # this star at all: stop adding slots once the sequential
                    # spacing would place one beyond it, rather than letting
                    # that compounding run unbounded. A system that runs out
                    # of stable room this way simply ends up with fewer
                    # objects than `system_objects` estimated, the same
                    # physically-honest outcome a real protoplanetary disk of
                    # finite extent would produce.
                    if estimated_distance > orbit_ceiling_au:
                        break
                    # Nothing forms past the disk's outer edge (GEN.37), but a
                    # slot a guarantee or SLOTS still needs is placed anyway.
                    pending = slot_spec is not None
                    if estimated_distance > disk_edge_au and not pending:
                        break
                else:
                    # A close binary's first slot starts no closer than its
                    # circumbinary stability limit (0 for any other star).
                    estimated_distance = max(seed.distance_au, self._orbit_floor_au(star))

                if slot_spec is None and i > 0:
                    estimated_distance = max(estimated_distance, self._distance_clear_of(planets, seed, star))      # GEN.1791: born where the spacing pass would put it, so its zone is the final one

                hz = planetPhysics.in_candidate_zone(habitable_zone, estimated_distance)       # GEN.1807: the zone the request and the dials go to, wider than the habitable zone

                # An explicit per-slot specification takes priority over all of the
                # normal random/forced generation logic below.
                if slot_spec is not None:
                    obj = self.generate_slot_object(star, slot_spec, estimated_distance, planets=planets)
                    if obj.body_type != "a":
                        obj.plan_slot = i       # DB.75b: a belt of a slot list is not a planet of the plan
                    planets.append(obj)
                    if _exceeds_orbit_ceiling(planets[-1], orbit_ceiling_au):
                        planets.pop()
                        break
                    continue

                given = dict(planned_objects=system_objects, mass=seed.mass_kg, formation_distance_au=seed.formation_au, collision_count=max(int(seed.merged) - 1, 0), plan_eccentricity=seed.eccentricity)
                if apply_guarantees and hz and self._habitable_requested():
                    planet = self._planet_in_ecosphere(star, habitable_zone, estimated_distance, **given)
                else:
                    planet = Planet(self.system_config, star, habitable_zone, estimated_distance, defer_climate=True, **given)   # GEN.1282: its air and moons come once the spacing has settled
                planet.plan_core_kg = seed.core_kg       # GEN.1925: the seed's own core, the giant's heavy-element budget for the planetesimals it throws out (`planetesimal_ejection`)
                planet.plan_slot = i       # DB.75b: the place the plan drew it in, which the trims of the planets after this leave alone
                planets.append(planet)

                if _exceeds_orbit_ceiling(planets[-1], orbit_ceiling_au):
                    planets.pop()
                    break

        return planets

    @staticmethod
    def _distance_clear_of(planets, seed, star):
        """
        The nearest distance the planet `seed` plans may be born at outside the planets already built (`planets`): the distance the spacing pass (`validation.space_orbits`) would have moved it to, by the pass's own rule
        (`clearance_ledger.planets_needed_au`: ten mutual Hill radii from the inner planets' apoapses to its periapsis with the eccentricity the plan drew, and the chain rule). 0 with no planet inside it. Belts are not counted:
        they are added afterwards (`_add_belts`) and the pass still settles them.
        """
        rows = [(planet.distance, planet.eccentricity or 0.0, planet.mass) for planet in planets if planet.body_type != 'a']
        return clearance_ledger.planets_needed_au(rows, seed.mass_kg, seed.eccentricity, star.mass) if rows else 0.0

    def _add_trojan_planets(self):
        """
        The whole planets at L4 and L5 of the giants (GEN.1151, `generation/trojan_planet.py`): each made from its giant's orbit, put in its star's list after the giant and settled as a promoted belt planet is. Made once the planets, belts and
        ages are final, before the irregular moons (they may catch bodies for these too). A system whose bodies the author named (`SLOTS`, `NUM_ORBITS`) is left as written, and
        one asked for no planets (`PLANETS` False) gets none.
        """
        config = self.system_config
        if config.SLOTS or config.NUM_ORBITS is not None or config.PLANETS is False:
            return
        with log.timed_phase("trojan planets"):
            for star, bodies in ((host.star, host.orbiters) for host in self.hosts):
                if self._holds_its_disk(star) or self._too_massive_for_planets(star):
                    continue
                made = trojan_planet.build(self, star, bodies)
                if made:
                    bodies[:] = sorted([*bodies, *made], key=lambda body: body.distance)         # a stable sort: a trojan stands after its giant
                    self._settle_promoted(star, bodies, made)

    def _add_trojan_regions(self):
        """
        The trojan regions of the giants (GEN.1150, `trojan_region.build`): the L4 and L5 swarm of each giant that swept an outer disk, put at the end of the list of the star that giant orbits
        (the system's own host and a wide pair's secondary; a member star or a pair node gets none). They are made once the planets, belts and moons are final, so the spacing pass never sees
        a body that shares a giant's orbit. A system whose bodies the author named (`SLOTS`, `NUM_ORBITS`) is left as written, and one asked for no planets (`PLANETS` False) gets none.
        """
        config = self.system_config
        if config.SLOTS or config.NUM_ORBITS is not None or config.PLANETS is False:
            return
        for star, bodies in ((host.star, host.orbiters) for host in self.hosts if host.role in (PRIMARY, SECONDARY)):
            bodies.extend(trojan_region.build(bodies, star, config))

    def _add_belts(self, bodies, star, orbit_ceiling_au, apply_guarantees=True):
        """
        Adds the belts of `star`'s finished, spaced planets to `bodies` in place (GEN.1068, `belt_birth`): the stretches the chain leaves unfinished, not slots rolled for. It runs once
        `validate_system` has settled the planets, so a belt stands in the gap the planets really leave, and the spacing is checked again with the belts in. A `SLOTS` list names its belts
        itself, `NUM_ORBITS` is the whole count of bodies and `MAX_PLANETS` False the fewest (both give way to `ASTEROID_BELT` True: a belt asked for is added), `ASTEROID_BELT` False has
        none, `PLANETS` False has no bodies, a pulsar's disk or a planetary nebula's pair holds none, and neither does a black hole with no disk (GEN.1648).
        """
        config = self.system_config
        counted = (apply_guarantees and bool(config.SLOTS)) or ((config.NUM_ORBITS is not None or config.MAX_PLANETS is False) and config.ASTEROID_BELT is not True)
        if (config.PLANETS is False or counted or config.ASTEROID_BELT is False or pulsar_planets.applies(star) or remnant_orbits.is_post_agb_pair(star)
                or (remnant_orbits.is_diskless_black_hole(star) and config.PLANETS is not True)):
            return
        scatter = next((architecture.disk_scatter for planned, architecture in getattr(self, "architectures", ()) if planned is star), 1.0)     # the disk the planets grew in (GEN.1261)
        lost, ejected = [], []
        belts = belt_birth.build(config, star, bodies, self._orbit_floor_au(star), orbit_ceiling_au, self._disk_outer_edge_au(star),
                                 instability=capture_windows.instability_level(self.capture_windows(star)), disk_scatter=scatter, lost=lost, ejected=ejected)
        self.planetesimals_ejected_kg += sum(ejected)       # GEN.1918: what the giants' chaotic zones threw out
        self.lost_reservoirs[id(star)] = lost       # GEN.1493 slice 2: what the star's belts were before the giants cleared them, for the air of the planets inside them
        if not belts and config.ASTEROID_BELT is True and not any(body.body_type == 'a' for body in bodies):
            belts = self._requested_belt(bodies, star, orbit_ceiling_au)
        if not belts:
            return
        for belt in belts:
            log.choice("Asteroid belt", belt.origin, f"{belt.lower_limit:.3g} to {belt.upper_limit:.3g} AU, {belt.origin_sentence}")
        bodies[:] = sorted([*bodies, *belts], key=lambda body: body.distance)
        self.validate_system(bodies)
        validation.trim_to_orbit_ceiling(bodies, orbit_ceiling_au)
        belt_birth.hand_on(bodies, star)         # GEN.1308: where the mass the outer disks lost went (the inner belt it was implanted in, the moons, the rogues)
        self.planetesimals_ejected_kg += disk_ejection.disk_debris_kg(bodies)       # GEN.1918: and the debris of what the outer disks threw out
        self._set_debris_disk(bodies, star)

    def _set_debris_disk(self, bodies, star):
        """
        The cold debris disk of a main-sequence star (GEN.1071): the dust of its outer-disk belt, when a survey would find it (`debris_dust`). The star's `disk_kind` is then "debris" and the disk's edges are
        the belt's, so the disk and the belt are one thing; a star without such a belt, or whose belt is too faint, holds none. Where two belts are outer disks the brighter one is the disk.
        """
        if any(star is host for host in self.node_hosts):       # GEN.332 slice C: the belt row at an inner pair node is the disk; the dust note stays the star's own (a star of the pair may hold another disk)
            return
        holder = star.stars[0] if isinstance(star, PairHost) else star       # a close pair's circumbinary belt is the pair's: its disk is kept on the primary
        if holder.disk_kind not in (None, debris_dust.DEBRIS_KIND):                  # GEN.1550: a young star's own class 0, I or II disk (`pre_main_sequence.draw_disk`) is not this method's to clear
            return
        holder.disk_kind = holder.disk_mass_solar = holder.disk_inner_au = holder.disk_outer_au = None
        if any(member.yerkes_class not in debris_dust.DEBRIS_CLASSES for member in getattr(star, "stars", [star])):
            return
        age_myr, mass_sol = star.age * 1.0e3, _kg_to_msun(remnant_orbits.formation_mass_kg(star))
        formation_kg, snow_line_au = remnant_orbits.formation_mass_kg(star), star.snow_line_au

        def solids(distance_au):
            """The disk's solids at `distance_au`, g/cm^2, that the dust rings share the belt's mass by: the nebula of the belt's own origin (`belt_mass.primordial_mass_earth`)."""
            return planet_mass.solids_surface_density_gcm2(distance_au, formation_kg, snow_line_au)

        brightest = None
        for belt in bodies:
            if belt.body_type != 'a' or belt.origin != "outer-disk" or not belt.mass_kg > 0.0:
                continue
            luminosity_sol = star.luminosity / constants.SOLAR_LUMINOSITY
            fractional = debris_dust.belt_fractional_luminosity(belt.lower_limit, belt.upper_limit, luminosity_sol, age_myr, belt.largest_body_km,
                                                                _kg_to_mearth(belt.mass_kg), mass_sol, solids)
            if debris_dust.is_detectable(fractional, luminosity_sol) and (brightest is None or fractional > brightest[0]):
                brightest = (fractional, belt)
        if brightest is not None:
            belt = brightest[1]
            holder.disk_kind, holder.disk_inner_au, holder.disk_outer_au = debris_dust.DEBRIS_KIND, belt.lower_limit, belt.upper_limit

    def _promote_belt_members(self):
        """
        The heaviest round members of each belt become planets of their star (GEN.1510, `generation/belt_planets.py`): made by the planet generator from the member, put in the star's planets by
        distance, and taken out of the belt. It runs once the planets, belts and ages are final, before the irregular moons. A system whose bodies the author named (`SLOTS`, `NUM_ORBITS`) is left as written.
        """
        if self.system_config.SLOTS is not None or self.system_config.NUM_ORBITS is not None:
            return
        with log.timed_phase("belt planets"):
            for star, bodies in self.hosts:
                if self._holds_its_disk(star) or self._too_massive_for_planets(star):      # a star that still holds its disk holds no bodies (`_apply_star_history`); a round member of its debris is not one either
                    continue
                promoted = belt_planets.promote(self, star, bodies)
                if promoted:
                    self._settle_promoted(star, bodies, promoted)       # GEN.1668: the pass the first settle could not give them

    def _add_irregular_moons(self):
        """
        Gives every planet that orbits a star its irregular moons (GEN.1083, `generation/irregular_moons.py`): the small bodies it caught from the outer disk of its star's bodies and from its own feeding zone. It runs once the
        planets, belts and ages are final, so the outer disk, the instabilities of the architecture (`capture_windows`) and the regular moons are all known; a planet of a star with no outer disk has none. Nothing is stored yet.
        """
        for bodies, star in self._belt_hosts():
            source = irregular_moons.source_of(bodies, star, self.capture_windows(star), star_al26_ratio(self.system_config, star))
            sets = []
            for body in bodies:
                if body.body_type != 'a' and not body.is_moon:
                    body.irregulars = irregular_moons.for_planet(body, source)
                    irregular_moons.record(source, body.irregulars)
                    sets.append(body.irregulars)
            irregular_moons.take_from_disks([belt for belt in bodies if belt.body_type == 'a' and getattr(belt, "origin", None) == "outer-disk"], sets)     # GEN.1085
            irregular_moons.take_from_belts(dict(source.belts), sets)

    def capture_windows(self, star):
        """
        The capture windows of the planets of `star` (GEN.1082, `physics/capture_windows.py`): the giant-giant instabilities its architecture holds and their close encounters; none for a star
        whose planets were not drawn from an architecture (a pulsar's planets, a planetary nebula's pair, a black hole with no disk, or a system loaded from the database, which keeps
        no architecture). Not stored.
        """
        for planned, architecture in getattr(self, "architectures", ()):
            if planned is star:
                return capture_windows.from_architecture(architecture)
        return capture_windows.NO_WINDOWS

    def _requested_belt(self, bodies, star, orbit_ceiling_au):
        """
        The belt a request for one (`ASTEROID_BELT` True) is owed where the planets' chain leaves no stretch for one (a star whose disk, between its orbit floor and its edge, is too
        narrow to hold any): one belt just outside the outermost body (innermost, where the planets fill the room), `ASTEROID_BELT_MAX_DISTANCE_FACTOR_MIN` to `_MAX` times as far out as its inner edge, as the
        old slot did. It has no origin, as a belt a `SLOTS` entry names has none. An empty list where the star holds no room for any belt (the request is then unmet).
        """
        if bodies:
            last = bodies[-1]
            lower = last.upper_limit + tuning.MIN_ASTEROID_BELT_SEPARATION if last.body_type == 'a' else validation.apoapsis_au(last) + last.min_orbit_distance
        else:
            lower = 0.0
        lower = max(lower, self._orbit_floor_au(star))
        if lower <= 0.0:
            lower = star.snow_line_au                  # nothing orbits it and nothing bounds it: where the disk's ice begins
        factor = draw.uniform(tuning.ASTEROID_BELT_MAX_DISTANCE_FACTOR_MIN, tuning.ASTEROID_BELT_MAX_DISTANCE_FACTOR_MAX)
        if lower * tuning.ASTEROID_BELT_MAX_DISTANCE_FACTOR_MIN > orbit_ceiling_au:
            lower = self._orbit_floor_au(star) or star.snow_line_au       # the planets fill the star's room: the belt takes the innermost orbit and the spacing pass moves them out (the outermost are trimmed)
        upper = min(lower * factor, orbit_ceiling_au)
        if upper < lower * tuning.ASTEROID_BELT_MAX_DISTANCE_FACTOR_MIN:
            return []
        log.choice("Asteroid belt", "requested", f"{lower:.3g} to {upper:.3g} AU: ASTEROID_BELT is True and the chain leaves no stretch for one")
        return [AsteroidBelt(self.system_config, star, lower, lower, upper, giants_au=cai_zone.giants_of(bodies))]

    def _generate_member_planets(self, star):
        """
        The planets and belts of a member star (GEN.332): the same draw as a wide pair's secondary's, inside the S-type
        window of the tree (`build_ledger`), never under a `SLOTS` list or a forced habitable world.
        """
        return self._build_host(star, apply_guarantees=False)

    def _build_host(self, star, apply_guarantees, circumbinary_floor=False):
        """
        The planets and belts of one host star, drawn and settled: its slots (`_generate_planets`; the circumbinary floor cleared after them when `circumbinary_floor`), the spacing pass
        (`validate_system`, which only ever pushes a body outward, so the trim after it uses each body's own final place), the ceiling trim, the belts, the star's history, and a white
        dwarf's survivors moved out and settled again (GEN.318). One path for the primary, a wide pair's secondary, a member of the tree and a node's proxy (GEN.1656; they were four copies
        that each fix had to find). Only the primary is under the guarantees of `system_config` (`apply_guarantees`).

        Returns:
            list: The host's planets and belts, in orbital order.
        """
        ceiling_au = self._orbit_ceiling_au(star)
        bodies = self._generate_planets(star, star.habitable_zone, ceiling_au, apply_guarantees=apply_guarantees)
        if circumbinary_floor:
            self._clear_circumbinary_floor(bodies)
        self.validate_system(bodies)
        validation.trim_to_orbit_ceiling(bodies, ceiling_au)
        self._add_belts(bodies, star, ceiling_au, apply_guarantees=apply_guarantees)
        self._apply_star_history(bodies, star)
        if remnant_orbits.widen_for_mass_loss(bodies, star, self._explicit_request()):
            self.validate_system(bodies)
            validation.trim_to_orbit_ceiling(bodies, ceiling_au)
        return bodies

    def _generate_node_planets(self, host):
        """
        The planets of an inner pair node (GEN.332, slice A): the same draw as a member's, round the node's proxy `host` and inside the
        P-type window of the tree (`build_ledger`), never under a `SLOTS` list or a forced habitable world, and with the belts the chain leaves
        (`_add_belts`, GEN.332 slice C: a circumbinary disk is a belt row hosted at the node, `asteroid_belts.host_node_id`). The draw comes from a stream keyed by the node, its two stars and its orbit, so a system without such a
        node draws exactly what it drew before and one with a node draws the same planets whatever else the system holds.
        """
        node = self.orbit_nodes[host.host_node_no]
        first, second = host.stars
        key = (f"node-planets:{host.host_node_no}:{first.mass!r}:{second.mass!r}:{first.age!r}:{first.metallicity_fe_h!r}"
               f":{node.separation_km!r}:{node.eccentricity!r}")
        with draw.bound(draw.Stream(key)):
            return self._build_host(host, apply_guarantees=False)

    def _orbit_ceiling_au(self, star):
        """
        The AU distance beyond which `_generate_planets` stops placing
        slots around `star`: that star's own Hill sphere relative to the
        galaxy (`system_perimeter`), or, for a star with a companion, the
        tighter of that and its companion-driven Holman & Wiegert stability
        limit (`a_crit_au`, which `build_ledger` sets from the clearance
        ledger for every host something hangs beside: each star of a wide
        pair, each member star of the tree, and a close pair's or an inner
        pair node's proxy below a wider orbit; see `Star.a_crit_au`'s own
        docstring). `a_crit_au` is `None` for a lone star and for a close
        pair at the root of the tree, so this is a no-op fallback to
        `system_perimeter` alone in those cases
        (`validation.orbit_ceiling_au`).

        The place's passing systems cut it further (GEN.325): the largest orbit whose expected number of ionizing passes
        over the star's age is one (`place_terms.planet_limit_au`), a few hundred AU in the Sun's neighborhood and a few
        AU in a nuclear disk. Comets keep their own ceiling (`validation.orbit_ceiling_au`).

        Args:
            star (Star): The star to compute this boundary for.

        Returns:
            float: The orbit ceiling, in AU.
        """
        terms = getattr(self.system_config, "PLACE_TERMS", None) or place_terms.SOLAR_NEIGHBOURHOOD
        return min(validation.orbit_ceiling_au(star), place_terms.planet_limit_au(terms, getattr(star, "age", None)))

    @staticmethod
    def _engulfment_radius_au(star, explicit_request=False):
        """
        The distance (AU) inside which `star`'s history has removed every
        planet: `GIANT_ENGULFMENT_RADIUS_FACTOR` times the present radius of
        a subgiant, giant or supergiant, and the progenitor's engulfment radius
        (`mass_loss.engulfment_radius_au`, GEN.318) around a white dwarf (whose
        progenitor's giant phases reached that far). A close binary's proxy takes
        the larger of its two stars. 0 for anything else. A white dwarf of a forced
        type (no model progenitor) leaves nothing out when the config asks for
        conditions or lists its slots (`explicit_request`, `_explicit_request`):
        the request names bodies around it, and its giant phase is no part of
        what was specified.
        """
        radius_au = 0.0
        for member in getattr(star, "leaf_stars", None) or getattr(star, "stars", None) or [star]:
            yerkes = getattr(member, "yerkes_class", None)
            if yerkes in ("VII", "D"):
                if explicit_request and member.initial_mass_sol is None:
                    continue
                progenitor_sol = mass_loss.progenitor_mass_sol(_kg_to_msun(member.mass),
                                                               member.initial_mass_sol)
                radius_au = max(radius_au, mass_loss.engulfment_radius_au(progenitor_sol))
            elif yerkes not in (None, "V", "VI", "PMS", "protostar"):
                radius_au = max(radius_au, _km_to_au(tuning.GIANT_ENGULFMENT_RADIUS_FACTOR
                                          * member.radius))
        return radius_au

    def _explicit_request(self):
        """Whether the config asks for conditions, or lists its slots."""
        return bool(self.system_config.SLOTS) or bool(self.system_config.CONDITIONS)

    _tier_request = False
    """bool: Whether the Class M abundance tier gave this system the request for a habitable world (`_draw_tier_request`, GEN.1704). Drawn by the system, never kept in the config
    or stored: a system made again under the same tier and seed draws it again. A class attribute so a system loaded from the database (`object.__new__`) reads False."""

    def _draw_tier_request(self):
        """
        The Class M abundance tier's request dial (GEN.1704): whether this system is given the request for a habitable world, one draw in the tier's
        `request_share` of systems, made once the stars are built and before any planet, so the stars are exactly as without the tier. The request acts on the planets
        only (`_habitable_requested`): a request in the config would also thin out the host stars (white dwarfs 36 to 5 of 500 systems, `physics.stellar_evolution`)
        and the companions. A config that says True or False is the user's and wins; the system then reports a tier request as it reports none
        (`habitable_request_status`). One draw when the share is over 0, none on `science`.
        """
        share = abundance_tier.request_share(self.system_config)
        if (share <= 0.0 or self.system_config.HABITABLE_WORLD is not None or self.system_config.PLANETS is False
                or self.system_config.ASTEROID_BELT is True):  # a belt and a habitable world together need a large star, which a drawn star cannot be made
            return False
        return draw.random() < share

    def _habitable_requested(self):
        """Whether the planets are drawn under a request for a habitable world: the user's (`HABITABLE_WORLD` True) or the abundance tier's (`_tier_request`)."""
        return self.system_config.HABITABLE_WORLD is True or self._tier_request

    def _habitable_request_stands(self):
        """
        Whether the planets just drawn stand under the system's request for a habitable world (GEN.1130): always without a request or when
        a rocky planet is in the ecosphere (where `_planet_in_ecosphere` has already kept the draws that meet the request's conditions
        and raised their odds), else one time in `tuning.REQUEST_ODDS` (`util.request_odds.keeps`; one draw under a request, none without). A
        system with no rocky planet in the ecosphere is drawn again; the one that is left when the draws are spent stands whatever it holds,
        and `habitable_request_status` says `"unmet"` when it holds no habitable world.
        """
        if not self._habitable_requested():
            return True
        in_ecosphere = any(planet.body_type == "t" and abundance_tier.candidate(planet) for planet in self.primary.orbiters)
        return request_odds.keeps(in_ecosphere or habitable_request.count(self.primary.orbiters) > 0)

    def _habitable_found(self):
        """Whether the primary's planets hold a habitable world (True when none was asked for)."""
        return not self._habitable_requested() or habitable_request.count(self.primary.orbiters) > 0

    def _belt_found(self):
        """Whether the primary's bodies hold an asteroid belt (True when none was asked for)."""
        return self.system_config.ASTEROID_BELT is not True or self.count_objects(self.primary.orbiters)[1] > 0

    def _unmet_requirements(self):
        """
        What the config asked for that the finished system lacks, as the words `StarSystem.unmet_requirements` reports: a belt, a planet that meets the
        forced conditions, the forced number of stars (GEN.631, GEN.899, GEN.706), a comet and a world with the forced life class (GEN.1620), in that
        order.
        """
        unmet = []
        if not self._belt_found():
            unmet.append("an asteroid belt")
        if not self._conditions_present():
            unmet.append(f"a planet that meets {condition_request.words(self.system_config.CONDITIONS)}")
        forced = self._forced_star_count()
        if forced is not None and len(self.stars) != forced and forced > 1:
            # A star under the hydrogen-burning limit has no lighter star to be its companion (GEN.631); a brown dwarf is no star of the count
            # (GEN.899), so the refusal says so (GEN.706).
            wanted = "a companion star" if forced == 2 else f"{forced} stars"
            if place_terms.born_mass_solar(self.primary_star) < multistar.companion_floor_solar(
                    getattr(self.primary_star, "metallicity_fe_h", None)):
                wanted += " (a primary under the hydrogen-burning limit has no lighter star, and a brown dwarf is no star of the count)"
            unmet.append(wanted)
        # A wide pair a few AU apart leaves each star a stable limit under any comet's orbit (GEN.448): a forced comet then has no room, like a forced
        # habitable world or belt.
        if self.system_config.COMETS is True and not (self.comets or self.secondary_comets):
            unmet.append("a comet")
        if self.system_config.FORCE_LIFE_CLASS and not self.bodies_with_life_class(self.system_config.FORCE_LIFE_CLASS):
            unmet.append(f"a world with life class {self.system_config.FORCE_LIFE_CLASS}")
        return unmet

    def bodies_with_life_class(self, life_class):
        """
        The planets and moons that hold life of `life_class` (GEN.1620): a number (`"6"`) for any variant of it, or a number and variant (`"4c"`).
        """
        found = []
        for planet in self.all_planets:
            for body in (planet, *getattr(planet, "moons", ())):
                number = getattr(body, "life_class", None)
                if number is None:
                    continue
                if life_class in (str(number), f"{number}{getattr(body, 'life_class_variant', None) or ''}"):
                    found.append(body)
        return found

    def _conditions_present(self):
        """Whether the system holds a planet that meets `system_config.CONDITIONS` (True when none are asked for)."""
        conditions = self.system_config.CONDITIONS
        return not conditions or any(condition_request.meets(planet, conditions) for planet in self.primary.orbiters if planet.body_type != "a")

    def _holds_its_disk(self, star):
        """
        Whether `star` still holds its own protoplanetary disk (GEN.1552: `disk_kind` of class 0, I or II, which the star was given by its age and its own dispersal time, `pre_main_sequence.dispersal_yr`), so it holds no
        bodies yet, planets or belts: they stand once the disk is gone, and the belts are the debris that follows. A config that asks for conditions or lists its slots (`_explicit_request`) overrides it.
        A close pair's disk is its primary's.
        """
        holder = star.stars[0] if isinstance(star, PairHost) else star
        return getattr(holder, "disk_kind", None) in pre_main_sequence.DISK_KINDS and not self._explicit_request()

    def _too_massive_for_planets(self, star):
        """
        Whether `star` is at or above `tuning.PLANET_HOST_MAX_MASS_SOLAR` at birth (GEN.1866): such a star (a Wolf-Rayet, O or heavy B star) keeps no planets, though its disk is gone by its age (`_holds_its_disk`), and no round
        belt member is promoted to one; its belts stand. A close pair's mass is its primary's. A config that asks for conditions or lists its slots (`_explicit_request`) overrides it.
        """
        holder = star.stars[0] if isinstance(star, PairHost) else star
        mass_sol = getattr(holder, "initial_mass_sol", None) or _kg_to_msun(holder.mass)
        return mass_sol >= tuning.PLANET_HOST_MAX_MASS_SOLAR and not self._explicit_request()

    def _apply_star_history(self, planets, star):
        """
        Removes, in place, the bodies `star`'s age and history rule out: a
        star that still holds its own disk (`_holds_its_disk`, GEN.1552) has no
        planets and no belts yet; every body whose inner edge lies inside
        `_engulfment_radius_au` is gone (a belt that reaches past it keeps the
        part outside, `remnant_orbits.engulf_belt`); and so is every planet of
        a star too massive to hold any (`_too_massive_for_planets`, GEN.1866;
        its belts stand). Forced conditions or a `SLOTS` list
        (`_explicit_request`) override the disk and the mass rules, so a
        specified young or heavy type (an O star) keeps what was asked for.
        """
        explicit_request = self._explicit_request()
        engulfed_au = self._engulfment_radius_au(star, explicit_request)
        holds_disk = self._holds_its_disk(star)
        too_massive = self._too_massive_for_planets(star)
        kept = []
        for body in planets:
            if body.body_type == 'a':
                remnant_orbits.engulf_belt(body, engulfed_au)    # GEN.1072: the part of a belt outside the envelope's reach survives
            inner_edge = body.lower_limit if body.body_type == 'a' else body.distance
            if inner_edge < engulfed_au or holds_disk or (too_massive and body.body_type != 'a'):
                continue
            kept.append(body)
        if len(kept) != len(planets):
            if log.debug_log_active():
                log.debug(f"Removed {len(planets) - len(kept)} bodies ruled out by the star's age or history "
                          f"(age {star.age:.3g} Gyr, engulfed inside {engulfed_au:.3g} AU).")
        planets[:] = kept

    def _validate_cross_star_clearance(self):
        """
        For an S-type (wide) binary, prunes bodies from whichever star's
        list gravitationally encroaches on a body of the other star, using
        a [R1583]-derived mutual Hill radius between the two bodies
        (`validation.cross_star_clearance`). Every body of one star is held
        against every body of the other (GEN.1460), not only the two
        outermost, though a pair of outermost bodies is still the usual
        worst.

        Each star's own [R1990] `a_crit_au` (see
        `_orbit_ceiling_au`) only guarantees a *test particle* is long-term
        stable there: a real generated planet carries its own mass and
        Hill sphere, so the two stars' planets (above all the outermost
        ones, nearest the gap between the stars) can still encroach on each
        other even though each individually respects its own star's
        `a_crit_au`. This is a physically-motivated EXTENSION of Gladman's
        mutual-Hill-radius criterion, not a literal application of it:
        Gladman's own derivation assumes both bodies orbit the SAME central
        star, but here they orbit two different ones. `M_relevant`
        (Gladman's "central mass") is taken as the pair's COMBINED mass
        (`primary_star.mass + secondary_star.mass`), the same "combined
        mass governs the pair's local dynamics" reasoning the wide pair's
        stability limit already applies via `mu` in the Holman & Wiegert
        formula, and a reasonable proxy specifically near the gap between
        the two disks, where both stars' gravity is comparably significant
        (that's the entire reason `a_crit_au` exists in the first place).

        Computes the worst-case center-to-center separation between two
        bodies, one of each star, as `the pair's periapsis - edge_p -
        edge_s` (each body's outer edge, `validation.edge_au`): the
        conservative case where the stars are at their closest approach and
        the two bodies' independent, uncorrelated `orbital_phase_deg` happen
        to point directly at each other along the binary axis. This is
        deliberately the worst case, not an average: nothing in this
        generator correlates a primary-planet's instantaneous phase against
        a secondary-planet's (each is rolled independently, and
        `planetgen.cli.orbits` advances them independently over time too), so
        it's the only separation value that stays valid across the whole
        orbital cycle, not just at generation time.

        While any pair's worst-case gap is smaller than
        `constants.GLADMAN_MUTUAL_HILL_STABILITY_FACTOR` mutual Hill radii
        (which grow with the two bodies' masses, so a heavy inner planet can
        need more room than a light outer one), the worst pair loses one
        body: the one whose star has the least room left to its own
        `a_crit_au`. The check repeats until every pair clears or one star's
        list is empty. Framed physically as the companion star's gravity
        "clearing"/"capturing" that orbital slot, the same spirit as
        `_generate_planets`'s own documented "runs out of stable room"
        behavior.

        A belt has no Hill sphere of its own, so the Gladman
        mutual-Hill-radius criterion only applies when BOTH bodies of a pair
        are planets; if either one is a belt, this falls back to a plain
        geometric non-overlap requirement (the worst-case gap must clear
        `tuning.MIN_ASTEROID_BELT_SEPARATION`, the same fixed buffer
        `validate_system` already uses between same-star neighbors).

        As the equal-mass, circular-orbit sanity check in
        `orbits.holman_wiegert_critical_semimajor_axis`'s own docstring
        shows (`a_crit_au` sitting at roughly 0.27-0.30 * a_bin for that
        case, comfortably under half of `a_bin`), this should rarely
        trigger for ordinary wide, low-eccentricity pairs: it exists as a
        safety net for tight/eccentric edge cases and `MAX_PLANETS=True`-
        forced systems, where both stars' lists are pushed all the way out
        to their own `a_crit_au`.

        Called from `__init__`'s retry loop only after both lists reflect
        their own truly final positions (each star's own `validate_system`
        pass and `validation.trim_to_orbit_ceiling` trim have already run),
        so the worst-case gap is computed from real, final distances rather
        than positions `validate_system` might still push outward; and again
        by `_settle_to_final_age` when its spacing pass moved or trimmed a
        body.

        Mutates the orbiters of `self.hosts` in place. No-op if
        `binary_type != "wide"` or either list is empty.
        """
        validation.cross_star_clearance(self)

    def to_dict(self):
        """
        Returns a JSON-serializable dict of the entire generated object
        graph: this system's config, star (polymorphic: it includes the
        nested primary/secondary of a P-type/close binary), every
        planet/belt of every host (in orbital order, each recursively
        including its own moons), the comets, the tree of stars, and the
        system-level flavor text (made at generation time, so it's a plain,
        idempotent read here).

        `binary_type` (`None`/`"close"`/`"wide"`) is the authoritative
        discriminator; `is_binary` is stored alongside it and means "this
        system has two stars", true for either configuration. `secondary_star` and
        `secondary_planets` are only non-empty when `binary_type == "wide"` (a
        P-type binary's secondary is already nested inside `star`, the
        `PairHost` dict). `secondary_planets` is the wide binary
        secondary's own independently-generated planet list, empty for
        every other configuration.

        Deliberately omits `planet_count`/`belt_count`/`moon_count`/
        `hab_count`/`m_count` (bookkeeping recomputed on load via
        `count_objects`/`count_habitable`, never trusted from disk) and
        `stars`/`primary_star` (resolvable from `star`, `secondary_star`
        and `member_stars` alone; see `from_dict`).

        Note: a system anchored by a `phenomena.compact_remnant.BlackHole`/
        `NeutronStar` (see `StarSystem.__init__`'s `compact_remnant`
        parameter) serializes its `star` dict with that subclass's own
        extra fields intact, but `from_dict` has no `star_kind`
        discriminator to reconstruct it as anything other than a plain
        `Star`, so round-tripping such a system through this JSON is not
        supported. `store.py`'s own read/write path, which does not use
        `to_dict` (`insert_star_system`/`load_star_system`), persists such
        a system.

        Returns:
            dict: `schema_version`, `name`, `star_words`, `system_config`, `star`, `is_binary`,
                 `binary_type`, `secondary_star`, `planets`,
                 `secondary_planets`, `comets`, `secondary_comets`,
                 `system_flavor_text`, `binary_planetary_wobble_x`/`_y`/`_z`,
                 `runaway_class`, `runaway_speed_kms`, `planetesimals_ejected_kg`,
                 `runaway_origin`, `runaway_direction`, and the tree:
                 `orbit_nodes`, `member_stars`, `member_planets`, `node_planets`,
                 `star_slots` and `dark_members`.
        """
        is_wide = self.binary_type == "wide"
        return {
            "schema_version": SERIALIZATION_SCHEMA_VERSION,
            "name": self.name,
            "star_words": list(self.star_words) if getattr(self, "star_words", None) else None,
            "system_config": self.system_config.to_dict(),
            "star": self.star.to_dict(),
            "is_binary": self.binary_type is not None,
            "binary_type": self.binary_type,
            "secondary_star": self.secondary_star.to_dict() if is_wide else None,
            "planets": [obj.to_dict() for obj in self.primary.orbiters],
            "secondary_planets": [obj.to_dict() for obj in self.secondary.orbiters] if is_wide else [],
            "comets": [comet.to_dict() for comet in self.comets],
            "secondary_comets": [comet.to_dict() for comet in self.secondary_comets],
            "system_flavor_text": self.system_flavor_text,
            "binary_planetary_wobble_x": self.binary_planetary_wobble_x,
            "binary_planetary_wobble_y": self.binary_planetary_wobble_y,
            "binary_planetary_wobble_z": self.binary_planetary_wobble_z,
            "runaway_class": self.runaway_class,
            "runaway_speed_kms": self.runaway_speed_kms,
            "planetesimals_ejected_kg": self.planetesimals_ejected_kg,
            "runaway_origin": self.runaway_origin,
            "runaway_direction": list(self.runaway_direction) if self.runaway_direction is not None else None,
            "orbit_nodes": [dataclasses.asdict(node) for node in self.orbit_nodes],
            "member_stars": [star.to_dict() for star in self.member_stars],
            "member_planets": [[obj.to_dict() for obj in host.orbiters] for host in self.hosts_of(MEMBER)],
            "node_planets": [{"node_no": host.star.host_node_no, "planets": [obj.to_dict() for obj in host.orbiters]}
                             for host in self.hosts_of(NODE)],
            "star_slots": [list(place) for place in self.star_slots] if self.star_slots is not None else None,
            "dark_members": [dataclasses.asdict(member) for member in self.dark_members],
        }

    @classmethod
    def from_dict(cls, data):
        """
        Reconstructs a `StarSystem` from a dict in the shape `to_dict()`
        produces, without re-running any generation (`__init__` is bypassed
        via `object.__new__`): this is a pure, faithful replay of
        already-decided data, not a new roll. A seed reproduces a system
        only as part of its galaxy and on the release that made it
        (GEN.39), so the actual decided values are stored and read back
        directly instead.

        This is the single place that resolves both shared back-references
        once and re-attaches the same instances everywhere: `system_config`
        is built once and threaded into every child, every star included
        (generation built them all under the one config too); `star` is
        built once (via a `binary_type` discriminator choosing
        `Star.from_dict` vs. `PairHost.from_dict`) and threaded into every
        top-level `Planet`/`AsteroidBelt` of the primary host. For an
        S-type (wide) binary, `star` IS the primary (never wrapped), and the
        secondary is reconstructed separately from `data["secondary_star"]`.
        The tree's member stars come from `data["member_stars"]`, and the
        hosts are made again from the tree (`build_ledger`) before their
        bodies are read in (`planets`, `secondary_planets`,
        `member_planets`, `node_planets`).

        Each item of a host's list is dispatched to `AsteroidBelt.from_dict`
        (`trojan_region.TrojanRegion.from_dict` for a belt with a Lagrange
        point) or `Planet.from_dict` based on its own `body_type` (`'a'` vs.
        `'t'`/`'g'`), the same discriminator `StarSystem` itself already
        uses to tell the two apart at runtime.

        Args:
            data (dict): A dict in the shape `to_dict()` produces.

        Returns:
            StarSystem: The reconstructed system.

        Raises:
            ValueError: If `data["schema_version"]` is newer than this code
                       understands.
        """
        schema_version = data.get("schema_version", SERIALIZATION_SCHEMA_VERSION)
        if schema_version > SERIALIZATION_SCHEMA_VERSION:
            raise ValueError(
                f"StarSystem.from_dict: schema_version {schema_version} is newer "
                f"than this code understands (max {SERIALIZATION_SCHEMA_VERSION})."
            )

        system_config = SystemConfig.from_dict(data["system_config"])

        binary_type = data.get("binary_type")

        system = object.__new__(cls)
        system.system_config = system_config
        system.binary_type = binary_type
        system.orbit_nodes = tuple(OrbitNode(**node) for node in data.get("orbit_nodes", ()))
        slots = data.get("star_slots")
        system.star_slots = tuple(tuple(place) for place in slots) if slots is not None else None

        if binary_type == "close":
            pair_node, turned = system._pair_node_and_turn()
            star = PairHost.from_dict(data["star"], system_config, pair_node, turned)
        else:
            star = Star.from_dict(data["star"], system_config)
        system.star = star

        if binary_type == "close":
            system.primary_star = star._primary
            system.secondary_star = star._secondary
            system.stars = [star._primary, star._secondary]
        elif binary_type == "wide":
            system.primary_star = star
            system.secondary_star = Star.from_dict(data["secondary_star"], system_config)
            system.stars = [system.primary_star, system.secondary_star]
        else:
            system.primary_star = star
            system.stars = [star]

        def _load_objects(obj_data_list, obj_star):
            """The bodies of one host, read from `obj_data_list` around `obj_star`, with each trojan linked to the giant at its distance."""
            objects = []
            for obj_data in obj_data_list:
                if obj_data.get("body_type") == "a":
                    obj = (trojan_region.TrojanRegion if obj_data.get("lagrange_point") else AsteroidBelt).from_dict(obj_data, system_config)     # TEST.818 (GEN.1150): a trojan region keeps its Lagrange point and libration
                else:
                    obj = Planet.from_dict(obj_data, obj_star, system_config)
                objects.append(obj)
            giants = [body for body in objects if body.body_type == 'g' and getattr(body, "lagrange_point", None) is None]
            for body in objects:         # a trojan stands on its giant's orbit, so the giant is the one at its distance (the JSON holds no row ids to link by)
                if getattr(body, "lagrange_point", None) is None:
                    continue
                host = next((giant for giant in giants if giant.distance == body.distance), None)
                if body.body_type == 'a':
                    body.host = host
                else:
                    body.lagrange_host = host
            return objects

        system.hosts = [Host(star, PRIMARY)]

        system.comets = [Comet.from_dict(c, system_config) for c in data.get("comets", [])]
        system.secondary_comets = (
            [Comet.from_dict(c, system_config) for c in data.get("secondary_comets", [])]
            if binary_type == "wide" else []
        )

        system.member_stars = tuple(Star.from_dict(member, system_config) for member in data.get("member_stars", ()))
        system.stars = system.stars + list(system.member_stars)
        system.dark_members = tuple(stored_trees.DarkMember(**member) for member in data.get("dark_members", ()))
        system.build_ledger()
        system.primary.orbiters = _load_objects(data["planets"], star)
        if binary_type == "wide":
            system.secondary.orbiters = _load_objects(data.get("secondary_planets", []), system.secondary_star)
        for host, bodies in zip(system.hosts_of(MEMBER), data.get("member_planets") or [[] for _ in system.member_stars]):
            host.orbiters = _load_objects(bodies, host.star)
        by_node = {entry["node_no"]: entry["planets"] for entry in data.get("node_planets") or ()}
        for host in system.hosts_of(NODE):
            host.orbiters = _load_objects(by_node.get(host.star.host_node_no, []), host.star)
        system.system_flavor_text = data.get("system_flavor_text")
        system.runaway_class = data.get("runaway_class")
        system.runaway_speed_kms = data.get("runaway_speed_kms")
        system.planetesimals_ejected_kg = data.get("planetesimals_ejected_kg") or 0.0
        system.runaway_origin = data.get("runaway_origin")
        direction = data.get("runaway_direction")
        system.runaway_direction = tuple(direction) if direction is not None else None
        # Absent from an export written before names/bodies.py: the star's
        # own name was the system name then.
        system._name = data.get("name") or star.name
        star_words = data.get("star_words")
        system.star_words = tuple(star_words) if star_words else None

        # Schema v20: absent on a pre-v20 save, where 0.0 (no wobble) is the
        # correct default, the same "was implicitly zero before this field
        # existed" reasoning as Star.reflex_offset_x's own docstring.
        system.binary_planetary_wobble_x = data.get("binary_planetary_wobble_x", 0.0)
        system.binary_planetary_wobble_y = data.get("binary_planetary_wobble_y", 0.0)
        system.binary_planetary_wobble_z = data.get("binary_planetary_wobble_z", 0.0)

        system.planet_count, system.belt_count, system.moon_count = system.count_objects()
        system.hab_count, system.m_count = system.count_habitable()
        system.habitable_class_count = system.count_habitable_class_worlds()
        system.habitable_request = system.habitable_request_status()
        system.comet_count = system.count_comets()

        return system

    def generate_slot_object(self, star, slot_spec, estimated_distance, planets=None):
        """
        Builds the celestial object explicitly requested for one orbital slot
        by `system_config.SLOTS`.

        Args:
            star: The star the slot orbits (a belt reads its stored snow line, GEN.442). A planet slot is built around
                `self.star`, which is this same star: only the system's own host takes `SLOTS` (`_generate_planets`'
                `apply_guarantees`).
            slot_spec (dict): The slot specification, with a required "type"
                              key ("planet" or "asteroid_belt") and optional
                              "conditions"/"moons" keys (see `SystemConfig.SLOTS`).
            estimated_distance (float): The orbital distance (in AU) computed
                                        for this slot by the generation loop.
            planets (list, optional): Objects already placed earlier in this same loop.

        Returns:
            Planet or AsteroidBelt: The generated object for this slot.

        Raises:
            ValueError: If `slot_spec["type"]` is not "planet" or "asteroid_belt", or a planet slot's conditions are not a list of conditions.
        """
        slot_type = slot_spec.get("type", "planet")

        if slot_type == "asteroid_belt":
            min_distance = estimated_distance
            max_distance = estimated_distance * draw.uniform(tuning.ASTEROID_BELT_MAX_DISTANCE_FACTOR_MIN, tuning.ASTEROID_BELT_MAX_DISTANCE_FACTOR_MAX)
            return AsteroidBelt(self.system_config, star, estimated_distance, min_distance, max_distance, giants_au=cai_zone.giants_of(planets or ()))

        if slot_type == "planet":
            return self.build_planet(self.star, self.star.habitable_zone, estimated_distance, conditions=condition_request.slot_conditions(slot_spec),
                                     moon_count=slot_spec.get("moons"))

        raise ValueError(f"Invalid slot type '{slot_type}'; expected 'planet' or 'asteroid_belt'.")

    def build_planet(self, star, habitable_zone, distance, conditions=None, moon_count=None, planned_objects=None):
        """
        A planet at `distance`, as a slot asks for it (GEN.688): a request for `conditions` (`generation.condition_request`) only raises the odds, as a request for a
        habitable world does (`_planet_in_ecosphere`, GEN.1130). Each draw is a whole planet as it would be without the request (a new mass, make and air from the stream); it
        is kept when it meets the conditions and otherwise one time in `tuning.REQUEST_ODDS` (`util.request_odds.keeps`), else drawn again, up to
        `REQUEST_MAX_PLANET_ATTEMPTS` draws for the place, and the last stands. Nothing is aimed at a class: a slot that is not reached stays as drawn, and the system's own
        retry (`MAX_SYSTEM_GENERATION_ATTEMPTS`) judges a request for the whole system (`CONDITIONS`). With no conditions this is one `Planet`.

        Args:
            star (Star): The star the planet orbits.
            habitable_zone (tuple): `(inner_au, outer_au)`.
            distance (float): Its orbital distance in AU.
            conditions (tuple, optional): The conditions the finished planet should meet.
            moon_count (int, optional): As `Planet`'s; the moons are added to the planet that is kept, not to every draw.
            planned_objects (int, optional): As `Planet`'s: how many planets and belts the system planned for this star.

        Returns:
            Planet: The planet.
        """
        if not conditions:
            return Planet(self.system_config, star, habitable_zone, distance, moon_count=moon_count, planned_objects=planned_objects)
        for _ in range(tuning.REQUEST_MAX_PLANET_ATTEMPTS):
            planet = Planet(self.system_config, star, habitable_zone, distance, moon_count=DEFER_MOONS, planned_objects=planned_objects)
            if request_odds.keeps(condition_request.meets(planet, conditions)):
                break
            draw.redrawn("planet.request_missed")
        planet.add_moons(moon_count)
        return planet

    def _planet_in_ecosphere(self, star, habitable_zone, distance, **given):
        """
        A planet drawn at `distance` in the star's ecosphere under a request for a habitable world (GEN.1130): the draw as it would be
        without the request, kept when it has the conditions the request asks for (`habitable_request.meets`) and otherwise one time in
        `tuning.REQUEST_ODDS` (`util.request_odds.keeps`), else drawn again (the mass the architecture gave the slot stays), up to
        `REQUEST_MAX_PLANET_ATTEMPTS` draws for one place and `REQUEST_PLANET_DRAW_BUDGET` for the whole system (a star that never gives such a world, as a hot one, would otherwise draw planets for ever); the last stands. A giant, which can have no surface, is kept as drawn. The moons are added to
        the planet that is kept.
        """
        for _ in range(tuning.REQUEST_MAX_PLANET_ATTEMPTS):
            planet = Planet(self.system_config, star, habitable_zone, distance, moon_count=DEFER_MOONS, **given)
            if planet.body_type != "t" or request_odds.keeps(habitable_request.meets(planet)):
                break
            if self._request_draws_left <= 0:
                break
            self._request_draws_left -= 1
            draw.redrawn("planet.request_missed")
        planet.add_moons(None)
        return planet

    def _distance_within_zone_with_margin(self, inner, outer, planets=None):
        """
        Draws a distance uniformly within `[inner, outer]`, leaving a
        safety margin at both edges against `validate_system`'s own
        `MIN_ASTEROID_BELT_SEPARATION` nudge.

        A planet deliberately placed right at a zone boundary (by the
        forced-habitable-world logic, via `_forced_habitable_distance`, or
        an explicit slot request) could
        otherwise get pushed across that boundary later, when
        `validate_system` enforces minimum separation from a neighboring
        asteroid belt -- which `physics.planets.reconcile_zone`
        would then have to redraw away from the very class this draw
        was placing it as. Reserving this margin up front avoids that in
        the common case; margin is capped at a quarter of the zone's own
        width so a pathologically narrow zone still gets a valid
        (non-empty) range to draw from.

        Args:
            inner (float): Zone's inner bound, in AU.
            outer (float): Zone's outer bound, in AU.
            planets (list, optional): Objects already placed earlier in
                this same orbit-placement loop (`AsteroidBelt`/`Planet`
                mix). When given, any already-placed belt's own
                `[lower_limit, upper_limit]` span is excluded from the
                draw (see `_distance_avoiding_belts`) -- this is what
                keeps a forced-habitable-world/explicit-class placement
                from landing *inside* an asteroid belt that happened to
                be placed earlier at a smaller loop index but a
                numerically closer distance (the loop's `estimated_distance`
                sequence isn't monotonic once a zone-forced placement
                overrides it, so "placed earlier" doesn't imply "closer
                in").  `None` (the default) keeps the old belt-blind
                behavior, e.g. for callers with no `planets` list yet.

        Returns:
            float: A distance in AU, safely inside `[inner, outer]`, and
                  outside every already-placed belt's span when `planets`
                  is given.
        """
        margin = min(tuning.MIN_ASTEROID_BELT_SEPARATION, (outer - inner) / 4)
        lo, hi = inner + margin, outer - margin
        if planets:
            return self._distance_avoiding_belts(lo, hi, planets)
        return draw.uniform(lo, hi)

    def _distance_avoiding_belts(self, lo, hi, planets):
        """
        Draws a distance uniformly within `[lo, hi]`, excluding any
        already-placed `AsteroidBelt`'s own `[lower_limit, upper_limit]`
        span -- the belt-awareness `_distance_within_zone_with_margin` needs so a zone-forced planet
        placement can't land inside a belt that already occupies part of
        that zone (see `docs/TODO.md`'s "generated system had two
        overlapping asteroid belts, and a planet orbit inside a belt"
        entry -- this is the second half of that fix; the first half is
        `_validate_cross_star_clearance` no longer skipping belts).

        Falls back to a plain uniform draw across `[lo, hi]` if belts
        already cover the whole range (a rare, pathological case) --
        `validate_system`'s own adjacent-pair spacing correction remains
        the backstop for whatever residual overlap that leaves.

        Args:
            lo (float): Range lower bound, in AU.
            hi (float): Range upper bound, in AU.
            planets (list): Already-placed `AsteroidBelt`/`Planet` objects
                to check against (only belts, `body_type == 'a'`, actually
                constrain anything here).

        Returns:
            float: A distance in AU, inside `[lo, hi]` and outside every
                  belt span in `planets` when that leaves any room at all.
        """
        if hi <= lo:
            return lo

        belt_spans = sorted(
            (max(lo, obj.lower_limit), min(hi, obj.upper_limit))
            for obj in planets
            if obj.body_type == 'a' and obj.lower_limit < hi and obj.upper_limit > lo
        )

        free_spans = []
        cursor = lo
        for span_lo, span_hi in belt_spans:
            if span_lo > cursor:
                free_spans.append((cursor, span_lo))
            cursor = max(cursor, span_hi)
        if cursor < hi:
            free_spans.append((cursor, hi))

        if not free_spans:
            return draw.uniform(lo, hi)

        weights = [span_hi - span_lo for span_lo, span_hi in free_spans]
        pick = draw.uniform(0, sum(weights))
        for (span_lo, span_hi), weight in zip(free_spans, weights):
            if pick <= weight:
                return draw.uniform(span_lo, span_hi)
            pick -= weight
        return draw.uniform(*free_spans[-1])

    def count_objects(self, planets=None):
        """
        Counts the number of planets, asteroid belts, and moons in the system.

        This method iterates through the list of celestial objects in the system
        and tallies the number of each type. It distinguishes between planets and
        asteroid belts, and also counts the total number of moons orbiting the
        planets. The totals are the system's `planet_count`, `belt_count` and
        `moon_count`.

        Args:
            planets (list, optional): Defaults to `all_planets`, the whole
                system's objects across every host. Pass one host's
                `orbiters` explicitly to count just one star's own list, e.g. to check a HABITABLE_WORLD/
                ASTEROID_BELT guarantee against the primary alone (see
                `__init__`'s retry loop).

        Returns:
            tuple: A tuple containing the total number of planets, asteroid belts,
                   and moons in the system, in that order.
        """
        if planets is None:
            planets = self.all_planets
        planet_counter, moon_counter, belt_counter = 0, 0, 0
        for planet in planets:
            if planet.body_type == 'a':
                belt_counter += 1
            else:
                planet_counter += 1
                moon_counter += len(planet.moons)
        return planet_counter, belt_counter, moon_counter

    def count_habitable(self, planets=None):
        """
        Counts the habitable worlds in the system: the planets and moons whose overall PHI-6 score is Blue or Green
        (`habitability.is_habitable`; Boss, 2026-10-23), and separately the Class M worlds, which are considered the
        most Earth-like. This is used for the system summary output.

        Args:
            planets (list, optional): See `count_objects`'s identical
                parameter: defaults to every host's combined lists.

        Returns:
            tuple: A tuple containing the total number of habitable worlds and
                   the total number of Class M worlds, in that order.
        """
        if planets is None:
            planets = self.all_planets
        hab_count, m_count = 0, 0
        for planet in planets:
            if planet.body_type != 'a':
                for body in (planet, *planet.moons):
                    if habitability.is_habitable(getattr(body, "phi4", None)):
                        hab_count += 1
                    if class_outcome.has_class(body, "M"):      # GEN.1315: a Class M world is one that matches M well enough to count
                        m_count += 1
        return hab_count, m_count

    def habitable_request_status(self, planets=None):
        """
        How the system answers a request for a habitable world (`system_config.HABITABLE_WORLD`), `None` when none was made:
        `"aim"` when a planet or moon meets the request's conditions (temperate, air, a surface ocean) and has life on it
        (`habitable_request.count_living`), else `"unmet"`. A report only (GEN.1130, GEN.1248): the request raises the odds of a world that meets those
        conditions and steers by no score, so `"unmet"` is an ordinary answer, and it is the answer exactly when no body meets them with life on it
        (GEN.1778: a world with the conditions whose life never began is not a habitable world, so the system answers `"unmet"` and `habitable_class_count`
        agrees with the answer, never `"aim"` over a count of 0).
        """
        if getattr(getattr(self, "system_config", None), "HABITABLE_WORLD", None) is not True:
            return None
        return "aim" if habitable_request.count_living(self.all_planets if planets is None else planets) > 0 else "unmet"

    def _finish_planet(self, obj):
        """The end of a planet's making, after the system is whole (the life data pass): the thermal history, the final-age refresh, the class,
        the star's induced field, the moons' classes and the planet's own life (a moon's end follows, `_finish_moon`)."""
        with alive.reporting(bodybeat.settled):      # OPS.311: each step of an air solve in it tells the unit (a world's air history alone is a dozen solves, seconds each under load)
            interior_heat.update_heat(obj)  # GEN.763: the thermal history to the star's final age (no draws)
            planetPhysics.refresh_at_final_age(obj)  # GEN.839: the ice shell and the volcanism gate follow it (the body's own stream)
            planetPhysics.prepare_class(obj)  # GEN.689: the light each body gets is final only now; the class is read once, after its life (`planetLife.apply_life_data`, GEN.1745)
            magnetism.generate_stellar_induction(obj)  # GEN.981: the star's field at the orbit, from the final water and core
            planetLife.apply_life_data(obj)
            planetLife.decide_flavor_text(obj)
        bodybeat.settled()      # OPS.265: a world's final pass (its seasons alone can take seconds) starts the unit's quiet clock again

    def _finish_moon(self, moon, obj):
        """The end of a moon's making (the life data pass), after its parent's (`_finish_planet`)."""
        with alive.reporting(bodybeat.settled):      # OPS.311: as `_finish_planet`
            interior_heat.update_heat(moon)
            planetPhysics.refresh_at_final_age(moon)
            planetPhysics.prepare_class(moon)  # GEN.1587: after its water is remade at the final age; the class is read once, after its life (`planetLife.apply_life_data`, GEN.1745)
            magnetism.generate_induced_field(moon, obj)  # GEN.178: from the final water and orbit
            radiation.apply_parent_belts(moon, obj)  # GEN.983: the parent's belts at the moon's orbit; the life pass rebuilds the dose from it
            planetLife.apply_life_data(moon)
            planetLife.decide_flavor_text(moon)
        bodybeat.settled()

    @staticmethod
    def _barred(body):
        """Whether a finished planet or moon is what a system that bars habitable worlds keeps out: it meets the request's conditions or its rating is habitable,
        Blue or Green (GEN.1250, GEN.1275, GEN.1387: a rating from the conditions, never a list of class letters; life on a world a human cannot live on is not barred)."""
        return habitable_request.meets(body) or habitability.is_habitable(getattr(body, "phi4", None))

    def _secular_exchange(self):
        """
        GEN.1450: every star's planets take the orbits the Laplace-Lagrange exchange (`physics.secular_chain`) leaves them at the star's final age (`planets.secular_exchange`). It is
        kept only where the spacing and the moons' stable range still hold with the new eccentricities, judged against the problems the system already had; `self.secular_outcomes`
        counts what became of each star's planets (a record for the census, not stored).
        """
        self.secular_outcomes = {}
        for star, planets in self.hosts:
            bodies = [p for p in planets if p.body_type != 'a']
            baseline = {self._problem_key(problem) for problem in self._planet_problems(planets)}

            def keeps(group, baseline=baseline):
                """Whether every problem of `group` is one the star's planets already had (`baseline`)."""
                return all(self._problem_key(problem) in baseline for problem in self._planet_problems(group))

            outcome = planetPhysics.secular_exchange(planets, star.mass, star.age * 1.0e9, keeps) if bodies else "unchanged"
            self.secular_outcomes[star.name] = outcome
            if outcome != "unchanged":
                log.debug(f"{star.name}: secular exchange of its planets: {outcome}")

    def _kozai_planets(self):
        """
        GEN.1645: the planets' own Kozai-Lidov screen (`physics.kozai_planets`): a companion star on a plane 39.2 to 140.8 degrees from a planet's, or a heavier outer sibling on one, pumps its
        eccentricity and turns its plane when nothing faster turns its orbit (`planets.kozai_pump_planets`). It runs after the secular exchange and the resonant chains and before the tide wears an
        eccentricity down (`settle_orbit` wears the pumped one). A planet whose maximum puts its periapsis inside the star or its Roche limit is lost with its moons. `self.kozai_planet_outcomes`
        counts the planets screened and what became of them (a record for the census, not stored).
        """
        self.kozai_planet_outcomes = {"screened": 0, "cycling": 0, "lost": 0}
        for star, planets in self.hosts:
            screened = [p for p in planets if p.body_type in ('t', 'g')]
            if not screened:
                continue
            self.kozai_planet_outcomes["screened"] += len(screened)
            lost = planetPhysics.kozai_pump_planets(star, planets, self.effect_ledger)
            self.kozai_planet_outcomes["cycling"] += sum(1 for p in screened if p.build.kozai is not None)
            for planet in lost:
                planets.remove(planet)
                self.kozai_planet_outcomes["lost"] += 1
                log.debug(f"{planet.name}: lost to Kozai-Lidov pumping by {star.name}")

    def _kozai_pumping(self):
        """
        GEN.1447: every moon is the inner body of the triple (its planet, the moon, the planet's star): the star's torque, averaged over both orbits, pumps the moon's eccentricity when their
        planes are inclined by 39.2 to 140.8 degrees and nothing faster turns the moon's orbit (`physics.kozai_bodies`). A survivor takes the eccentricity of its place in the cycle at the
        star's age and a moon whose maximum puts its periapsis inside the Roche limit or the planet is lost. It runs after the secular exchange and before the tide wears an eccentricity down
        (`settle_orbit` wears the pumped one). `self.kozai_outcomes` counts the moons screened and what became of them (a record for the census, not stored).
        """
        self.kozai_outcomes = {"screened": 0, "cycling": 0, "lost": 0}
        for _star, planets in self.hosts:
            for planet in planets:
                if planet.body_type == 'a' or not planet.moons:
                    continue
                self.kozai_outcomes["screened"] += len(planet.moons)
                before = {id(moon): moon.eccentricity for moon in planet.moons}
                lost = kozai_bodies.pump_moons(planet, self.effect_ledger)
                for moon in planet.moons:
                    if moon not in lost and moon.eccentricity != before[id(moon)]:
                        planetPhysics.update_orbital_position(moon)     # GEN.1540: the moon goes on the ellipse of the eccentricity it now has, in its place in its plane
                self.kozai_outcomes["cycling"] += sum(1 for moon in planet.moons if moon.build.kozai is not None)
                for moon in lost:
                    planet.moons.remove(moon)
                    self.kozai_outcomes["lost"] += 1
                    log.debug(f"{moon.name}: lost to Kozai-Lidov pumping by {planet.star.name}")

    def _moon_resonances(self):
        """GEN.1449 slice 2: every moon pair near a first-order period ratio (captured on the way out, `moon_history`, or just close) forces an eccentricity on both (`moon_resonances`). `self.resonance_outcomes`
        counts the moons screened and the moons raised (a record for the census, not stored)."""
        self.resonance_outcomes = {"screened": 0, "raised": 0}
        for _star, planets in self.hosts:
            for planet in planets:
                if planet.body_type == 'a' or len(planet.moons) < 2:
                    continue
                self.resonance_outcomes["screened"] += len(planet.moons)
                self.resonance_outcomes["raised"] += len(moon_resonances.give_forced_eccentricities(planet))

    @staticmethod
    def _problem_key(problem):
        """A problem as the secular exchange compares it (GEN.1600): its body and its message with the numbers taken out, because the message quotes distances and a planet that
        moved a hair would otherwise make a problem the system already had read as a new one, and the exchange would be turned down for it."""
        return problem.body, re.sub(r"[-+]?\d+(?:\.\d+)?(?:e[-+]?\d+)?", "#", problem.message)

    @staticmethod
    def _planet_problems(planets):
        """The problems of one star's planets for the secular exchange to compare: their spacing and each planet with its moons."""
        problems = list(validation.check_orbit_spacing(planets))
        problems.extend(validation.Problem("belt", f"the belt at {belt.distance:.6g} AU would be pushed outward") for last, belt in zip(planets, planets[1:])
                        if belt.body_type == 'a' and validation.belt_needs_pushing(belt, last))
        for planet in planets:
            if planet.body_type != 'a':
                problems.extend(validation.check_lunar_system(planet))
        return problems

    def _settle_to_final_age(self):
        """
        Makes what the star's age touches again, now that it is final (GEN.961, GEN.985, GEN.992; the star's age is fixed when the star is made, GEN.1546, so
        only the orbit can still move what an age touched). In order: every planet's place and velocity (`finish_motion`, GEN.1548); the planets' pull on each
        other (`_secular_exchange`, GEN.1450), the planets each belt sees (GEN.1492), the resonant chains (GEN.1049) and the planets' Kozai screen (GEN.1645);
        each planet's tides, giant's size, envelope and chain oddities (`_settle_body` without the refinish); the spacing pass again where the settled
        eccentricities broke its rule, and every star's ceiling (GEN.1783); the first air of the bodies built bare (`late_accretion.give_first_air`,
        `finish_climate`); the moons' Kozai pumping (GEN.1447), resonances (GEN.1449) and tides, with the moons the pumps left unstable dropped; the
        moons' own air, a warm water-rich body's tide (GEN.1760) and a rocky planet made again (`planets.refinish_rocky`); and last the tilts
        (`settle_obliquity`, GEN.1454; `settle_moon_tilts`, GEN.1556). Every draw is from a stream of the body's own, so the run's stream does not move.
        It runs before what the config asked for is judged for the record (`_unmet_requirements`, `habitable_request_status`), so that is judged on the
        finished bodies.
        """
        with log.timed_phase("settle pass"):
            for obj in self.all_planets:    # GEN.1548: a body built bare has its position and velocity now, for the planets' pull on each other
                if obj.body_type != 'a':
                    obj.finish_motion()
            self._secular_exchange()    # GEN.1450: the planets' pull on each other, before the tide wears an eccentricity down
            self._give_belts_their_planets()    # GEN.1492: the apsidal rate of the planets beside each belt, which dilutes a companion star's forcing of its members
            # GEN.1049: the planets' places in a resonant chain (oddity W5) are known once the orbits are final
            resonant_chains.give_forced_eccentricities(self.primary.orbiters, self.star.mass)
            if self.binary_type == "wide":
                resonant_chains.give_forced_eccentricities(self.secondary.orbiters, self.secondary_star.mass)
            self._kozai_planets()       # GEN.1645: a companion's or a heavier sibling's pull on each planet, before the tide wears an eccentricity down
            # GEN.1548: the orbit and the size of every planet, before any air: a body built bare (GEN.1282) takes the tide, the forced eccentricity, the giant's radius and the envelope
            # and has no air to make again; one built whole (a system that bars habitable worlds, GEN.1397) is made again as it always was
            for obj in self.all_planets:
                if obj.body_type == 'a':  # a belt is not a body
                    continue
                self._settle_body(obj, refinish=False)      # GEN.1548: the rocky bodies are made again below, once their air is final
            # An eccentricity the settle pass raised or the oddities forced (a resonant chain's, W5) can close the gap the spacing pass left exactly at its rule; where the final check would now refuse a
            # star's planets, the pass is run once more on that star (it moves nothing where the rule holds, so a system that passes is untouched).
            respaced = False
            for star, planets in self.hosts:
                if validation.check_orbit_spacing(planets):
                    for moved in validation.space_orbits(planets):
                        if log.debug_log_active():
                            log.debug(f"{getattr(moved, 'name', 'a belt')}: moved to {moved.distance:.4g} AU, the eccentricities having settled.")
                    respaced = True
                # the pass only pushes outward, so it can carry the outermost body past the star's stability ceiling (a wide binary's a_crit) as the first spacing pass can: trimmed the same way. GEN.1783: so can
                # an eccentricity the exchange, the resonant chain or the Kozai pump raised (the apoapsis reaches farther with no gap closed), so every star's planets are held to the ceiling here, not only a respaced star's
                if validation.trim_to_orbit_ceiling(planets, validation.orbit_ceiling_au(star)):
                    respaced = True
            if respaced and self.binary_type == "wide":
                self._validate_cross_star_clearance()       # and the bodies of the two stars keep clear of each other (every pair, GEN.1460)
            # GEN.1548: the orbits are final, so the air, class and spin of the bodies built bare are made now, once, and their moons (bare, with their orbits) with them
            late_accretion.give_first_air(self.all_planets, self.lost_reservoirs)       # PERF.271: the belts and orbits are final, so the first air reads the late accretion the system gives, and the pass at the end finds most planets done
            for obj in self.all_planets:
                if obj.body_type != 'a':
                    obj.finish_climate()
            self._kozai_pumping()       # GEN.1447: the star's pull on each moon, before the tide wears an eccentricity down
            self._moon_resonances()     # GEN.1449: the eccentricity moons near a first-order ratio force on each other, before the tide wears an eccentricity down
            for obj in self.all_planets:
                if obj.body_type == 'a':
                    continue
                for moon in obj.moons:
                    if planetPhysics.settle_orbit(moon):
                        if log.debug_log_active():
                            log.debug(f"{moon.name}: eccentricity settled to {moon.eccentricity:.4f} at the star's age of {obj.star.age:.3g} Gyr.")
                lost_moons = planetPhysics.drop_unstable_moons(obj)      # the pumps and resonances above moved eccentricities nothing checked against the stable range; the tide has worn them as far as it will
                if lost_moons and log.debug_log_active():
                    log.debug(f"{obj.name}: {lost_moons} moon{'s' if lost_moons != 1 else ''} lost, the orbit left outside the stable range of the eccentricities the pumps gave.")
                obj.finish_moons()      # GEN.1548: the moons built bare take their air, class and spin on the orbit the tide left
                for body in (obj, *obj.moons):      # GEN.1760: a water-rich body now known to be too warm for ice is worn by the tide of a rocky mantle, not a shell's, then its air is made again
                    if planetPhysics.settle_warm_icy_orbit(body) and log.debug_log_active():
                        log.debug(f"{body.name}: eccentricity settled to {body.eccentricity:.4f} under the tide of its warm surface.")
                made = planetPhysics.refinish_rocky(obj)
                obj.finish_moons()      # the history run again (`refinish_rocky`) is run from the moons the planet was born with: one the pass dropped can take a new orbit in it, and comes back finished (GEN.1856)
                if made:
                    if log.debug_log_active():
                        log.debug(f"{obj.name}: {made} bod{'y' if made == 1 else 'ies'} made again at the star's age of {obj.star.age:.3g} Gyr.")
            for star, planets in self.hosts:      # GEN.1454: the orbits and the moons are final, so the planets' pull on each other's tilt can be judged
                moved = planetPhysics.settle_obliquity(planets, star.mass)
                if moved:
                    log.debug(f"{star.name}: {moved} planet{'s' if moved != 1 else ''} given a tilt from a chaotic zone of the spin-orbit resonances.")
                moon_tilts = planetPhysics.settle_moon_tilts(planets, star.mass)        # GEN.1556: the locked moons' Cassini states, once the planets' tilts are final
                if moon_tilts:
                    log.debug(f"{star.name}: {moon_tilts} locked moon{'s' if moon_tilts != 1 else ''} given the tilt of their Cassini state.")

    @staticmethod
    def _settle_body(obj, refinish=True):
        """The settle pass for one planet and its moons (`_settle_to_final_age`; and, for a belt member made a planet, `_settle_promoted`): the giant sized again, the tides of the orbit, the envelope, the oddities of a resonant chain and the end stages of a rocky body made again."""
        for body in (obj, *obj.moons):
            if planetPhysics.settle_orbit(body):
                log.debug(f"{body.name}: eccentricity settled to {body.eccentricity:.4f} at the star's age of {obj.star.age:.3g} Gyr.")
        # the tides above can move a giant's eccentricity, and with it the mean light its radius is sized on (`orbit_elements.flux_distance_au`): size it once,
        # on the final orbit (GEN.1659; a giant the tables move by under `SETTLE_TOLERANCE` is left as it is)
        if obj.body_type == 'g' and not obj.is_moon and planetPhysics.settle_giant(obj):
            log.debug(f"{obj.name}: settled again to {obj.radius:.0f} km on its final orbit.")
        if planetPhysics.settle_envelope(obj):
            log.debug(f"{obj.name}: kept a hydrogen envelope of {obj.envelope_mass_fraction:.3g} of its mass, radius {obj.radius:.0f} km.")
        if planetPhysics.finish_orbit_oddities(obj):
            log.debug(f"{obj.name}: held on eccentricity {obj.eccentricity:.4f} by its resonant neighbors.")
        if not refinish:
            return
        made = planetPhysics.refinish_rocky(obj)
        if made:
            log.debug(f"{obj.name}: {made} bod{'y' if made == 1 else 'ies'} made again at the star's age of {obj.star.age:.3g} Gyr.")

    def _settle_promoted(self, star, bodies, promoted):
        """
        The settle pass for the belt members that were made planets (GEN.1668; `_promote_belt_members` runs once the first pass is over, so they missed it): each is told who else pulls on it
        (`tide_sources.register`, the sibling planets and its moons), goes through `_settle_body`, and then the tilt range and the chaotic-tilt check of `settle_obliquity` and the locked
        moons' Cassini states of `settle_moon_tilts`, judged against the modes of all the star's planets. It does not run the secular exchange or the Kozai pumping again: a promoted planet is a
        dwarf in a belt, exempt from the spacing of the slots, and the planets already settled keep the orbits they were settled to.
        """
        tide_sources.register(self.all_planets)
        for planet in promoted:
            self._settle_body(planet)
        moved = planetPhysics.settle_obliquity(bodies, star.mass, only=promoted)
        if moved:
            log.debug(f"{star.name}: {moved} belt planet{'s' if moved != 1 else ''} given a tilt from a chaotic zone of the spin-orbit resonances.")
        moon_tilts = planetPhysics.settle_moon_tilts(bodies, star.mass, only=promoted)
        if moon_tilts:
            log.debug(f"{star.name}: {moon_tilts} locked moon{'s' if moon_tilts != 1 else ''} of a belt planet given the tilt of their Cassini state.")

    def _give_belts_their_planets(self):
        """Tells every belt the semi-major axes and masses of the planets of its own star (GEN.1492, `AsteroidBelt.give_secular_planets`), now that the orbits are final."""
        for _star, planets in self.hosts:
            bodies = [p for p in planets if p.body_type != 'a']
            for belt in planets:
                if belt.body_type == 'a':
                    belt.give_secular_planets([p.distance for p in bodies], [p.mass for p in bodies])

    def _refresh_wobble(self):
        """The reflex wobble of the planets and of the stars, from the planets and moons as they are (called when the orbits are final, and again if a body is dropped, GEN.1275)."""
        self.binary_planetary_wobble_x = self.binary_planetary_wobble_y = self.binary_planetary_wobble_z = 0.0
        # A planet's own wobble from its moons was made when the moons were; their positions have moved since (the orbits were
        # settled and the bodies made again at the star's final age), so it is made again from the final ones.
        for planet in self.all_planets:
            if planet.body_type != "a":
                validation.refresh_planet_reflex(planet, force=True)      # a planet whose moons all went since (Kozai-Lidov, a bar on habitable worlds) has no wobble left
        if self.binary_type == "close":
            # Circumbinary planets orbit the merged proxy, not either
            # individual star (their `star_id` IS NULL, see schema.sql), so
            # their combined pull is modeled as one shared wobble on the
            # whole pair rather than split between primary/secondary:
            # splitting it would require solving a real 3+-body problem,
            # which is out of scope.
            self.binary_planetary_wobble_x, self.binary_planetary_wobble_y, self.binary_planetary_wobble_z = \
                calculate_reflex_offset(self.star.mass, self._reflex_children(self.primary.orbiters))
        else:
            self.primary_star.reflex_offset_x, self.primary_star.reflex_offset_y, self.primary_star.reflex_offset_z = \
                calculate_reflex_offset(self.primary_star.mass, self._reflex_children(self.primary.orbiters))
            if self.binary_type == "wide":
                self.secondary_star.reflex_offset_x, self.secondary_star.reflex_offset_y, self.secondary_star.reflex_offset_z = \
                    calculate_reflex_offset(self.secondary_star.mass, self._reflex_children(self.secondary.orbiters))
        for host in self.hosts_of(MEMBER):
            host.star.reflex_offset_x, host.star.reflex_offset_y, host.star.reflex_offset_z = \
                calculate_reflex_offset(host.star.mass, self._reflex_children(host.orbiters))

    def _drop_barred_bodies(self):
        """
        GEN.1275, GEN.1397: in a system that bars habitable worlds (`HABITABLE_WORLD` False) a planet or moon that is what the bar keeps out (`_barred`: it
        meets the request's conditions, or its rating is habitable) is not in the system, judged on the finished body, after the life pass and the final age:
        a moon leaves its planet's list, and a planet leaves the system's with its moons. Nothing is drawn again. `barred_world_dropped` counts them.
        Returns whether any went.
        """
        if self.system_config.HABITABLE_WORLD is not False:
            return False
        dropped = 0
        for planets in (host.orbiters for host in self.hosts):
            for planet in list(planets):
                if planet.body_type == "a":
                    continue
                if self._barred(planet):
                    planets.remove(planet)
                    dropped += 1
                    continue
                for moon in list(planet.moons):
                    if self._barred(moon):
                        planet.moons.remove(moon)
                        dropped += 1
        self.barred_world_dropped = dropped
        if dropped:
            if log.debug_log_active():
                log.debug(f"{dropped} habitable bodies left a system that bars them.")
        return dropped > 0

    def count_habitable_class_worlds(self, planets=None):
        """
        Counts the planets and moons with life on them (`habitable_request.carries_life`, GEN.1387: life comes from the conditions of the finished body,
        never from its class letter). A report column only: a request for a habitable world steers by conditions (GEN.916, `habitable_request.count`),
        and `count_habitable` says how a body scored.

        Args:
            planets (list, optional): See `count_objects`'s identical parameter.

        Returns:
            int: The number of planets and moons with life.
        """
        if planets is None:
            planets = self.all_planets
        return sum(1 for planet in planets if planet.body_type != 'a'
                   for body in (planet, *planet.moons) if habitable_request.carries_life(body))

    def count_comets(self, comets=None):
        """
        Counts native comets in the system (see `_generate_comets`).

        Kept as its own method, separate from `count_objects`, since
        `self.comets`/`self.secondary_comets` is its own list, not part of
        the orbiters of `self.hosts` (see `_generate_comets`'s own
        docstring for why a comet doesn't share that list).

        Args:
            comets (list, optional): Defaults to `self.comets +
                self.secondary_comets`, both stars' combined comet
                population (for a single star or P-type binary,
                `self.secondary_comets` is always `[]`).

        Returns:
            int: The total number of comets.
        """
        if comets is None:
            comets = self.comets + self.secondary_comets
        return len(comets)

    def ejected_losses(self):
        """
        What the planet architecture of each star of this system threw out, as `(star, Loss)` pairs (GEN.1119, GEN.1111): the `thrown` and `sub_minimum` losses of the
        plan (and the `stripped` ones, the planets its birth cluster pulled off, GEN.1288) each star's kept planets were built from, with the share of each that ends ejected (`Loss.ejected`). Empty for a system rebuilt from
        storage (`from_dict` has no plan; a donor's rogues are made and saved when it is generated) and for a star with no plan.
        """
        found = []
        for star, architecture in getattr(self, "architectures", ()):
            found.extend((star, loss) for loss in planet_architecture.losses(architecture) if loss.kind in ("thrown", "stripped", "sub_minimum") and loss.ejected > 0.0)
        for bodies, star in self._belt_hosts():
            found.extend((star, loss) for loss in disk_ejection.disk_losses(bodies, star))     # GEN.1308: the bodies of rogue mass an outer disk's giant threw out
        return found

    def _belt_hosts(self):
        """`[(bodies, star)]` for each star that holds bodies of its own: the primary's planets, a wide binary's secondary and the member stars' planets (the bodies a belt is among)."""
        return [(host.orbiters, host.star) for host in self.hosts if host.role != NODE]

    def _strip_by_cluster(self, star, architecture):
        """
        `architecture` without the planets the star's birth cluster pulled off (GEN.1288, `physics/cluster_unbinding.py`): a star with a `CLUSTER_HISTORY` (the cluster's density and speed through its life) gives each planet a draw,
        and the planet whose draw the history unbinds (`unbinding_epoch_myr`) is taken out and recorded as a loss (`planet_architecture.strip`), so it leaves the system and is made again as a rogue. Every planet takes its draw
        whether or not it can be stripped, so the stream is the same each time. A system with its planets asked for by count (`NUM_ORBITS`) or by slot (`SLOTS`) is left as asked.
        """
        history = getattr(self.system_config, "CLUSTER_HISTORY", None)
        config = self.system_config
        if not history or config.NUM_ORBITS is not None or config.SLOTS:
            return architecture
        stripped = []
        disk_myr = disk_truncation.disk_time_yr(star) / 1.0e6        # the planets exist from the end of the star's own disk (GEN.1551)
        for seed in architecture.planets:
            epoch_myr = cluster_unbinding.unbinding_epoch_myr(seed.distance_au, _kg_to_msun(star.mass), history, draw.random(), disk_myr)
            if epoch_myr is not None:
                stripped.append((seed, epoch_myr * 1.0e6))
        return planet_architecture.strip(architecture, stripped)

    def _plan_architecture(self, star, orbit_ceiling_au):
        """
        The planets `star` is to hold and how many bodies the system is to have (GEN.728, GEN.729, GEN.730, GEN.828, GEN.829, GEN.920,
        `physics/planet_architecture.py`): an inner system drawn at the observed share, a chain of oligarchs thinned by dynamical instability,
        gas giants and migration, all from the star and its disk. The planets of the chain are the system's slots, in order, each with its
        distance and mass; a system asked to hold more has the next oligarchs out added (`planet_architecture.Plan.seed`).

        `PLANETS` False gives no object, `NUM_ORBITS` exactly that many (the first of the chain, then more oligarchs). `MAX_PLANETS` True
        gives the star an inner system and a starting count two widths of its spread above the mean (the most its disk holds), False the
        fewest (none, or one when `PLANETS` is True); a `max_planets` prevalence (GEN.52) scales the chance of the most. Planets inside
        the star's orbit floor (`_orbit_floor_au`) are left out.

        Args:
            star (Star): The star: `self.star` for a single star or a P-type binary, individually `self.primary_star` or
                `self.secondary_star` for an S-type binary, a member star of the tree, or an inner pair node's proxy (see
                `_generate_planets`, this method's only caller).
            orbit_ceiling_au (float): The orbit ceiling of the star (`_orbit_ceiling_au`).

        Returns:
            tuple: The `planet_architecture.Plan` and the number of bodies the system holds.
        """
        config = self.system_config
        fe_h = getattr(star, "metallicity_fe_h", None)
        fe_h = 0.0 if fe_h is None else fe_h
        metal_ratio = bulk_draw.metal_ratio_to_solar(star)
        disk_edge_au = self._disk_outer_edge_au(star)
        if math.isinf(disk_edge_au):
            disk_edge_au = disk_size.edge_au(star)
        outer_au = min(orbit_ceiling_au, disk_edge_au)

        sublimation_au = planet_architecture.sublimation_au(star.luminosity or 0.0)
        gas_factor = disk_truncation.gas_survival_factor(star)       # a companion inside 47 AU disperses the disk's gas early (GEN.1475)
        disk_time_yr = disk_truncation.disk_time_yr(star)             # the age the star's disk is gone (GEN.1551): when the build's losses happen

        def plan_of(architecture, limit=None):
            """The `planet_architecture.Plan` of `architecture`: the planets inside the star's orbit floor left out, the ones its birth
            cluster pulled off taken out (`_strip_by_cluster`), and cut to `limit` slots when given."""
            floor_au = self._orbit_floor_au(star)
            if floor_au > 0.0:
                architecture = architecture._replace(planets=tuple(s for s in architecture.planets if s.distance_au >= floor_au))
            return planet_architecture.Plan(self._strip_by_cluster(star, architecture), star.mass, star.snow_line_au, metal_ratio, fe_h, limit, sublimation_au, gas_factor)

        def built(maximum=False):
            """The star's own architecture (`planet_architecture.build`) out to `outer_au`; `maximum` draws the most its disk holds."""
            return planet_architecture.build(star.mass, star.snow_line_au, metal_ratio, fe_h, outer_au, maximum=maximum, floor_au=sublimation_au, gas_factor=gas_factor, disk_time_yr=disk_time_yr)

        if config.PLANETS is False:
            return plan_of(planet_architecture.Architecture((), 1.0, tuning.OLIGARCH_SEPARATION_MEDIAN, 0, planet_architecture.Lost(0.0, 0.0, 0, 0.0, 0, (), (), (), 0.0, 0.0, ())), 0), 0
        minimum = 1 if config.PLANETS is True else 0
        if config.NUM_ORBITS is not None:
            return plan_of(built(), config.NUM_ORBITS), config.NUM_ORBITS
        if config.MAX_PLANETS is False:
            return plan_of(built(), minimum), minimum
        architecture = built(maximum=True) if config.MAX_PLANETS is True else built()
        if config.MAX_PLANETS is not True and prevalence.percent(config, "max_planets"):
            if draw.random() < prevalence.scaled_chance(config, "max_planets", 1.0 / (len(architecture.planets) + 1)):
                architecture = built(maximum=True)
        plan = plan_of(architecture)
        return plan, max(len(plan), minimum)

    def validate_system(self, planets=None):
        """
        Spaces the orbits of `planets` (default the primary host's; pass another host's orbiters, such as an S-type binary's secondary, whose list is spaced on
        its own) by `validation.space_orbits`, which holds the Hill-radius and belt rules. A planet built without its climate (GEN.1282) that moves only
        has its zone, Hill sphere and period follow it here (`validation.reconcile_moved_planet`): `_settle_to_final_age` finishes its climate once the
        orbits are final (GEN.1548).
        """
        if planets is None:
            planets = self.primary.orbiters
        validation.space_orbits(planets)

from planetgen.generation import object_timing  # noqa: E402 -- registers the generators below (PERF.92)

_kg_to_msun = units.converter("kg", "Msun")
_msun_to_kg = units.converter("Msun", "kg")
_kg_to_mearth = units.converter("kg", "Mearth")
object_timing.track(StarSystem, "system")
