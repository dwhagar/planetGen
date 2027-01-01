# planetgen/generation/belt.py

"""
Asteroid Belt Generation
========================

This module contains the `AsteroidBelt` class, which provides a representation
for asteroid belts within a star system, and the helpers the belt and its
builders share: the light and the aluminum-26 a belt's bodies are made under
(`ring_light_ratio`, `lit_distance_au`, `star_al26_ratio`), its size law and its
settled state at the star's age (`size_law`, `present_state`, `present_settled`),
the one place a member's row is made (`member_row`) and the map of the star each
belt of this run was made around (`_STARS`).

`format_composition_summary` is a shared, module-level extraction of `AsteroidBelt`'s own
formatting logic, reused as-is by `phenomena.asteroid_field.AsteroidField` -- a
standalone asteroid field encountered in open space is physically the same
thing (density + mineral composition), just without a host star/orbit --
so that field-specific class delegates to it rather than duplicating
this module's logic.
"""


import functools
import math
import weakref

from planetgen.generation.config import SystemConfig
from planetgen.physics import belt_forcing, belt_ledger, belt_mass, belt_origin, belt_page, belt_pairs, belt_populations, belt_roster, bulk_draw, dry_oxidation, radiation_field, radiogenic, small_body_composition
from planetgen.physics import unit_registry as units
from planetgen.util import draw
from planetgen.util import log
from planetgen.util.serialization import fields_from_dict, fields_to_dict


def format_composition_summary(composition):
    """
    Builds the human-readable composition summary sentence fragment (e.g.
    "high concentrations of iron, moderate concentrations of nickel, and
    trace amounts of platinum") for a (component, concentration) list in
    the shape `small_body_composition.describe` produces.

    Args:
        composition (list): A list of (component, concentration) tuples.

    Returns:
        str: The composition summary phrase, or "various unknown
            materials" if `composition` is empty.
    """
    composition_phrases = []
    for component, concentration in composition:
        if concentration == "trace":
            composition_phrases.append(f"trace amounts of {component}")
        else:
            composition_phrases.append(f"{concentration} concentrations of {component}")

    if not composition_phrases:
        return "various unknown materials"  # Fallback if no components are selected
    if len(composition_phrases) == 1:
        return composition_phrases[0]
    if len(composition_phrases) == 2:
        return f"{composition_phrases[0]} and {composition_phrases[1]}"
    return ", ".join(composition_phrases[:-1]) + f", and {composition_phrases[-1]}"


def star_al26_ratio(system_config, star):
    """The aluminum-26 the star was born with (`radiogenic.star_al26_ratio`); a star with no [Fe/H] or age takes its galaxy's mean."""
    shape = getattr(system_config, "GALAXY_SHAPE", None)
    ratio = radiogenic.star_al26_ratio(star, shape)
    return radiogenic.al26_mean(shape, getattr(star, "metallicity_fe_h", None)) if ratio is None else ratio


def ring_light_ratio(star, lower_limit, upper_limit):
    """The total starlight over the host's own across the belt's ring (GEN.1444, `radiation_field.ring_light_ratio`): 1.0 round a lone star."""
    return radiation_field.ring_light_ratio(star, lower_limit, upper_limit)


def lit_distance_au(star, distance, lower_limit, upper_limit):
    """The distance from a lone star of `star`'s light that is lit as much as the belt's ring is by `star` and its companions: where the belt's bodies take their temperature and taxa from the one disk
    law (GEN.1444, GEN.1911). `distance` itself, to the last digit, round a lone star."""
    ratio = ring_light_ratio(star, lower_limit, upper_limit)
    return distance if ratio == 1.0 else distance / math.sqrt(ratio)


def size_law(distance, snow_line_au, light_ratio=1.0):
    """The size law of a belt at `distance`: the icy one where it is lit like a lone star's belt out past the snow line (`light_ratio`, the ring's total starlight over the host's own, GEN.1444), else the rocky one."""
    return belt_ledger.ICY_LAW if distance / math.sqrt(light_ratio) >= snow_line_au else belt_ledger.ROCKY_LAW


def belt_age_gy(star, event_age_yr=None):
    """The age of a belt's rubble, Gyr (GEN.2143, age fix C): the star's age, or for a belt of collisional debris the time since its collision (`event_age_yr`, years since the star formed), at least `MIN_BELT_AGE_GY`."""
    return star.age if event_age_yr is None else max(star.age - event_age_yr / 1.0e9, min(star.age, MIN_BELT_AGE_GY))


def present_state(star, distance, lower_limit, upper_limit, primordial_earth=None, event_age_yr=None):
    """
    `(largest body km, mass kg, density word)` of a belt between `lower_limit` and `upper_limit` AU around `star` at its age: the largest body drawn from the size law (`belt_ledger.ICY_LAW` for a
    belt out past the snow line, `ROCKY_LAW` inside it) from a stream of the belt's own and settled with the mass the disk's solids leave after `star.age` of collisions (`belt_ledger.belt_state`,
    GEN.1000), from `primordial_earth` Earth masses when the giants have already acted on it (`belt_origin`, GEN.1068) or from the whole disk otherwise. `belt_birth` reads it to keep only the belts
    that are left to count.
    """
    return _settled(star, distance, lower_limit, upper_limit, primordial_earth, event_age_yr)[:3]


def present_settled(star, distance, lower_limit, upper_limit, primordial_earth=None, event_age_yr=None):
    """The `belt_ledger.BeltLedger` that `present_state` settled (the stored bodies and the mass), or None where the giants took all of the belt's solids (GEN.1070)."""
    return _settled(star, distance, lower_limit, upper_limit, primordial_earth, event_age_yr)[3]


def _settled(star, distance, lower_limit, upper_limit, primordial_earth, event_age_yr=None):
    """`_present_state` on the numbers `star` gives it."""
    return _present_state(star.mass, star.snow_line_au, belt_age_gy(star, event_age_yr), bulk_draw.metal_ratio_to_solar(star), distance, lower_limit, upper_limit, primordial_earth,
                          ring_light_ratio(star, lower_limit, upper_limit))


@functools.lru_cache(maxsize=4096)
def _present_state(star_mass_kg, snow_line_au, age_gy, metal_ratio, distance, lower_limit, upper_limit, primordial_earth, light_ratio=1.0):
    """`present_state` on the numbers it reads (so the same belt asked for again, by the builder and by the belt itself, is settled once), with the settled ledger as a fourth item.
    The size law is the icy one where the belt is lit like a lone star's belt out past the snow line (`light_ratio`, GEN.1444: the ring's total starlight over the host's own); the
    disk's solids (`belt_ledger.belt_state`) are the disk the belt grew in, at its own distance."""
    law = size_law(distance, snow_line_au, light_ratio)
    stream = draw.Stream(f"belt-largest:{distance!r}:{lower_limit!r}:{star_mass_kg!r}")   # not the outer limit: a belt cut back keeps its own draw
    mass_kg, density, settled = belt_ledger.belt_state(lower_limit, upper_limit, star_mass_kg, snow_line_au, metal_ratio, age_gy, law, stream, primordial_earth)
    return (0.0 if settled is None else settled.largest_km), mass_kg, density, settled


def member_row(body, entry):
    """The member row (`AsteroidBelt.members`) of a belt page `body` entry (`belt_page.body_entry`) and its roster `entry` (`belt_roster.Entry`): the one place a row is made, for a stored member and for a body drawn on demand (`belt_ondemand`, GEN.1674)."""
    composition = body["composition"]
    return {
        "rank": body["rank"], "mass_kg": body["mass"]["value"], "radius_km": body["diameter"]["value"] / 2.0, "distance_au": body["distance"]["value"],
        "eccentricity": entry.eccentricity, "inclination_deg": entry.inclination_deg, "node_deg": entry.node_deg, "periapsis_deg": entry.periapsis_deg,
        "anomaly_deg": entry.anomaly_deg, "taxon": body["taxon"], "density_g_cm3": body["density"]["value"] / 1000.0,
        "rock_fraction": composition["rock"]["value"], "metal_fraction": composition["metal"]["value"], "water_fraction": composition["water"]["value"],
        "ice_fraction": composition["ice"]["value"], "status": body["status"]["word"], "soter_mu": body["status"]["soter_mu"], "scatter_tag": entry.tag,
        "roundness_ratio": body["strength"]["roundness_ratio"], "yield_strength_pa": body["strength"]["yield_strength_pa"], "binding_energy_j": body["strength"]["binding_energy_j"]}


MIN_BELT_AGE_GY = 1.0e-4
"""float: The least age, Gyr, a belt of collisional debris grinds for (stand-in, tier T6, tweak L0: a collision at the very end of the system's age leaves rubble that has barely begun to grind; it keeps the settled state finite)."""

_STARS = weakref.WeakKeyDictionary()
"""weakref.WeakKeyDictionary: The star each belt of this run was made around, by the belt (a belt puts itself in when it is made, and so does a `trojan_region.TrojanRegion`). The belt's members, `settle_to_mass`,
`receive`, `shift_by` and `shorten_to` read it, and `late_accretion` asks it whose belt a belt is. Kept apart from the belt so it is never one of its stored attributes; a belt read back from a store is not in it."""


class AsteroidBelt:
    """
    A basic class to store information for an asteroid belt.

    It holds the belt's stretch of orbits, the mass its disk's solids leave at the
    star's age and the largest body, its composition, where it came from (the
    origin fields below, GEN.1068) and its stored members, which are drawn on first
    use (`members`). The star it was made around is kept apart from it (`_STARS`).

    `body_type` is always `'a'` here -- see `Planet`'s class docstring for how
    this is a shared discriminator with `Planet.body_type` (values `'t'`/`'g'`),
    used by `StarSystem` to tell the two classes apart within the mixed list of
    planets and belts it keeps for each star (`Host.orbiters`).

    Attributes:
        distance (float): The average distance of the asteroid belt from the star in AU.
        lower_limit (float): The inner boundary of the asteroid belt in AU.
        upper_limit (float): The outer boundary of the asteroid belt in AU.
        body_type (str): Always 'a' for an asteroid belt.
        density (str): The density of the asteroid belt ('dense', 'sparse', 'typical'): its mass per area against the median belt of its age (GEN.477).
        mass_kg (float): What its disk's solids leave after the star's age of collisions (`belt_ledger.belt_state`, [R4785]).
        chondrite_group (str): The nearest meteorite group of the mean composition (`small_body_composition.chondrite_group`, GEN.475): `CI`, `CM`, `H`, `L` ..., or `none` far from every group.
        composition (list): A list of (component, concentration) tuples -- contrast
                            `Planet.composition`, a descriptive string (same name,
                            unrelated shape, on the two classes). The words of the
                            makeup below (`small_body_composition.describe`).
        makeup (SmallBodyMakeup or None): The drawn composition the words come from (GEN.442):
                            taxon shares, grain mixture, porosity, bulk density and albedo.
                            None for a belt read back from a store that predates it.
    """

    SERIALIZABLE_FIELDS = ["distance", "lower_limit", "upper_limit", "body_type", "density", "mass_kg", "chondrite_group", "origin", "co_causes",
                           "formation_snow_line_au", "primordial_mass_earth", "cleared_mass_earth", "scattered_mass_earth", "stirred", "origin_history",
                           "origin_sentence", "scatter_fates", "largest_body_km", "history", "flavor_key", "event_age_yr"]
    """
    Every attribute set by `__init__`, excluding `system_config` (a shared
    back-reference), `composition` (handled separately in `to_dict`/
    `from_dict`, since it's a list of tuples -- JSON has no tuple type) and `makeup`.
    """

    flavor_key = None
    """str or None: The id of the flavor line the belt shows (`life.decide_flavor_text_alone`, GEN.1433), a line of the `belt` scope of `physics/data/flavor_tree.json`."""
    origin = None
    co_causes = ()
    formation_snow_line_au = None
    primordial_mass_earth = None
    cleared_mass_earth = None
    scattered_mass_earth = None
    stirred = None
    origin_history = ()
    origin_sentence = None
    scatter_fates = None
    scatter_giant_au = None
    """float or None: The distance, AU, of the giant that swept an outer disk (see `__init__`); the disk's scattered members are placed from it. Not stored."""
    captured_mass_kg = 0.0
    """float: The mass the planets' irregular moons took from this belt, kg (`irregular_moons` adds what it takes). Not stored: the planets' own sets say what they hold."""
    mass_set_kg = None
    """float or None: The mass a later event left the belt (`settle_to_mass`: the mass its star's loss and the envelope took from it, GEN.1924), which its members are drawn for. Set only where such an event acted. Not stored."""
    swept_kg = None
    """dict or None: Where the mass an outer disk lost went (GEN.1308, `physics/swept_hand_on.hand_on`: `ejected`, `implanted`, `captured`, `other`, kilograms); set by `belt_birth.hand_on`. Not stored."""
    scatter_giant_kg = None
    scatter_giant_radius_km = None
    """float or None: The mass, kg, and the radius, km, of the giant that swept an outer disk, set by `belt_birth` when it builds the belt; `belt_birth.hand_on` and `disk_ejection` read them for the giant's Safronov
    number. Not stored."""
    swarm_kg = 0.0
    """float: The part of `swept_kg["other"]` the outermost giant's trojan swarm holds (GEN.1150, `swept_hand_on.trojan_part`), kg; set by `belt_birth.hand_on`, read by `trojan_region.build`. Not stored: the regions made from it are."""
    lagrange_point = libration_amplitude_deg = libration_phase_deg = mean_eccentricity = mean_inclination_deg = None
    """The trojan region's own fields (`generation/trojan_region.TrojanRegion`, GEN.1150): None for every other belt, so the store writes NULL."""
    implanted_kg = 0.0
    """float: The mass an outer disk's giant implanted in this inner belt (GEN.1308), kg; part of the mass and the primordial mass it has. Not stored."""
    largest_body_km = None
    """Where the belt came from (GEN.1068, `physics/belt_origin.py`): the formation cause (`gap`, `tail`, `snow-line-bump`, `outer-disk`, `collisional-debris`), the causes that
    coincide with it, the snow line when the system formed, the mass the belt formed with, what the giants cleared from it and what an instability scattered (Earth masses), whether a giant stirs it,
    the sentences of what shaped it, its sentence for the page and, for an outer disk, the shares the scatter step gave each population (`physics/scatter.py`). All empty for a belt a `SLOTS` entry asked for. `largest_body_km` is the largest body of the belt (Dc) as settled with its mass (GEN.1000, GEN.1069); None for a belt stored before GEN.1069."""
    history = ()
    """tuple: What the star's evolution did to the belt, one sentence per event, in order (GEN.1232: `physics/belt_history`, run by `remnant_orbits` for the giant branch and the mass loss). Stored as one
    paragraph (`asteroid_belts.history_text`) and shown on the belt's page; empty for a belt nothing has happened to."""

    event_age_yr = None       # the time of the collision behind a belt of rubble, years since the star formed (GEN.2143); a belt of any other cause grinds from the star's birth

    def __init__(self, system_config: SystemConfig, star, distance, lower_limit, upper_limit, origin=None, scatter_fates=None, scatter_giant_au=None, giants_au=()):
        """
        Initializes an AsteroidBelt object.

        Args:
            system_config (SystemConfig): The shared SystemConfig object for the system.
            star: The star (or binary proxy) the belt orbits; its luminosity and the aluminum-26 it was born with decide the taxa (GEN.473).
            distance (float): The average distance from the star in AU.
            lower_limit (float): The inner boundary of the belt in AU.
            upper_limit (float): The outer boundary of the belt in AU.
            origin (belt_origin.BeltOrigin, optional): Where the belt came from; its mass after the giants is the mass the belt begins to grind from (GEN.1068).
            scatter_fates (dict, optional): The shares of an outer disk in each population after the scatter step (`scatter.scatter_shares`).
            giants_au (tuple, optional): The orbits, AU, of the gap-opening giants (`cai_zone.giants_of`, where they formed) of the system; the inclusion share of the belt's zone reads them (GEN.1992), and its makeup keeps them.
            scatter_giant_au (float, optional): The distance of the giant that swept that disk; the resonant, scattered and crossing members of the disk are placed from it (GEN.1092). Not stored: the members it placed are.
        """
        self.system_config = system_config
        self.distance = distance
        self.lower_limit = lower_limit
        self.upper_limit = upper_limit
        self.body_type = 'a'
        self.swarm_kg = 0.0
        self.event_age_yr = None if origin is None else origin.event_age_yr
        self.largest_body_km, self.mass_kg, self.density = present_state(star, distance, lower_limit, upper_limit, None if origin is None else origin.mass_earth, self.event_age_yr)
        _STARS[self] = star       # what `shorten_to` needs; not stored, a belt read back from a store is not shortened
        if origin is not None:
            self.origin, self.co_causes, self.formation_snow_line_au = origin.origin, list(origin.co_causes), origin.formation_snow_line_au
            self.primordial_mass_earth, self.cleared_mass_earth, self.scattered_mass_earth = origin.primordial_mass_earth, origin.cleared_earth, origin.scattered_earth
            self.stirred, self.origin_history, self.origin_sentence = origin.stirred, [event.text for event in origin.history], origin.sentence
            self.scatter_fates = scatter_fates
            self.cleared_spans = tuple(origin.cleared_spans)
            self.scatter_giant_au = scatter_giant_au
        log.choice("Asteroid belt density", self.density, f"{self.mass_kg:.4g} kg left of the disk's solids after {star.age:.4g} Gy, its largest body {self.largest_body_km:.4g} km (stand-in)")
        self.makeup = small_body_composition.draw_belt(lit_distance_au(star, distance, lower_limit, upper_limit), star.snow_line_au, star_al26_ratio(system_config, star), host=bulk_draw.host_ratios(star), giants_au=giants_au)
        self.composition = small_body_composition.describe(self.makeup)
        self.chondrite_group = self.makeup.detail["group"]

    _members = None
    """list or None: The member rows once they are drawn or read back (`members`); `None` until then, and again whenever the belt changes, so they are drawn for the belt as it then stands."""
    _secular_planets = ((), ())
    """tuple: `(axes in AU, masses in kg)` of the planets that stand beside the belt (`give_secular_planets`); empty until the system gives them."""
    cleared_spans = ()
    """tuple: The `(low, high)` stretches of the belt the giants cleared (GEN.1092, `belt_origin.BeltOrigin.cleared_spans`); the members are not placed in them. Not stored: a belt read back keeps the members it was saved with."""

    def give_secular_planets(self, axes_au, masses_kg):
        """
        Tells the belt which planets of its star stand beside it (their semi-major axes in AU and masses in kg) once their orbits are final, for the apsidal rate that dilutes a companion
        star's forcing of its members (GEN.1492, `belt_forcing`); the members are drawn again with it on next use.
        """
        self._secular_planets = (tuple(axes_au), tuple(masses_kg))
        self._members = None

    def __getstate__(self):
        """
        The belt's state for a copy or a pickle (GEN.1610): its members are drawn first. The star they are drawn around is held apart from the belt (`_STARS`, a weak map that is neither copied nor
        pickled), so a copy would otherwise find no star and return no members for a belt whose members were never read.
        """
        self.members
        return self.__dict__.copy()

    def _force_by_companions(self, star, rows):
        """
        The members' orbits as a companion star's secular forcing leaves them (GEN.1492, `belt_forcing`). The eccentricity and periapsis are the vector sum of the drawn eccentricity and the forced
        one, at each member's own distance, with the dilution of the planets given by `give_secular_planets`. The inclination and node are the drawn orbit normal turned to a drawn phase on the cone
        about the forced axis (the planets' plane and each companion's plane, weighted by their nodal rates), for a companion whose plane is known and a member the theory reaches. A star with
        no companion, and a member outside the theory, keep what was drawn.
        """
        companions = [c for c in radiation_field.companions_of(star) if getattr(c.star, "mass", None)]
        if not companions:
            return rows
        sources = [(c.star.mass, c.axis_au, c.eccentricity, belt_forcing.periapsis_rad(star.mass, c.member_no, c.axis_au)) for c in companions]
        planes = [(c.star.mass, c.axis_au, c.eccentricity, c.normal) for c in companions if c.normal is not None]
        axes, masses = self._secular_planets
        phases = draw.Stream(f"belt-tilt:{self.distance!r}:{self.lower_limit!r}:{star.mass!r}")
        for row in rows:
            distance = row["distance_au"]
            phase = math.tau * phases.random()
            vector = belt_forcing.forced_vector(distance, star.mass, sources, belt_forcing.planet_rate(distance, axes, masses, star.mass))
            if vector != 0j:
                eccentricity, periapsis = belt_forcing.combined(row["eccentricity"], math.radians(row["periapsis_deg"]), vector)
                row["eccentricity"], row["periapsis_deg"] = min(eccentricity, belt_roster.E_MAX), math.degrees(periapsis)
            if planes:
                axis = belt_forcing.forced_normal(distance, star.mass, planes, belt_forcing.planet_nodal_rate(distance, axes, masses, star.mass))
                if axis is not None and axis[2] < 1.0 - 1e-12:
                    row["inclination_deg"], row["node_deg"] = belt_forcing.tilted_orbit(row["inclination_deg"], row["node_deg"], axis, phase)
        return rows

    @property
    def members(self):
        """
        The stored members of the belt (GEN.1070): one dict for each body the belt's ledger holds, heaviest first (rank 1), with its mass, radius, orbit, taxon, density, composition shares and status.
        Drawn on first use from the belt's own stream (`belt_roster.draw_roster`), so a belt always has the same members; a belt read back from a store has the ones it was saved with, and a belt
        that was not made in this run and was saved without any has none.
        """
        if self._members is None:
            self._members = self._draw_members()
        return self._members

    def _left_earth(self):
        """The mass the belt grinds from, Earth masses: what the giants left of what it formed with; None for a belt with no origin (the whole disk's)."""
        return None if self.origin is None else self.primordial_mass_earth - self.cleared_mass_earth - self.scattered_mass_earth

    def _ledger_at_mass(self, star, law, mass_kg):
        """The belt's stored bodies for `mass_kg` (`belt_ledger.ledger_from` on the draw `present_state` takes), or None for a belt with nothing left."""
        if not mass_kg > 0.0:
            return None
        return belt_ledger.ledger_from(law, mass_kg, belt_ledger.draw_exponentials(draw.Stream(f"belt-largest:{self.distance!r}:{self.lower_limit!r}:{star.mass!r}")))

    def settle_to_mass(self, mass_kg):
        """
        Gives the belt the mass a later event left it (GEN.1924: the mass loss of a white dwarf's star and the envelope take part of a belt, `belt_history`) and draws its members and its largest body for
        that mass, so the members never hold more than the belt does. A belt that was not made in this run only takes the mass.
        """
        self.mass_kg = mass_kg
        self.mass_set_kg = mass_kg
        self._members = None
        star = _STARS.get(self)
        settled = None if star is None else present_settled(star, self.distance, self.lower_limit, self.upper_limit, self._left_earth(), self.event_age_yr)
        ledger = None if settled is None else self._ledger_at_mass(star, settled.ledger.law, mass_kg)
        if ledger is not None:
            self.largest_body_km = ledger.largest_km

    def _resettle(self, star):
        """Settles the largest body, the mass and the density again for the belt as it now stands."""
        self.__dict__.pop("mass_set_kg", None)
        self.largest_body_km, self.mass_kg, self.density = present_state(star, self.distance, self.lower_limit, self.upper_limit, self._left_earth(), self.event_age_yr)

    def dry(self, star):
        """The belt's dry material (`dry_oxidation.Dry`) round `star` (GEN.475): see `dry_in`."""
        return self.dry_in(star.snow_line_au, bulk_draw.host_ratios(star))

    def dry_in(self, snow_line_au, host):
        """The belt's dry material (`dry_oxidation.Dry`): the dust enrichment and the distance its makeup was drawn at (both in `makeup.detail`) over the snow line and the ratios of its star (GEN.475)."""
        detail = self.makeup.detail
        return dry_oxidation.belt_dry(detail["dust_enrichment"], detail["dry_distance_au"], snow_line_au, detail["al26_ratio"], host, detail["cai_giants_au"])

    def _draw_members(self):
        """
        The member rows of the belt as it stands; none for a belt with no star known (one read back from a store) or with nothing left. The ledger is the one settled for the belt (for `mass_set_kg` when a
        later event set the mass); each stored body gets a roster entry from the belt's own stream (`belt_roster.draw_roster`) and the page's body (`belt_page.member_bodies`), and the orbits are as a
        companion star's forcing leaves them (`_force_by_companions`).
        """
        star = _STARS.get(self)
        if star is None:
            return []
        settled = present_settled(star, self.distance, self.lower_limit, self.upper_limit, self._left_earth(), self.event_age_yr)
        if settled is None:
            return []
        ledger = settled.ledger if self.mass_set_kg is None else self._ledger_at_mass(star, settled.ledger.law, self.mass_set_kg)
        if ledger is None:
            return []
        stream = draw.Stream(f"belt-members:{self.distance!r}:{self.lower_limit!r}:{star.mass!r}")
        populations = None if self.scatter_fates is None else belt_populations.member_weights(self.scatter_fates)
        entries = belt_roster.draw_roster(len(ledger.masses_kg), self.lower_limit, self.upper_limit, star.mass, star.snow_line_au, bulk_draw.metal_ratio_to_solar(star), stream,
                                          populations, self.scatter_giant_au, self.cleared_spans)
        record = belt_page.BeltRecord(None, self.lower_limit, self.upper_limit, units.convert(star.mass, "kg", "Msun"), star.snow_line_au, ring_light_ratio(star, self.lower_limit, self.upper_limit),
                                      star_al26_ratio(self.system_config, star), self.dry(star), ledger, tuple(entry.placement for entry in entries))
        rows = [member_row(body, entry) for body, entry in zip(belt_page.member_bodies(record), entries)]
        rows = self._force_by_companions(star, rows)
        pair_stream = draw.Stream(f"belt-pairs:{self.distance!r}:{self.lower_limit!r}:{star.mass!r}")       # its own stream, so no draw of the roster moves (GEN.2004)
        return belt_pairs.pair_members(rows, star.mass, star.snow_line_au, pair_stream.random)

    def receive(self, mass_kg, sentence=None):
        """
        Adds `mass_kg` of bodies a giant implanted from an outer disk (GEN.1308) to this belt: its primordial mass and so the mass it has after the star's age grow by it, the members are drawn again for the
        larger belt on next use, and `sentence` (if any) is added to what the belt says of its origin. Returns False, and changes nothing, for a belt that was not made in this run.
        """
        star = _STARS.get(self)
        if star is None or self.origin is None or not mass_kg > 0.0:
            return False
        self.primordial_mass_earth += units.convert(mass_kg, "kg", "Mearth")
        self.implanted_kg += mass_kg
        self._members = None
        self._resettle(star)
        if sentence:
            self.origin_sentence = f"{self.origin_sentence} {sentence}"
        return True

    def shift_by(self, amount):
        """
        Moves the belt outward by `amount` AU, its middle and both edges (the spacing push, `validation.shift_belt`), and settles it again where it now lies (GEN.1924): the mass the disk's solids
        leave after the star's age, the largest body, the density word and the members all depend on where the belt is, so a pushed belt keeps the ones of its old place only if they are settled
        again here. A belt that was not made in this run (no star known) moves with its stored members.
        """
        self.distance += amount
        self.upper_limit += amount
        self.lower_limit += amount
        self._moved(lambda distance_au: distance_au + amount)

    def scale_by(self, factor):
        """
        Moves the belt to `factor` times its distance, its middle and both edges, so its width scales with it (an admin's change of star, ADM.7), and settles it again as `shift_by` does.
        """
        self.distance *= factor
        self.upper_limit *= factor
        self.lower_limit *= factor
        self._moved(lambda distance_au: distance_au * factor)

    def _moved(self, place):
        """
        What a move of the belt leaves to do (`shift_by`, `scale_by`). A belt made in this run settles again where it now lies and draws its members again on next use. A belt read back from a store
        has no star to draw for, so its stored members are moved with it (`place` gives a member's new distance in AU from the old; ADM.158): the belt's page lists them, so they must stay inside the belt.
        """
        star = _STARS.get(self)
        if star is not None:
            self._members = None          # drawn again for the belt where it now is, on next use
            self._resettle(star)
        elif self._members:
            for member in self._members:
                member["distance_au"] = place(member["distance_au"])

    def shorten_to(self, upper_limit):
        """
        Cuts the belt back to end at `upper_limit` AU (the orbits the star holds, once its age is final): the mass it formed with, what the giants cleared and what was scattered shrink with
        the disk's solids between the limits, and the mass left after the star's age is worked out again. Returns True for a belt it cut, and for one that already ends at or inside `upper_limit` (nothing to cut). Returns False, and
        changes nothing, for a belt that reaches past it and was not made in this run or has no origin, or whose stretch would be narrower than `belt_origin.MIN_BELT_RATIO`.
        """
        star = _STARS.get(self)
        if star is None or self.origin is None or upper_limit >= self.upper_limit:
            return self.upper_limit <= upper_limit
        if upper_limit < self.lower_limit * belt_origin.MIN_BELT_RATIO:
            return False
        metal = bulk_draw.metal_ratio_to_solar(star)
        solids = lambda upper: belt_mass.primordial_mass_earth(self.lower_limit, upper, star.mass, star.snow_line_au, metal)
        share = solids(upper_limit) / solids(self.upper_limit)
        self.primordial_mass_earth *= share
        self.cleared_mass_earth *= share
        self.scattered_mass_earth *= share
        self.upper_limit = upper_limit
        self.distance = min(self.distance, upper_limit)     # a belt whose middle lay past the cut keeps it inside its limits (PERF.229: A2VII)
        self._members = None          # drawn again for the shorter belt, on next use
        self._resettle(star)
        return True

    def to_dict(self):
        """
        Returns a JSON-serializable dict of this belt's properties, per
        `SERIALIZABLE_FIELDS`, with `composition` stored as a list of
        2-element lists (JSON has no tuple type).

        Returns:
            dict: One entry per field in `SERIALIZABLE_FIELDS`, plus
                 `composition`.
        """
        data = fields_to_dict(self, self.SERIALIZABLE_FIELDS)
        data["composition"] = [list(pair) for pair in self.composition]
        data["history"] = list(self.history)        # a tuple until the star's evolution has written a line; a read-back belt holds a list, and the two must agree
        data["makeup"] = self.makeup.to_dict() if self.makeup is not None else None
        data["members"] = self.members
        return data

    @classmethod
    def from_dict(cls, data, system_config):
        """
        Reconstructs an `AsteroidBelt` from a dict in the shape `to_dict()`
        produces, without re-running generation (`__init__` is bypassed via
        `object.__new__`).

        Args:
            data (dict): A dict in the shape `to_dict()` produces.
            system_config (SystemConfig): The system's shared config.

        Returns:
            AsteroidBelt: The reconstructed belt.
        """
        belt = object.__new__(cls)
        belt.system_config = system_config
        fields_from_dict(belt, data, cls.SERIALIZABLE_FIELDS)
        belt.composition = [tuple(pair) for pair in data["composition"]]
        belt.history = tuple(data.get("history") or ())      # a tuple on a belt as on a new one (JSON gives a list), so what is read back equals what was saved
        belt.makeup = small_body_composition.SmallBodyMakeup.from_dict(data["makeup"]) if data.get("makeup") else None
        belt._members = data.get("members") or []      # a belt read back keeps the members it was saved with, and none it was not (it is not drawn again)
        return belt

    @property
    def flavor_text(self):
        """The flavor line `flavor_key` names (`life.flavor_line`), or `None`."""
        from planetgen.generation import life
        return life.flavor_line(self.flavor_key)

    def get_composition_summary(self):
        """
        Builds the human-readable composition summary sentence fragment
        (e.g. "high concentrations of iron, moderate concentrations of
        nickel, and trace amounts of platinum") as its own method so the
        database persistence layer can store the same as-published text
        (`asteroid_belts.composition_summary`) without duplicating this
        formatting logic (see `planetgen/db/store.py`). Belts have no
        properties-dict data table the way stars/planets do, so this is
        their equivalent "searchable, as-published" text.

        Returns:
            str: The composition summary phrase, or
                "various unknown materials" if no components were selected.
        """
        return format_composition_summary(self.composition)

from planetgen.generation import object_timing  # noqa: E402 -- registers the generators below (PERF.92)
object_timing.track(AsteroidBelt, "belt")
