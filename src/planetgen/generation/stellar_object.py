# planetgen/generation/stellar_object.py

"""
Stellar Object
==============

The family class of everything that shines, or once shone, as a star or was made by one's collapse (GEN.565d; the
`StellarObject` of docs/design/architecture/mass-object-class.md, section 10): what a main-sequence star, a giant, a white dwarf,
a binary's merged proxy, a neutron star and a black hole share. It holds the persisted field list, the class-level
defaults a reloaded object needs, the save and load of its two non-JSON fields, the age rules that keep a star's
class true to its planets, and the system perimeter and galactic orbit every one of them has. `Star` adds the
procedural draw of a main-sequence, giant or dwarf star on top of it; `CompactRemnant` and `PairHost` fill in
their own properties and used to do it by telling `Star.__init__` to skip its own (`_skip_property_init`), a
workaround that went with this class.

Nothing here draws a random number except `MassObject.set_galactic_motion`, where each family's constructor calls
it.
"""

from planetgen import tuning
from planetgen.generation.mass_object import GALACTIC_MOTION_UNITS, MassObject
from planetgen.galaxy import enclosed_mass, scales
from planetgen.galaxy.galactic_orbit import calculate_galactic_orbit
from planetgen.names.wordsalad import LazySaladName
from planetgen.physics import activity, constants, pre_main_sequence, spin
from planetgen.physics.orbits import calculate_hill_sphere
from planetgen.util import draw
from planetgen.physics import unit_registry as units

_ly_to_m = units.converter("ly", "m")
_m_to_pc = units.converter("m", "pc")
_m_to_au = units.converter("m", "au")


class StellarObject(LazySaladName, MassObject):
    """
    A star-like object: its name, its mass and radius, its luminosity, temperature and type, its age and lifespan,
    its habitable zone and system perimeter, its galactic orbit, its spin and activity and its [Fe/H]. A subclass
    sets them: `Star` by drawing a star, `CompactRemnant` by its collapse, `PairHost` from the pair it stands
    for.
    """

    flavor_key = None
    """str or None: The id of the flavor line `life.decide_flavor_text_alone` drew from the tree (GEN.1433), `None` for none."""

    def __init__(self, system_config, name=None, galactic_center_dist_ly=None):
        """
        Args:
            system_config (SystemConfig): The shared SystemConfig object for the system.
            name (str, optional): The name to give; one is drawn on first read when omitted (PERF.43).
            galactic_center_dist_ly (float, optional): This object's distance from the galactic center, in
                light-years, threaded into `calculate_system_perimeter`; `None` uses the radius that holds half of
                the galaxy's disk stars (`galaxy.scales`).
        """
        self.system_config = system_config
        self._init_salad_name(name)  # drawn on first read (PERF.43)
        self.galactic_center_dist_ly = galactic_center_dist_ly

    FIELD_UNITS = {
        "name": "text", "type": "text", "yerkes_class": "text", "mass": "kg", "radius": "km", "temperature": "K",
        "luminosity": "W", "age": "Gyr", "lifespan": "Gyr", "habitable_zone": "au", "system_perimeter": "au",
        "heliosphere_radius": "au", **GALACTIC_MOTION_UNITS,
        "a_crit_au": "au", "reflex_offset_x": "au", "reflex_offset_y": "au", "reflex_offset_z": "au",
        "rotation_period_hours": "h", **spin.SPIN_UNITS, **activity.STAR_ACTIVITY_UNITS, "metallicity_fe_h": "dex",
        "snow_line_au": "au", "nuclear_arrival_age_gy": "Gyr", **pre_main_sequence.DISK_UNITS, "flavor_key": "text",
    }
    """
    Every attribute set by `__init__`/`generate_star`, excluding `system_config` (a shared back-reference threaded
    into `from_dict` rather than serialized redundantly on every star), with its native unit (GEN.570). The habitable
    zone is a pair (its inner and outer edge) of AU.
    """

    SERIALIZABLE_FIELDS = list(FIELD_UNITS)
    """The names of `FIELD_UNITS`, in the order they persist."""

    metallicity_fe_h = None
    """float or None: [Fe/H] in dex (GEN.158); class-level default for the same reason as `a_crit_au`."""

    snow_line_au = None
    """float: This star's own snow line in AU (GEN.458), drawn once around the blackbody position for its luminosity
    (`formation.draw_snow_line_au`) and stored; the water share, the small-body zones and the moons read it. Set by
    the end of every star's and compact remnant's `__init__`; None only before that."""

    disk_kind = None
    """str or None: The kind of the disk of a protostar or a young pre-main-sequence star (GEN.242,
    `pre_main_sequence.draw_disk`): "class-0", "class-i" or "class-ii"; None for every other star. The disk is a
    descriptor only: no body is placed in it. This field and the three after it are class-level defaults for the same
    reason as `a_crit_au`."""
    disk_mass_solar = None
    """float or None: The disk's mass, solar masses."""
    disk_inner_au = None
    """float or None: The disk's inner edge, AU."""
    disk_outer_au = None
    """float or None: The disk's outer edge, AU."""

    a_crit_au = None
    """
    float or None: The distance, AU, past which no orbit of this star is
    stable against the other stars of its system (GEN.332, GEN.1014): the
    tightest S-type limit above it, the [R1990] critical axis against the
    stars beside it at every level of the tree, or its Hill radius in the
    pair (`clearance_ledger.Ledger.stability_limit_au`). A close pair's host
    (the merged `PairHost`) and the proxy of each inner pair node have the
    pair's own limit against the stars beside it, the edge of their P-type
    window. `StarSystem.build_ledger` sets it, the one place it is worked
    out, and `validation.orbit_ceiling_au` reads it; a star never works it
    out on its own, since it depends on its companions. `None` for a lone
    star (or pair) that nothing hangs beside, and for each star of a close
    pair (their planets orbit the pair's host). A class-level default (not only
    an instance assignment) so a star read back through `from_dict`
    (`object.__new__` and `serialization.fields_from_dict`, which leaves a
    field untouched when its key is missing from the data) still reads
    `None` for a system saved before the field existed, instead of raising
    `AttributeError`.
    """

    initial_mass_sol = None
    """float or None: The initial (zero-age) mass in Msun of a star drawn
    from the population model (`Star._apply_params`; a forced type is drawn
    from the model too, GEN.941), and of a star read back from a row that
    stores it (DB.133). None for an object no model star stands behind (a
    remnant made on its own, a pair's proxy) or a row that stores none. A
    binary secondary's mass is a fraction of the primary's initial mass,
    since the primary may have lost mass since (a white dwarf)."""

    phase_end_age_gy = None
    """float or None: The age (Gy) at which a population-model star leaves
    its present evolutionary phase; the age the star is drawn at stays below it
    so the star's class stays true. None otherwise."""

    nuclear_arrival_age_gy = None
    """float or None: For a pre-main-sequence star of the population model,
    the age (Gy) at which MIST's tracks put it on the main sequence (GEN.1174),
    later than its `phase_end_age_gy`, the age its radius settles. None for
    every other star."""

    _model_age_lifespan = None
    """tuple or None: The `(age, lifespan)` in Gy the star's parameters give (`Star._apply_params`), which
    `Star._finish_init` makes the star's own."""
    _model_fe_h = None
    """float or None: The [Fe/H] the star's parameters carry (a horizontal-branch star's is drawn with its color,
    GEN.286); `Star._finish_init` takes it when the caller gives none."""
    _model_rotation_hours = None
    """float or None: The rotation period, hours, the star's parameters carry (a stored star keeps its row's, GEN.846);
    `Star._finish_init` draws one when there is none."""

    reflex_offset_x = reflex_offset_y = reflex_offset_z = 0.0
    """
    float: Class-level defaults (schema v20), same "still readable after
    `from_dict`'s `object.__new__`+`fields_from_dict` path" reasoning as
    `a_crit_au` above. This star's own displacement (AU) from its nominal
    fixed point, caused by the combined gravitational pull of every planet
    orbiting it directly -- the "wobble" half of a proper two-body
    treatment, alongside the planets' own unchanged `position_x/y/z` (see
    `orbits.calculate_reflex_offset`'s docstring). Zero for a star with no
    planets, and for both stars of a close pair, whose planets pull the
    pair as one (the system's `binary_planetary_wobble_x`, `_y` and `_z`).
    `StarSystem._refresh_wobble` sets it once the orbits are final (and
    again when a body is dropped, GEN.1275), as `validation.refresh_star_reflex`
    does after a stabilization: a star never works it out on its own, since
    it depends on the planets. A remnant (`BlackHole`, `NeutronStar`, both
    `CompactRemnant`s of this family) carries it the same way, consistent with
    `store.advance_orbital_phases`' class-blind bulk `UPDATE`s.
    """

    def _encode(self, data):
        """`habitable_zone` is stored as a list (JSON has no tuple type). `lifespan` is stored as `None` in place of
        `float('inf')` (white dwarfs) -- the same convention `planetgen/db/store.py` uses via `_lifespan_gy` --
        since `float('inf')` round-trips through the standard `json` module as a non-standard `Infinity` token that
        not every JSON consumer accepts."""
        data["habitable_zone"] = list(self.habitable_zone)
        data["lifespan"] = None if self.lifespan == float('inf') else self.lifespan

    def _decode(self, data):
        """Reads back what `_encode` wrote (the habitable zone as a tuple, an infinite lifespan from `None`), and the
        stored columns that are not serialized fields: the state word and the age since a white dwarf stopped burning
        (GEN.786), the birth mass and the end of the drawn phase (DB.133)."""
        self.habitable_zone = tuple(data["habitable_zone"])
        self.lifespan = float('inf') if data["lifespan"] is None else data["lifespan"]
        # GEN.786: the state word and the age since a white dwarf stopped burning are stored columns (`stars.state`, `stars.decay_age_yr`), not serialized fields; a star read
        # back keeps them, so a text that names its kind ("a young star", `physics.sky_view.kind_of`) says what the generated star said.
        self.state = data.get("state")
        self.decay_age_yr = data.get("decay_age_yr")
        # DB.133: the birth mass and the end of the drawn phase are stored columns (`stars.initial_mass_sol`, `stars.phase_end_age_gy`; an infinite end is a NULL beside a birth mass), not serialized fields
        self.initial_mass_sol = data.get("initial_mass_sol")
        self.phase_end_age_gy = data.get("phase_end_age_gy")


    def calculate_system_perimeter(self, galactic_center_dist_ly=None):
        """
        Calculates the Hill sphere for the star system relative to the galaxy.

        The Hill sphere defines the gravitational sphere of influence of the star
        within the larger galactic environment. Any object orbiting the star
        beyond this radius would be more strongly perturbed by the galaxy's
        gravity than by the star's, making it unlikely to be gravitationally
        bound to the star system.

        This method uses the star's mass, the mass of its galaxy inside the star's own distance from the
        galactic center (`galaxy.enclosed_mass`, GEN.370) and that distance to compute this boundary.
        The result is converted from meters to Astronomical Units (AU) for
        convenience and consistency with other system-scale measurements.

        Args:
            galactic_center_dist_ly (float, optional): This star's actual
                distance from the galactic center, in light-years -- derived
                from its owning sector's `galactic_radius_pc` once sectors
                are placed in galaxy-space (see
                `docs/design/galaxy/galaxy-coordinate-system.md` section 5). `None`
                (the default) falls back to the radius that holds half of the galaxy's disk stars (`galaxy.scales`) --
                the correct behavior for a system generated outside any
                galaxy context (a stand-alone system or a test, never placed
                in a galaxy).

        Returns:
            float: The radius of the Hill sphere in Astronomical Units (AU).
        """
        if galactic_center_dist_ly is None:
            galactic_center_dist_ly = scales.default_galactocentric_ly()
        galactic_center_dist_m = _ly_to_m(max(galactic_center_dist_ly, constants.MIN_TIDAL_DISTANCE_LY))
        hill_radius_m = calculate_hill_sphere(galactic_center_dist_m, self.mass, enclosed_mass.current_enclosed_mass_kg(_m_to_pc(galactic_center_dist_m)))
        return _m_to_au(hill_radius_m)

    def calculate_galactic_orbit(self, galactic_center_dist_ly=None):
        """
        Calculates this star system's circular orbital speed and period
        around the galactic center, via `galactic_orbit.calculate_galactic_orbit`.

        Unlike `calculate_system_perimeter`, the result doesn't depend on
        this star's own mass -- see that function's docstring -- so this
        method exists purely to thread the star's `galactic_center_dist_ly`
        fallback convention through, the same way `calculate_system_perimeter`
        does.

        Args:
            galactic_center_dist_ly (float, optional): This system's actual
                distance from the galactic center, in light-years -- see
                `calculate_system_perimeter`'s docstring for the same
                parameter. `None` (the default) uses the radius that holds half of the galaxy's disk stars (`galaxy.scales`).

        Returns:
            tuple: `(orbital_speed_kms, orbital_period_gy)` -- see
                  `galactic_orbit.calculate_galactic_orbit`.
        """
        if galactic_center_dist_ly is None:
            galactic_center_dist_ly = scales.default_galactocentric_ly()
        return calculate_galactic_orbit(galactic_center_dist_ly)


SPECTRAL_LETTERS = "OBAFGKM"
"""str: The spectral letters of a star whose life the paces are judged for; a remnant or a substellar object (any other letter) has none."""


def supported_evolutionary_scales(star):
    """
    The evolutionary paces (`tuning.EVOLUTIONARY_TIMELINES`: `fast`, `normal`, `slow`) a planet of `star` can follow to a technological
    civilization, from the time the star gives (GEN.942): the paces whose last milestone comes at or before the end of the star's own
    lifespan, the star model's, not a table of lifespans by spectral letter. A white dwarf's lifespan is infinite (it just cools forever),
    so the time it has had so far, its age, stands in. A star that gives less time than the fastest pace needs still has `fast`, as
    `get_evolutionary_state` does. A remnant or substellar object (a letter outside `SPECTRAL_LETTERS`) has none.

    Args:
        star: A `Star` or `PairHost` instance.

    Returns:
        list[str]: The paces, fastest first; empty for a star with no spectral letter of the main sequence.
    """
    reference_star = star._primary if hasattr(star, '_primary') else star
    letter = reference_star.type[0].upper()
    if letter not in SPECTRAL_LETTERS:
        return []
    time_budget = reference_star.age if reference_star.lifespan == float('inf') else reference_star.lifespan
    reachable = [scale for scale in ["fast", "normal", "slow"]
                 if tuning.EVOLUTIONARY_TIMELINES[scale]['technological_civilization'] <= time_budget]
    return reachable or ["fast"]
