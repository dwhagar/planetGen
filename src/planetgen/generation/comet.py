# planetgen/generation/comet.py

"""
Star-Bound Comet Generation
===========================

This module contains the `Comet` class: a comet gravitationally bound to
a star, propagated via real two-body Kepler/Barker orbital mechanics (see
`physics/kepler.py`) -- contrast `phenomena.rogue.InterstellarComet`, an
unbound object passing through on a fixed hyperbolic trajectory,
encountered independently of any star system.

See docs/design/systems/comet-orbital-realism.md for the full research/design
writeup this implements. In short, real comets split by orbital
eccentricity into three physically distinct categories; this module adds
the two that were missing (`InterstellarComet` already covers the third,
`e > 1`, hyperbolic case):

- "elliptical" (`0 <= eccentricity < 1`): a periodic, bound orbit that
  returns every `orbital_period_years` -- further tagged with a
  `period_class` (`tuning.COMET_PERIOD_CLASSES`) purely for
  descriptive/plausibility flavor (Jupiter-family/Halley-type/long-period
  -- propagation itself is identical for every subtype).
- "parabolic" (`eccentricity` just under 1, always propagated as an exact
  parabola): a marginally-bound, single-apparition orbit that escapes
  after this one perihelion passage and never returns, without ever
  having been an interstellar visitor -- it originated in this system's
  own outer reaches (its Oort-Cloud analog).

This is a straightforward two-body model: `Comet` is generated given its
primary's mass (in solar masses) and rolls its own orbital elements. What
the rest of its system gives it comes in as arguments (see `Comet.__init__`):
the reach its star's orbits allow (GEN.182), the star whose disk it formed
in (GEN.595), the giant that controls a Jupiter-family comet (GEN.1457), and
the family weights and the largest nucleus of a scattered outer disk
(GEN.1765). It does not (yet) model gravitational capture or a
planetary slingshot, both of which require a genuine three-body close
encounter (see docs/design/systems/comet-orbital-realism.md's Context section for
why that's out of scope for this pass).
"""

import math

from planetgen.generation.config import SystemConfig
from planetgen.physics import body_strength, bulk_draw, comet_activity, comet_coma, comet_control, comet_ice_budget, comet_ice_formation, disk_size, kepler, radiation_field, small_body_composition, spin
from planetgen.physics.position import axis_property, velocity_axis_property
from planetgen import tuning
from planetgen.util import draw
from planetgen.util.random import sample_power_law
from planetgen.util import log
from planetgen.physics.planets import calculate_orbital_period_years
from planetgen.generation.phenomena.rogue import format_comet_composition_summary
from planetgen.generation.small_body import SmallBody
from planetgen.physics.orbits import minimum_update_interval_years
from planetgen.physics import unit_registry as units

# The unit converters the comet needs, looked up once when the module loads.
_au_yr_to_kms = units.converter("au_yr", "km_s")
_msun_to_kg = units.converter("Msun", "kg")

PERIOD_CLASS_LABELS = {
    "jupiter_family": "Jupiter-family",
    "halley_type": "Halley-type",
    "long_period": "long-period",
}
"""dict: Human-readable label per `tuning.COMET_PERIOD_CLASSES`
key, for a comet's description (`describe/build.py`) and the class
reference page (`web/lib/classref.py`) -- presentation
only, not consulted by generation or propagation."""


PERIODIC_COMET_MAX_PERIOD_YEARS = 200
"""float: A bound comet with an orbital period under this many years is
periodic (`P/`); every other star-bound comet is `C/` -- the IAU's own
split (GEN.13, v40)."""


def family_of_period(period_years):
    """
    The comet family whose period range (`tuning.COMET_PERIOD_CLASSES`) holds `period_years`: the ranges follow each other, each taking its lower end, so a period of exactly 200 years is a
    long-period comet. A period under the shortest range is the first family's, one over the longest range the last family's.
    """
    families = sorted(tuning.COMET_PERIOD_CLASSES.items(), key=lambda item: item[1]["period_range_years"][0])
    for name, data in families:
        if period_years < data["period_range_years"][1]:
            return name
    return families[-1][0]


def period_class_of(drawn_class, period_years):
    """
    The period class of a comet of `drawn_class` whose orbit has come out with `period_years` (GEN.1608, GEN.1612). The orbit is drawn within the family's period range where the perihelion allows it
    (`Comet._period_window`); where no eccentricity of the family's range and the star's ceiling gives a period in it, the class is the family whose range does (`family_of_period`), so every comet's
    period lies in the range of its own family. A period of 200 years or more is the long-period family, as `comet_designation` calls it (`C/`), and a shorter one is periodic (`P/`).
    """
    low, high = tuning.COMET_PERIOD_CLASSES[drawn_class]["period_range_years"]
    if low <= period_years < high:
        return drawn_class
    return family_of_period(period_years)


def comet_designation(host_name, index, comet):
    """
    A star-bound comet's designation (v40): `P/<host>-<n>` for a periodic
    comet (elliptical, period under `PERIODIC_COMET_MAX_PERIOD_YEARS`), or
    `C/<host>-<n>` otherwise, after the real IAU prefixes. `<host>` is the
    star it orbits (the system's name for a single star or close pair)
    and `<n>` counts that star's comets from 1.
    """
    periodic = (comet.orbit_type == "elliptical" and comet.orbital_period_years is not None
                and comet.orbital_period_years < PERIODIC_COMET_MAX_PERIOD_YEARS)
    return f"{'P' if periodic else 'C'}/{host_name}-{index}"


def rename_comet_designation(name, old_host, new_host):
    """
    `name` with its host swapped when it's a `comet_designation` whose
    host is `old_host` or starts with `old_host` followed by a space
    (`names.bodies.rename_prefix`'s rule), else `None`.
    """
    if name is None or len(name) < 3 or name[1] != "/" or name[0] not in "PC" or "-" not in name:
        return None
    host, _, number = name[2:].rpartition("-")
    if not number.isdigit():
        return None
    if host == old_host:
        renamed = new_host
    elif host.startswith(old_host + " "):
        renamed = new_host + host[len(old_host):]
    else:
        return None
    return f"{name[:2]}{renamed}-{number}"


def _activity_chance(perihelion_distance_au):
    """
    Linearly interpolates the chance a comet currently shows a coma/tail,
    from `tuning.COMET_ACTIVITY_MAX_CHANCE` at
    `perihelion_distance_au == 0` down to `COMET_ACTIVITY_MIN_CHANCE` at
    or beyond `COMET_ACTIVITY_PERIHELION_THRESHOLD_AU` -- real cometary
    activity is driven by solar heating at the comet's *closest* approach,
    not by which orbit_type/period_class it happens to be (see those
    constants' own docstrings and docs/design/systems/comet-orbital-realism.md).

    Args:
        perihelion_distance_au (float): Perihelion distance `q`, in AU. The
            constructor gives the distance round the Sun that is lit as the
            comet's own perihelion is (`comet_activity.solar_equivalent_au`,
            GEN.1491), so the threshold means the same for every star.

    Returns:
        float: Activity chance, in `[COMET_ACTIVITY_MIN_CHANCE,
              COMET_ACTIVITY_MAX_CHANCE]`.
    """
    threshold = tuning.COMET_ACTIVITY_PERIHELION_THRESHOLD_AU
    max_chance = tuning.COMET_ACTIVITY_MAX_CHANCE
    min_chance = tuning.COMET_ACTIVITY_MIN_CHANCE
    fraction = min(1.0, max(0.0, perihelion_distance_au / threshold))
    return max_chance - fraction * (max_chance - min_chance)


class Comet(SmallBody):
    """
    A comet gravitationally bound to a star, on either a periodic
    elliptical orbit or a single-apparition parabolic one (see this
    module's own docstring).

    Attributes:
        name (str): A generated or explicitly given name.
        orbit_type (str): `"elliptical"` or `"parabolic"`.
        period_class (str or None): One of
            `tuning.COMET_PERIOD_CLASSES`'s keys for an
            elliptical comet (`"jupiter_family"`/`"halley_type"`/
            `"long_period"`); `None` for a parabolic comet (no period to
            classify).
        nucleus_diameter_km (float): Nucleus diameter, in kilometers.
        mass_kg (float): The nucleus's mass, kg: its sphere at the bulk density of its makeup (GEN.442).
        density_g_cm3 (float): The nucleus's bulk density, g/cm3, and `ice_mass_fraction` the share of its mass that is ice of any kind (GEN.1159).
        roundness_ratio, yield_strength_pa, binding_energy_j (float): How far it is from round (its radius over the round radius of its
            material), the strength of its material mix and the energy that assembling it releases (`physics/body_strength.py`, GEN.1159).
        composition (list): The names of the three largest components of `makeup`.
        makeup (SmallBodyMakeup): The drawn composition (`physics/small_body_composition.py`).
        perihelion_distance_au (float): Perihelion distance `q`, in AU.
        eccentricity (float): Orbital eccentricity.
        inclination_deg (float): Orbital plane tilt, in degrees.
        arg_periapsis_deg (float): Argument of periapsis, in degrees.
        ascending_node_deg (float): Longitude of the ascending node, in
            degrees.
        orbital_period_years (float or None): Orbital period, in years --
            `None` for a parabolic comet (infinite/undefined).
        mean_anomaly_deg (float or None): Current mean anomaly, in
            degrees -- the eccentric-orbit analog of
            `Planet.orbital_phase_deg`, advancing linearly with time
            (`0-360`, wraps). `None` for a parabolic comet.
        parabolic_mean_anomaly (float or None): Current parabolic mean
            anomaly (see `kepler.parabolic_mean_anomaly`) -- `None`
            for an elliptical comet. Unlike `mean_anomaly_deg`, this does
            NOT wrap: a parabolic pass is a one-shot event, not periodic,
            and may be negative (still approaching perihelion).
        min_update_interval_years (float or None): The floating-point
            update guard `mean_anomaly_deg` needs (see
            `orbits.minimum_update_interval_years`) -- `None` for a
            parabolic comet, which has no periodic angle to guard the
            same way (see `parabolic_mean_anomaly`'s own docstring).
        primary_mass_solar (float): The host star's mass, in solar
            masses -- stored directly (rather than a `Star` back-
            reference) so this class stays decoupled from the full `Star`
            object graph, the same way `AsteroidBelt` needs no star
            reference of its own.
        is_active (bool): Whether it currently shows a coma/tail from
            sublimating ices (see `_activity_chance`).
        distance_au (float): Current distance from the star, in AU.
        position_x_au / position_y_au / position_z_au (float): Current
            3D position relative to the star, in AU.
        orbital_speed_kms (float): Current orbital speed, in km/s.
        velocity_x_kms / velocity_y_kms / velocity_z_kms (float): Current
            velocity relative to the star, km/s (`orbital_speed_kms` long).
    """

    FIELD_UNITS = {
        "name": "text", "flavor_key": "text", "orbit_type": "text", "period_class": "text", "nucleus_diameter_km": "km", "mass_kg": "kg",
        "perihelion_distance_au": "au", "eccentricity": "ratio", "inclination_deg": "deg",
        "arg_periapsis_deg": "deg", "ascending_node_deg": "deg", "orbital_period_years": "yr",
        "mean_anomaly_deg": "deg", "parabolic_mean_anomaly": "ratio", "min_update_interval_years": "yr",
        "primary_mass_solar": "Msun", "is_active": "flag",
        "distance_au": "au", "position_x_au": "au", "position_y_au": "au", "position_z_au": "au",
        "orbital_speed_kms": "km_s", "velocity_x_kms": "km_s", "velocity_y_kms": "km_s", "velocity_z_kms": "km_s",
        "rotation_period_hours": "h", **spin.SPIN_UNITS,
        "density_g_cm3": "g_cm3", "ice_mass_fraction": "ratio", "roundness_ratio": "ratio", "yield_strength_pa": "Pa", "binding_energy_j": "J",
        **comet_coma.UNITS,
    }
    SERIALIZABLE_FIELDS = list(FIELD_UNITS)
    """Every attribute set by `__init__`, with its native unit (GEN.570), excluding `system_config` (a
    shared back-reference) and `composition` (handled separately, by
    `SmallBody._encode` and `_decode` with the makeup and the coma's species,
    mirroring `InterstellarComet.SERIALIZABLE_FIELDS`'s identical exclusion)."""

    position_x_au = axis_property(0)
    position_y_au = axis_property(1)
    position_z_au = axis_property(2)
    velocity_x_kms = velocity_axis_property(0)
    velocity_y_kms = velocity_axis_property(1)
    velocity_z_kms = velocity_axis_property(2)
    """float: This comet's offset from its star, AU (`position_*_au`), and its velocity
    relative to the star, km/s (`velocity_*_kms`): the "system" frame of `spatial`, its
    `SpatialPosition3D` (GEN.74), which `set_position_au` and `set_velocity_kms` set."""

    flavor_key = None
    """str or None: The id of the flavor line `life.decide_flavor_text_alone` drew from the tree (GEN.1433), `None` for none."""

    def __init__(self, system_config: SystemConfig, primary_mass_solar, name=None, orbit_type=None, ceiling_au=None, star=None, giant_au=None, family_weights=None, nucleus_top_km=None):
        """
        Initializes a Comet object.

        Args:
            system_config (SystemConfig): The shared SystemConfig object
                (its settings).
            primary_mass_solar (float): The host star's mass, in solar
                masses.
            name (str, optional): An explicit name. Random if omitted.
            orbit_type (str, optional): Force `"elliptical"` or
                `"parabolic"` rather than rolling
                `tuning.COMET_PARABOLIC_CHANCE`.
            ceiling_au (float, optional): How far from its star an elliptical comet's orbit may reach (GEN.182,
                GEN.591): the star's Hill sphere against the galaxy, or a wide pair's tighter stable limit
                (`validation.orbit_ceiling_au`). The eccentricity is drawn from its period class's range cut at
                the value that puts the aphelion at `ceiling_au`, so a closed orbit never leaves its star
                (a range that lies wholly above the cut gives the cut itself). A parabolic comet is unbound
                on purpose and reads no ceiling.
            star (optional): The star (or binary proxy) the comet orbits: its luminosity, snow line, disk edge and carbon and oxygen put the comet's
                formation in a zone of the disk, and the zone sets the median CO and CO2 of its ice (GEN.595). Without it the ice keeps the Solar
                System population's medians.
            giant_au (float, optional): The distance of the star's controlling giant (`comet_control.controlling_giant_au`, GEN.1457). A Jupiter-family comet
                is then one whose Tisserand parameter about that giant is in the family's range: its elements are drawn again until it is (up to
                `tuning.COMET_CEILING_ATTEMPTS` times), and a comet no orbit of which that giant can control is of another family. Without a giant the
                orbit is as it was.
            family_weights (dict, optional): `{family: weight}` over the keys of `tuning.COMET_PERIOD_CLASSES` (`physics/comet_supply.family_weights`, GEN.1765): the
                weights the family is drawn by when the star's outer disk was scattered by a giant. Without it the table's own weights.
            nucleus_top_km (float, optional): The largest body of the star's outer disks (`physics/comet_supply.nucleus_top_km`): the top of the nucleus draw is cut to it,
                never under the draw's lower end. Without it the range's own top.
        """
        # The name is a placeholder: `store.insert_star_system` replaces it with the
        # comet's designation (`comet_designation`, v40).
        super().__init__(system_config, name=name)
        self.primary_mass_solar = primary_mass_solar

        if orbit_type:
            self.orbit_type = orbit_type
            if log.debug_log_active():
                log.debug(f"Comet orbit type: {orbit_type!r} (forced).")
        else:
            self.orbit_type = (
                "parabolic" if draw.random() < tuning.COMET_PARABOLIC_CHANCE else "elliptical"
            )
            log.choice("Comet orbit type", self.orbit_type,
                       f"roll against COMET_PARABOLIC_CHANCE ({tuning.COMET_PARABOLIC_CHANCE})")

        nucleus_low_km, nucleus_high_km = tuning.BOUND_COMET_NUCLEUS_DIAMETER_RANGE_KM
        if nucleus_top_km is not None:
            nucleus_high_km = max(nucleus_low_km, min(nucleus_high_km, nucleus_top_km))
        self.nucleus_diameter_km = sample_power_law(nucleus_low_km, nucleus_high_km, tuning.COMET_NUCLEUS_CUMULATIVE_INDEX)

        self.perihelion_distance_au = draw.uniform(*tuning.COMET_PERIHELION_DISTANCE_RANGE_AU)
        self.arg_periapsis_deg = draw.uniform(0, 360)
        self.ascending_node_deg = draw.uniform(0, 360)

        if self.orbit_type == "elliptical":
            class_names = list(tuning.COMET_PERIOD_CLASSES.keys())
            weights = [family_weights[c] if family_weights else tuning.COMET_PERIOD_CLASSES[c]["weight"] for c in class_names]
            self.period_class = draw.choices(class_names, weights=weights, k=1)[0]
            log.choice("Comet period class", self.period_class,
                       f"weighted draw among {class_names} (weights {weights})")
            class_data = tuning.COMET_PERIOD_CLASSES[self.period_class]

            self._draw_shape(class_data, ceiling_au)
            if giant_au is not None and self.period_class == "jupiter_family":
                self._place_under_giant(giant_au, ceiling_au, class_names, weights)
                class_data = tuning.COMET_PERIOD_CLASSES[self.period_class]

            semi_major_axis_au = self.perihelion_distance_au / (1 - self.eccentricity)
            primary_mass_kg = _msun_to_kg(primary_mass_solar)
            self.orbital_period_years = calculate_orbital_period_years(semi_major_axis_au, primary_mass_kg)
            self.period_class = period_class_of(self.period_class, self.orbital_period_years)       # GEN.1608: the label follows the orbit it was drawn for

            self.mean_anomaly_deg = draw.uniform(0, 360)
            self.parabolic_mean_anomaly = None
            self.min_update_interval_years = minimum_update_interval_years(self.orbital_period_years)
        else:
            self.period_class = None
            self.eccentricity = draw.uniform(*tuning.PARABOLIC_COMET_ECCENTRICITY_RANGE)
            self.inclination_deg = draw.uniform(0, tuning.PARABOLIC_COMET_INCLINATION_MAX_DEG)

            self.orbital_period_years = None
            self.mean_anomaly_deg = None
            # A parabolic comet is "encountered" somewhere around its one
            # perihelion passage, not necessarily exactly at it -- drawn
            # symmetrically around zero (negative: still approaching;
            # positive: receding) so generated instances vary realistically
            # in current distance/activity rather than all starting frozen
            # at perihelion itself.
            self.parabolic_mean_anomaly = draw.uniform(-3.0, 3.0)
            self.min_update_interval_years = None

        # GEN.442: the ices and refractories of the nucleus, its porosity and the mass they make (period class: how volatile-rich).
        ice_ratios, noble = self._formation_ice(star)
        self.makeup = small_body_composition.draw_comet(self.period_class, ice_ratios=ice_ratios, noble_ices=noble)
        self.composition = small_body_composition.component_names(self.makeup)
        self.mass_kg = self.makeup.mass_kg(self.nucleus_diameter_km)
        body_strength.generate_comet(self)    # GEN.1159: its density, ice share, roundness ratio, strength and binding energy

        self.update_orbital_state()
        lit_perihelion_au = self.perihelion_distance_au if star is None else radiation_field.lit_distance_au(star, self.perihelion_distance_au)    # GEN.1444: every star's light at q
        solar_perihelion_au = comet_activity.solar_equivalent_au(lit_perihelion_au, getattr(star, "luminosity", None))    # GEN.1491: and the host's luminosity, against the Sun's 3 AU
        activity_chance = _activity_chance(solar_perihelion_au)
        self.is_active = draw.random() < activity_chance
        log.choice("Comet activity", self.is_active,
                   f"roll against activity chance {activity_chance:.4g} at perihelion "
                   f"{self.perihelion_distance_au:.4g} AU (lit like {solar_perihelion_au:.4g} AU round the Sun)")
        comet_coma.generate(self, star)    # GEN.455: the coma of an active comet, from its ices and the host's light, on a stream of its own
        # GEN.104: a small body's spin, YORP-tilted from its orbit normal.
        self.rotation_period_hours = spin.small_body_period_hours()
        spin.set_spin(self, spin.orbit_normal(self.inclination_deg, self.ascending_node_deg),
                      spin.yorp_tilt_deg())

    def _period_window(self, period_range_years):
        """
        The eccentricities (low, high) at which a comet of this perihelion distance has a period inside `period_range_years` about its star (GEN.1612), or `None` where none does (a perihelion at or
        beyond the semi-major axis of the longest period). The semi-major axis is `q / (1 - e)`, and it scales with the period as the 2/3 power (Kepler's third law, `calculate_orbital_period_years`).
        """
        mass_kg = _msun_to_kg(self.primary_mass_solar)
        unit_period = calculate_orbital_period_years(1.0, mass_kg)
        axis_low, axis_high = ((period / unit_period) ** (2.0 / 3.0) for period in period_range_years)
        perihelion_au = self.perihelion_distance_au
        if axis_high <= perihelion_au:
            return None
        return max(1.0 - perihelion_au / axis_low, 0.0), 1.0 - perihelion_au / axis_high

    def _draw_shape(self, class_data, ceiling_au):
        """The eccentricity and inclination of a comet of the family `class_data` about its perihelion: the family's ranges, the eccentricity cut so that the aphelion stays inside `ceiling_au`."""
        low, high = self._eccentricity_range(class_data, ceiling_au)
        if low is None:
            # GEN.1612: no eccentricity of the family puts this perihelion's period in the family's range; the perihelion is drawn again where one does (a comet of 0.2 AU cannot have a 3-year period at an
            # eccentricity under 0.75, nor one of 5 AU a period under the longest of the range), and when the ceiling leaves none the orbit is the ceiling's and `period_class_of` names the family
            self._redraw_perihelion(class_data)
            low, high = self._eccentricity_range(class_data, ceiling_au)
            if low is None:
                low, high = self._eccentricity_range(class_data, ceiling_au, window=False)
        self.eccentricity = draw.uniform(low, high)
        self.inclination_deg = draw.uniform(0, class_data["inclination_max_deg"])

    def _eccentricity_range(self, class_data, ceiling_au, window=True):
        """
        The eccentricities `(low, high)` a comet of the family `class_data` can have about its perihelion: the family's range cut so that the aphelion stays inside `ceiling_au` (a range that lies wholly
        above the cut gives the cut itself) and, with `window`, to those that put the period in the family's period range (GEN.1612); `(None, None)` where the two leave nothing.
        """
        low, high = class_data["eccentricity_range"]
        if ceiling_au is not None:
            # aphelion q (1 + e) / (1 - e) <= ceiling  <=>  e <= (ceiling - q) / (ceiling + q)
            perihelion_au = self.perihelion_distance_au
            high = max(min(high, (ceiling_au - perihelion_au) / (ceiling_au + perihelion_au)), 0.0)
            low = min(low, high)
        if not window:
            return low, high
        reach = self._period_window(class_data["period_range_years"])
        if reach is None or max(low, reach[0]) > min(high, reach[1]):
            return None, None
        return max(low, reach[0]), min(high, reach[1])

    def _redraw_perihelion(self, class_data):
        """
        Draws the perihelion again among those at which the family's eccentricity range gives a period in the family's period range (GEN.1612): the semi-major axis `q / (1 - e)` of the shortest period
        and the largest eccentricity bound `q` from below, that of the longest period and the smallest eccentricity from above. Keeps the perihelion where no such distance is in the perihelion range.
        """
        mass_kg = _msun_to_kg(self.primary_mass_solar)
        unit_period = calculate_orbital_period_years(1.0, mass_kg)
        axis_low, axis_high = ((period / unit_period) ** (2.0 / 3.0) for period in class_data["period_range_years"])
        e_low, e_high = class_data["eccentricity_range"]
        range_low, range_high = tuning.COMET_PERIHELION_DISTANCE_RANGE_AU
        low, high = max(range_low, axis_low * (1.0 - e_high)), min(range_high, axis_high * (1.0 - e_low))
        if low <= high:
            self.perihelion_distance_au = draw.uniform(low, high)

    def _place_under_giant(self, giant_au, ceiling_au, class_names, weights):
        """
        Keeps a Jupiter-family comet where its controlling giant can hold it (GEN.1457): its Tisserand parameter about the giant must lie in the family's range, so the perihelion, eccentricity
        and inclination are drawn again, in that order, until it does (`tuning.COMET_CEILING_ATTEMPTS` times). When no draw does, no orbit of this family fits the giant (one far outside the
        comets' perihelion range, say): the comet is of another family, drawn among the others by their weights, with the shape drawn from that family.
        """
        class_data = tuning.COMET_PERIOD_CLASSES[self.period_class]
        for _attempt in range(tuning.COMET_CEILING_ATTEMPTS):
            if comet_control.controls(giant_au, self.perihelion_distance_au, self.eccentricity, self.inclination_deg):
                return
            draw.redrawn("comet.tisserand")
            self.perihelion_distance_au = draw.uniform(*tuning.COMET_PERIHELION_DISTANCE_RANGE_AU)
            self._draw_shape(class_data, ceiling_au)
        if comet_control.controls(giant_au, self.perihelion_distance_au, self.eccentricity, self.inclination_deg):
            return
        others = [(name, weight) for name, weight in zip(class_names, weights) if name != "jupiter_family"]
        if not sum(weight for _, weight in others) > 0.0:       # a disk that scattered only inward: the others by the table's weights
            others = [(name, tuning.COMET_PERIOD_CLASSES[name]["weight"]) for name, _ in others]
        self.period_class = draw.choices([name for name, _ in others], weights=[weight for _, weight in others], k=1)[0]
        log.choice("Comet period class", self.period_class, f"no Jupiter-family orbit about a giant at {giant_au:.4g} AU; weighted draw among {[name for name, _ in others]}")
        self._draw_shape(tuning.COMET_PERIOD_CLASSES[self.period_class], ceiling_au)

    def orbit_mu_au3_per_year2(self):
        """AU^3/yr^2 of the comet's host star: 4 pi^2 per solar mass."""
        return 4.0 * math.pi ** 2 * self.primary_mass_solar

    def _formation_ice(self, star):
        """
        `(ice_ratios, noble_ices)` of the zone this comet formed in, from a stream of its own (keyed by the comet's orbit so the run's stream is unchanged): the `(CO2/H2O, CO/H2O)` of the zone
        (`comet_ice_budget.formation_ratios`) and the argon, krypton and xenon, percent of the water, its ice held at the zone's temperature (`comet_ice_formation.noble_percent`, GEN.1915);
        `(None, None)` without a star or for one with no abundances.
        """
        carbon_oxygen = None if star is None else bulk_draw.ice_forming_ratios(star)
        if carbon_oxygen is None:
            return None, None
        stream = draw.Stream(f"comet-zone:{self.perihelion_distance_au!r}:{self.nucleus_diameter_km!r}:{self.arg_periapsis_deg!r}:{self.primary_mass_solar!r}")
        outer_au = disk_size.edge_au(star)
        distance_au = comet_ice_budget.formation_distance_au(star.snow_line_au, outer_au, stream.random())
        ratios = comet_ice_budget.ice_ratios(distance_au, star.snow_line_au, *carbon_oxygen)
        temperature = comet_ice_formation.disk_formation_temperature_k(distance_au, star.snow_line_au)
        normals = [stream.gauss() for _ in comet_ice_formation.NOBLE_GASES]
        noble = comet_ice_formation.noble_percent(ratios[1], temperature, normals, bulk_draw.host_n_over_c(star), bulk_draw.host_ar_over_c(star))
        return ratios, noble

    def update_orbital_state(self):
        """
        Recomputes `distance_au`, `position_x/y/z_au`,
        `orbital_speed_kms` and `velocity_x/y/z_kms` from this comet's current orbital elements and
        anomaly (`mean_anomaly_deg` or `parabolic_mean_anomaly`, whichever
        applies to `orbit_type`), via `kepler.comet_orbital_state`.

        Called at generation time (right after the anomaly is rolled) and
        meant to be called again by any future periodic updater once
        `mean_anomaly_deg`/`parabolic_mean_anomaly` has been advanced by
        elapsed time -- the same "recompute anything derived from current
        orbital position" role `physics.planets.update_orbital_position`
        plays for a planet/moon after its own `orbital_phase_deg` changes.
        """
        mean_anomaly_rad = math.radians(self.mean_anomaly_deg) if self.mean_anomaly_deg is not None else None
        state = kepler.comet_orbital_state(
            self.orbit_type, self.perihelion_distance_au, self.eccentricity,
            self.inclination_deg, self.arg_periapsis_deg, self.ascending_node_deg,
            self.primary_mass_solar,
            mean_anomaly_rad=mean_anomaly_rad,
            parabolic_mean_anomaly_value=self.parabolic_mean_anomaly,
            orbital_period_years=self.orbital_period_years,
        )
        self.distance_au = state["distance_au"]
        self.set_position_au(state["position_x_au"], state["position_y_au"], state["position_z_au"])
        self.orbital_speed_kms = state["orbital_speed_kms"]
        to_kms = _au_yr_to_kms(1.0)
        self.set_velocity_kms(state["velocity_x_au_per_year"] * to_kms, state["velocity_y_au_per_year"] * to_kms,
                              state["velocity_z_au_per_year"] * to_kms)

    def get_composition_summary(self):
        """
        Builds the human-readable composition summary phrase, the same
        as-published-text role `AsteroidBelt.get_composition_summary`/
        `InterstellarComet.get_composition_summary` play elsewhere.

        Returns:
            str: The composition summary phrase.
        """
        return format_comet_composition_summary(self.composition)

from planetgen.generation import object_timing  # noqa: E402 -- registers the generators below (PERF.92)

object_timing.track(Comet, "comet")
