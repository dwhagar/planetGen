# planetgen/generation/phenomena/nebula.py

"""
Nebula Generation
=================

This module contains the `Nebula` class, a standalone descriptive phenomenon
representing an interstellar gas/dust cloud encountered independently of any
particular star system. Unlike `Planet`/`AsteroidBelt`, a `Nebula` never
orbits a star and is never placed into the orbiters of `StarSystem.hosts`, and
the draw of a system's slots (`StarSystem._generate_planets`) never makes one.
It is made by the phenomenon builders (`phenomena.builders`, `run_phenomenon`),
by a sector's fill for its planetary nebulae (`run_sector`), by the nebula
field (`galaxy.nebula_field`), around a given host star (`nebula_contents`)
and by the phenomena's plausibility check (`phenomena_plausibility.py`).

The class table (`tuning.NEBULA_CLASSES`) holds the supernova remnants' classes
too: `phenomena.supernova_remnant` draws their contents with the helpers here,
and a `Nebula` is never one of them.
"""

import math

from planetgen.generation.config import SystemConfig
from planetgen import tuning
from planetgen.util import draw
from planetgen.util import log
from planetgen.util.serialization import fields_from_dict, fields_to_dict
from planetgen.galaxy.galactic_orbit import generate_galactic_orbit_fields
from planetgen.names.wordsalad import LazySaladName
from planetgen.physics import hii, imf, wolf_rayet
from planetgen.util.random import log_uniform


NEBULA_CLASS_LETTERS = tuple(
    letter for letter, data in tuning.NEBULA_CLASSES.items()
    if data["family"] != "supernova-remnant"
)
"""tuple: The nebula classes (A-Q and X); R-W are supernova remnants."""

FREE_CLASS_LETTERS = tuple(letter for letter in NEBULA_CLASS_LETTERS
                           if not tuning.NEBULA_CLASSES[letter].get("host_only"))
"""tuple: The classes a nebula drawn with no host is given: all but the `host_only` ones (the Wolf-Rayet ring X, only a
Wolf-Rayet star lights one, GEN.243)."""

IONIZED_CLASS_LETTERS = ("C", "D", "E", "G")
"""tuple: The classes an H II region's size follows from its stars' photons
(`physics.hii`); the reflection class F has hosts but nothing ionized."""

REMNANT_CLASS_LETTERS = tuple(
    letter for letter, data in tuning.NEBULA_CLASSES.items()
    if data["family"] == "supernova-remnant"
)
"""tuple: The supernova remnant classes (R-W)."""


def _draw_in_range(low, high):
    """Log-uniform between `low` and `high`, or uniform when `low` is 0
    (a log scale can't start at nothing)."""
    if low <= 0:
        return draw.uniform(low, high)
    return log_uniform(low, high)


def _mid_of_range(low, high):
    """The geometric middle of a range (arithmetic when `low` is 0) -- the
    typical value a row saved before its class is given (`typical_class_contents`)."""
    if low <= 0:
        return (low + high) / 2
    return math.sqrt(low * high)


def draw_class_contents(letter):
    """
    Draws the physical contents of one nebula or remnant class.

    Args:
        letter (str): A `tuning.NEBULA_CLASSES` key.

    Returns:
        tuple: `(dominant_species, density_cm3, temperature_k,
            extinction_av)`.
    """
    data = tuning.NEBULA_CLASSES[letter]
    return (
        data["species"],
        _draw_in_range(*data["density_range_cm3"]),
        _draw_in_range(*data["temperature_range_k"]),
        _draw_in_range(*data["extinction_range_av"]),
    )


def typical_class_contents(letter):
    """The same tuple as `draw_class_contents`, but each value the middle
    of its range -- what a nebula or a supernova remnant saved before classes
    existed (schema v38) is given when it is read back (`Nebula.from_dict`,
    `SupernovaRemnant.from_dict`)."""
    data = tuning.NEBULA_CLASSES[letter]
    return (
        data["species"],
        _mid_of_range(*data["density_range_cm3"]),
        _mid_of_range(*data["temperature_range_k"]),
        _mid_of_range(*data["extinction_range_av"]),
    )


def choose_weighted_class(letters, label):
    """Picks one of `letters` by its `NEBULA_CLASSES` frequency, logging
    the choice under `label`."""
    weights = [tuning.NEBULA_CLASSES[letter]["frequency"] for letter in letters]
    letter = draw.choices(letters, weights=weights, k=1)[0]
    log.choice(label, letter, f"weighted draw among {list(letters)} by NEBULA_CLASSES frequency")
    return letter


def infer_nebula_class(nebula_type, radius_ly):
    """
    The class a nebula saved before classes existed (schema v38) most
    likely belongs to, from its family and size: the most common class of
    that family whose radius range holds `radius_ly`, else the family's
    most common class.
    """
    candidates = [letter for letter in FREE_CLASS_LETTERS
                  if tuning.NEBULA_CLASSES[letter]["family"] == nebula_type]
    if not candidates:
        candidates = list(FREE_CLASS_LETTERS)
    by_frequency = sorted(candidates, key=lambda letter: -tuning.NEBULA_CLASSES[letter]["frequency"])
    for letter in by_frequency:
        low, high = tuning.NEBULA_CLASSES[letter]["radius_range_ly"]
        if low <= radius_ly <= high:
            return letter
    return by_frequency[0]


class Nebula(LazySaladName):
    """
    A basic class to store information for an interstellar nebula.

    Modeled on `AsteroidBelt`'s "simple container of already-decided
    properties" shape, but standalone rather than tied to a star system --
    see module docstring.

    Attributes:
        name (str): A generated or explicitly given name for the nebula.
        name_given (bool): Whether the name was given, so it is kept over an
            Object ID name (GEN.1256); never stored.
        nebula_class (str): A nebula letter class, A to Q or the Wolf-Rayet
            ring X (`tuning.NEBULA_CLASSES`); never a remnant's R to W.
        nebula_type (str): The class's family, one of
            `tuning.NEBULA_FAMILIES`' keys (`"diffuse"`,
            `"emission"`, `"reflection"`, `"planetary"` or `"dark"`).
        radius_ly (float): The nebula's approximate radius, in light-years.
        composition (str): A descriptive composition string for the family.
        formation_cause (str): A descriptive formation-cause string for
            the family.
        dominant_species (str): What the cloud is mostly made of.
        density_cm3 (float): Particle density nH, per cm^3.
        temperature_k (float): Gas temperature, kelvin.
        extinction_av (float): Optical extinction through the cloud,
            magnitudes.
        age_myr (float or None): The age of a nebula with host stars (classes C
            to G, and X), Myr: the age of its stars.
        q_total (float or None): The host stars' total ionizing photon rate,
            photons a second; `None` for classes with no ionized gas.
        hosts (str or None): The host stars as counts by spectral type, hottest
            first (`"O5V x1, O9V x4, B0V x9"`; a Wolf-Rayet ring's one star as
            `"WN6 x1"`), `None` for a class with none.
        galactic_orbital_speed_kms (float): Circular orbital speed around
            the galactic center, km/s -- a nebula is still gravitationally
            part of the galaxy even though it isn't bound to any star (see
            `galactic_orbit.generate_galactic_orbit_fields`).
        galactic_orbital_period_gy (float): Orbital period, billions of
            years.
        galactic_orbital_phase_deg (float): Current angular position
            around that orbit -- the value `store.advance_orbital_phases`
            advances over time, the same role `Star.galactic_orbital_phase_deg`
            plays.
        galactic_min_update_interval_years (float): Floating-point update
            guard for `galactic_orbital_phase_deg`
            (`orbits.minimum_update_interval_years`).
    """

    SERIALIZABLE_FIELDS = [
        "name", "flavor_key", "nebula_class", "nebula_type", "radius_ly", "composition", "formation_cause",
        "dominant_species", "density_cm3", "temperature_k", "extinction_av",
        "age_myr", "q_total", "hosts",
        "galactic_orbital_speed_kms", "galactic_orbital_period_gy",
        "galactic_orbital_phase_deg", "galactic_min_update_interval_years",
    ]
    """Every attribute set by `__init__`, excluding `system_config` (a
    shared back-reference, threaded into `from_dict` rather than
    serialized redundantly) and `name_given` (the insert reads it), with
    `flavor_key`, which the flavor pass sets later."""

    flavor_key = None
    """str or None: The id of the flavor line `life.decide_flavor_text_alone` drew from the tree (GEN.1433), `None` for none."""

    def __init__(self, system_config: SystemConfig, name=None, nebula_type=None, nebula_class=None,
                 host=None, age_myr=None):
        """
        Initializes a Nebula object.

        Args:
            system_config (SystemConfig): The shared SystemConfig object
                (its settings).
            name (str, optional): An explicit name. Random if omitted.
            nebula_type (str, optional): A `NEBULA_FAMILIES` key; the
                class is then drawn within that family (sector generation
                asks for `"planetary"`, the one family with a point rate).
            nebula_class (str, optional): An explicit class letter, A to Q
                or X. Drawn by frequency if omitted, among the classes a
                nebula with no host may have (`FREE_CLASS_LETTERS`), in
                `nebula_type`'s family when that is given.
            host (tuple, optional): The `(letter, subclass)` of the main-sequence
                star the nebula is built around (`("O", 5)` for an O5V star), for a
                class that has hosts (C to G); one is drawn from the IMF if omitted.
                For a Wolf-Rayet ring (X) it is the star's subtype and subclass (`("WN", 6)`).
            age_myr (float, optional): The nebula's age in Myr (its host star's);
                drawn up to the class's limit if omitted.

        Raises:
            ValueError: `nebula_class` is not a nebula's class, or `nebula_type` is not a family.
        """
        self.system_config = system_config
        # A draft name: `store.insert_nebula` reserves it through the
        # system-name registry (v40), which may decorate it.
        self._init_salad_name(name)  # drawn on first read (PERF.43)
        self.name_given = bool(name)  # a given name is kept over an Object ID name (GEN.1256)

        if nebula_class is not None:
            if nebula_class not in NEBULA_CLASS_LETTERS:
                raise ValueError(f"nebula_class must be one of {list(NEBULA_CLASS_LETTERS)}, got {nebula_class!r}")
            self.nebula_class = nebula_class
        else:
            if nebula_type is not None and nebula_type not in tuning.NEBULA_FAMILIES:
                raise ValueError(f"nebula_type must be one of {list(tuning.NEBULA_FAMILIES)}, got {nebula_type!r}")
            letters = tuple(letter for letter in FREE_CLASS_LETTERS
                            if nebula_type is None
                            or tuning.NEBULA_CLASSES[letter]["family"] == nebula_type)
            self.nebula_class = choose_weighted_class(letters, "Nebula class")
        class_data = tuning.NEBULA_CLASSES[self.nebula_class]
        self.nebula_type = class_data["family"]
        family_data = tuning.NEBULA_FAMILIES[self.nebula_type]
        self.radius_ly = draw.uniform(*class_data["radius_range_ly"])
        self.composition = family_data["composition"]
        self.formation_cause = family_data["formation_cause"]
        (self.dominant_species, self.density_cm3, self.temperature_k,
         self.extinction_av) = draw_class_contents(self.nebula_class)
        self.age_myr = self.q_total = self.hosts = None
        if self.nebula_class in tuning.NEBULA_CLASS_MAX_AGE_MYR:
            self._draw_hosts(host, age_myr)

        (self.galactic_orbital_speed_kms, self.galactic_orbital_period_gy,
         self.galactic_orbital_phase_deg, self.galactic_min_update_interval_years) = \
            generate_galactic_orbit_fields()

    def _draw_hosts(self, host, age_myr):
        """
        Gives a nebula of a class with host stars (C to G) its age, host list and
        photon rate (GEN.150), and sizes an ionized one from them. The age is the
        host's or drawn up to the class's limit; the host is the star the nebula is
        built around (drawn from the IMF if none is given), and classes D and E add a
        cluster behind it, drawn from the IMF (`physics.hii.cluster_hosts`); the H II
        radius and density follow from the photon rate and the age (Stromgren sphere
        and Spitzer expansion, `physics.hii.region`) and are kept inside the class's
        ranges. A reflection nebula (F) has the host but no photons to size it by.
        A Wolf-Rayet ring (X, GEN.243) has its one star at its center, the given
        one or one drawn (`wolf_rayet.drawn_type`), and the class's own radius.
        """
        letter = self.nebula_class
        self.age_myr = age_myr if age_myr is not None else draw.uniform(0.0, tuning.NEBULA_CLASS_MAX_AGE_MYR[letter])
        if tuning.NEBULA_CLASSES[letter].get("host_only"):
            # GEN.243: a Wolf-Rayet ring has the one star at its center and no photon sizing (its radius is the class's).
            self.hosts = f"{host[0]}{host[1]} x1" if host is not None else f"{wolf_rayet.drawn_type()} x1"
            return
        if host is not None:
            name, seed_log_q = f"{host[0]}{host[1]}V", hii.log_q_of_type(*host)
        else:
            mass = imf.sample(*tuning.NEBULA_SEED_MASS_RANGE_SOL[letter])
            name, seed_log_q = hii.type_name_of_mass(mass), hii.log_q_of_mass(mass)
        counts = {name: 1}
        others = []
        if letter in tuning.NEBULA_CLUSTER_MASS_RANGE_SOL:
            others = hii.cluster_hosts(log_uniform(*tuning.NEBULA_CLUSTER_MASS_RANGE_SOL[letter]), self.age_myr)
            for kind, count in hii.host_counts(others).items():
                counts[kind] = counts.get(kind, 0) + count
        self.hosts = hii.host_summary(counts)
        if letter not in IONIZED_CLASS_LETTERS:
            return
        log_q = hii.total_log_q(others, extra_log_q=(() if seed_log_q is None else (seed_log_q,)))
        if log_q is None:
            return
        self.q_total = 10.0 ** log_q
        radius_ly, density = hii.region(self.q_total, self.density_cm3, self.age_myr)
        class_data = tuning.NEBULA_CLASSES[letter]
        self.radius_ly = min(max(radius_ly, class_data["radius_range_ly"][0]), class_data["radius_range_ly"][1])
        self.density_cm3 = min(max(density, class_data["density_range_cm3"][0]), class_data["density_range_cm3"][1])

    def to_dict(self):
        """
        Returns a JSON-serializable dict of this nebula's properties, per
        `SERIALIZABLE_FIELDS`.

        Returns:
            dict: One entry per field in `SERIALIZABLE_FIELDS`.
        """
        return fields_to_dict(self, self.SERIALIZABLE_FIELDS)

    @classmethod
    def from_dict(cls, data, system_config):
        """
        Reconstructs a `Nebula` from a dict in the shape `to_dict()`
        produces, without re-running generation (`__init__` is bypassed
        via `object.__new__`).

        Args:
            data (dict): A dict in the shape `to_dict()` produces.
            system_config (SystemConfig): The shared config.

        Returns:
            Nebula: The reconstructed nebula.
        """
        nebula = object.__new__(cls)
        nebula.system_config = system_config
        nebula.age_myr = nebula.q_total = nebula.hosts = None  # a nebula saved before GEN.150 has none
        data = dict(data)
        if data.get("nebula_class") is None:
            # Saved before classes existed (schema v38): infer one, and
            # give it its class's typical contents.
            data["nebula_class"] = infer_nebula_class(data["nebula_type"], data["radius_ly"])
            (data["dominant_species"], data["density_cm3"], data["temperature_k"],
             data["extinction_av"]) = typical_class_contents(data["nebula_class"])
        fields_from_dict(nebula, data, cls.SERIALIZABLE_FIELDS)
        return nebula

    @property
    def class_name(self):
        """The class's own name, e.g. "Classical H II region"."""
        return tuning.NEBULA_CLASSES[self.nebula_class]["name"]

from planetgen.generation import object_timing  # noqa: E402 -- registers the generators below (PERF.92)
object_timing.track(Nebula, "nebula")
