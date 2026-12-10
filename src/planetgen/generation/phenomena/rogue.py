# planetgen/generation/phenomena/rogue.py

"""
Rogue Planets & Interstellar Comets
====================================

This module contains `RoguePlanet` and `InterstellarComet`, two standalone
descriptive phenomena representing unbound objects encountered while
surveying a sector, rather than orbiting any star. Both are made by a
sector's roll (`generation/phenomena/builders.py`) and on demand by `planetgen phenomenon`
(`generation/run_phenomenon.py`), never by
`StarSystem._generate_planets`'s normal per-slot rolls.

Kept in one module since they share a generation trigger ("an unbound
wanderer encountered in interstellar space") and a CLI sub-choice, despite
being physically distinct. A `RoguePlanet` is today always a free-floating
brown dwarf: the planet-mass body a star system threw out is an ordinary
`Planet` built with no star (`generation/phenomena/starless_host.py`, GEN.1111), and the
class here kept its name and the brown-dwarf bin when that path left it. An
`InterstellarComet` is a much smaller icy planetesimal passing through on a
hyperbolic trajectory (real confirmed examples: 1I/'Oumuamua, 2I/Borisov).
"""


from planetgen.generation.config import SystemConfig
from planetgen.physics.rogue_surface import ROGUE_SURFACE_FIELDS, ROGUE_SURFACE_UNITS, SURFACE_REGIME_LABELS, rogue_surface_conditions
from planetgen.physics import body_strength, brown_dwarf as brownDwarf, comet_coma, constants, rings, rogue_habitability, small_body_composition, spin
from planetgen.physics.stellar_evolution import sample_star_age_gy
from planetgen import tuning
from planetgen.util import draw
from planetgen.util import log
from planetgen.names.wordsalad import LazySaladName
from planetgen.generation.mass_object import GALACTIC_MOTION_UNITS
from planetgen.generation.phenomena import small_body_age
from planetgen.generation.planetary_object import PlanetaryObject
from planetgen.generation.small_body import SmallBody
from planetgen.util.format import format_flux_w_m2, format_number
from planetgen.physics import unit_registry as units

# Converters of the unit registry, each named for the unit it takes and the unit it gives.
_m_to_km = units.converter("m", "km")
_kg_to_msun = units.converter("kg", "Msun")
_msun_to_kg = units.converter("Msun", "kg")


def format_comet_composition_summary(composition):
    """
    Builds the human-readable composition summary phrase (e.g. "water
    ice, silicate dust, and complex organic compounds") for a plain list
    of component strings, in the shape `InterstellarComet.composition`/
    `comet.Comet.composition` both use -- extracted here, the same
    way `belt.format_composition_summary` is, so `comet.Comet`
    (a star-bound sibling of `InterstellarComet`, see that module's own
    docstring) can reuse this formatting logic instead of duplicating it.

    Args:
        composition (list): A list of component strings.

    Returns:
        str: The composition summary phrase, or "unknown composition" if
            `composition` is empty.
    """
    if not composition:
        return "unknown composition"
    if len(composition) == 1:
        return composition[0]
    if len(composition) == 2:
        return f"{composition[0]} and {composition[1]}"
    return ", ".join(composition[:-1]) + f", and {composition[-1]}"


class RoguePlanet(LazySaladName, PlanetaryObject):
    """
    A free-floating brown dwarf with no host star, kept in the family of
    the planetary objects and saved as a row of the `rogue_planets` table.
    The class once drew planet-mass rogues of several mass bins as well;
    those are `Planet`s with no star today (see the module docstring), and
    what is left here always makes the brown dwarf.

    Attributes:
        name (str): A generated or explicitly given name.
        mass_bin (str): Always `"brown-dwarf"`.
        planet_type (str): Always `'g'`, the letter `Planet.body_type` uses
            for a gas giant: a brown dwarf counts as one (`is_giant`).
        planet_class (None): A failed star has no planet class.
        mass_kg (float): Mass in kilograms.
        radius_km (float): Radius in kilometers, that of the cooling track at
            its age.
        composition (str): A descriptive bulk-composition string.
        has_internal_heat (bool): Always True: its own heat is all the heat
            it has.
        age_gy, internal_heat_flux_w_m2, effective_temperature_k,
        surface_regime, surface_temperature_k, surface_pressure_pa,
        ice_shell_thickness_km, ocean_depth_km, has_liquid_water: Its
            surface conditions (`rogue_surface.rogue_surface_conditions`): the
            regime is `brown-dwarf`, the temperature and the pressure are
            those of the 1 bar level, and it has no ice shell, ocean or
            liquid water.
    """

    FIELD_UNITS = {
        "name": "text", "planet_type": "text", "planet_class": "text", "mass_bin": "text", "mass_kg": "kg",
        "radius_km": "km", "composition": "text", "has_internal_heat": "flag",
        "density_g_cm3": "g_cm3", "roundness_ratio": "ratio", "yield_strength_pa": "Pa", "binding_energy_j": "J",
        **rings.UNITS,
        **ROGUE_SURFACE_UNITS, **rogue_habitability.ROGUE_UNITS, **GALACTIC_MOTION_UNITS, "rotation_period_hours": "h", **spin.SPIN_UNITS,
    }
    SERIALIZABLE_FIELDS = list(FIELD_UNITS)
    """Every attribute set by `__init__`, with its native unit (GEN.570), excluding `system_config` (a
    shared back-reference). The `galactic_orbital_*` fields (see
    `nebula.Nebula`'s identical fields' docstring) reflect that a
    rogue planet is unbound from any specific STAR, not from the galaxy
    itself -- it still orbits the galactic center like a lone star does."""

    def __init__(self, system_config: SystemConfig, name=None):
        """
        Initializes a free-floating brown dwarf.

        Args:
            system_config (SystemConfig): The shared SystemConfig object
                (its settings).
            name (str, optional): An explicit name. Random if omitted.
        """
        self.system_config = system_config
        self._init_salad_name(name)  # drawn on first read (PERF.43)
        self.name_given = bool(name)  # a given name is kept over an Object ID name (GEN.1256)

        self.mass_bin = "brown-dwarf"
        # GEN.252: the substellar mass function of the 20 pc census [R2374], not log-uniform.
        self.mass_kg = _msun_to_kg(brownDwarf.sample_mass_solar(draw))
        log.choice("Rogue planet type", "brown dwarf", "mass_bin 'brown-dwarf'")
        self.planet_type = 'g'
        # The radius of the cooling track at its age (GEN.549): larger when young, nearly Jupiter's when old. The age
        # is drawn here, before the surface conditions, which are given it. It is a star's age (GEN.553): the
        # window of the population it belongs to, spread by that population's star formation rate; a brown dwarf
        # made without a place has the whole disk's window.
        brown_dwarf_age_gy = sample_star_age_gy(
            system_config.AGE, draw, getattr(system_config, "POPULATION", None), getattr(system_config, "AGE_LAW", None))
        self.radius_km = _m_to_km(
            brownDwarf.radius_sol(_kg_to_msun(self.mass_kg), brown_dwarf_age_gy) * constants.SOLAR_RADIUS_M)
        self.composition = (
            "hydrogen and helium, a failed star that briefly fused deuterium and now glows faintly "
            "in the infrared as it cools"
        )
        self._apply_surface_conditions(rogue_surface_conditions(self.mass_kg, self.radius_km, age_gy=brown_dwarf_age_gy))
        self.planet_class = None    # a failed star has no planet class
        for name, value in body_strength.rogue_values(self, 0.0).items():
            setattr(self, name, value)

        rings.clear(self)  # GEN.1057: a ring is what a planet's history made, and a brown dwarf has none
        self.set_galactic_motion()
        # GEN.104: a giant keeps a day from the gas-giant law and a Rayleigh tilt, from the galactic pole (the axis a free object has in place of an orbit normal).
        self.rotation_period_hours = spin.planet_day_hours(self.planet_type)
        spin.set_spin(self, spin.GALACTIC_POLE, spin.rayleigh_tilt_deg())

    def _apply_surface_conditions(self, conditions):
        """Sets `ROGUE_SURFACE_FIELDS`, `has_internal_heat` and the habitability score
        (`rogue_habitability.ROGUE_FIELDS`) from a `rogue_surface_conditions` result."""
        for field in ROGUE_SURFACE_FIELDS:
            setattr(self, field, conditions[field])
        self.has_internal_heat = conditions["has_internal_heat"]
        rogue_habitability.generate(self)  # the score a visitor would get on its surface; no life is drawn for a rogue

    @classmethod
    def from_dict(cls, data, system_config):
        """Reconstructs a brown dwarf from a dict in the shape `to_dict()` produces, without re-running generation."""
        return cls._rebuild(data, system_config)

    @property
    def giant_kind(self):
        """Its `planet_type`, the name this family member stores the letter under (always `'g'`)."""
        return self.planet_type

    @property
    def parent_kind(self):
        """`None`: it orbits nothing."""
        return None

    @property
    def kind_label(self):
        """`"Brown Dwarf"`."""
        return "Brown Dwarf"

    @property
    def spectral_type(self):
        """Its L, T or Y type (`"T5"`) from its effective temperature (GEN.252)."""
        return brownDwarf.spectral_type(self.effective_temperature_k)

    def surface_sentences(self):
        """
        Plain sentences on its age and own heat (`rogue_surface`): it has no star, and nothing to stand on.

        Returns:
            list[str]: The sentences.
        """
        return [
            f"It is about {format_number(self.age_gy, ',.1f')} billion years old. With no star to warm it, its only heat is its own: "
            f"{format_flux_w_m2(self.internal_heat_flux_w_m2)} leaking from its interior, so it glows at an effective "
            f"temperature of {format_number(self.effective_temperature_k)} K.",
            f"It has no solid surface; at the 1 bar level the temperature is {format_number(self.surface_temperature_k)} K.",
        ]

    @property
    def surface_regime_label(self):
        """`SURFACE_REGIME_LABELS`' text for `surface_regime`."""
        return SURFACE_REGIME_LABELS.get(self.surface_regime, self.surface_regime)


def interstellar_comet_designation(sector_code, index):
    """
    An interstellar comet's designation (v40): `I/<sector>-<n>`, after
    the IAU's `I/` prefix, where `<sector>` is the sector it was found in
    (its grid designation, or its name) and `<n>` counts that sector's
    interstellar comets from 1. `I/<n>` for one found in no sector.
    """
    return f"I/{sector_code}-{index}" if sector_code else f"I/{index}"


class InterstellarComet(SmallBody):
    """
    A basic class to store information for a small icy body passing
    through on an unbound, hyperbolic interstellar trajectory (real
    confirmed examples: 1I/'Oumuamua, 2I/Borisov).

    Attributes:
        name (str): A generated or explicitly given name (real interstellar
            objects are cataloged as `1I/...`, `2I/...`, etc. -- this
            generator's own name is purely descriptive/narrative).
        nucleus_diameter_km (float): Nucleus diameter in kilometers.
        mass_kg (float): The nucleus's mass, kg: its sphere at the bulk density of its makeup (GEN.442).
        composition (list): The names of the three largest components of `makeup`.
        makeup (SmallBodyMakeup): The drawn composition (`physics/small_body_composition.py`).
        velocity_kms (float): Hyperbolic excess speed, in km/s.
        is_active (bool): Whether it currently shows a coma/tail from
            sublimating ices.
        age_gy (float): The age of its material, Gy (GEN.2046, `small_body_age`); `None` for a comet read back from a row made before v289.
    """

    age_gy = None
    """float or None: Set by `__init__`; `None` on a comet read back from a row that has none."""

    FIELD_UNITS = {
        "name": "text", "flavor_key": "text", "nucleus_diameter_km": "km", "mass_kg": "kg", "velocity_kms": "km_s", "is_active": "flag",
        "density_g_cm3": "g_cm3", "ice_mass_fraction": "frac", "roundness_ratio": "ratio", "yield_strength_pa": "Pa", "binding_energy_j": "J",
        **comet_coma.UNITS, "carbon_chain_depleted": "flag", "age_gy": "Gyr", **GALACTIC_MOTION_UNITS, "rotation_period_hours": "h", **spin.SPIN_UNITS,
    }
    SERIALIZABLE_FIELDS = list(FIELD_UNITS)
    """Every attribute set by `__init__`, with its native unit (GEN.570), excluding `system_config` (a
    shared back-reference) and `composition` (handled separately in
    `to_dict`/`from_dict` -- a plain list, but kept alongside the others
    for symmetry with `AsteroidBelt.composition`'s own separate handling).
    `velocity_kms` (this comet's own hyperbolic excess speed relative to
    whatever star it passes) is a separate, non-advancing descriptive
    stat from `galactic_orbital_*` (its own bulk motion around the galactic
    center, see `nebula.Nebula`'s identical fields' docstring) -- the
    two don't conflict, the same way a planet's `rotation_period_hours`
    doesn't conflict with its own orbital motion."""

    flavor_key = None
    """str or None: The id of the flavor line `life.decide_flavor_text_alone` drew from the tree (GEN.1433), `None` for none."""

    carbon_chain_depleted = None
    """bool or None: Whether the nucleus was drawn with little CN and C2, so a coma with no green (GEN.1227; the flag of its volatiles, `comet_population`); `None` for a comet read back from a record made before it was kept."""

    def __init__(self, system_config: SystemConfig, name=None):
        """
        Initializes an InterstellarComet object.

        Args:
            system_config (SystemConfig): The shared SystemConfig object
                (its settings).
            name (str, optional): An explicit name. Random if omitted.
        """
        super().__init__(system_config, name=name)

        self.nucleus_diameter_km = draw.uniform(*tuning.INTERSTELLAR_COMET_NUCLEUS_DIAMETER_RANGE_KM)
        self.velocity_kms = draw.uniform(*tuning.INTERSTELLAR_OBJECT_SPEED_KMS_RANGE)
        self.is_active = draw.random() < tuning.INTERSTELLAR_COMET_ACTIVE_CHANCE
        log.choice("Interstellar comet activity", self.is_active,
                   f"roll against INTERSTELLAR_COMET_ACTIVE_CHANCE "
                   f"({tuning.INTERSTELLAR_COMET_ACTIVE_CHANCE})")

        # GEN.442: an interstellar comet's ices and refractories, the wider carbon-oxide ranges of its class.
        self.makeup = small_body_composition.draw_comet(interstellar=True)
        self.composition = small_body_composition.component_names(self.makeup)
        self.mass_kg = self.makeup.mass_kg(self.nucleus_diameter_km)
        body_strength.generate_comet(self)    # GEN.1162: its density, ice share, roundness ratio, strength and binding energy
        comet_coma.generate(self)    # GEN.455: the coma of an active comet, on a stream of its own (an interstellar comet has no host: the Sun's far ultraviolet)
        self.carbon_chain_depleted = bool(self.makeup.detail["carbon_chain_depleted"])    # GEN.1227: the flag the nucleus was drawn with (no draw), which the coma rows do not hold
        self.age_gy = small_body_age.draw_age_gy(system_config, f"comet:{float(self.nucleus_diameter_km)!r}:{float(self.mass_kg)!r}:{float(self.velocity_kms)!r}")    # GEN.2046: the age of its material, on a stream of its own (no other draw moves)

        self.set_galactic_motion()
        # GEN.104: a small body's spin, YORP-tilted from the galactic pole.
        self.rotation_period_hours = spin.small_body_period_hours()
        spin.set_spin(self, spin.GALACTIC_POLE, spin.yorp_tilt_deg())

    def get_composition_summary(self):
        """
        Builds the human-readable composition summary phrase (e.g. "water
        ice, silicate dust, and complex organic compounds"), the same
        as-published-text role `AsteroidBelt.get_composition_summary`
        plays for the database persistence layer.

        Returns:
            str: The composition summary phrase.
        """
        return format_comet_composition_summary(self.composition)

from planetgen.generation import object_timing  # noqa: E402 -- registers the generators below (PERF.92)
object_timing.track(RoguePlanet, "rogue-planet")
object_timing.track(InterstellarComet, "interstellar-comet")
