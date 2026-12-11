# planetgen/physics/surface_composition.py

"""
The surface and crust composition of a planet or moon (GEN.441, docs/design/composition/surface-composition.md)
==============================================================================================================

What lies on the ground, as shares of rows of the shared materials table (`physics.materials`, GEN.427): the minerals of the
crust, the ices that survive the surface temperature, the ocean and its salts. It reads the bulk fractions of GEN.428 (how
much ice, metal and carbon rock the body has), the hydrosphere of GEN.461 (what covers the surface: liquid, ice or nothing,
and how much of it), the surface temperature and pressure, the air's oxygen and the body's heat flow and age. Nothing here
is a Solar System preset: the ground is the one the body's own inputs allow.

**The draw, in order** (the order is part of the generator epoch):

1. *What covers the surface.* The hydrosphere gives a covered share `f`: liquid ocean (`liquid water` and its salts), or ice
   (`water ice`, with the other ices of the body that the temperature and the air let stand, `ice_stable`). A body that is
   ice-rich all through (water and other ices at least half the rock's mass) and frozen is ice from pole to pole.
2. *The dominant ground of the rest* (`DOMINANT_TABLE`, a gated possibility table): metal-rich where the mantle is stripped
   (a metal share of 0.7 or more, Hu et al. 2012), carbon where the rock is carbon rock, otherwise by the primary and
   secondary crust rules of Hu, [R2024] (part E section 3.2): basaltic where decompression melting still
   resurfaces (the heat flow is over a floor `q_min`, log-uniform), else the primary crust of the magma ocean, ultramafic
   where the mantle overturned (more likely the more FeO) and anorthositic where it did not.
3. *Modifiers*, each an areal share of the land and drawn only when the inputs allow it: granitoid (`felsic`) with plate
   tectonics, clay where liquid water ever stood, iron-oxidized ground where the air holds free oxygen, evaporite where an
   ocean dried back, and sulfur where tidal heating beats the radiogenic flow.
4. *Grain state* (slab, crushed or powder): a surface under 0.1 Gyr old or molten is not yet regolith.

The minerals of the ultramafic, anorthositic, basaltic and intermediate grounds are the norm of the body's own rock (`crust_assemblage`, GEN.474) and those of the felsic ground the quartz-albite-orthoclase minimum its alkalis fill (`rock_assemblage.haplogranite`, GEN.1900). The assemblages that are still recipes (`GROUND_TYPES`: clay,
oxidized, metal, carbon, evaporite, sulfur) are those of Hu et al. 2012 Table 2; where the materials table has no row for one of their
minerals the nearest row stands in and the row says so. Every range that is a parametrisation rather than a measurement is
named in `RANGES` with what it stands in for; none is read from a Solar System body.

Use:

    composition = draw_surface(inputs)          # a SurfaceComposition, or None for a body with no solid ground
    composition.components                      # {materials row: mass share}, adds up to 1
    composition.mix                             # {ground type: areal share}, adds up to 1
    band_albedo(composition)                    # the albedo by band, area-weighted over the rows that have one
    land_rock_ppm(body)                         # K, Th, U of the rock of the land, for the ground dose
"""

import math
from dataclasses import dataclass, field

from planetgen import tuning
from planetgen.generation import possibility_table as pt
from planetgen.physics import bulk_draw, constants, evaporite_sequence, hydrosphere, ice_retention, ice_species, mantle_oxides, materials, mixture, planet_type, rock_assemblage, rock_types, saturation, surface_liquid_world, waterworld_carbon
from planetgen.util import draw
from planetgen.util.random import log_uniform

SOURCES = {
    "hu2012": "Hu, [R2024] [R2024: Table 2]: mineral assemblages of airless-planet crusts",
    "partE": "part E of the body composition research (docs/design/composition/body-composition-parts/E-ground-radiogenic-"
             "shielding.md) section 3.2, the ground-type decision rules",
    "palme2014": "[R3417] via pyrolite; [R1494, R3842, R4775] "
                 "(part E table 2.8b, second-hand)",
    "rock_types": "physics/rock_types.py: the CIPW norm and the total alkali-silica bands [R0277] applied to a melt of the stored mantle",
    "millero": "mean ocean salinity 35 g/kg ([R3078], Deep-Sea Research I 55, 50)",
    "evaporite": "physics/evaporite_sequence.py: the salts of a brine in the order of its chemical divides, the gypsum and anhydrite boundary of [R5164]",
}

RANGES = {
    "volcanism_floor_w_m2": (1.0e-4, 1.0e-3),
    "overturn_feo_scale": 0.20,
    "felsic_share": (0.0, 0.5),
    "clay_share": (0.0, 0.3),
    "oxidized_share": (0.05, 0.4),
    "evaporite_share": (0.0, 0.02),
    "sulfur_share": (0.05, 0.3),
    "young_surface_gy": 0.1,
    "ice_rich_over_rock": 0.5,
    "metal_stripped": 0.7,
    "free_oxygen_pa": 20.0,
    "molten_k": 1400.0,
    "ocean_salt": 0.035,
}
"""dict: The parametrisations of part E section 3.2 (none is a measurement; each is a placeholder for a fit against data).

- `volcanism_floor_w_m2`: the heat flow below which a body no longer melts and resurfaces, log-uniform (E 3.2 rule 4).
- `overturn_feo_scale`: the probability that the magma-ocean mantle overturned is the rock's FeO share over this (more FeO,
  denser late cumulates, E 3.2 rule 3).
- `felsic_share`: the granitoid share of the land of a body with plate tectonics, uniform (E 3.2 rule 5).
- `clay_share`, `oxidized_share`, `evaporite_share`, `sulfur_share`: the areal shares of the modifiers, uniform (E 3.2 rules 6, 7).
- `young_surface_gy`: a surface younger than this (the body's age) is not yet a regolith (E 3.2 rule 8).
- `ice_rich_over_rock`: water and other ices, over the rock's mass, from which a frozen body is ice at the surface.
- `metal_stripped`: the metal share of a body from which the mantle is taken to be stripped (Hu et al. 2012's metal-rich surface).
- `free_oxygen_pa`: the O2 partial pressure from which the ground oxidises, Pa (the ozone floor of 0.02 kPa, `physics.ozone`).
- `molten_k`: a surface at least this hot is molten (the lava-world threshold of `physics.mixture_draw`).
- `ocean_salt`: salts as a share of the ocean's mass (Earth's mean; no other world's is known).
"""

MELT_FRACTION_RANGE = (0.03, 0.30)
"""tuple: The share of the mantle that melts to make the volcanic crust at the lowest and the highest heat flow (GEN.474). [Stand-in 6.45 MF1, tier T9, tweak L3.]"""

MELT_FLUX_DECADES = 5.0
"""float: The decades of heat flow over the middle of the volcanism floor's range over which the melt share runs from its lowest to its highest (log-linear). Earth's heat flow of
0.09 W/m2 is 2.5 decades over it and melts 8 to 9 percent of its mantle, the share of the mid-ocean ridges; Io's 2 W/m2 is 3.8 decades and melts about 17. [Stand-in 6.45 MF1, tier T9, tweak L3.]"""
VOLCANISM_FLOOR_MIDDLE_W_M2 = math.sqrt(RANGES["volcanism_floor_w_m2"][0] * RANGES["volcanism_floor_w_m2"][1])
"""float: The middle (geometric) of the volcanism floor's range, the heat flow `melt_fraction` starts its ramp at."""


OCEAN, ICE = "ocean", "ice"
LIQUID_STATES = ("surface ocean", "brine seep", "hycean", "ice-covered ocean")
FROZEN_STATES = ("ice", "ice-covered ocean")
SLAB, CRUSHED, POWDER = "slab", "crushed", "powder"
GRAINS = (SLAB, CRUSHED, POWDER)

ICE_FORMULAS = {"water_ice": "H2O", "co2_ice": "CO2", "ch4_ice": "CH4", "nh3_ice": "NH3", "n2_ice": "N2", "so2_ice": "SO2",
                "co_ice": "CO", "hcn_ice": "HCN"}
"""dict: The ice rows of the materials table and the formula whose saturation curve says when each stands."""

ICE_ROW_OF_FORMULA = {formula: row for row, formula in ICE_FORMULAS.items() if row != "water_ice"}
"""dict: The materials row of each non-water ice, by the formula comet volatiles are listed under."""



# The assemblages of Hu et al. 2012 Table 2, on rows of the materials table. The ultramafic, anorthositic, basaltic and intermediate crusts are not recipes: they are the norm of the rock
# the body's own mantle makes (`crust_assemblage`, GEN.474). Hu's Mg-smectite has no row (kaolinite, the clay row
# with a measured albedo, stands in), its pyrite is the `pyrite` row (GEN.1384, Hu's whole metal-rich crust), its glass is
# the quenched melt (`basalt powder`) and its augite `diopside`; the others are the minerals Hu names.
GROUND_TYPES = pt.REGISTRY.register(pt.Table(
    "surface-ground-types", 1,
    [
        pt.Row("clay", (pt.ANY_CLASS,), 1.0, SOURCES["hu2012"], state=pt.PARTLY_VERIFIED,
               limit="Hu's Mg-smectite has no row; kaolinite stands in",
               fractions={"kaolinite": 0.50, "serpentine": 0.50}, notes="aqueous alteration of basalt"),
        pt.Row("metal", (pt.ANY_CLASS,), 1.0, SOURCES["hu2012"], fractions={"pyrite": 1.0},
               notes="a mantle stripped to metal and sulfide; Hu's metal-rich crust is the pyrite sample alone (Table 2)"),
        pt.Row("carbon", (pt.ANY_CLASS,), 1.0, SOURCES["partE"], state=pt.PARTLY_VERIFIED,
               limit="the carbon-rich crust rule was not reached in part E; graphite and the organics are the rows with albedo",
               fractions={"carbon_graphite": 0.40, "kerogen": 0.30, "anthracite": 0.30}, notes="carbon-rock ground"),
        pt.Row("evaporite", (pt.ANY_CLASS,), 1.0, SOURCES["evaporite"], fractions={"halite": 1.0}, state=pt.PARTLY_VERIFIED,
               limit="the salts a drawn body's basins hold are the sequence of its own brine (`evaporite_sequence`); this recipe, halite alone, is only what a body "
                     "with no silicate rock to weather has (volcanic sodium chloride)",
               notes="dried basins"),
        pt.Row("sulfur", (pt.ANY_CLASS,), 1.0, SOURCES["partE"], fractions={"sulfur": 1.0},
               notes="sulfur deposits of a tidally heated body"),
    ],
    components=pt.SHARED_COMPONENTS,
    description="The mineral assemblage of each kind of ground. Nothing is drawn from this table: it holds the recipes."))
"""Table: The recipes of the ground types, on rows of the shared materials table (weights are 1 and unused)."""

ROCK_GROUNDS = ("ultramafic", "anorthositic", "basaltic", "intermediate", "felsic", "oxidized")
"""tuple: The ground types that have no recipe: their minerals are the norm of the body's own rock (`crust_assemblage`, GEN.474) or, for the felsic ground, the minimum its alkalis fill (`rock_assemblage.haplogranite`, GEN.1900)."""

DOMINANT_TABLE = pt.REGISTRY.register(pt.Table(
    "surface-dominant-ground", 1,
    [
        pt.Row("metal", (pt.ANY_CLASS,), 1.0, SOURCES["hu2012"], state=pt.PARTLY_VERIFIED,
               limit="the stripped-mantle threshold is a parametrisation (RANGES)",
               conditions=(pt.Condition("metal_exposed", equals=1),), notes="a stripped mantle"),
        pt.Row("carbon", (pt.ANY_CLASS,), 1.0, SOURCES["partE"], state=pt.PARTLY_VERIFIED,
               limit="the carbon-rich crust rule was not reached in part E",
               conditions=(pt.Condition("metal_exposed", equals=0), pt.Condition("carbon_rock", equals=1))),
        pt.Row("basaltic", (pt.ANY_CLASS,), 1.0, SOURCES["partE"], state=pt.PARTLY_VERIFIED,
               limit="the heat-flow floor is a parametrisation",
               conditions=(pt.Condition("metal_exposed", equals=0), pt.Condition("carbon_rock", equals=0),
                           pt.Condition("volcanic", equals=1))),
        pt.Row("ultramafic", (pt.ANY_CLASS,), 1.0, SOURCES["partE"], state=pt.PARTLY_VERIFIED,
               limit="the overturn chance is a parametrisation",
               conditions=(pt.Condition("metal_exposed", equals=0), pt.Condition("carbon_rock", equals=0),
                           pt.Condition("volcanic", equals=0), pt.Condition("overturn", equals=1))),
        pt.Row("anorthositic", (pt.ANY_CLASS,), 1.0, SOURCES["partE"], state=pt.PARTLY_VERIFIED,
               limit="the overturn chance is a parametrisation",
               conditions=(pt.Condition("metal_exposed", equals=0), pt.Condition("carbon_rock", equals=0),
                           pt.Condition("volcanic", equals=0), pt.Condition("overturn", equals=0))),
    ],
    description="The ground type that covers a body's land, by whether its mantle is stripped, its rock is carbon rock, "
                "decompression melting still resurfaces it and the magma ocean overturned."))
"""Table: The dominant ground of the land; exactly one row passes."""

# K, Th and U (ppm by mass) of the reservoirs that model a ground type (part E table 2.8b; second-hand, via pyrolite).
RESERVOIRS = {
    "ultramafic": {"k_ppm": 51.0, "th_ppm": 0.0079, "u_ppm": 0.0032, "model": "depleted mantle [R4775]"},
    "basaltic": {"k_ppm": 1162.0, "th_ppm": 0.252, "u_ppm": 0.083, "model": "N-MORB [R1494]"},
    "felsic": {"k_ppm": 23244.0, "th_ppm": 10.5, "u_ppm": 2.7, "model": "upper continental crust [R3842]"},
}
"""dict: The K, Th and U of the ground types that have a measured reservoir model."""

RESERVOIR_OF = {"ultramafic": "ultramafic", "basaltic": "basaltic", "intermediate": "basaltic", "felsic": "felsic", "clay": "basaltic", "oxidized": "basaltic"}
"""dict: Which reservoir a ground type's K, Th and U follow. Clay and iron-oxidized ground are altered basalt (Hu et al. 2012 Table 2),
so they keep its heat producers, and intermediate ground keeps basalt's until a reservoir of its own is read (registry RT4); anorthositic, metal, carbon, evaporite and sulfur ground have no reservoir in the sources read and are
left to the caller's default."""

GROUND_FRACTION_TYPES = (OCEAN, ICE, "ultramafic", "anorthositic", "basaltic", "felsic", "clay", "oxidized", "metal", "carbon",
                         "evaporite", "sulfur", "intermediate")
"""tuple: The ground types a body's areal mix is stored for, in column order."""

FRACTION_FIELDS = tuple(f"ground_{name}_fraction" for name in GROUND_FRACTION_TYPES)
"""tuple: The stored areal share of each ground type (`ground_ocean_fraction`, ...), `None` for a body with no solid ground."""

COLUMN_FIELDS = ("ground_type", "ground_grain", *FRACTION_FIELDS, *surface_liquid_world.COLUMN_FIELDS)
"""tuple: Everything a body stores of its surface composition (columns of `planets` and `moons`)."""


@dataclass(frozen=True)
class SurfaceInputs:
    """
    What the surface draw reads (the stored values of a planet or moon).

    Attributes:
        giant (bool): The body is a gas or ice giant: no solid ground, every field empty. Read from the body's structure (its
            `body_type`), never from its class letter (GEN.917, GEN.915).
        surface_temperature_k, pressure_pa (float): The surface temperature and the air pressure (0 for none).
        o2_partial_pa (float): The free oxygen's partial pressure.
        partial_pressures_pa (dict): Other gases' partial pressures by formula (`CO2`, `N2`, ...), for the ices that stand.
        water_mass_fraction, ice_mass_fraction, rock_mass_fraction, metal_mass_fraction (float): The bulk fractions (GEN.428).
        rock_feo_fraction (float or None): FeO as a share of the rock.
        carbon_rock (bool): The rock is silicon carbide and graphite.
        volatile_shares (dict): The other ices' mass shares by materials row (`co2 ice`, ...), adding up to the
            non-water ice; empty means water only.
        hydrosphere (str or None): The hydrosphere state (`hydrosphere.HYDROSPHERE_STATES`).
        ocean_fraction (float): The share of the surface the liquid sea covers (GEN.1567).
        ice_cover_fraction (float): The share the ice covers (a frozen body's whole cover).
        ocean_class (str or None): The ocean's chemistry class.
        internal_heat_flux_w_m2 (float): The body's own heat flow.
        tidal_heat_flux_w_m2 (float): The tidal heat flow (0 for none).
        age_gy (float): The body's age.
        mobile_lid (bool): Whether the body has plate tectonics (its stored `lid_regime`, GEN.721).
        rock_oxides (dict or None): The oxides of the rock in weight percent (`rock_types.rock_oxides`), None where the body stores no silicate rock (carbon rock, no composition).
        gravity_m_s2 (float): The surface gravity, which turns the oxygen's partial pressure into its column mass (the iron it can oxidize, GEN.1901).
    """

    surface_temperature_k: float
    giant: bool = False
    pressure_pa: float = 0.0
    o2_partial_pa: float = 0.0
    partial_pressures_pa: dict = field(default_factory=dict)
    water_mass_fraction: float = 0.0
    ice_mass_fraction: float = 0.0
    rock_mass_fraction: float = 1.0
    metal_mass_fraction: float = 0.0
    rock_feo_fraction: float | None = None
    carbon_rock: bool = False
    volatile_shares: dict = field(default_factory=dict)
    hydrosphere: str | None = None
    ocean_fraction: float = 0.0
    ice_cover_fraction: float = 0.0
    ocean_class: str | None = None
    internal_heat_flux_w_m2: float = 0.0
    tidal_heat_flux_w_m2: float = 0.0
    age_gy: float = 4.5
    mobile_lid: bool = False
    rock_oxides: dict | None = None
    gravity_m_s2: float = constants.EARTH_GRAVITY


@dataclass(frozen=True)
class SurfaceComposition:
    """
    A body's surface composition.

    Attributes:
        ground_type (str): The ground type with the largest areal share (`ocean` and `ice` included).
        mix (dict): Areal share by ground type (`ocean`, `ice` and the rows of `GROUND_TYPES`), adding up to 1.
        components (dict): Mass share by materials row, adding up to 1 (a share of the surface is taken as a share of its mass).
        grain (str): `slab`, `crushed` or `powder`.
    """

    ground_type: str
    mix: dict
    components: dict
    grain: str


def ice_stable(material_name, temperature_k, pressure_pa, column_kg_m2, age_s, partial_pa=0.0):
    """
    Whether the ice `material_name` stands on a surface at `temperature_k` after `age_s` (GEN.2029), `column_kg_m2` of it per area of the surface.

    Water ice stands under 273.15 K where the air holds at least water's triple-point pressure. Where it does not, and for any other ice, the ice stands while its loss to the air above it
    (`ice_retention.exposed_ice_stands`: the Hertz-Knudsen rate at the ice's vapor pressure, less the vapor's own partial pressure `partial_pa` in the air) over the age is under its column: an ice
    whose vapor pressure is no higher than its partial pressure loses nothing. There is no one temperature: a thin layer on a small body is gone at 130 K, a deep one on a large body stands past 200 K.
    """
    formula = ICE_FORMULAS[material_name]
    if formula == "H2O" and pressure_pa >= saturation.WATER_TRIPLE_POINT_PA:
        return temperature_k < hydrosphere.WATER_MELTING_K
    return temperature_k > 0.0 and ice_retention.exposed_ice_stands(formula, temperature_k, column_kg_m2, age_s, partial_pa)


def _frozen_components(inputs):
    """The ices that stand at the surface, as mass shares adding up to 1 (water ice first); empty if none stands."""
    other = {m: s for m, s in inputs.volatile_shares.items() if s > 0.0}
    water = max(inputs.water_mass_fraction, 0.0)
    age_s = inputs.age_gy * 1.0e9 * constants.SECONDS_PER_YEAR
    ices = {}
    if water > 0.0 and ice_stable("water_ice", inputs.surface_temperature_k, inputs.pressure_pa, ice_retention.surface_column_kg_m2(water, inputs.gravity_m_s2), age_s):
        ices["water_ice"] = water
    total_other = math.fsum(other.values())
    scale = inputs.ice_mass_fraction / total_other if total_other > 0.0 else 0.0
    for name, share in other.items():
        partial = inputs.partial_pressures_pa.get(ICE_FORMULAS[name], 0.0)
        if ice_stable(name, inputs.surface_temperature_k, inputs.pressure_pa, ice_retention.surface_column_kg_m2(share * scale, inputs.gravity_m_s2), age_s, partial):
            ices[name] = share * scale
    total = math.fsum(ices.values())
    return {name: share / total for name, share in ices.items()} if total > 0.0 else {}


def _quantities(inputs, frozen):
    """The stored quantities the dominant-ground table's gates read, with the two draws that decide them."""
    floor = log_uniform(*RANGES["volcanism_floor_w_m2"])
    feo = inputs.rock_feo_fraction or 0.0
    overturn = draw.random() < min(1.0, feo / RANGES["overturn_feo_scale"])
    stripped = inputs.metal_mass_fraction >= RANGES["metal_stripped"] and not inputs.carbon_rock
    return {"metal_exposed": int(stripped), "carbon_rock": int(bool(inputs.carbon_rock)),
            "volcanic": int(inputs.internal_heat_flux_w_m2 >= floor), "overturn": int(overturn)}


def _covered(inputs, frozen):
    """The covered share of the surface and its kind: `(share, OCEAN | ICE | None)`."""
    if inputs.hydrosphere in ("surface ocean", "brine seep", "hycean"):
        share = min(max(inputs.ocean_fraction or 0.0, 0.0), 1.0)
        return (share, OCEAN) if share > 0.0 else (0.0, None)
    if inputs.hydrosphere in FROZEN_STATES and frozen:
        share = min(max(inputs.ice_cover_fraction or 0.0, 0.0), 1.0)      # GEN.1567: the ice a frozen body wears (the liquid under an ice lid is not at its surface)
        return (share, ICE) if share > 0.0 else (0.0, None)
    return 0.0, None


def _ice_rich(inputs, frozen):
    """Whether a frozen body is ice through and through, so its whole surface is ice."""
    if not frozen:
        return False
    rock = max(inputs.rock_mass_fraction, 1e-9)
    return (max(inputs.water_mass_fraction, 0.0) + max(inputs.ice_mass_fraction, 0.0)) >= RANGES["ice_rich_over_rock"] * rock


def _grain(inputs):
    if inputs.surface_temperature_k >= RANGES["molten_k"]:
        return SLAB
    if inputs.age_gy < RANGES["young_surface_gy"]:
        return draw.choice((SLAB, CRUSHED))
    return POWDER


def _modifiers(inputs, covered_kind):
    """The modifier shares of the land, drawn in a fixed order: `{ground type: share of the land}`."""
    shares = {}
    if inputs.mobile_lid:
        shares["felsic"] = draw.uniform(*RANGES["felsic_share"])
    water_ever = covered_kind is not None or inputs.hydrosphere in LIQUID_STATES
    if water_ever:
        shares["clay"] = draw.uniform(*RANGES["clay_share"])
    if inputs.o2_partial_pa >= RANGES["free_oxygen_pa"]:
        shares["oxidized"] = draw.uniform(*RANGES["oxidized_share"])
    if covered_kind == OCEAN:
        shares["evaporite"] = draw.uniform(*RANGES["evaporite_share"])
    if inputs.tidal_heat_flux_w_m2 > inputs.internal_heat_flux_w_m2 > 0.0 or \
            (inputs.tidal_heat_flux_w_m2 > 0.0 and inputs.internal_heat_flux_w_m2 == 0.0):
        shares["sulfur"] = draw.uniform(*RANGES["sulfur_share"])
    return shares


def melt_fraction(heat_flux_w_m2):
    """
    The share of the mantle that melts to make the volcanic crust at a heat flow (GEN.474): log-linear from `MELT_FRACTION_RANGE`'s lowest at the middle of the volcanism floor's range
    to its highest `MELT_FLUX_DECADES` decades over it.
    """
    low, high = MELT_FRACTION_RANGE
    position = min(1.0, max(0.0, math.log10(max(heat_flux_w_m2, 1e-30) / VOLCANISM_FLOOR_MIDDLE_W_M2) / MELT_FLUX_DECADES))
    return low * (high / low) ** position


def volcanic_ground_type(inputs):
    """
    The ground type the melt of the body's mantle makes at its heat flow (`rock_types.ground_type_of` of `partial_melt`). A melt the staged allocation gives as pure plagioclase
    (the feldspars melt before the pyroxene joins them, and the stored rock has no alkalis) is a plagioclase-rich basalt, not an anorthosite, which is a flotation cumulate
    and never a melt of a mantle: it reads basaltic (registry RT4).
    """
    melt, _residue = rock_types.partial_melt(inputs.rock_oxides, melt_fraction(inputs.internal_heat_flux_w_m2))
    ground = rock_types.ground_type_of(melt)
    return "basaltic" if ground == "anorthositic" else ground


def _melt_oxides(inputs):
    """The oxides of the melt of the stored mantle at the body's heat flow: the volcanic crust."""
    melt, _residue = rock_types.partial_melt(inputs.rock_oxides, melt_fraction(inputs.internal_heat_flux_w_m2))
    return melt


def oxidized_assemblage(inputs, melted):
    """
    The minerals of the oxidized ground (GEN.1901): the crust's own rock (the melt of the stored mantle where the crust is volcanic, else the stored rock) with the iron that the air's oxygen column
    can oxidize turned to hematite and magnetite (`rock_assemblage.oxidized`). `None` where the body stores no silicate rock.
    """
    if inputs.rock_oxides is None:
        return None
    crust = _melt_oxides(inputs) if melted else inputs.rock_oxides
    return rock_assemblage.oxidized(crust, inputs.o2_partial_pa / inputs.gravity_m_s2)


def crust_assemblage(inputs, ground, melted):
    """
    The mineral assemblage of the silicate crust of `ground` (GEN.474), from the oxides of the body's own rock and not from a list of the Earth's and the Moon's crusts (`rock_assemblage`):
    the norm of the melt of the stored mantle where the crust is volcanic (`melted`), else a magma ocean's primary crust: the plagioclase that floated (`anorthositic`) or the mafic cumulate that
    sank and overturned (`ultramafic`). `None` where the body stores no silicate rock to work from.
    """
    if inputs.rock_oxides is None:
        return None
    if melted:
        return rock_assemblage.assemblage(_melt_oxides(inputs))[0]
    if ground == "anorthositic":
        return rock_assemblage.plagioclase_cumulate(inputs.rock_oxides)
    return rock_assemblage.mafic_cumulate(inputs.rock_oxides)


def draw_surface(inputs):
    """
    Draws the surface composition of a body (see the module text for the order).

    Args:
        inputs (SurfaceInputs): The body's stored values.

    Returns:
        SurfaceComposition or None: `None` for a giant, which has no solid ground.
    """
    if inputs.giant:
        return None
    frozen = _frozen_components(inputs)
    quantities = _quantities(inputs, frozen)
    covered, kind = _covered(inputs, frozen)
    if _ice_rich(inputs, frozen):
        covered, kind = 1.0, ICE
    mix = {}
    if kind is not None:
        mix[kind] = covered
    land = 1.0 - covered
    if land > 1e-12:
        dominant = DOMINANT_TABLE.draw(pt.ANY_CLASS, quantities).name
        melted = dominant == "basaltic" and inputs.rock_oxides is not None
        if melted:  # the volcanic crust is the melt of the stored mantle (GEN.474)
            dominant = volcanic_ground_type(inputs)
        mods = _modifiers(inputs, kind)
        if inputs.rock_oxides is None:
            mods.pop("oxidized", None)      # GEN.1901: the oxidized ground is the crust's iron the air's oxygen oxidizes; a body of carbon rock stores no silicate crust to oxidize
        if dominant in ("metal", "carbon"):
            mods.pop("felsic", None)
        total_mods = math.fsum(mods.values())
        if total_mods > 0.9:
            mods = {k: v * 0.9 / total_mods for k, v in mods.items()}
            total_mods = 0.9
        mix[dominant] = mix.get(dominant, 0.0) + land * (1.0 - total_mods)
        for name, share in mods.items():
            mix[name] = mix.get(name, 0.0) + land * share
    crusts = {}
    if land > 1e-12 and dominant not in ("metal", "carbon"):
        assemblage = crust_assemblage(inputs, dominant, melted)
        if assemblage is not None:
            crusts[dominant] = assemblage
    if "oxidized" in mix and inputs.rock_oxides is not None:
        crusts["oxidized"] = oxidized_assemblage(inputs, melted)
    if "felsic" in mix and inputs.rock_oxides is not None:
        crusts["felsic"] = rock_assemblage.haplogranite(inputs.rock_oxides)[0]    # the end of the body's own fractionation (GEN.1900)
    components = _components(mix, frozen, inputs, crusts)
    ground_type = max(mix, key=lambda name: (mix[name], name))
    return SurfaceComposition(ground_type=ground_type, mix=mix, components=components, grain=_grain(inputs))


def weathered_oxides(inputs):
    """
    The oxides (weight percent) of the crust the brine weathers: the melt of the body's mantle at its heat flow (the volcanic crust of `volcanic_ground_type`), with the alkalis the stored
    rock does not carry (`rock_types.rock_oxides` leaves them zero) put back: sodium at the leached-crust figure `waterworld_carbon.CRUST_SODIUM_WT` and potassium at the basalt reservoir's
    `RESERVOIRS["basaltic"]` K ppm (registry row EV11). `None` for a body with no silicate rock.
    """
    if inputs.rock_oxides is None:
        return None
    melt = dict(rock_types.partial_melt(inputs.rock_oxides, melt_fraction(inputs.internal_heat_flux_w_m2))[0])
    sodium_oxide = waterworld_carbon.CRUST_SODIUM_WT * 100.0 * evaporite_sequence.OXIDE_PER_ELEMENT["Na2O"]
    potassium_oxide = RESERVOIRS["basaltic"]["k_ppm"] * 1.0e-4 * evaporite_sequence.OXIDE_PER_ELEMENT["K2O"]
    melt["Na2O"] = max(melt.get("Na2O", 0.0), sodium_oxide)
    melt["K2O"] = max(melt.get("K2O", 0.0), potassium_oxide)
    return melt


def dried_salts(inputs):
    """The mass shares of the salts a body's basins dry to (`evaporite_sequence.salts_of`): its crust, its ocean's class, the surface temperature and the air's carbon dioxide, pressure and ozone shield."""
    return evaporite_sequence.salts_of(weathered_oxides(inputs), inputs.ocean_class, inputs.surface_temperature_k, pco2_pa=inputs.partial_pressures_pa.get("CO2", 0.0),
                                       pressure_pa=inputs.pressure_pa, o2_shield=inputs.o2_partial_pa >= RANGES["free_oxygen_pa"])


def ocean_salts(inputs):
    """
    The mass shares of the salt the ocean holds: the salts of its own brine (`dried_salts`) less the calcite, which is the seafloor's and not the water's. A body with no silicate rock
    has the volcanic sodium chloride, halite.
    """
    salts = {name: share for name, share in dried_salts(inputs).items() if name != "calcite"}
    total = math.fsum(salts.values())
    return {name: share / total for name, share in salts.items()} if total > 0.0 else {"halite": 1.0}


def _components(mix, frozen, inputs, crusts=None):
    """The mass shares by materials row of the areal `mix`; `crusts` is `{ground type: assemblage}` of the silicate grounds the body's own rock makes (`crust_assemblage`; the felsic ground is `rock_assemblage.haplogranite`), which stand for those types in place of a recipe."""
    parts = {}

    def add(name, share):
        parts[name] = parts.get(name, 0.0) + share

    for kind, areal in mix.items():
        if kind == OCEAN:
            salt = RANGES["ocean_salt"]
            add("water_liquid", areal * (1.0 - salt))
            for name, share in ocean_salts(inputs).items():
                add(name, areal * salt * share)
        elif kind == ICE:
            for name, share in frozen.items():
                add(name, areal * share)
        elif kind == "evaporite":
            for name, share in (dried_salts(inputs) or GROUND_TYPES.row(kind).normalised_fractions()).items():
                add(name, areal * share)
        elif crusts and kind in crusts:
            for name, share in crusts[kind].items():
                add(name, areal * share)
        elif kind in ROCK_GROUNDS:
            raise ValueError(f"the {kind} ground is the norm of the body's own rock, and this body stores no silicate rock to work it from")
        else:
            for name, share in GROUND_TYPES.row(kind).normalised_fractions().items():
                add(name, areal * share)
    total = math.fsum(parts.values())
    return {name: share / total for name, share in parts.items()}


ALBEDO_ROWS = {
    "ultramafic": {"ultramafic_dunite_powder": 0.5, "ultramafic_pyroxenite_powder": 0.5},
    "anorthositic": {"anorthosite_powder": 1.0},
    "basaltic": {"basalt_powder": 1.0},
    "felsic": {"felsic_granite_powder_a": 0.5, "felsic_granite_powder_b": 0.5},
    "intermediate": {"basaltic_andesite_powder": 0.5, "andesite_powder": 0.5},
    "clay": {"kaolinite": 0.5, "serpentine": 0.5},
    "oxidized": {"hematite_fine": 1.0},
    "carbon": {"kerogen": 0.5, "carbon_black": 0.5},
    "evaporite": {"halite": 0.4, "gypsum": 0.3, "calcite": 0.3},
    "sulfur": {"sulfur": 1.0},
    ICE: {"water_ice": 1.0},
}
"""dict: The lab-spectrum rows of the materials table that stand for a ground type's colour (part E table 2.6; the assemblage
minerals have no spectra of their own). A grain state of slab or crushed swaps the basalt powder for the slab. The ocean and the
metal have no measured visible spectrum in the sources read, so they are not covered (`band_albedo` reports the covered share)."""

BANDS = ("alb_040_050", "alb_050_060", "alb_060_070")
BAND_CENTERS_NM = (450.0, 550.0, 650.0)
"""tuple: The middle of each of `BANDS`, nm."""


def band_albedo(composition):
    """
    The lab reflectance by band of the surface (`BANDS`), area-weighted over the ground types that have a measured spectrum
    (`ALBEDO_ROWS`), and the share of the surface they cover. It is a reflectance proxy, not a Bond albedo: the weathering and
    the ocean belong to the albedo of GEN.462.

    Returns:
        tuple: `({band: reflectance or None}, covered areal share)`.
    """
    covered = math.fsum(share for name, share in composition.mix.items() if name in ALBEDO_ROWS)
    result = {}
    for band in BANDS:
        total, weight = 0.0, 0.0
        for name, areal in composition.mix.items():
            rows = dict(ALBEDO_ROWS.get(name, {}))
            if name == "basaltic" and composition.grain != POWDER:
                rows = {"basalt_slab": 1.0}
            for row, part in rows.items():
                value = materials.material(row).prop(band).value
                if value is not None:
                    total += areal * part * value
                    weight += areal * part
        result[band] = total / weight if weight > 0.0 else None
    return result, covered


def _reservoir_of_mix(mix):
    land = {name: share for name, share in mix.items() if name not in (OCEAN, ICE) and share}
    total_land = math.fsum(land.values())
    known = {}
    for name, share in land.items():
        if name in RESERVOIR_OF:
            reservoir = RESERVOIR_OF[name]
            known[reservoir] = known.get(reservoir, 0.0) + share
    weight = math.fsum(known.values())
    if total_land <= 0.0 or weight <= 0.0:
        return None, 0.0
    result = {key: math.fsum(RESERVOIRS[name][key] * share for name, share in known.items()) / weight
              for key in ("k_ppm", "th_ppm", "u_ppm")}
    return result, weight / total_land


def land_rock_ppm(body):
    """
    `(K, Th, U)` ppm of the rock a body's land is made of, for the ground dose: the area-weighted reservoirs of its stored ground
    (`_reservoir_of_mix`), with the land that has no reservoir of its own taking basalt's (the secondary crust of any body that was
    still melting, part E 3.2 rule 4). A body with no stored ground, or no land, is basalt.
    """
    basalt = RESERVOIRS["basaltic"]
    default = (basalt["k_ppm"], basalt["th_ppm"], basalt["u_ppm"])
    mix = mix_of(body)
    if mix is None:
        return default
    reservoir, covered = _reservoir_of_mix(mix)
    if reservoir is None:
        return default
    return tuple(covered * reservoir[key] + (1.0 - covered) * fallback
                 for key, fallback in zip(("k_ppm", "th_ppm", "u_ppm"), default))


def mix_of(body):
    """The stored areal mix of `body` as `{ground type: share}` (types with no share left out), or `None` for a body with no solid
    ground or one saved before the columns."""
    values = {name: getattr(body, f"ground_{name}_fraction", None) for name in GROUND_FRACTION_TYPES}
    if all(value is None for value in values.values()):
        return None
    return {name: value for name, value in values.items() if value}


def inputs_of(body):
    """The `SurfaceInputs` of a planet or moon that has its air, water and heat flow (called after the hydrosphere)."""
    from planetgen.physics import interior_heat, magnetism, planets

    pressure = getattr(body, "atmospheric_pressure", None) or 0.0
    partials = mixture.partial_pressures_pa(body)
    return SurfaceInputs(
        giant=body.body_type == "g", surface_temperature_k=body.surface_temperature or 0.0, pressure_pa=pressure,
        o2_partial_pa=partials.get("O2", 0.0), partial_pressures_pa=partials,
        water_mass_fraction=getattr(body, "water_mass_fraction", None) or 0.0,
        ice_mass_fraction=getattr(body, "ice_mass_fraction", None) or 0.0,
        rock_mass_fraction=getattr(body, "rock_mass_fraction", None) or 0.0,
        metal_mass_fraction=getattr(body, "metal_mass_fraction", None) or 0.0,
        rock_feo_fraction=getattr(body, "rock_feo_fraction", None), carbon_rock=bool(getattr(body, "carbon_rock", False)),
        volatile_shares=_volatile_shares(body), hydrosphere=getattr(body, "hydrosphere", None),
        ocean_fraction=getattr(body, "ocean_fraction", None) or 0.0, ice_cover_fraction=getattr(body, "ice_cover_fraction", None) or 0.0,
        ocean_class=getattr(body, "ocean_class", None),
        internal_heat_flux_w_m2=planets.internal_heat_flux_w_m2(body), tidal_heat_flux_w_m2=getattr(body, "tidal_flux_w_m2", None) or 0.0,
        age_gy=getattr(body.star, "age", None) or tuning.ROGUE_EARTH_REFERENCE_AGE_GY,
        mobile_lid=interior_heat.lid_of(body) == magnetism.LID_MOBILE, rock_oxides=_rock_oxides_of(body),
        gravity_m_s2=(getattr(body, "gravity", None) or 1.0) * constants.EARTH_GRAVITY)


def _rock_oxides_of(body):
    """The oxides of the body's silicate rock from its stored FeO, Al2O3 and seven minor-oxide shares and Mg/Si, with the star's Ca/Mg; None for carbon rock or a body that stores no rock composition."""
    feo, al2o3, mg_si = (getattr(body, name, None) for name in ("rock_feo_fraction", "rock_al2o3_fraction", "rock_mg_si_ratio"))
    if getattr(body, "carbon_rock", False) or None in (feo, al2o3, mg_si):
        return None
    stored = {oxide: getattr(body, f"rock_{oxide.lower()}_fraction", None) for oxide in mantle_oxides.OXIDE_NAMES}
    others = None if None in stored.values() else stored    # a body saved before GEN.1362 stores none of the seven
    return rock_types.rock_oxides(feo, al2o3, mg_si, bulk_draw.host_ratios(body.star).ca, others)


def _volatile_shares(body):
    """The other ices' proportions as shares of that ice by materials row: the stored amounts per species (`ice_species`, GEN.834), or for a body
    saved before them the comet volatiles at the medians (`ice_species.median_shares`); the ices with no row of their own are left out."""
    if not (getattr(body, "ice_mass_fraction", None) or 0.0) > 0.0:
        return {}
    shares = ice_species.shares_of(body) or ice_species.median_shares()
    rows = {ICE_ROW_OF_FORMULA[name]: value for name, value in shares.items() if name in ICE_ROW_OF_FORMULA}
    total = math.fsum(rows.values())
    return {name: value / total for name, value in rows.items()} if total > 0.0 else {}


def generate_surface(body):
    """Sets `COLUMN_FIELDS` on a planet or moon from its stored composition, hydrosphere and air (call after the hydrosphere). A giant
    has no ground (every field `None`)."""
    for name in COLUMN_FIELDS:
        setattr(body, name, None)
    if not planet_type.has_ground(body):      # GEN.1334: nor has a planet under a deep envelope
        return
    result = draw_surface(inputs_of(body))
    if result is not None:
        body.ground_type = result.ground_type
        body.ground_grain = result.grain
        for name in GROUND_FRACTION_TYPES:
            setattr(body, f"ground_{name}_fraction", result.mix.get(name, 0.0))
    surface_liquid_world.generate(body)
