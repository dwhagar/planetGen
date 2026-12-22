# planetgen/physics/hydrosphere.py

"""
Water on planets, moons and rogue planets (GEN.88).

The design is docs/design/habitability/activity-magnetism-radiation-hydrosphere.md
section 5. Both star-system bodies (`generate_hydrosphere`) and rogue
planets (`physics.rogue_surface`) use the functions here.

1. **Inventory.** A rocky body's water mass fraction is drawn with its bulk
   composition (`bulk_draw`, GEN.428) from the delivery law of its mass and where it formed
   (`delivered_water`, GEN.849; Earth's oceans are 2.34e-4). The mantle holds part of it: the surface
   keeps `w / b`, `b` log-uniform 1 to 8, but the mantle never holds more
   than its minerals can store (`mantle_max_water_fraction`: the upper mantle, the transition zone and the lower mantle each hold what their minerals can,
   GEN.1365). Gas giants have no
   hydrosphere (every field `None`).
2. **Land.** A two-level hypsometry (GEN.1147, [R0914]'s idea): the surface is ocean crust and continental crust, each a
   Gaussian of height (`HYPSOMETRY`: shares, mean height and spread in km), the relief scaled as `g_E / g`. `D`, the global water layer, fills the
   lowest ground to a level `z`; the share of the surface under `z` is `ocean_fraction`, the liquid sea (under its ice lid if it has one; none for a body that is ice
   through), and `land_fraction` the rest of the surface (ice that lies on land counts as land). The ice a frozen body wears is `ice_cover_fraction`, kept apart (GEN.1567: the
   classes, the weathering land and the sea of the deposits read the liquid sea, not "anything wet or frozen"). Earth's 2.7 km layer covers 0.71.
3. **State.** Under water's triple-point pressure the water at the surface has sublimated away (`dry`) when its loss at the Hertz-Knudsen rate over the star's age is more
   than the layer the body holds (`ice_retention.exposed_ice_stands`, GEN.2029: ice stands in a vacuum under about 140 K for a small body); above the
   boiling curve it is in the air (`vapor`). Below freezing, an ice lid grows to
   `ice_shell_thickness_km` from the body's internal heat; it seals the
   whole column (`ice`) or floats on an ocean (`ice-covered ocean`). The
   lid is ice (917 kg/m3) and is compared with the column by mass; its base
   melts at 273.15 K less 0.0074 K per bar of ice above it. A body whose
   surface water is under `BRINE_MAX_WATER_FRACTION` has its salts
   concentrated (GEN.1730): the water holds Earth's salt per planet mass or
   more, so it is saturated with rock salt, a halite-saturated sea with the
   water activity of that solution (`NACL_SATURATION_ACTIVITY`, 0.753) that
   melts at the sodium chloride eutectic (`NACL_EUTECTIC_K`, 252 K). Colder
   than that only the deliquescent salts hold the liquid: the base melts at the
   drawn eutectic of a perchlorate brine (`clathrate_brine.draw_brine`, 198 to
   236 K, GEN.762) and the brine ocean keeps that salt's water activity. A
   liquid surface whose ocean class is the chloride brine is a `brine seep`,
   not a `surface ocean` (GEN.908), when it is a perchlorate brine or under
   `SEA_MIN_DEPTH_KM` of liquid: a puddle whose salts fix its chemistry, often
   under no air at all. A halite sea deeper than that is a `surface ocean`.
4. **The compressed column and high-pressure ice (GEN.461).** The water over
   the covered area is integrated from the surface down with its density
   rising with the pressure (`water_layer.column`: 746 km deep at 11 GPa for
   a tenth of an Earth mass of water, not the 1047 km of a fixed 1000 kg/m3),
   and the pressure at its bottom is stored (`water_base_pressure_pa`). No
   liquid lies deeper than the liquidus of the bottom temperature (the melting
   curves of ice III, V and VI, recomputed from the Journaux splines); the
   rest of the column is ice VI or VII (`hp_ice_km`), and the ocean is
   ice-sealed: no contact with rock. The depths are the real, compressed
   kilometres, not water-equivalent.
5. **Ocean class** (section 5.4), by rule, first match: ice-sealed;
   chloride brine (surface water under 2e-5 of the mass, saturated with rock
   salt at 0.753 where it is liquid above 252 K, GEN.1730); acid sulfate
   (oxidized mantle and SO2 over 1 percent of SO2 + CO2); soda (reduced
   or intermediate mantle, CO2 over 10 kPa, ocean over 90 percent of the
   surface); neutral. Each draws its pH and water activity; the ocean's phosphate
   is `phosphorus_budget`'s (GEN.1367), made after the ground.
6. **Hycean** (section 5.5): a liquid surface ocean under air that is
   mostly hydrogen.

The ranges are design defaults, not fits.
"""

from planetgen.generation.build_record import record_of
import math

from planetgen import tuning
from planetgen.physics import aquifers, atmosphere, clathrate_brine, climate_branches, constants, gases, ice_retention, mantle_reservoirs, planet_type, runaway_history, saturation, unit_registry, water_layer
from planetgen.util import draw
from planetgen.util.random import log_uniform


HYDROSPHERE_FIELDS = (
    "water_mass_fraction", "hydrosphere", "ocean_fraction", "land_fraction", "ice_cover_fraction",
    "ocean_depth_km", "ice_shell_km", "hp_ice_km", "water_base_pressure_pa",
    "ocean_class", "ocean_ph", "water_activity", *aquifers.AQUIFER_FIELDS,
)
"""tuple: What `generate_hydrosphere` sets on a planet or moon, as stored in
`planets` and `moons` (the aquifer layer on a world with no liquid at its surface)."""

BRINE_SEEP = "brine seep"
"""str: The state of a liquid surface whose ocean is a chloride brine (GEN.908): a puddle of concentrated salt water that melts below
273 K under thin or no air, not a sea. It is a liquid surface (the ocean columns apply, and it holds water for a base), but the checks
that ask for a `surface ocean` (a sunlit sea for life, the plate tectonics of a wet world, an induction ocean) do not take it."""
HYDROSPHERE_STATES = ("dry", "vapor", "ice", "ice-covered ocean", "surface ocean", BRINE_SEEP, "hycean")
OCEAN_CLASSES = ("ice-sealed", "chloride brine", "acid sulfate", "soda", "neutral")

WATER_MELTING_K = aquifers.WATER_MELTING_K
FROZEN_OVER_ICE_SHARE = 0.9
"""float: GEN.2028 (a sea with open water is a sea): the share of the world the albedo law's ice must cover (`climate_branches.IceAlbedoLaw.ice_fraction`) before the sea counts as frozen over. Under it the sea has
open water (the glacial Earth was open at the equator with 30 to 45 percent ice; the waterbelt states of the 3D studies are open-sea worlds). One meaning of frozen for the sea, the ice, the rain and the oxygen. TODO's
ruling 12-10, option 1 of three (90 percent; the others were half and the mean at 273.15 K); tier educated guess from physics (the closing of the ice is not a sharp law), tweak L1."""


def frozen_over_below_k():
    """The mean temperature under which the albedo law's ice covers `FROZEN_OVER_ICE_SHARE` of the world (about 242 K for the law of the day): the sea is frozen over under it."""
    law = climate_branches.IceAlbedoLaw()
    return law.free_above_k - (law.free_above_k - law.covered_below_k) * FROZEN_OVER_ICE_SHARE ** (1.0 / law.exponent)
FROZEN_COVER_STATES = ("ice", "ice-covered ocean")
"""tuple: The hydrosphere states whose surface is ice (GEN.833: their cover is the water layer the body holds, `frozen_cover`)."""
LIQUID_WATER_DENSITY_KG_M3 = constants.LIQUID_WATER_DENSITY_KG_M3
ICE_DENSITY_KG_M3 = water_layer.ICE_LID_DENSITY_KG_M3
ICE_CONDUCTIVITY_A_W_M = 567.0
"""float: Water ice conducts heat as k = A / T (Turcotte and Schubert)."""
REFERENCE_PRESSURE_MPA = 0.1
"""float: The pressure (1 bar) at which `WATER_MELTING_K` is the melting point of ice Ih, MPa: the lid's weight lowers the melting point from here along the
ice Ih melting curve (`water_layer.ice_ih_melting_k`, [R4585]). GEN.1190 replaced the straight 0.0074 K per bar, which falls short of the curve past a few hundred bar."""

EARTH_OCEAN_FRACTION = 2.34e-4
MANTLE_WATER_EARTH = 5.8e-4
"""float: The water Earth's mantle holds now, as a mass fraction of the mantle (about 1.7 oceans in a mantle of 4.0e24 kg; Earth's total water 6.2e-4 of its mass is this
and the surface's 2.34e-4). [R0914] take it as their anchor and call it the dominant uncertainty; the draw is `MANTLE_WATER_EARTH_FACTOR` times it. Stand-in row HY7."""
MANTLE_WATER_EARTH_FACTOR = (0.3, 3.0)
"""tuple: The range the mantle water of Earth is drawn from, times `MANTLE_WATER_EARTH`, log-uniform (a factor of a few; Dai and Karato's one to two oceans bound the factor-10
extreme of [R0914]'s sensitivity test out). Stand-in row HY7."""
MANTLE_PRESSURE_EXPONENT = (1.0, 3.0)
"""tuple: The exponent of the seafloor pressure in the mantle's water uptake, `x = x_Earth (P / P_Earth)^phi`, drawn uniformly ([R0914] take 2 and find 1 to 3 moves the answer under a factor of 2). Stand-in row HY7."""
COVER_SNAP = 0.999
"""float: A cover this high is all of the surface: the last tenth of a percent of a Gaussian tail is a seamount, not an island."""
ISOSTATIC_BASIN_KM = 11.4
"""float: The deepest the mean ocean basin gets at Earth's gravity before the continents are covered, km (GEN.1573; [R0914]: continental crust
flows above 70 km / g thick, so a basin deeper than 11.4 km / g~ leaves no land). Stand-in row HY3."""
HYPSOMETRY = ((0.6, -4.5, 1.0), (0.4, 0.45, 0.9))
"""tuple: The surface of a rocky body as two Gaussians of height, each `(share of the area, mean height km, spread km)` at Earth's gravity: ocean crust and
continental crust ([R0914]: two levels, relief as 1 / g; Guimond et al.: continental crust is about 40 percent of Earth's surface).
The four heights and spreads are stand-ins tuned only so that Earth's 2.7 km water layer covers 0.71 of the surface (L2). Stand-in row HY2."""

BRINE_MAX_WATER_FRACTION = 2e-5
"""float: Surface water under this fraction of the planet's mass holds Earth's salt (8.2e-6 of the planet's mass, 4.9e19 kg in the ocean of 6e24 kg) at or over the saturation of rock salt
(26.4 percent of the solution by mass; Earth's 8.2e-6 x 0.736 / 0.264 = 2.3e-5), so its salts are concentrated (GEN.1730; stand-in row HY4). Stand-in tier T3, tweak level L0."""
NACL_SATURATION_ACTIVITY = 0.753
"""float: The water activity of a sodium chloride solution saturated at 25 C (753 per mille, the deliquescence humidity of the salt). A halite-saturated sea has this activity ([R5164] gives about 0.75 for the
brine of the gypsum-halite assemblage); a sea with a lower activity holds other salts (chlorides of calcium and magnesium, perchlorates) and has no sodium chloride equivalent. Registry row HY5, tier T1, tweak level L0."""
NACL_EUTECTIC_K = 251.85
"""float: The eutectic of the sodium chloride and water system, K (minus 21.3 C, [R4397]): the coldest a halite-saturated sea is liquid. Under it only the deliquescent salts
(`clathrate_brine.draw_brine`) hold a liquid. Registry row HY5, tier T1, tweak level L0."""
SEA_MIN_DEPTH_KM = 0.01
"""float: The least liquid depth of a halite-saturated sea that is a `surface ocean` and not a `brine seep`, km: ten metres, a shallow lake and not a puddle (GEN.1730). Stand-in row HY6, tier T9
(a needed output: the line between a lake the sea laws apply to and a seep they leave out), tweak level L3."""
ACID_SO2_SHARE = 0.01
SODA_MIN_CO2_KPA = 10.0
SODA_MIN_OCEAN_FRACTION = 0.9
HYCEAN_MIN_H2_SHARE = 0.5

OCEAN_CHEMISTRY = {
    "ice-sealed": ((3.0, 5.5), (0.99, 1.0)),
    "chloride brine": ((3.5, 6.5), (0.30, 0.65)),
    "acid sulfate": ((1.0, 4.5), (0.90, 0.98)),
    "soda": ((9.0, 11.5), (0.92, 0.99)),
    "neutral": ((6.5, 8.5), (0.97, 0.99)),
}
"""dict: Each class's `(pH range, water activity range)`, drawn uniformly
(section 5.4; neutral's water activity is 20 to 50 g/kg of salt)."""

ICY_MIN_WATER_FRACTION = 0.01
"""float: The water mass fraction from which a body's surface is ice (an icy body holds guest gases in the cages of its ice skin, `surface_air`)."""


def water_boiling_k(pressure_pa):
    """Water's boiling point at `pressure_pa`, from the one saturation function (`physics/saturation.py`), capped at its critical
    point: above that there is no liquid, only a supercritical fluid. Under the triple-point pressure it is the sublimation
    temperature, below the melting point."""
    if pressure_pa <= 0:
        return WATER_MELTING_K
    critical = gases.gas("H2O").critical_temperature_k
    if pressure_pa >= saturation.pressure_pa("H2O", critical - 1e-6):
        return critical
    low, high = 1.0, critical
    for _ in range(80):
        middle = 0.5 * (low + high)
        if saturation.pressure_pa("H2O", middle) < pressure_pa:
            low = middle
        else:
            high = middle
    return 0.5 * (low + high)


def ice_shell_thickness_km(flux_w_m2, top_temperature_k, base_temperature_k=WATER_MELTING_K):
    """The conducting lid: with k = A / T, Fourier's law integrates to
    D = (A / F) ln(T_base / T_top). 0 when the top is already at melting. The flux an icy body's shell conducts includes its own tide, which
    in turn depends on this thickness (`icy_tide`, GEN.960): the stored `internal + tidal` flux is the one in equilibrium with it."""
    if top_temperature_k >= base_temperature_k:
        return 0.0
    return ICE_CONDUCTIVITY_A_W_M / flux_w_m2 * math.log(base_temperature_k / top_temperature_k) / 1000.0


def pressure_melted_shell_km(flux_w_m2, top_temperature_k, gravity_m_s2, melting_k=WATER_MELTING_K):
    """`ice_shell_thickness_km` with the base melting point (`melting_k`: pure water's, or a brine's eutectic) lowered by the
    lid's own weight (fix 3 of section 5.3) along the ice Ih melting curve (`water_layer.ice_ih_melting_k`). The fall stops at the ice III triple point (`water_layer.ICE_IH_III_TRIPLE_K`, 251.165 K): under
    more pressure than that the base meets ice III, not a deeper Ih melt (GEN.1222: with no floor a thick lid of a cold, low-heat body pulled its own
    base under the surface temperature, the shell came out 0 and the body a liquid ocean at 25 K)."""
    base_k = melting_k
    floor_k = min(melting_k, water_layer.ICE_IH_III_TRIPLE_K)
    shell_km = ice_shell_thickness_km(flux_w_m2, top_temperature_k, base_k)
    for _ in range(3):
        lid_mpa = ICE_DENSITY_KG_M3 * gravity_m_s2 * shell_km * 1000.0 / 1e6
        fall_k = water_layer.ice_ih_melting_k(REFERENCE_PRESSURE_MPA) - water_layer.ice_ih_melting_k(REFERENCE_PRESSURE_MPA + lid_mpa)
        base_k = max(melting_k - fall_k, floor_k)
        shell_km = ice_shell_thickness_km(flux_w_m2, top_temperature_k, base_k)
    return shell_km


def water_layer_depth_km(mass_kg, radius_km, water_mass_fraction):
    """How deep `water_mass_fraction` of the body's mass would lie spread
    over its surface, at liquid water's density (ignores compression): the
    volume the hypsometry of `ocean_fraction` is about. The depth of the
    column itself, compressed, is `water_layer.column`'s."""
    area_m2 = 4 * math.pi * (radius_km * 1000.0) ** 2
    return water_mass_fraction * mass_kg / (LIQUID_WATER_DENSITY_KG_M3 * area_m2) / 1000.0


def _normal_cdf(x):
    return 0.5 * (1.0 + math.erf(x / math.sqrt(2.0)))


def _normal_pdf(x):
    return math.exp(-0.5 * x * x) / math.sqrt(2.0 * math.pi)


def _relief(layer_km, scale, deepen):
    """
    The surface of `HYPSOMETRY` at this gravity as `(share, mean height, spread)` rows in km, the relief times `scale`. With `deepen` (GEN.1573) the ocean
    crust sits as deep as the water needs: its mean depth is at least the layer spread over its share of the area, and at most `ISOSTATIC_BASIN_KM`
    times `scale`: the basins of a heavier ocean sink under its load and keep the continents dry, until the basin is as deep as the crust can hold.
    """
    rows = [(share, mean * scale, spread * scale) for share, mean, spread in HYPSOMETRY]
    if deepen:
        share, mean, spread = rows[0]
        rows[0] = (share, -min(max(-mean, layer_km / share), ISOSTATIC_BASIN_KM * scale), spread)
    return rows


def _filled_volume_km(level_km, relief):
    """The water per unit area, km, that fills the surface `relief` (`_relief`'s rows) to `level_km`: the mean of `max(0, level - height)`."""
    total = 0.0
    for share, mean, spread in relief:
        a = (level_km - mean) / spread
        total += share * ((level_km - mean) * _normal_cdf(a) + spread * _normal_pdf(a))
    return total


def relief_scale(gravity_m_s2, icy=False, radius_km=None):
    """
    How many times Earth's relief a body of `gravity_m_s2` has: 1 / g, at most 1 for `icy`, and (GEN.1951) no more than makes the deepest basin, or the highest ground, as far from the surface as the body's `radius_km` is (the relief of a small
    water-rich body used to scale as 1 / g to land and water columns deeper than the body). `None` for `radius_km` leaves it unbounded.
    """
    scale = constants.EARTH_GRAVITY / gravity_m_s2
    if icy:
        scale = min(scale, 1.0)
    if radius_km:
        extent_km = max(max(abs(mean) + 6.0 * spread for _share, mean, spread in HYPSOMETRY), ISOSTATIC_BASIN_KM)
        scale = min(scale, radius_km / extent_km)
    return scale


def ocean_fraction(layer_km, gravity_m_s2, icy=False, radius_km=None):
    """
    The share of the surface a global water layer of `layer_km` covers (GEN.1147): the level `z` at which the water fills the two-level surface of
    `HYPSOMETRY` (found by bisection, the volume rising with the level), and the share of the surface under `z`. The relief is scaled as 1 / g.
    The ocean crust sinks under the water it carries (GEN.1573, isostasy, [R0914: Eq. 10]): its mean depth is the layer over its share of the area
    where that is deeper than Earth's, so a heavier ocean does not flood the continents until its basins are `ISOSTATIC_BASIN_KM / g~` deep; the water
    beyond that fills the continents ([R0914]'s waterworld: no land left). Earth's 2.7 km layer is untouched: its basins are already as deep as
    that layer needs.
    For `icy` (GEN.833) it is at most Earth's: observed icy relief is a few to 20 km on bodies of any gravity (Enceladus, Callisto, Iapetus), ice
    being strength-limited, so it does not grow as 1 / g below Earth's, and the basins do not sink (ice is not an isostatic load).
    """
    if layer_km <= 0 or gravity_m_s2 <= 0:
        return 0.0
    scale = relief_scale(gravity_m_s2, icy, radius_km)
    relief = _relief(layer_km, scale, deepen=not icy)
    low = min(mean - 6.0 * spread for _share, mean, spread in relief)
    high = max(mean + 6.0 * spread for _share, mean, spread in relief) + layer_km
    if _filled_volume_km(high, relief) <= layer_km:
        return 1.0
    for _ in range(60):
        middle = 0.5 * (low + high)
        if _filled_volume_km(middle, relief) < layer_km:
            low = middle
        else:
            high = middle
    level = 0.5 * (low + high)
    covered = sum(share * _normal_cdf((level - mean) / spread) for share, mean, spread in relief)
    return 1.0 if covered >= COVER_SNAP else covered


ICE_CAPPED_MIN_COVER = 0.25
"""float: The share of its surface that ice (sea ice and land ice together) covers, above which a body is called ice-capped (GEN.1572, [CC18, T6, L0]): a design edge from the water-land research (reports/water-land-split-h-m-o-2026-11-12.md section 4),
Boss approved. It changes no class letter and no liquid cover; the flag is derived (`ice_capped`), not stored. On the ramp of `climate_branches` (CC16) the edge falls at a mean surface temperature of about 264 K."""
ICE_CAPPED_STATES = ("surface ocean", "brine seep", "hycean", "ice-covered ocean", "ice")
"""tuple: The hydrospheres of a body that has surface water for ice to form from: the ones that can be ice-capped. A `dry` or `vapor` body holds none at its surface, and a giant has no hydrosphere."""


def ice_cover_share(hydrosphere, ice_cover_fraction, surface_temperature_k):
    """
    The share of its surface a body's ice covers (GEN.1572): the larger of the ice the hydrosphere stored (`ice_cover_fraction`: an ice lid, or a body that is ice through) and the ice, sea ice and land ice together, that
    the body's own albedo law puts on a world of its mean surface temperature (`climate_branches.IceAlbedoLaw.ice_fraction`, the share GEN.1697 takes off the weathering land). 0 for a body with no surface water.
    """
    if hydrosphere not in ICE_CAPPED_STATES or surface_temperature_k is None:
        return 0.0
    return max(ice_cover_fraction or 0.0, climate_branches.IceAlbedoLaw().ice_fraction(surface_temperature_k))


def ice_capped(hydrosphere, ice_cover_fraction, surface_temperature_k):
    """Whether ice covers more than `ICE_CAPPED_MIN_COVER` of a body's surface (GEN.1572, `ice_cover_share`). Derived from stored values and shown by the sheet and the pages; it changes nothing the generator makes."""
    return ice_cover_share(hydrosphere, ice_cover_fraction, surface_temperature_k) > ICE_CAPPED_MIN_COVER


def water_cover(body):
    """The share of the surface the water covers, liquid or frozen (GEN.1567: `ocean_fraction`, the liquid sea, and `ice_cover_fraction`, the ice, the larger of the two since an ice lid lies over its sea): for the
    readers that ask whether a surface is wet at all."""
    return min(1.0, max(getattr(body, "ocean_fraction", None) or 0.0, getattr(body, "ice_cover_fraction", None) or 0.0))


def frozen_cover(body, gravity_m_s2):
    """
    The share of its surface the water of a frozen body covers as ice (GEN.833): the cover (`ocean_fraction`'s law) of the layer all of the body's
    water makes at ice's density. The surface water (`draw_surface_water`, what the mantle leaves) is the reservoir of a liquid ocean;
    a frozen body holds its water as ice through its outer layers, so the ice that covers it is the water it holds, not the part
    a liquid ocean would have had. A small moon with a thick ice shell is covered (`ocean_fraction`'s `icy` relief).
    """
    area_m2 = 4 * math.pi * (body.radius * 1000.0) ** 2
    layer_km = (body.water_mass_fraction or 0.0) * body.mass / (ICE_DENSITY_KG_M3 * area_m2) / 1000.0
    return ocean_fraction(layer_km, gravity_m_s2, icy=True, radius_km=body.radius)


def mantle_max_water_fraction(mass_kg, radius_m, rock_fraction):
    """The most water, as a mass fraction of the body, its mantle stores (GEN.1365, `mantle_reservoirs.water_capacity_fraction`): the minerals of
    each zone of the mantle hold what they can. A body with no rock stores none."""
    if rock_fraction <= 0.0:
        return 0.0
    return mantle_reservoirs.water_capacity_fraction(mass_kg, radius_m, min(rock_fraction, 1.0))


def seafloor_pressure_ratio(surface_fraction, mass_kg, radius_m):
    """The pressure a surface ocean of `surface_fraction` of a body's mass puts on its sea floor, in Earth's (the weight of the water over the body's area,
    `g * surface_fraction * mass / area`, over the same for Earth's 2.34e-4 of its mass)."""
    def load(fraction, mass, radius):
        return constants.G * mass * fraction * mass / (radius ** 2 * 4.0 * math.pi * radius ** 2)
    return load(surface_fraction, mass_kg, radius_m) / load(EARTH_OCEAN_FRACTION, constants.EARTH_MASS_TO_KG, constants.EARTH_RADIUS_KM * 1000.0)


def mantle_water_fraction(surface_fraction, mass_kg, radius_m, rock_fraction, exponent, earth_fraction):
    """The water a mantle keeps under a surface ocean of `surface_fraction` of the body's mass, as a mass fraction of the body (GEN.1574, [R0914: Eq. 18]): the
    uptake of a mantle rises with the seafloor pressure, `x = x_Earth (P / P_Earth)^phi` of the mantle (`exponent` phi, `earth_fraction` x_Earth), the mantle being the body's
    rock; never more than its minerals hold (`mantle_max_water_fraction`)."""
    if rock_fraction <= 0.0 or surface_fraction <= 0.0:
        return 0.0
    ratio = seafloor_pressure_ratio(surface_fraction, mass_kg, radius_m)
    return min(earth_fraction * ratio ** exponent * min(rock_fraction, 1.0), mantle_max_water_fraction(mass_kg, radius_m, rock_fraction))


SURFACE_SOLVE_STEPS = 80
"""int: The halvings of the search for the surface water of a body (the bracket is 0 to its total water, so the answer is good to 1e-24 of it). [Iteration count, GEN.1574; not a tuned value.]"""


def surface_water_fraction(water_mass_fraction, mass_kg, radius_m, rock_fraction, rng=draw):
    """
    Rule 1 (GEN.1574): what the mantle leaves at the surface of a body of `mass_kg`, `radius_m` and `rock_fraction`. The water is shared between the surface and the mantle
    in the steady state of [R0914]: the mantle takes up more the harder the sea floor is pressed (`mantle_water_fraction`), so a body that has more water at the surface has the
    mantle hold more of it, and one whose gravity is higher presses harder. The two things that are not known are drawn: the exponent phi (`MANTLE_PRESSURE_EXPONENT`) and
    the water Earth's mantle holds (`MANTLE_WATER_EARTH_FACTOR`), both from `rng` and always, so the stream does not move with the body. The surface water is the root of
    `surface + mantle = total` (the sum rises with the surface water), found by halving.
    """
    exponent = rng.uniform(*MANTLE_PRESSURE_EXPONENT)
    earth_fraction = MANTLE_WATER_EARTH * log_uniform(*MANTLE_WATER_EARTH_FACTOR, rng=rng)
    total = max(water_mass_fraction, 0.0)
    low, high = 0.0, total
    for _ in range(SURFACE_SOLVE_STEPS):
        middle = 0.5 * (low + high)
        if middle + mantle_water_fraction(middle, mass_kg, radius_m, rock_fraction, exponent, earth_fraction) < total:
            low = middle
        else:
            high = middle
    return 0.5 * (low + high)


def salts_concentrated(surface_fraction):
    """Whether so little water lies at the surface that it holds Earth's salt at or over the saturation of rock salt, so its salts fix its chemistry (rules 3 and 5; GEN.1730)."""
    return surface_fraction < BRINE_MAX_WATER_FRACTION


def halite_sea(surface_fraction, temperature_k):
    """Whether a sea of `surface_fraction` of the planet's mass at `temperature_k` is saturated with rock salt and liquid at that temperature (GEN.1730): concentrated salts, warmer than the sodium chloride eutectic."""
    return salts_concentrated(surface_fraction) and temperature_k >= NACL_EUTECTIC_K


def ocean_class(body, hp_ice_km, surface_fraction, covered):
    """Rule 5's class for a liquid ocean."""
    if hp_ice_km > 0:
        return "ice-sealed"
    if salts_concentrated(surface_fraction):
        return "chloride brine"
    so2 = atmosphere.partial_kpa(body, "so2")
    co2 = atmosphere.partial_kpa(body, "co2")
    redox = getattr(body, "mantle_redox", None)
    if redox == "oxidized" and so2 > ACID_SO2_SHARE * (so2 + co2):
        return "acid sulfate"
    if redox in ("reduced", "intermediate") and co2 > SODA_MIN_CO2_KPA and covered > SODA_MIN_OCEAN_FRACTION:
        return "soda"
    return "neutral"


def _clear(body):
    """Clears what the hydrosphere sets; the water mass fraction is the bulk composition's (`bulk_draw`) and stays."""
    for field in HYDROSPHERE_FIELDS:
        if field != "water_mass_fraction":
            setattr(body, field, None)


def water_loss_kg(body):
    """The water escape has stripped from a body, kg (GEN.639; `runaway_history.loss_kg`; no draws)."""
    return runaway_history.loss_kg(getattr(body, "star", None), record_of(body).star_distance_au, body.mass, body.radius, locked=runaway_history.body_locked(body))


def draw_surface_water(body):
    """
    The water mass fraction at the surface of a rocky body: what its mantle leaves of the bulk water (rule 1: the mantle's pressure law, GEN.1574, with two seeded draws), less what escape has stripped (GEN.639), plus the part of the mantle's that volcanism returns. Drawn before the
    air (`planets.calculate_atmospheric_conditions`): the ocean is the reservoir the air's water vapor stands in contact with, and the
    carbonate cycle needs it, so the air and the ocean are solved together.

    Raises:
        ValueError: The body has no water mass fraction (its bulk composition is drawn first).
    """
    w = body.water_mass_fraction
    if w is None:
        raise ValueError("the body has no water mass fraction: its bulk composition is drawn first")
    surface_w = surface_water_fraction(w, body.mass, body.radius * 1000.0, body.rock_mass_fraction or 0.0)
    if getattr(body, "build", None) is not None:
        body.build.first_surface_w = surface_w      # GEN.2014: the air's history starts from the water the mantle first left
    trace = []
    lost_kg = runaway_history.loss_kg(getattr(body, "star", None), record_of(body).star_distance_au, body.mass, body.radius, trace=trace, locked=runaway_history.body_locked(body))
    if lost_kg:  # GEN.639: escape strips the air and the oceans, and volcanism later returns part of the mantle's water
        potential = lost_kg / body.mass
        lost = min(surface_w, potential)
        mantle = w - surface_w  # volcanism returns part of the mantle's water, never more than was lost
        returned = min(lost, tuning.MANTLE_OUTGAS_SHARE * mantle)
        if runaway_history.still_running(trace):      # GEN.2013: a body still past its limit at its age goes on losing what comes up: the escape left after the first water is gone strips the return too
            returned -= min(returned, potential - lost)
        surface_w = surface_w - lost + returned
    return surface_w


def ocean_cover(body, surface_w):
    """The share of the surface a body's surface water (mass fraction `surface_w`) would cover (rule 1 and 2: `ocean_fraction` of the
    layer it makes)."""
    return ocean_fraction(water_layer_depth_km(body.mass, body.radius, surface_w), (body.gravity or 0.0) * constants.EARTH_GRAVITY, radius_km=body.radius)


def generate_hydrosphere(body, internal_flux_w_m2, surface_w):
    """Sets `HYDROSPHERE_FIELDS` on a planet or moon from its class, mass,
    radius, surface temperature (K), pressure (Pa) and gases. Any ice lid
    grows to match `internal_flux_w_m2` (plus the body's tide, `tidal_flux_w_m2`, set with the heat model by
    `interior_heat.update_heat`, GEN.737), and a world with no liquid at its surface may hold
    water underground (`aquifers`, GEN.654). `surface_w` is the surface water mass
    fraction (`draw_surface_water`). Call after its atmosphere."""
    _clear(body)
    if not planet_type.has_ground(body):      # a giant, or a planet under a deep envelope (GEN.1334), has no surface to hold water
        return
    _generate_surface(body, internal_flux_w_m2, surface_w)
    aquifers.generate(body, surface_w, internal_flux_w_m2)


def _all_vapor(body, water_kg, temperature_k, gravity_m_s2):
    """
    Whether the surface water would all stand as vapor in the air at `temperature_k` (GEN.1773): the pressure the whole of it makes (its weight over the area) is under water's
    saturation pressure there, so the air cannot be saturated and no liquid stays at the surface. Under a thick air an ocean does not boil (`water_boiling_k` reads the total
    pressure), yet a body past its runaway limit with a little water settles warm with all of it in the air; the air's own fixed point says the same (`surface_air.Air.ocean_present`),
    so the hydrosphere agrees with it. A body at or past water's critical point has no liquid and no saturation curve, and is left to `water_boiling_k`.
    """
    if temperature_k >= gases.gas("H2O").critical_temperature_k or not gravity_m_s2:
        return False
    area_m2 = 4.0 * math.pi * (body.radius * 1000.0) ** 2
    return water_kg * gravity_m_s2 / area_m2 < saturation.pressure_pa("H2O", temperature_k)


def _surface_ice_stands(body, surface_w, temperature_k):
    """
    Whether the water that lies at the surface of a body with no air to hold its vapor (GEN.2029) is still there after the star's age: the Hertz-Knudsen loss of ice at `temperature_k` over the age against the
    mass per area of the water layer (`surface_w` of the body's mass over its area, `ice_retention.exposed_ice_stands`). Ice the body holds under dry regolith is the other law (`ice_retention.retain`) and is not read here.
    """
    age_gy = getattr(getattr(body, "star", None), "age", None) or tuning.ROGUE_EARTH_REFERENCE_AGE_GY
    column = surface_w * body.mass / (4.0 * math.pi * (body.radius * 1000.0) ** 2)
    return ice_retention.exposed_ice_stands("H2O", temperature_k, column, age_gy * 1.0e9 * constants.SECONDS_PER_YEAR)


def _generate_surface(body, internal_flux_w_m2, surface_w):
    """The surface part of `generate_hydrosphere`: the ocean, its ice and its chemistry; returns `surface_w`."""
    w = body.water_mass_fraction
    gravity = (body.gravity or 0.0) * constants.EARTH_GRAVITY
    layer_km = water_layer_depth_km(body.mass, body.radius, surface_w)
    covered = ocean_fraction(layer_km, gravity, radius_km=body.radius)
    body.ocean_fraction = covered
    body.land_fraction = 1.0 - covered
    body.ice_cover_fraction = 0.0
    temperature = body.surface_temperature or 0.0
    pressure = body.atmospheric_pressure or 0.0
    if not covered:
        body.hydrosphere = "dry"
        return surface_w

    if pressure < saturation.WATER_TRIPLE_POINT_PA and temperature > 0.0 and not _surface_ice_stands(body, surface_w, temperature):
        body.hydrosphere = "dry"
        body.ocean_fraction, body.land_fraction = 0.0, 1.0
        return surface_w
    water_kg = surface_w * body.mass
    salt = None
    if temperature >= WATER_MELTING_K or (temperature >= frozen_over_below_k() and not (halite_sea(surface_w, temperature) or salts_concentrated(surface_w))):      # GEN.2028: the sea has open water until the albedo law's ice has closed over it (the open part is at the melting point at least)
        if temperature >= water_boiling_k(pressure) or _all_vapor(body, water_kg, temperature, gravity):
            body.hydrosphere = "vapor"
            body.ocean_fraction, body.land_fraction = 0.0, 1.0
            return surface_w
        column = water_layer.column(body.mass, body.radius, water_kg, covered=covered, bottom_temperature_k=max(temperature, WATER_MELTING_K),
                                    pressure_pa=pressure)
        h2 = atmosphere.partial_kpa(body, "h2")
        state = "hycean" if h2 > HYCEAN_MIN_H2_SHARE * pressure / 1000.0 else "surface ocean"
        if not column.liquid_km:    # GEN.1222: under the pressure of a thick air the warm water is high-pressure ice all the way, not an ocean
            state = "ice"
    else:
        flux = internal_flux_w_m2 + (getattr(body, "tidal_flux_w_m2", None) or 0.0)  # GEN.737: the tide stored with the heat model (GEN.700: the heat an ice-covered ocean's life can use)
        melting_k = WATER_MELTING_K
        if halite_sea(surface_w, temperature):
            melting_k = NACL_EUTECTIC_K     # GEN.1730: saturated with rock salt, the ice melts at its eutectic
        elif salts_concentrated(surface_w):
            salt, melting_k = clathrate_brine.draw_brine()  # GEN.762: colder than that only the deliquescent salts hold a liquid, and the ice melts at their eutectic
        shell = pressure_melted_shell_km(max(flux, 1e-6), max(temperature, 1.0), gravity, melting_k)
        column = water_layer.column(body.mass, body.radius, water_kg, covered=covered, shell_km=shell,
                                    bottom_temperature_k=melting_k, pressure_pa=pressure)
        if not column.liquid_km:
            state = "ice"
        else:  # a brine warmer than its eutectic is liquid at the surface (GEN.762): no lid to cover it
            state = "ice-covered ocean" if column.ice_shell_km else "surface ocean"
    shell_km, liquid_km, hp_km = column.ice_shell_km, column.liquid_km or None, column.hp_ice_km
    if state == "ice" and not shell_km:     # GEN.1222: water that is high-pressure ice all the way (no lid over a liquid): the ice is the shell
        shell_km = hp_km
    body.hydrosphere = state
    if state in FROZEN_COVER_STATES:    # GEN.833: the ice covers what the water the body holds makes, not the toy ocean cover
        body.ice_cover_fraction = max(covered, frozen_cover(body, gravity))
        if state == "ice":              # GEN.1567: ice through and through has no liquid sea; the ice lies on land, which stays land for the weathering
            body.ocean_fraction, body.land_fraction = 0.0, 1.0
    body.ice_shell_km = shell_km or None
    body.hp_ice_km = hp_km or None
    body.ocean_depth_km = liquid_km
    body.water_base_pressure_pa = column.base_pressure_pa
    if not liquid_km:
        return surface_w
    kind = ocean_class(body, hp_km, surface_w, covered)
    halite = kind == "chloride brine" and halite_sea(surface_w, temperature)
    if kind == "chloride brine" and state == "surface ocean" and not (halite and liquid_km >= SEA_MIN_DEPTH_KM):
        body.hydrosphere = BRINE_SEEP
    (ph_lo, ph_hi), (aw_lo, aw_hi) = OCEAN_CHEMISTRY[kind]
    body.ocean_class = kind
    body.ocean_ph = draw.uniform(ph_lo, ph_hi)
    body.water_activity = draw.uniform(aw_lo, aw_hi)
    if halite:
        body.water_activity = NACL_SATURATION_ACTIVITY  # GEN.1730: the activity of the saturated solution, not a draw
    elif kind == "chloride brine" and salt is not None and clathrate_brine.water_activity(salt) is not None:
        body.water_activity = clathrate_brine.water_activity(salt)  # GEN.762: the drawn salt's own figure
    return surface_w
