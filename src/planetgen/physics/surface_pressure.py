# planetgen/physics/surface_pressure.py

"""
How much gas a rocky body has delivered to its surface and kept there (GEN.726; docs/design/composition/surface-pressure-supply-law.md)
=============================================================================================================================

The pressure of a hydrostatic air is its mass over the area, `P = g M_air / (4 pi R^2)`. This module is the mass: the element
budget of the mantle (`mixture_rocky.rocky_inventory`, per 100 g of mantle), the share of it that the body's age has brought to the
surface, and the sinks that take gas back.

* *Degassing.* The share of an element at the surface is `eps_e * (1 - exp(-Theta))` with `Theta = E_release / (M_mantle e_proc)`:
  the mantle processed through melting follows the heat the interior has carried out (`interior_heat.Heat.released_j`), the picture
  of [R4413]. `eps_e` is the share the melt cannot hold dissolved (1 for CO2, N2 and argon; water is
  drawn). `PROCESSING_ENERGY_J_PER_KG` is the one calibrated number: it makes an Earth twin of the interior model give the surface
  carbon of the Earth (1e22 mol), and Venus (about the same carbon in its air) is the check.
* *Carbonate-silicate cycle.* With liquid water at the surface, silicate weathering and volcanic outgassing balance
  [R4596]; the land law of [R2628] with the limits of [R1660] and the seafloor sink (`continental_weathering`, GEN.1713) gives the
  CO2 pressure of the balance, and `balance_root_bar` finds it for every sink. The temperature depends on the pressure through the
  greenhouse, so the caller passes it as a function.
* *Ocean.* Water vapor is capped by the saturation pressure and sulfur gases are taken up by an ocean; both are the callers' (they
  have the temperature).

* *Impacts.* The late accretion delivers and erodes gas before the degassing has done much (`impact_history`, GEN.739); `impact_inventory`
  turns its balance into the same element budget and the caller adds it (`surface_air` adds the carbon and the nitrogen, GEN.819).

Escape is not subtracted: the retention rows (`d1` to `d5`) and the Jeans filter of `mixture_escape` own it.

Every number that is not read from a source is a design constant with its source tier and tweak level in
`docs/design/research/gap-filling-plan.md` (GEN.725 rule).
"""

import math

from planetgen.physics import impact_history
from planetgen.physics.mixture_base import bracket

# --- degassing --------------------------------------------------------------------------------------------------------------

EARTH_DEGASSED_SHARE = 0.36
"""float: The share of the Ortenzi CO2 inventory (log-middle 0.032 weight percent of a 4.0e24 kg mantle) that the surface carbon of the
Earth, 1e22 mol or 4.6e20 kg of CO2, is. An Earth twin of the interior model is made to reach it (`THETA_EARTH`)."""

THETA_EARTH = -math.log(1.0 - EARTH_DEGASSED_SHARE)
"""float: `Theta` of the Earth twin."""

PROCESSING_ENERGY_J_PER_KG = 9.72e6
"""float: Heat released per kilogram of mantle for one e-folding of the undegassed share: the Earth twin of the interior model (mid rheology,
4.568 Gy) releases 4.34e6 J per kilogram of its mantle, which is `THETA_EARTH` of this (calibrated, tier 5, tweak level 1; it was 9.17e6 against 4.09e6
before the mantle's ceiling became its liquidus, GEN.735, which lowers the heat the young Earth twin released, then 7.81e6 against 3.49e6, and is 9.72e6 against 4.34e6 now that the
mantle's melting curves are the peridotite solidus and a liquidus above it, GEN.1937, which holds the young mantle hotter)."""

DEGAS_EFFICIENCY = {"C": 1.0, "Ar": 1.0, "S": 0.5}
"""dict: The share of an element the melt cannot hold dissolved. CO2 is far less soluble than water in basalt (Tosi et al.
2017); sulfur stays partly in the melt as sulfide (a stand-in, tier 6). Nitrogen is drawn (`DEGAS_EFFICIENCY_N`, GEN.1584)."""

DEGAS_EFFICIENCY_N = (0.3, 0.55, "log")
"""tuple: The same for nitrogen, drawn (GEN.1584). [R2171] (their Table 4) keep 4 of 21 to 35 x 1e18 kg of the bulk silicate Earth's nitrogen in the air, 11 to 19
percent, where the carbon-calibrated degassed share of the Earth twin is 36 percent: 0.31 to 0.53. Stand-in 6.281 NB3 (tier T5, tweak level L1, a published ratio of two published numbers)."""

DEGAS_EFFICIENCY_H = (0.05, 0.5, "log")
"""tuple: The same for hydrogen, drawn: water is highly soluble and the magma ocean retains much of it ([R4413]; Bower et al.
2022; [R2923]: up to 90 percent of the water in the mantle). Stand-in, tier 6 (a marginal educated guess)."""

DEGAS_EFFICIENCY_HALOGEN = (0.05, 0.5, "log")
"""tuple: The same for chlorine and fluorine, drawn for each: both dissolve in a silicate melt far better than carbon dioxide does and leave it
with the water (GEN.524 part 2). Stand-in, tier 6 (a marginal educated guess, the bracket of hydrogen's)."""

# --- the carbonate-silicate cycle -------------------------------------------------------------------------------------------

OUTGASSING_EXPONENT = (1.0, 2.0, "uniform")
"""tuple: The exponent of the heat flow in the volcanic outgassing flux ([R2628: Table 1])."""

LAND_FRACTION_EARTH = 0.29
"""float: The land share of the Earth's surface, the reference of the weathering law."""

OCEAN_COVER_EARTH = 0.55
"""float: The ocean cover above which a larger sea adds no rain to the land (GEN.1403, `weathering_land_share`): the cover the generator itself makes for the Earth's own ocean mass (0.55 of the surface, 0.38 to 0.65 over 24
trials of the Earth analog; the Earth's measured 0.71 is not what the generator's basins give that much water), so an Earth-sized sea waters all the land of a body that has it (GEN.1830, Boss's yes of 3:24 PM EST 11-22 on the
GEN.1829 report: with 0.71 an exact Earth copy had 0.55 / 0.71 of its land wet and ran 5 K warm). [Stand-in 6.309 WW2, tier T6 educated guess from physics, tweak L1: inside its range of 0.5 to 0.8.]"""

CO2_MODERN_BAR = 288e-6
"""float: The preindustrial CO2 pressure of the Earth [R2628]."""

TS_MODERN_K = 289.0
"""float: The preindustrial surface temperature of the Earth [R2628]."""

HEAT_FLUX_EARTH_W_M2 = 0.0614
"""float: The heat flow of the Earth twin in the interior model (a mid draw of the rheology): the one Earth heat-flow reference of the generator (GEN.1636). It scales the volcanic outgassing flux, the heat a life
supply stands for (`life_supply.heat_share`) and the heat the hydrothermal ores scale from (`hydrothermal_deposits`), so a body that is the model's Earth twin has a share of 1 in all three. It is under the Earth's
measured 0.087 to 0.09 W/m2 because the stagnant lid loses heat less freely than a mobile one (`interior_heat`): a modeled body is read against the model's own Earth, not against the measurement (registry AM33)."""

MIN_PCO2_BAR = 1e-12
"""float: The floor of the balance's CO2 pressure (a world whose weathering takes all it is given)."""

EARTH_NET_BURIAL_SHARE = 3.0 / 6.6
"""float: The share of Earth's volcanic CO2 that its living biosphere buries for good: the net organic sink at the oxygen balance, `R`, 3 Tmol of carbon a year ([R5300: Table 1]), over the modern outgassing, 6.6 Tmol a year
([R2489], registry AM60). The weathering law is levelled so that the modern Earth balances at its own pressure **with** this sink (registry AM110), so a world with no life needs the weathering of `1 / (1 - EARTH_NET_BURIAL_SHARE)`
(1.83 times) the modern value to balance its volcanoes (GEN.1821 option 2, the Boss's choice of 3:25 PM EST 11-22). [Stand-in 6.322 CB1, tier T1 arithmetic of two registered numbers, tweak L0.]"""

LIFELESS_WEATHERING_SHARE = 1.0 - EARTH_NET_BURIAL_SHARE
"""float: What of the weathering law's modern rate a carbon sink keeps in the balance, the rest being the biosphere's burial (`burial_rate`): 1 minus `EARTH_NET_BURIAL_SHARE`."""

BURIAL_FLOOR_BAR = 5.0e-6
"""float: The CO2 pressure, bar, under which life buries no more carbon: 0.5 Pa, the floor of the producers (`life_classes.json` class 1a `co2_partial_pa`, freshwater algae fix carbon above compensation points of 0.2 to
41.5 ppm [R5241], cyanobacteria with a carbon-concentrating mechanism from 20 ppm [R5240])."""

BURIAL_FULL_FACTOR = 10.0
"""float: The CO2 pressure at which the burial is whole is this many times `BURIAL_FLOOR_BAR` (5 Pa): between the two the burial rises in a line, so the air is never drained under the floor by the life that needs it.
[Stand-in 6.322 CB2, tier T7 educated guess from inferred physics, tweak L1.]"""


def burial_rate(burial, p_bar):
    """
    The organic carbon a biosphere buries, in units of the modern outgassing, in an air of `p_bar` of CO2: `burial` (`b`, the biosphere's net sink over Earth's outgassing per area) at 5 Pa or more of CO2, falling in a line to nothing at the
    0.5 Pa floor of the producers (`BURIAL_FLOOR_BAR`). Rises with the pressure like every sink of the balance. 0 for a world with no burial.
    """
    if burial <= 0.0:
        return 0.0
    full = BURIAL_FLOOR_BAR * BURIAL_FULL_FACTOR
    return burial * min(max((p_bar - BURIAL_FLOOR_BAR) / (full - BURIAL_FLOOR_BAR), 0.0), 1.0)


LIQUID_WATER_K = (273.15, 647.0)
"""tuple: The surface temperatures between which an ocean can exist (freezing point and critical point of water)."""


LAND_INSENSITIVE_MIN = 0.1
"""float: The land share of the surface under which the rain on the land no longer rises as the land shrinks (GEN.2099, `weathering_land_share`): above it a world's continental weathering does not depend on how much land it has [R0009], below it a thinner land
weathers in proportion. (stand-in, tier T6, tweak L1: the paper's range of land fractions is not read here; a tenth of the surface keeps the law linear for the specks of land of a waterworld.)"""


def weathering_land_share(land_fraction, ocean_cover):
    """
    The share of the surface the continental weathering counts as (GEN.2099), in the units of `continental_weathering.pco2_bar`'s land argument, Earth's `LAND_FRACTION_EARTH` for a world as wet as Earth: the wet share of the sea
    (`min(1, ocean_cover / OCEAN_COVER_EARTH)`) times Earth's land, whatever the land share, because less land is rained on harder [R0009: the weathering of a world is nearly insensitive to its land fraction; the seafloor term of the law is
    the other half of the paper's two-term law]. Under `LAND_INSENSITIVE_MIN` of land it falls in proportion; no land weathers nothing; no sea waters none.
    """
    if land_fraction <= 0.0 or ocean_cover <= 0.0:
        return 0.0
    return LAND_FRACTION_EARTH * min(1.0, ocean_cover / OCEAN_COVER_EARTH) * min(1.0, land_fraction / LAND_INSENSITIVE_MIN)


def degassed_share(released_j, mantle_kg):
    """`1 - exp(-Theta)`, the share of an easily degassed element at the surface after the interior has released `released_j` J."""
    if mantle_kg <= 0.0 or released_j <= 0.0:
        return 0.0
    return -math.expm1(-released_j / (mantle_kg * PROCESSING_ENERGY_J_PER_KG))


def draw_efficiencies(constants):
    """`{element: eps}` with the hydrogen share drawn (and recorded in `constants`)."""
    return {**DEGAS_EFFICIENCY, "H": bracket(constants, "degas_efficiency_h", DEGAS_EFFICIENCY_H),
            "N": bracket(constants, "degas_efficiency_n", DEGAS_EFFICIENCY_N),
            "Cl": bracket(constants, "degas_efficiency_cl", DEGAS_EFFICIENCY_HALOGEN),
            "F": bracket(constants, "degas_efficiency_f", DEGAS_EFFICIENCY_HALOGEN)}


def impact_inventory(balance, mantle_kg):
    """
    The element budget the late accretion left at the surface (GEN.739): the air and the part held in the ground, ocean or ice of
    `impact_history.veneer_balance`, in moles of atoms per 100 g of mantle like the budget the degassed share of `degassed_share` of the mantle's inventory gives, to be added to it. Gas the impactors
    brought is already at the surface, so no degassed share applies; the sinks that follow do.

    Args:
        balance (dict): The result of `impact_history.veneer_balance`.
        mantle_kg (float): The mantle's mass.

    Returns:
        dict: `{"H", "C", "N"}` moles of atoms per 100 g of mantle.
    """
    if mantle_kg <= 0.0:
        return {"H": 0.0, "C": 0.0, "N": 0.0}
    held = {species: balance["air_kg"][species] + balance["kept_kg"][species] for species in impact_history.SPECIES}
    moles = {species: kg * 1000.0 / impact_history.MOLAR_MASS[species] for species, kg in held.items()}
    per_100_g = 0.1 / mantle_kg
    return {"H": 2.0 * moles["H2O"] * per_100_g, "C": moles["CO2"] * per_100_g, "N": 2.0 * moles["N2"] * per_100_g}


def pressure_pa(air_mass_kg, gravity_m_s2, radius_m):
    """The surface pressure of an air of `air_mass_kg`: `g M / (4 pi R^2)`."""
    return gravity_m_s2 * air_mass_kg / (4.0 * math.pi * radius_m ** 2)


def air_mass_kg(pressure_pa_, gravity_m_s2, radius_m):
    """The mass of the air that makes `pressure_pa_` (the inverse of `pressure_pa`)."""
    return pressure_pa_ * 4.0 * math.pi * radius_m ** 2 / gravity_m_s2


def balance_root_bar(supply_bar, excess):
    """
    The CO2 pressure at which a sink takes as much as the volcanoes give (the stable root), for every sink of the carbonate cycle.

    Args:
        supply_bar (float): The CO2 the volcanoes have delivered, as a pressure: all of it if the sink cannot keep up.
        excess (callable): `excess(p_bar)`, the sink's rate minus the outgassing, in units of the modern outgassing; it rises with the pressure
            (the surface temperature is held, so every sink rises with the CO2 in the air, or stays level).

    Returns:
        float: The CO2 pressure, bar: at most `supply_bar`; the floor `MIN_PCO2_BAR` when the sink takes everything even at the floor.
    """
    if supply_bar <= MIN_PCO2_BAR:
        return max(supply_bar, 0.0)
    if excess(supply_bar) <= 0.0:
        return supply_bar
    if excess(MIN_PCO2_BAR) >= 0.0:
        return MIN_PCO2_BAR
    low, high = math.log(MIN_PCO2_BAR), math.log(supply_bar)
    for _ in range(80):
        middle = 0.5 * (low + high)
        if excess(math.exp(middle)) > 0.0:
            high = middle
        else:
            low = middle
        if high - low < 1e-9:
            break
    return math.exp(0.5 * (low + high))
