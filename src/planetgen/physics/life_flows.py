# planetgen/physics/life_flows.py

"""
Life flows: does a world's carbon, nitrogen, sulfur, iron and charge close, and how far up the food chain its production reaches (GEN.2130, GEN.2133)
==============================================================================================================================================

Two small pure rules over the life ledger (`life_air`), for the world's own reaction fluxes, mol a year, that the generation reads once the classes of a world run the
reactions the ledger names (slices C3 and C6 of the life cycles):

* **Closure** (`species_balance`, `residuals`): every flux is a reaction of the ledger (a class's, an abiotic one as `abiotic:<name>`, or a supply as `supply:<name>`); each
  species' net is what the reactions give less what they take. What leaves the cycle (to the air, to the burial, to the open sink the ledger names) is given as `exchanged`,
  and every species that is left over, and every element (carbon, nitrogen, sulfur, iron) and the charge, is a residual the test fails on: a flow that does not close is a
  species made from nothing or lost to nowhere. Hydrogen and oxygen close through water and are not counted as elements; the charge is the electrons.
* **The ladder** (`ladder`, `steps_above`): the production of the producers carried up the food chain at the transfer efficiency of a step, `TROPHIC_TRANSFER_EFFICIENCY`
  (stand-in, tier T2, tweak L1: about a tenth of the energy of one level reaches the next, the textbook figure of ecological efficiency, range 0.05 to 0.2); the number of
  levels a flow reaches above a floor is the grade of the animals beside the complexity index.

Nothing here draws a random number or reads a world.
(derived: the balances are the ledger's own stoichiometry; the efficiency is the one stand-in.)
"""

import math

from planetgen.physics import life_air

TROPHIC_TRANSFER_EFFICIENCY = 0.10
"""float: The share of the energy one level of the food chain passes to the next (stand-in, tier T2, tweak L1: the ecological efficiency of the textbooks, about a tenth, observed 0.05 to 0.2)."""

CLOSED_ELEMENTS = ("C", "N", "S", "Fe", "charge")
"""tuple: What the closure counts besides the species themselves; hydrogen and oxygen close through water."""

RELATIVE_TOLERANCE = 1.0e-9
"""float: What the closure leaves over, against the largest flux, before it is a residual (derived: the rounding of a sum of double-precision fluxes, a few parts in 1e16 of the largest term, taken a million times wider)."""


def _entry(name):
    """The reaction named `name`: a class's, `abiotic:<name>`, or `supply:<name>` (an abiotic supply, which gives its species and takes none)."""
    if name.startswith("abiotic:"):
        return life_air.ABIOTIC_REACTIONS[name.partition(":")[2]]
    if name.startswith("supply:"):
        supply = name.partition(":")[2]
        for species, row in life_air.ABIOTIC_SUPPLIES.items():
            if row["supply"] == supply:
                return {"takes": {}, "gives": {species: 1.0}}
        raise KeyError(name)
    return life_air.REACTIONS[name]


def species_balance(fluxes):
    """
    `{species: net mol a year}` of the reactions at `fluxes` (`{name: mol a year of the reaction}`): what they give less what they take. A species an alias pairs with another is
    counted under its own name; `residuals` joins the pair.
    """
    net = {}
    for name, flux in fluxes.items():
        reaction = _entry(name)
        for species, count in reaction["gives"].items():
            net[species] = net.get(species, 0.0) + flux * count
        for species, count in reaction["takes"].items():
            net[species] = net.get(species, 0.0) - flux * count
    return net


def _partners():
    pool = {}
    for species, alias in life_air.ALIASES.items():
        pool[species] = alias["with"]
        pool[alias["with"]] = species
    return pool


def residuals(fluxes, exchanged=None):
    """
    What does not close at `fluxes` once `exchanged` (`{species: mol a year that leave the cycle}`, negative for what enters it) is taken off: `{"species": {species: left over},
    "elements": {element or "charge": left over}}`, both only for what is over `RELATIVE_TOLERANCE` of the largest flux of its kind. A species and its acid-base partner count as
    one pool (their nets are added under the name that comes first). Empty both when the world's life closes.
    """
    exchanged = exchanged or {}
    net = species_balance(fluxes)
    for species, amount in exchanged.items():
        net[species] = net.get(species, 0.0) - amount
    pool = _partners()
    joined = {}
    for species, amount in net.items():
        key = min(species, pool.get(species, species))
        joined[key] = joined.get(key, 0.0) + amount
    scale = max([abs(flux) for flux in fluxes.values()] + [abs(amount) for amount in exchanged.values()] + [1.0e-30])
    species_left = {species: amount for species, amount in joined.items() if abs(amount) > RELATIVE_TOLERANCE * scale}
    elements_left = {}
    for species, amount in net.items():
        for symbol, count in life_air.species_atoms(species).items():
            if symbol in CLOSED_ELEMENTS:
                elements_left[symbol] = elements_left.get(symbol, 0.0) + amount * count
    elements_left = {symbol: amount for symbol, amount in elements_left.items() if abs(amount) > RELATIVE_TOLERANCE * scale}
    return {"species": species_left, "elements": elements_left}


def ladder(production, steps, efficiency=TROPHIC_TRANSFER_EFFICIENCY):
    """The flow at each level of the food chain, the producers' `production` first: `[production, production * e, production * e^2, ...]` for `steps` more levels."""
    if production < 0.0 or steps < 0 or not 0.0 < efficiency < 1.0:
        raise ValueError("production and steps are not negative and the efficiency is between 0 and 1")
    return [production * efficiency ** level for level in range(steps + 1)]


def steps_above(production, floor, efficiency=TROPHIC_TRANSFER_EFFICIENCY):
    """How many levels above the producers still carry at least `floor` of the flow (0 when the producers alone do): `floor(ln(floor / production) / ln(efficiency))`."""
    if production <= 0.0 or floor <= 0.0 or not 0.0 < efficiency < 1.0:
        raise ValueError("the production and the floor are positive and the efficiency is between 0 and 1")
    if production < floor:
        return 0
    return int(math.floor(math.log(floor / production) / math.log(efficiency) + 1.0e-12))
