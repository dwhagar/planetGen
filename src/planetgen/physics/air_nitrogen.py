# planetgen/physics/air_nitrogen.py

"""
Nitrogen and argon in the epoch-stepped air (GEN.2239, slice E3; design: docs/design/composition/epoch-stepped-air.md, sections 3.1 to 3.3)
==============================================================================================================================================

The nitrogen sinks the present air path lacks and the clock its argon lacks, as flux laws on the ledger of `air_state` and the library of `air_fluxes`. Nothing here reads a body, draws or is read yet, so the stored output of
a run is the one it was. With these a world's nitrogen can fall and its argon can rise by the balances alone: **remove the nitrogen and the carbon dioxide and the argon is what is left** (design section 3.2).

**Nitrogen.**
* `fixation_flux`: reduction of air dinitrogen to ammonia, `N2 + 3 H2O -> 2 NH3 + 3/2 O2` (atoms and electrons balance on the ledger; the energy it costs is the caller's, the power budget of the class that does it, GEN.2228).
* `nitrification_flux` (lightning and photochemistry make nitrate): `N2 + 5/2 O2 + H2O -> 2 HNO3`.
* `burial_flux`: ammonia or nitrate of the ocean into the crust's sediment (a move; the sediment is the store that mantle nitrogen is refilled from by subduction in a later slice).
* `denitrification_flux`: the way back, `2 NH3 + 3/2 O2 -> N2 + 3 H2O` and `4 HNO3 -> 2 N2 + 5 O2 + 2 H2O`.
* `core_partition_flux`: the share of the mantle's dinitrogen the metal keeps (`nitrogen_budget.mantle_retention` is the share the mantle keeps); a move to the core that does not come back.

**Argon.** `radiogenic_argon_mol_yr(potassium_mol, age_gyr)`: the 40Ar the 40K of the rock makes per year at an age, `branch x lambda x N40(t)` with `N40(t) = f0 K exp(-lambda t)` (the constants of `mixture_rocky`: the formation mix, the 1.248 Gyr half-life,
the 0.104 electron-capture branch); `radiogenic_argon_flux` puts a step's worth into the mantle and `argon_degassing_flux` moves the share the interior's heat processes into the air. A nuclear decay changes the element, which no chemical
flux does, so the argon the decay makes enters from `DELIVERED` (the clock is outside the ledger; its potassium is a caller's input). Integrated over time with the whole potassium in the air it equals `mixture_rocky`'s end-state argon (the test checks it).
The primordial argon, neon and helium a body keeps from the nebula arrive through `air_fluxes.delivery_flux`.
"""

import math

from planetgen.physics import air_state, mixture_rocky
from planetgen.physics.air_state import AIR, CORE, CRUST, MANTLE, OCEAN, Flux, Term


def _held(state, place, species, moles):
    return min(max(moles, 0.0), state.held(place, species))


def fixation_flux(state, n2_mol, place=AIR, name="nitrogen fixation"):
    """`n2_mol` of dinitrogen of `place` (air) reduced to ammonia of the ocean, with the water of the ocean giving the oxygen to the air: `N2 + 3 H2O -> 2 NH3 + 3/2 O2`, held to the nitrogen and the ocean water there is."""
    moles = min(_held(state, place, "N2", n2_mol), state.held(OCEAN, "H2O") / 3.0)
    return Flux(name, (Term(place, "N2", -moles), Term(OCEAN, "H2O", -3.0 * moles), Term(OCEAN, "NH3", 2.0 * moles), Term(AIR, "O2", 1.5 * moles)))


def nitrification_flux(state, n2_mol, name="nitrate from the air"):
    """`n2_mol` of dinitrogen made into nitric acid of the ocean by oxygen and water (lightning, photochemistry): `N2 + 5/2 O2 + H2O -> 2 HNO3`, held to the nitrogen, the oxygen (two and a half to one) and the ocean water there is."""
    moles = min(_held(state, AIR, "N2", n2_mol), state.held(AIR, "O2") / 2.5, state.held(OCEAN, "H2O"))
    return Flux(name, (Term(AIR, "N2", -moles), Term(AIR, "O2", -2.5 * moles), Term(OCEAN, "H2O", -moles), Term(OCEAN, "HNO3", 2.0 * moles)))


def burial_flux(state, species, moles, name="nitrogen burial"):
    """`moles` of ocean `species` (`NH3` or `HNO3`) buried in the crust's sediment, held to what the ocean has."""
    moles = _held(state, OCEAN, species, moles)
    return Flux(name, (Term(OCEAN, species, -moles), Term(CRUST, species, moles)))


def denitrification_flux(state, species, moles, name="denitrification"):
    """`moles` of ocean `species` returned to the air as dinitrogen: `2 NH3 + 3/2 O2 -> N2 + 3 H2O` or `4 HNO3 -> 2 N2 + 5 O2 + 2 H2O`, held to what the ocean has (and, for ammonia, the oxygen the air has)."""
    if species == "NH3":
        moles = min(_held(state, OCEAN, "NH3", moles), state.held(AIR, "O2") / 0.75)
        return Flux(name, (Term(OCEAN, "NH3", -moles), Term(AIR, "O2", -0.75 * moles), Term(AIR, "N2", 0.5 * moles), Term(OCEAN, "H2O", 1.5 * moles)))
    if species == "HNO3":
        moles = _held(state, OCEAN, "HNO3", moles)
        return Flux(name, (Term(OCEAN, "HNO3", -moles), Term(AIR, "N2", 0.5 * moles), Term(AIR, "O2", 1.25 * moles), Term(OCEAN, "H2O", 0.5 * moles)))
    raise air_state.LedgerError(f"{species!r} is not a nitrogen compound the ocean returns to the air")


def core_partition_flux(state, mantle_share_kept, name="nitrogen to the core"):
    """The `Flux` of the metal taking its share of the mantle's dinitrogen: the mantle keeps `mantle_share_kept` (0 to 1; `nitrogen_budget.mantle_retention`) of it and the rest goes to the core."""
    moved = state.get(MANTLE, "N2") * (1.0 - min(max(mantle_share_kept, 0.0), 1.0))
    return Flux(name, (Term(MANTLE, "N2", -moved), Term(CORE, "N2", moved)))


def radiogenic_argon_mol_yr(potassium_mol, age_gyr):
    """The 40Ar the potassium of the rock makes per year at `age_gyr`, mol per year: `branch lambda N40(t)`, `N40(t) = f0 K exp(-lambda t)` (`mixture_rocky.K40_*`; lambda per Gyr turned to per year)."""
    per_gyr = mixture_rocky.K40_DECAY_PER_GY
    return mixture_rocky.K40_ARGON_BRANCH * per_gyr * 1.0e-9 * mixture_rocky.K40_FORMATION_ABUNDANCE * potassium_mol * math.exp(-per_gyr * max(age_gyr, 0.0))


def radiogenic_argon_flux(potassium_mol, from_gyr, to_gyr, name="argon from potassium-40"):
    """The `Flux` of the argon the rock's potassium makes between two ages (the exact integral of `radiogenic_argon_mol_yr`), entering the mantle from outside the ledger (a decay changes the element)."""
    per_gyr = mixture_rocky.K40_DECAY_PER_GY
    made = (mixture_rocky.K40_ARGON_BRANCH * mixture_rocky.K40_FORMATION_ABUNDANCE * potassium_mol
            * (math.exp(-per_gyr * max(from_gyr, 0.0)) - math.exp(-per_gyr * max(to_gyr, 0.0))))
    return Flux(name, (Term(air_state.DELIVERED, "Ar", -made), Term(MANTLE, "Ar", made)))


def argon_degassing_flux(state, share, name="argon outgassing"):
    """The `Flux` of `share` (0 to 1: the part of the mantle's argon the interior's heat processes in the step; `surface_pressure.degassed_share`'s kind of number) of the mantle's argon moving to the air."""
    moved = state.get(MANTLE, "Ar") * min(max(share, 0.0), 1.0)
    return Flux(name, (Term(MANTLE, "Ar", -moved), Term(AIR, "Ar", moved)))
