# planetgen/physics/air_life.py

"""
Life in the epoch-stepped air: a class's fluxes read the air and give gas back (GEN.2241, slice E5; design: docs/design/composition/epoch-stepped-air.md, sections 4.2, 4.3 and 7)
=====================================================================================================================================================================================

The interface of the energy thread (GEN.2225 to 2229) is `life_power.class_flux(life_class, found, world, values) -> {"carbon_mol_m2_yr", "power_w_m2", "electrons_mol_m2_yr"}`, read at the step with the air's own partial pressures
in `values`. This module takes that carbon a year (times the body's area, `carbon_mol_yr`) and turns it into the **gas changes** of the reaction the class runs, on the ledger of `air_state`. It imports nothing of the energy thread: the contract is
the dictionary, so the two build in step.

**The reactions** (`REACTIONS`, per mole of carbon fixed, each balanced in atoms and electrons, which the ledger checks): oxygenic photosynthesis `CO2 + H2O -> CH2O + O2`; photosynthesis on molecular hydrogen `CO2 + 2 H2 -> CH2O + H2O`;
on hydrogen sulfide `CO2 + 2 H2S -> CH2O + H2O + 2 S`; methanogenesis from hydrogen `CO2 + 4 H2 -> CH4 + 2 H2O`; the aerobic return `CH2O + O2 -> CO2 + H2O` (respiration and burning of what life made); and the anaerobic return
`2 CH2O -> CH4 + CO2` (fermentation).

**Availability is the order of life.** A reaction runs only on the reagents the air and the sea hold: `life_flux` holds the carbon to the least of what the class can fix and what the reagent in the state allows (`reagent_limit`), so a
class that needs hydrogen sulfide does nothing until the air has it, and a class that needs oxygen does nothing until life or photolysis has made some. The order of the life stages is what the reagents allow, not a list. The gases the reaction
makes enter the same state every other flux reads: the oxygen of one class is the oxidant of another.

**Burial.** Organic carbon buried is `CH2O` moved from the ocean to the crust (`burial_flux`); the nitrogen it takes with it is `air_nitrogen`'s fixation and burial at `nitrogen_burial_mol_yr` of `carbon_burial` (GEN.2228). The carbon that is not buried
returns by the aerobic or the anaerobic reaction, so the net oxygen a biosphere adds is the burial and not the fixation. Nothing reads this module yet, so the stored output of a run is the one it was.
"""

import math

from planetgen.physics import air_state
from planetgen.physics.air_state import AIR, CRUST, OCEAN, Flux, Term

REACTIONS = {
    "oxygenic": {(AIR, "CO2"): -1.0, (OCEAN, "H2O"): -1.0, (OCEAN, "CH2O"): 1.0, (AIR, "O2"): 1.0},
    "hydrogen": {(AIR, "CO2"): -1.0, (AIR, "H2"): -2.0, (OCEAN, "CH2O"): 1.0, (OCEAN, "H2O"): 1.0},
    "sulfide": {(AIR, "CO2"): -1.0, (AIR, "H2S"): -2.0, (OCEAN, "CH2O"): 1.0, (OCEAN, "H2O"): 1.0, (OCEAN, "S"): 2.0},
    "methanogen": {(AIR, "CO2"): -1.0, (AIR, "H2"): -4.0, (AIR, "CH4"): 1.0, (OCEAN, "H2O"): 2.0},
    "respiration": {(OCEAN, "CH2O"): -1.0, (AIR, "O2"): -1.0, (AIR, "CO2"): 1.0, (OCEAN, "H2O"): 1.0},
    "fermentation": {(OCEAN, "CH2O"): -2.0, (AIR, "CH4"): 1.0, (AIR, "CO2"): 1.0},
}
"""dict: The reactions of life, `{name: {(place, species): moles per mole of carbon fixed (negative: taken)}}`; the first four fix carbon, the last two return it. Chemistry (each balanced in atoms and electrons: `air_state.check_balanced` refuses one that is not)."""


def carbon_mol_yr(class_flux, area_m2):
    """The carbon a class fixes over the body, mol a year, from `life_power.class_flux`'s dictionary (`carbon_mol_m2_yr`) and the area it covers, m2."""
    return max(class_flux.get("carbon_mol_m2_yr", 0.0), 0.0) * max(area_m2, 0.0)


def reagent_limit(state, reaction):
    """The most moles of carbon the reagents of `reaction` in `state` allow: the least, over what the reaction takes, of what is held over what is taken per mole of carbon (infinite for a reaction that takes nothing)."""
    limit = math.inf
    for (place, species), per_carbon in REACTIONS[reaction].items():
        if per_carbon < 0.0:
            limit = min(limit, state.held(place, species) / -per_carbon)
    return limit


def can_run(state, reaction, least_mol=1.0):
    """True when the reagents of `reaction` in `state` allow at least `least_mol` of carbon: the class that needs them can begin."""
    return reagent_limit(state, reaction) >= least_mol


def life_flux(state, reaction, carbon_mol, name=None):
    """
    The `Flux` of a class running `reaction` on `carbon_mol` of carbon over a step, held to the reagents the state has (`reagent_limit`); the gases it takes and makes are the ledger's, so the air changes by the reaction and nothing else.
    """
    carbon = max(min(carbon_mol, reagent_limit(state, reaction)), 0.0)
    return Flux(name or f"life: {reaction}", tuple(Term(place, species, per_carbon * carbon) for (place, species), per_carbon in REACTIONS[reaction].items()))


def burial_flux(state, carbon_mol, name="organic carbon burial"):
    """The `Flux` of `carbon_mol` of organic carbon of the ocean buried in the crust, held to what the ocean has."""
    moles = min(max(carbon_mol, 0.0), state.held(OCEAN, "CH2O"))
    return Flux(name, (Term(OCEAN, "CH2O", -moles), Term(CRUST, "CH2O", moles)))


def biosphere_laws(class_fluxes, area_m2, reaction, buried_share):
    """
    The laws of a biosphere for the integrator (`air_integrator.run`): `class_fluxes` is a function `state -> {"carbon_mol_m2_yr": ...}` (the energy thread's `class_flux`, closed over the class and the body, reading the state's partial
    pressures), `reaction` the carbon-fixing reaction of the class, `buried_share` the share of the carbon fixed that is buried (`carbon_burial`). Returns `[fixation, burial, return]`: what is fixed and not buried goes back by respiration where there
    is oxygen and by fermentation where there is not.
    """
    def fixation(state, years):
        carbon = carbon_mol_yr(class_fluxes(state), area_m2) * years
        return life_flux(state, reaction, carbon)

    def burial(state, years):
        return burial_flux(state, buried_share * carbon_mol_yr(class_fluxes(state), area_m2) * years)

    def returned(state, years):
        carbon = (1.0 - buried_share) * carbon_mol_yr(class_fluxes(state), area_m2) * years
        carbon = min(carbon, state.held(OCEAN, "CH2O"))
        aerobic = min(carbon, state.held(AIR, "O2"))
        flux_a = life_flux(state, "respiration", aerobic)
        flux_b = life_flux(state, "fermentation", max(carbon - aerobic, 0.0) / 2.0)
        return Flux("life: return of carbon", flux_a.terms + flux_b.terms)

    return [fixation, burial, returned]


def photon_budget_w_m2(class_flux):
    """The power budget, W/m2, the energy thread gives a class (`power_w_m2`): the interface's second entry, read here only to name the class's power in a history's records."""
    return class_flux.get("power_w_m2", 0.0)
