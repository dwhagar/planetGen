# planetgen/physics/air_epoch.py

"""
A body's air as an epoch history: its formation state (GEN.2243, slice E7a; plan: docs/design/composition/epoch-stepped-air-e7-plan.md)
============================================================================================================================================

The adapter between a generated body and the ledger of `air_state`. This first part builds the **formation state**: the volatiles a body was delivered as an `AirState`, from the inventory the present path already draws
(`mixture_rocky.rocky_inventory`, atoms per 100 g of mantle, kept on the solved air as `Air.mixture.inventory`) and the late accretion it left (`Air.late`). Everything the body was given enters from `DELIVERED`, so over all places every element is
zero at the start and the history's conservation check (`air_integrator`) has an exact baseline. No gas is chosen here as the inert one and no share of an Earth quantity is read: the species are the bookkeeping forms of the elements
(`H` as water, `C` as carbon dioxide, `N` as dinitrogen, `S` as sulfur, `Ar`), and the history's fluxes make everything else.

The elements the ledger does not carry (chlorine and fluorine, the halogens `mixture_rocky` draws, which the present path leaves in the crust when no hydrogen is there to hold them) are returned in `unmodeled` with their moles, for the report that
compares the two paths and for the later slice that adds their species. Nothing reads this module yet.
"""

from planetgen.physics import air_fluxes, air_state, elements
from planetgen.physics.air_state import AIR, MANTLE

PER_ATOM_SPECIES = {"H": ("H2O", 0.5), "C": ("CO2", 1.0), "N": ("N2", 0.5), "S": ("S", 1.0), "Ar": ("Ar", 1.0)}
"""dict: The species each carried element is delivered as and the moles of it per mole of atoms (water holds two hydrogen atoms, dinitrogen two nitrogen atoms; chemistry). Oxygen comes with the water and carbon dioxide and is not separate."""
ATOMS_PER_100_G_TO_MOL = 10.0
"""float: Moles of atoms per kilogram of mantle for an inventory of atoms-as-moles per 100 g: 1 / 0.1 kg (defined by the unit of the inventory, `surface_air._shares` uses the same `mantle_kg / 0.1`)."""


def formation_state(mantle_kg, inventory, late=None):
    """
    `(state, late_pulses, unmodeled)`: the `AirState` of the volatiles in the mantle at formation, the late accretion as a list of `(species, mol)` to deliver to the air when the body's history reaches it, and the moles of the elements
    the ledger does not carry (`{symbol: mol}`).

    Args:
        mantle_kg (float): The mass of the mantle that holds the delivered volatiles (`surface_air.Setting.mantle_kg`).
        inventory (dict): Element -> atoms (as moles) per 100 g of mantle (`Air.mixture.inventory`).
        late (dict, optional): Carbon and nitrogen the late accretion left, the same unit (`Air.late`).
    """
    scale = mantle_kg * ATOMS_PER_100_G_TO_MOL
    delivered, unmodeled = {}, {}
    atoms = {}
    for key, amount in inventory.items():       # (a family's inventory may be written in species, `CH4`: its atoms are what is delivered)
        try:
            parts = elements.parse_formula(key)
        except ValueError:
            continue
        for symbol, count in parts.items():
            atoms[symbol] = atoms.get(symbol, 0.0) + amount * count
    for symbol, amount in atoms.items():
        moles = amount * scale
        if symbol in PER_ATOM_SPECIES and moles > 0.0:
            species, per_atom = PER_ATOM_SPECIES[symbol]
            delivered[species] = delivered.get(species, 0.0) + moles * per_atom
        elif moles > 0.0:
            unmodeled[symbol] = moles
    state = air_state.apply(air_state.AirState(), air_fluxes.delivery_flux(delivered, place=MANTLE, name="formation inventory"))
    pulses = []
    for symbol, amount in (late or {}).items():
        if symbol in PER_ATOM_SPECIES and amount > 0.0:
            species, per_atom = PER_ATOM_SPECIES[symbol]
            pulses.append((species, amount * scale * per_atom))
    return state, pulses, unmodeled


def late_event(pulses, age_gyr, place=AIR):
    """The `(age_gyr, Flux)` event of the integrator for the late accretion `pulses` of `formation_state`, delivered to `place` at `age_gyr`."""
    return age_gyr, air_fluxes.delivery_flux(dict(pulses), place=place, name="late accretion")
