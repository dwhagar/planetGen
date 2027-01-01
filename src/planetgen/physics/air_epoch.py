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

import math

from planetgen.physics import air_fluxes, air_state, constants, elements
from planetgen.physics.air_state import AIR, CRUST, MANTLE, OCEAN

BAR_PA = 1.0e5
"""float: Pascals in a bar (defined: the SI definition of the bar)."""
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


OUTGASSED_SPECIES = {"H": "H2O", "C": "CO2", "N": "N2", "Ar": "Ar"}
"""dict: The mantle species the outgassing law gives the air, by the element whose efficiency sets the share (the species `PER_ATOM_SPECIES` delivered them as). Sulfur stays in the mantle until the ledger carries its gases and the speciation of the melt (slice E7b, second part)."""


def outgassing_law(released_by, mantle_kg, efficiencies):
    """
    The law of the mantle giving its volatiles to the air as the interior carries heat out: at a step from age `a` to `a + dt` each species moves the share
    `(s(a + dt) - s(a)) / (1 - s(a))` of what the mantle still holds, `s(t) = eps (1 - exp(-released(t) / (mantle_kg x processing energy)))` (`surface_pressure.degassed_share`, the processing energy's level is the
    stand-in the Earth anchor list names), `eps` the element's efficiency of the present path (`surface_air.Air.constants`). The age is the one the integrator sets on the state (`AirState.age_gyr`).

    Args:
        released_by (callable): `age_gyr -> J`, the heat the interior has carried out by then (`interior_heat.released_by(body, age)`).
        mantle_kg (float): The mantle's mass (`Setting.mantle_kg`).
        efficiencies (dict): Element -> efficiency, 0 to 1.
    """
    from planetgen.physics import surface_pressure

    def share(age_gyr):
        return surface_pressure.degassed_share(released_by(age_gyr), mantle_kg)

    def law(state, years):
        start = state.age_gyr or 0.0
        before, after = share(start), share(start + years / 1.0e9)
        terms = []
        for symbol, species in OUTGASSED_SPECIES.items():
            fraction = efficiencies.get(symbol, 0.0) * (after - before) / (1.0 - efficiencies.get(symbol, 0.0) * before)
            moved = state.held(MANTLE, species) * min(max(fraction, 0.0), 1.0)
            if moved > 0.0:
                terms += [air_state.Term(MANTLE, species, -moved), air_state.Term(AIR, species, moved)]
        return air_state.Flux("outgassing", tuple(terms))

    return law


def column_pa(moles, gravity_m_s2, radius_m, species):
    """The pressure, Pa, that `moles` of `species` put on a sphere of `radius_m` at `gravity_m_s2`: `p = n m g / (4 pi R^2)`."""
    return moles * elements.molar_mass(species) * gravity_m_s2 / (4.0 * math.pi * radius_m ** 2)


def seed_crust_silicate(state, calcium_silicate_mol):
    """The state with `calcium_silicate_mol` of weatherable calcium silicate in the crust (from outside the ledger: the rock the body was made of; its amount is the caller's, from the crust's mass and calcium content)."""
    return air_state.apply(state, air_fluxes.delivery_flux({"CaSiO3": calcium_silicate_mol}, place=CRUST, name="crust silicate"))


def weathering_law(temperature_at, absorbed_flux_at, land_area_m2, gravity_m_s2, radius_m, lambda_scale=1.0):
    """
    The law of silicate weathering at the temperature of the step: `air_fluxes.silicate_weathering_flux` at the GP20 rate for the temperature (`temperature_at(age_gyr)`, K, from the anchored path of `air_history.temperatures`), the
    starlight absorbed there (`absorbed_flux_at(age_gyr)`, W/m2) and the carbon dioxide pressure the air's own carbon dioxide puts on the surface (`pco2` in bar). No Earth identity and no net burial share.
    """
    def law(state, years):
        age = state.age_gyr or 0.0
        pco2_bar = column_pa(state.get(AIR, "CO2"), gravity_m_s2, radius_m, "CO2") / BAR_PA
        return air_fluxes.silicate_weathering_flux(state, temperature_at(age), pco2_bar, absorbed_flux_at(age), land_area_m2, years, lambda_scale)

    return law


def seafloor_law(temperature_at, heat_flux_at, ocean_floor_m2, law, sealed, gravity_m_s2, radius_m):
    """
    The law of the seafloor sink at the step temperature and heat flow (`air_fluxes.seafloor_weathering_flux`, the law's own `waterworld_carbon` draws): the sink of a world with an ocean floor to react with, whether or not it has land. A sealed
    seafloor (an ocean so deep its floor pressure shuts the pore water off from the mantle's supply, `waterworld_carbon.is_sealed`) takes nothing.
    """
    def apply_law(state, years):
        if sealed or ocean_floor_m2 <= 0.0:
            return air_state.Flux("seafloor weathering", ())
        age = state.age_gyr or 0.0
        pco2_bar = column_pa(state.get(AIR, "CO2"), gravity_m_s2, radius_m, "CO2") / BAR_PA
        return air_fluxes.seafloor_weathering_flux(state, temperature_at(age), pco2_bar, heat_flux_at(age), ocean_floor_m2, law, years)

    return apply_law


CONDENSING_SPECIES = ("H2O", "CO2", "CH4", "NH3", "N2", "CO", "H2S", "SO2")
"""tuple: The gases of the air that stand at their saturation pressure over a cold enough surface and condense (each has a curve in `saturation`; defined by the gases the ledger carries that freeze or liquefy in the temperatures of a generated body)."""


def saturation_settle(temperature_at, gravity_m_s2, radius_m, species=CONDENSING_SPECIES):
    """
    The fast-species hold of vapor at saturation (`air_integrator.run`'s `settle`): after each step the vapor of each of `species` over its saturation pressure at the step's temperature (`surface_air.saturation_limit_pa`) condenses (water to the
    ocean, the rest as ice on the ground, the crust place), and the condensate evaporates into an air under it, so each vapor stands at the saturation or at what its condensate has. A gas with no curve, or above its critical point, never condenses.
    A cold body's carbon dioxide and nitrogen freeze out here instead of piling up in an air nothing takes them from.
    """
    from planetgen.physics import surface_air
    names = (species,) if isinstance(species, str) else tuple(species)

    def settle(state):
        temperature = temperature_at(state.age_gyr or 0.0)
        for name in names:
            limit = surface_air.saturation_limit_pa(name, temperature)
            ground = OCEAN if name == "H2O" else CRUST
            if limit == math.inf:      # over its critical point (or no curve): nothing stands as condensate, what the ground held is vapor again
                if state.get(ground, name) > 0.0:
                    state = air_state.apply(state, air_fluxes.phase_flux(state, name, state.get(ground, name), ground, AIR, "evaporation"))
                continue
            held = column_pa(state.get(AIR, name), gravity_m_s2, radius_m, name)
            wanted_mol = (limit - held) / column_pa(1.0, gravity_m_s2, radius_m, name)
            if wanted_mol < 0.0:
                state = air_state.apply(state, air_fluxes.phase_flux(state, name, -wanted_mol, AIR, ground, "condensation"))
            elif state.get(ground, name) > 0.0:
                state = air_state.apply(state, air_fluxes.phase_flux(state, name, wanted_mol, ground, AIR, "evaporation"))
        return state

    return settle


def exobase_density_m3(state, gravity_m_s2, radius_m, exobase_radius_m, exobase_k):
    """
    The number density, m-3, at the exobase of the air of `state`: the surface number density `p / (k T)` carried up by the barometric law at the exobase temperature, `exp(-(r_exo - R) / H)`, `H = k T / (m g)` with `m` the air's mean
    mass (an isothermal column: stand-in AE1, tier G, tweak level L3; the thermosphere model's own exobase solve, `thermosphere.exobase`, is the upgrade). 0 for no air.
    """
    gas = state.gas_moles()
    total = math.fsum(gas.values())
    if total <= 0.0:
        return 0.0
    mean_kg = math.fsum(value * elements.molar_mass(species) for species, value in gas.items()) / total / constants.AVOGADRO
    area = 4.0 * math.pi * radius_m ** 2
    surface_pa = total * mean_kg * constants.AVOGADRO * gravity_m_s2 / area
    scale_m = constants.BOLTZMANN * exobase_k / (mean_kg * gravity_m_s2)
    return surface_pa / (constants.BOLTZMANN * exobase_k) * math.exp(-(exobase_radius_m - radius_m) / scale_m)


def escape_law(loss_body, gravity_m_s2, radius_m, xuv_at, mesopause_at):
    """
    The law of the star taking the air (`air_loss.escape`, the one per-species law of GEN.2213 and GEN.2204) at each step of the integrator: the star's XUV flux at the age (`xuv_at(age) -> W/m2`), the exobase temperature that flux
    gives over the mesopause (`mesopause_at(age) -> K`, `thermosphere.exobase_temperature_k`, cooled by the air's own carbon dioxide) and the density the air has there (`exobase_density_m3`).
    """
    from planetgen.physics import air_loss, thermosphere

    def law(state, years):
        age = state.age_gyr or 0.0
        gas = state.gas_moles()
        total = math.fsum(gas.values())
        if total <= 0.0:
            return air_state.Flux("escape", ())
        xuv = xuv_at(age)
        mesopause = mesopause_at(age)
        exobase = thermosphere.exobase_temperature_k(xuv / constants.EARTH_XUV_FLUX_W_M2, mesopause, gas.get("CO2", 0.0) / total)
        step = air_loss.Step(years=years, xuv_w_m2=xuv, exobase_k=exobase, homopause_k=mesopause,
                             exobase_density_m3=exobase_density_m3(state, gravity_m_s2, radius_m, loss_body.exobase_radius_m, exobase))
        return air_loss.escape(state, loss_body, step)

    return law


def photolysis_law(rate_per_yr_at):
    """The law of water split by UV: `rate_per_yr_at(age)` of the air's water a year (`air_fluxes.photolysis_flux`)."""
    def law(state, years):
        return air_fluxes.photolysis_flux(state, rate_per_yr_at(state.age_gyr or 0.0) * years * state.get(AIR, "H2O"))

    return law
