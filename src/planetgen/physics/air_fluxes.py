# planetgen/physics/air_fluxes.py

"""
The flux library of an epoch-stepped air (GEN.2238, slice E2; design: docs/design/composition/epoch-stepped-air.md, section 4.2)
===================================================================================================================================

Each flux of the design as a function of the state and of the numbers its law reads, returning a `air_state.Flux` of one step (moles, not mol/yr) that the ledger checks and applies. A flux here is **a law of the
body's own state**: its inputs are gravity, temperature, light, heat, pressure and inventories in SI units, never an Earth share. The module reads no body and no star and draws nothing; the callers (the integrator of
slice E4 and the adapters that read a body) pass the numbers. Nothing reads this module yet, so the stored output of a run is the one it was.

**What is here.**
* `jeans_rate_mol_yr`, `diffusion_cap_mol_yr`, `hydrodynamic_loss_mol` and `escape_flux`: the per-species loss of one law. Thermal (Jeans) escape of each species from the exobase; the XUV energy-limited mass the air can lose
  (`thermosphere.energy_limited_mass_loss_kg_s`), handed to the species **lightest first**, each held to the most the rest of the air can carry up to it (`thermosphere.diffusion_limited_flux`, [R2050]): hydrogen leaves before
  the heavier gases it drags, and a species heavier than the rest of the air is not dragged at all. The one law GEN.2204 and the giant design name (decided 12-26) calls these per species at each step.
* `photolysis_flux`: water split by UV, `H2O -> H2 + 1/2 O2` (the oxygen source that stands when the hydrogen leaves).
* `outgassing_flux`: mantle species to air species at the share the interior's heat processes; the speciation (which gases the melt gives at the mantle's fO2 and the surface pressure) is the caller's (`mixture_rocky.volcanic_gas`
  and `gas_equilibrium`), the ledger refuses a speciation that does not conserve the atoms and the electrons.
* `silicate_weathering_flux`: the GP20 land law (`continental_weathering.rate_mol_m2_yr`, absolute: mol per m2 of land and year, no Earth identity) turning air carbon dioxide and crustal calcium silicate into crustal calcium
  carbonate and silica, held to the calcium silicate the crust holds.
* `oxidative_weathering_flux`: oxygen taking ferrous iron of the crust to ferric (`4 FeO + O2 -> 2 Fe2O3`) at a rate the caller gives (the law of `biogenic_oxygen`, whose supply level is an Earth anchor that E2's list below replaces).
* `phase_flux`: a species moving between places unchanged (evaporation from a melt, condensation).
* `delivery_flux`: what falls on the body from outside (`air_state.delivery`).

**What the Earth leveling still holds (the list E2 owes, replaced one by one in later slices with a stand-in of its tier, GEN.725).** `EARTH_ANCHORS` names each place the present path divides by an Earth quantity that this library's laws do not.
"""

import math

from planetgen.physics import air_state, carbon_burial, constants, continental_weathering, elements, thermosphere, waterworld_carbon

EARTH_ANCHORS = {
    "reductant_flux": "biogenic_oxygen.EARTH_REDUCTANT_MOL_YR times heat over Earth's heat: the crustal ferrous supply of `oxidative_weathering_flux` has no law of its own yet (the fresh-rock supply follows from the tectonic rate and the crust's FeO)",
    "weathering_identity": "continental_weathering.rate_over_modern and the net burial share divide by the Earth's rate; `silicate_weathering_flux` uses the absolute rate and has no land fraction law except the caller's",
    "processing_energy": "surface_pressure.degassed_share levels the melt processed to 9.72e6 J/kg; `outgassing_flux` takes the share from the caller",
    "fire_limit": "biogenic_oxygen's 0.35 atm cap: slice E6 replaces it with the flame criterion",
    "exobase_density": "the number density at the exobase that `jeans_rate_mol_yr` reads comes from the caller's column model",
}
"""dict: The Earth-anchored values of the present air path that the fluxes of this module do not use, by name, and why each is still open (slice E2's list; each gets a registered stand-in with its tier when its law is built)."""


def _mass_kg(species):
    return elements.molar_mass(species) / constants.AVOGADRO


def jeans_rate_mol_yr(species, number_density_m3, exobase_k, gravity_m_s2, exobase_radius_m):
    """The thermal (Jeans) loss of `species`, mol per year, through the whole exobase sphere: `thermosphere.jeans_flux` at the species' own number density there (m-3), over `4 pi r^2`. Gravity at the exobase is
    `g (R / r)^2`; the caller passes `gravity_m_s2` at the exobase radius and the radius with it, so `GM = g r^2`."""
    gm = gravity_m_s2 * exobase_radius_m ** 2
    flux = thermosphere.jeans_flux(number_density_m3, _mass_kg(species), exobase_k, gm, exobase_radius_m)
    return flux * 4.0 * math.pi * exobase_radius_m ** 2 * constants.SECONDS_PER_YEAR / constants.AVOGADRO


def diffusion_cap_mol_yr(species, fractions, gravity_m_s2, temperature_k, area_m2):
    """The most of `species`, mol per year, the rest of the air can carry up through the homopause over `area_m2` (`thermosphere.diffusion_limited_flux`, m-2 s-1); infinite for a species that is not lighter than the rest."""
    flux = thermosphere.diffusion_limited_flux(species, fractions, gravity_m_s2, temperature_k)
    return flux * area_m2 * constants.SECONDS_PER_YEAR / constants.AVOGADRO


def hydrodynamic_loss_mol(mass_budget_kg, caps_mol, fractions, moles_held):
    """
    The moles of each species the energy budget of one step carries away: `mass_budget_kg` (the XUV's energy-limited mass for the step) handed to the species **lightest first**, each up to the least of its diffusion cap
    (`caps_mol`, moles over the step; `math.inf` for none) and what the air holds (`moles_held`). Only species with a share in `fractions` take part. The budget that nothing can use is not spent.
    """
    loss, left = {}, max(mass_budget_kg, 0.0)
    for species in sorted((name for name, share in fractions.items() if share > 0.0), key=_mass_kg):
        if left <= 0.0:
            break
        mass = _mass_kg(species) * constants.AVOGADRO
        take = min(left / mass, caps_mol.get(species, math.inf), moles_held.get(species, 0.0))
        if take > 0.0:
            loss[species] = take
            left -= take * mass
    return loss


def escape_flux(state, losses_mol, name="escape"):
    """The `Flux` of the air losing `losses_mol` (`{species: mol}`, this step) to space, each held to what the air has."""
    terms = []
    for species, moles in losses_mol.items():
        moles = min(max(moles, 0.0), state.held(air_state.AIR, species))
        if moles > 0.0:
            terms += [air_state.Term(air_state.AIR, species, -moles), air_state.Term(air_state.LOST, species, moles)]
    return air_state.Flux(name, tuple(terms))


def photolysis_flux(state, water_mol, name="photolysis"):
    """The `Flux` of `water_mol` of air water split into hydrogen and oxygen (held to the water the air has); `H2O -> H2 + 1/2 O2`."""
    water = min(max(water_mol, 0.0), state.held(air_state.AIR, "H2O"))
    return air_state.Flux(name, (air_state.Term(air_state.AIR, "H2O", -water), air_state.Term(air_state.AIR, "H2", water), air_state.Term(air_state.AIR, "O2", 0.5 * water)))


def outgassing_flux(state, share, products_mol, name="outgassing"):
    """
    The `Flux` of the mantle giving `products_mol` (`{gas: mol}`, the speciation of the melt the caller computed) to the air, taking from the mantle `share`, `{mantle species: mol taken}`, each held to what the mantle has;
    the ledger then refuses the step unless the products carry the same atoms and electrons.
    """
    terms = []
    for species, moles in share.items():
        moles = min(max(moles, 0.0), state.held(air_state.MANTLE, species))
        if moles > 0.0:
            terms.append(air_state.Term(air_state.MANTLE, species, -moles))
    terms += [air_state.Term(air_state.AIR, gas, moles) for gas, moles in products_mol.items() if moles > 0.0]
    return air_state.Flux(name, tuple(terms))


def silicate_weathering_flux(state, temperature_k, pco2_bar, absorbed_flux_w_m2, land_area_m2, years, lambda_scale=1.0, name="silicate weathering"):
    """
    The `Flux` of silicate weathering over `years` on `land_area_m2`: `CO2 + CaSiO3 -> CaCO3 + SiO2` at the GP20 rate of `continental_weathering.rate_mol_m2_yr` (absolute, mol per m2 of land and year), held to the
    air's carbon dioxide and the crust's calcium silicate. No Earth identity and no net burial share.
    """
    rate = continental_weathering.rate_mol_m2_yr(temperature_k, pco2_bar, absorbed_flux_w_m2, lambda_scale)
    moles = min(rate * land_area_m2 * years, state.held(air_state.AIR, "CO2"), state.held(air_state.CRUST, "CaSiO3"))
    moles = max(moles, 0.0)
    return air_state.Flux(name, (air_state.Term(air_state.AIR, "CO2", -moles), air_state.Term(air_state.CRUST, "CaSiO3", -moles),
                                 air_state.Term(air_state.CRUST, "CaCO3", moles), air_state.Term(air_state.CRUST, "SiO2", moles)))


EARTH_OCEAN_FLOOR_M2 = 3.61e14
"""float: The area of Earth's ocean floor, m2: the area the seafloor law's modern reference rate is over (`waterworld_carbon.SEAFLOOR_SHARE_OF_OUTGASSING` of 6.6 Tmol a year [R2489], defined by the law's own reference, so a rate per unit area over the modern one is an absolute rate per m2)."""


def seafloor_weathering_flux(state, temperature_k, pco2_bar, heat_flux_w_m2, ocean_floor_m2, law, years, name="seafloor weathering"):
    """
    The `Flux` of the seafloor sink over `years` under `ocean_floor_m2` of ocean: basalt dissolving in the pore water takes carbon dioxide into carbonate, `CO2 + CaSiO3 -> CaCO3 + SiO2`, at `waterworld_carbon.seafloor_rate_over_modern`
    (the per-area rate over the modern one; `law` the body's `SeafloorLaw`) times the modern absolute rate per m2 of ocean floor. Held to the air's carbon dioxide and the crust's calcium silicate. A sealed seafloor (the caller's) takes none.
    """
    modern_mol_yr_m2 = waterworld_carbon.SEAFLOOR_SHARE_OF_OUTGASSING * carbon_burial.OUTGASSING_EARTH_MOL_YR / EARTH_OCEAN_FLOOR_M2
    rate = modern_mol_yr_m2 * waterworld_carbon.seafloor_rate_over_modern(pco2_bar, temperature_k, heat_flux_w_m2, law)
    moles = max(min(rate * ocean_floor_m2 * years, state.held(air_state.AIR, "CO2"), state.held(air_state.CRUST, "CaSiO3")), 0.0)
    return air_state.Flux(name, (air_state.Term(air_state.AIR, "CO2", -moles), air_state.Term(air_state.CRUST, "CaSiO3", -moles),
                                 air_state.Term(air_state.CRUST, "CaCO3", moles), air_state.Term(air_state.CRUST, "SiO2", moles)))


def oxidative_weathering_flux(state, ferrous_mol, name="oxidative weathering"):
    """The `Flux` of `ferrous_mol` of the crust's ferrous iron oxidized by air oxygen, `4 FeO + O2 -> 2 Fe2O3`, held to the iron the crust has and a quarter of it in oxygen the air has."""
    iron = min(max(ferrous_mol, 0.0), state.held(air_state.CRUST, "FeO"), 4.0 * state.held(air_state.AIR, "O2"))
    return air_state.Flux(name, (air_state.Term(air_state.CRUST, "FeO", -iron), air_state.Term(air_state.AIR, "O2", -0.25 * iron), air_state.Term(air_state.CRUST, "Fe2O3", 0.5 * iron)))


def phase_flux(state, species, moles, source, target, name=None):
    """The `Flux` of `moles` of `species` moving from the place `source` to `target`, held to what the source has: evaporation from the melt (`air_state.MELT`) or the ocean into the air (the vapor the caller's vapor-pressure law allows, GEN.2291) and the condensation back."""
    moles = min(max(moles, 0.0), state.held(source, species))
    return air_state.Flux(name or f"{species}: {source} to {target}", (air_state.Term(source, species, -moles), air_state.Term(target, species, moles)))


def delivery_flux(species_mol, place=air_state.AIR, name="delivery"):
    """The `Flux` of `species_mol` (`{species: mol}`) falling on the body from outside into `place`."""
    terms = []
    for species, moles in species_mol.items():
        if moles > 0.0:
            terms += [air_state.Term(air_state.DELIVERED, species, -moles), air_state.Term(place, species, moles)]
    return air_state.Flux(name, tuple(terms))
