# planetgen/physics/life_power.py

"""
The power budget of a life class: the carbon it fixes a year per square metre, from physics (GEN.2225)
=========================================================================================================

What a class fixes is the smaller of what it can be given and what it can use. Nothing here is a share of Earth's and nothing is capped:

* **Light classes** (1a, 1b, 1c; Class 2 with its donor): the power of the star's light in the class's band at the surface, `S (1 - A) / 4 x f_band` (the mean
  over the sphere; `S` the starlight at the body, `A` its Bond albedo; `f_band` the band's share of the star's power, from the star's own spectrum:
  `life_classes.star_band_share` against the Sun's 400 to 700 nm, times `reference_band_energy_share`), times the class's efficiency (the photon-energy penalty of
  its pigment), times the biosphere's `net_light_efficiency`, over `carbon_reduction_kj_per_mol`.
* **Chemical classes** (3 to 9, and the donor limit of Class 2): the electrons its fuel gives a year (a rate per joule of the body's own heat, its tide's included, times the
  water's contact with rock and the mantle's redox: `life_supply.contact`, `redox_factor`; or the radiolysis of the ground), times the carbon a mole of electrons buys,
  `growth_efficiency x |dG per electron| / (carbon_reduction / electrons_per_carbon)`, the thermodynamic yield of the class's couple (`couples` of `life_power.json`).
  Under an ice lid the fuel is the smaller of that and the reductants of the sea floor (`ocean_oxygen.sink`, four electrons per mol of O2-equivalent: GEN.1825's flux).

The result is mol C/m2/yr; its power is that times the energy of a mole of carbon, W/m2 (`power_w_m2`), which is what the class's energy term reads (`life_classes._energy_term`).
The Life energy setting (GEN.2074) scales both through `life_classes.energy_scale`. The complexity index is the carbon over `unit_mol_c_m2_yr` (`life_supply`'s
`ocean_production_mol_c_m2_yr`), the unit the thresholds of `tuning.LIFE_COMPLEXITY` are in until the energy-per-genome items replace them (GEN.2107, 2109, 2110).
"""

import functools
import json
import math
import os

from planetgen.physics import constants, elements, life_supply, ocean_oxygen, surface_pressure

DATA_FILE = os.path.join(elements.DATA_DIRECTORY, "life_power.json")
FUEL_SUPPLIES = ("h2_supply", "radiolytic_h2_supply", "donor_supply")
"""tuple: The supplies of `life_supply` that are fuels: the production of a class already counts their electrons (`electron_flux`), so they gate its likelihood but do not multiply its production again (GEN.2225)."""
SPECTRUM_BAND_FUELS = ("h2", "donor", "radiolytic", "sulfur", "haze")


class LifePowerError(ValueError):
    """A power file that is refused."""


def _earth_heat_j_yr():
    """The joules a year of the heat of the body the ledger's electron fluxes were measured on: its heat flow over its area, J/yr. The one place a measured body gives a rate per joule."""
    area = 4.0 * math.pi * constants.EARTH_RADIUS_M ** 2
    return surface_pressure.HEAT_FLUX_EARTH_W_M2 * area * constants.SECONDS_PER_YEAR


@functools.lru_cache(maxsize=1)
def _load():
    with open(DATA_FILE, encoding="utf-8") as handle:
        document = json.load(handle)
    ledger = _ledger_numbers()
    heat = _earth_heat_j_yr()
    numbers = document["numbers"]
    numbers["h2_electrons_per_joule"]["value"] = 2.0 * ledger["earth_h2_tmol_yr"] * 1.0e12 / heat
    numbers["donor_electrons_per_joule"]["value"] = ledger["earth_donor_electron_tmol_yr"] * 1.0e12 / heat
    numbers["sulfur_and_haze_electrons_per_joule"]["value"] = numbers["donor_electrons_per_joule"]["value"]
    for name, entry in numbers.items():
        elements.check_rule_entry(name, entry, LifePowerError)
    for class_id, couple in document["couples"].items():
        if couple["fuel"] not in SPECTRUM_BAND_FUELS or not couple.get("basis"):
            raise LifePowerError(f"{class_id}: a couple names a fuel of {SPECTRUM_BAND_FUELS} and a basis")
    return document


def _ledger_numbers():
    """`{name: value}` of the two measured electron fluxes (`life_ledger.json` `numbers`)."""
    with open(os.path.join(elements.DATA_DIRECTORY, "life_ledger.json"), encoding="utf-8") as handle:
        numbers = json.load(handle)["numbers"]
    return {name: numbers[name]["value"] for name in ("earth_h2_tmol_yr", "earth_donor_electron_tmol_yr")}


def number(name):
    """The value of the power file's number `name`."""
    return _load()["numbers"][name]["value"]


def couple(class_id):
    """The couple row (`fuel`, `dg_kj_per_electron`, `basis`) of a chemical class; `None` for a class with none (the light classes)."""
    return _load()["couples"].get(class_id)


def unit_mol_c_m2_yr():
    """The unit of the complexity index: the carbon a mole-of-ocean-surface fixes in a year (`life_supply` `ocean_production_mol_c_m2_yr`); a stand-in until GEN.2107."""
    return life_supply.number("ocean_production_mol_c_m2_yr")


def carbon_per_electron(dg_kj_per_electron):
    """mol C fixed per mol of electrons through a couple that frees `dg_kj_per_electron`: the thermodynamic yield `growth_efficiency x |dG| / (carbon_reduction / electrons_per_carbon)`."""
    per_electron_cost = number("carbon_reduction_kj_per_mol") / number("electrons_per_carbon")
    return number("growth_efficiency") * abs(dg_kj_per_electron) / per_electron_cost


def body_heat_j_yr_m2(values):
    """The heat a square metre of the body gives a year, its own and its tide's, J/m2/yr: the supply of every geochemical fuel. No cap."""
    heat = (values.get("internal_heat_flux_w_m2") or 0.0) + (values.get("tidal_flux_w_m2") or 0.0)
    return max(0.0, heat) * constants.SECONDS_PER_YEAR


def electron_flux(fuel, values, water=True):
    """mol of electrons per m2 a year that `fuel` ("h2", "donor", "radiolytic", "sulfur" or "haze") gives a class of the body `values`, before the clock and the dial. `water` is whether the class's solvent is water: its fuel
    then needs the water to reach the rock (`life_supply.contact`); a class that lives in another fluid (dense CO2, a hydrocarbon sea, acid, ammonia water) takes the fluid as in contact with its rock."""
    reach = life_supply.contact(values) if water else 1.0
    redox = values.get("mantle_redox")
    if fuel == "radiolytic":
        return reach * _radiolytic_electrons(values)
    heat = body_heat_j_yr_m2(values)
    if fuel == "h2":
        flux = reach * heat * number("h2_electrons_per_joule") * life_supply.redox_factor("h2_redox", redox)
    elif fuel == "donor":
        flux = reach * heat * number("donor_electrons_per_joule") * life_supply.redox_factor("donor_redox", redox)
    else:
        flux = reach * heat * number("sulfur_and_haze_electrons_per_joule")      # a placeholder: the donor rate on the body's heat; the supply layer's share of the sulfur or the haze still multiplies a class's production (GEN.2228)
    if ocean_oxygen.is_sealed(values):
        flux = min(flux, 4.0 * ocean_oxygen.sink(values))                 # GEN.1825: the reductants a sealed sea floor gives are what its life can eat; the smaller supply limits
    return flux


def _radiolytic_electrons(values):
    """Electrons per m2 a year of the radiolysis of the ground's water: 4 per mol of O2-equivalent of `ocean_oxygen.radiolysis`'s flux."""
    return 4.0 * ocean_oxygen.radiolysis(values)


def chemical_carbon(class_id, values, water=True):
    """mol C/m2/yr a chemical class of `class_id` fixes from its fuel on the body `values` (0 for a class with no couple); `water` as in `electron_flux`."""
    row = couple(class_id)
    if row is None or row["dg_kj_per_electron"] is None:
        return 0.0
    return electron_flux(row["fuel"], values, water) * carbon_per_electron(row["dg_kj_per_electron"])


def donor_limited_carbon(values):
    """mol C/m2/yr the donor electrons of the body allow a light class that needs one (Class 2: 4 electrons a carbon, no free-energy term)."""
    return electron_flux("donor", values) / number("electrons_per_carbon")


def band_power_w_m2(starlight_w_m2, albedo, band_ratio):
    """The power of the star's light in a class's band that the surface takes, W/m2, mean over the sphere: `S (1 - A) / 4 x reference_band_energy_share x band_ratio`, with `band_ratio` the class's
    band share over the Sun's share of 400 to 700 nm times its efficiency (`life_classes.band_ratio` without its cap at 1)."""
    if not starlight_w_m2 or starlight_w_m2 <= 0.0:
        return 0.0
    return starlight_w_m2 * (1.0 - min(max(albedo or 0.0, 0.0), 1.0)) / 4.0 * number("reference_band_energy_share") * band_ratio


def light_carbon(band_power):
    """mol C/m2/yr that `band_power` W/m2 of band light makes: its power times `net_light_efficiency` over the energy of a mole of carbon, per year."""
    return band_power * number("net_light_efficiency") * constants.SECONDS_PER_YEAR / (number("carbon_reduction_kj_per_mol") * 1000.0)


def power_w_m2(carbon_mol_m2_yr):
    """The power, W/m2, of a carbon flux: mol C/m2/yr times the energy of a mole of carbon (`carbon_reduction_kj_per_mol`) over the year."""
    return carbon_mol_m2_yr * number("carbon_reduction_kj_per_mol") * 1000.0 / constants.SECONDS_PER_YEAR


def energy_term(power):
    """0 to 1: the class's energy term from its power budget, W/m2: a log scale between `power_floor_w_m2` (0) and `power_full_w_m2` (1)."""
    low, high = number("power_floor_w_m2"), number("power_full_w_m2")
    if not power or power <= low:
        return 0.0
    return min(1.0, math.log10(power / low) / math.log10(high / low))


def class_flux(life_class, found, world, values):
    """
    What one class does on a body, for the epoch model's `class_fluxes` (docs/design/composition/epoch-stepped-air.md section 7; GEN.2228): `{"carbon_mol_m2_yr", "power_w_m2", "electrons_mol_m2_yr"}` from the physics above, with
    the body's `values` read at the step (its air's partial pressures, heat and water). The electrons are the limiting fuel's (0 for a light class whose light is the limit).
    """
    from planetgen.physics import life_classes
    carbon = life_classes.carbon_fixed(life_class, found, world, values)
    couple_row = couple(life_class.id)
    electrons = electron_flux(couple_row["fuel"], values, life_class.solvent["medium"] == "water") if couple_row else 0.0
    return {"carbon_mol_m2_yr": carbon, "power_w_m2": power_w_m2(carbon), "electrons_mol_m2_yr": electrons}


def nitrogen_burial_mol_yr(carbon_buried_mol_yr):
    """The nitrogen, mol a year, that a biosphere burying `carbon_buried_mol_yr` takes out of the air with it (`nitrogen_per_carbon`): the N2 sink of life that the air did not have before GEN.2228."""
    return carbon_buried_mol_yr * number("nitrogen_per_carbon")
