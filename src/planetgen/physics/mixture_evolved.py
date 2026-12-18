# planetgen/physics/mixture_evolved.py

"""
Evolved secondary air and frost-equilibrium air (GEN.479; part 05 section 6 of the atmosphere research)
=======================================================================================================

The `j` rows of the recipes (Venus-like, Mars-like, Titan-like, Pluto-like and the abiotic-oxygen world) are class recipes whose
Solar System bodies are TEST rows of the research, never presets. This module draws each as chemistry on the same pieces as the
rocky family and gives the pieces their own seeded design brackets, each a stand-in for the research item that will replace it.

* **Oxidized terrestrial (`j1` Venus-like, `j2` Mars-like): the outgassed gas at high redox, minus its water and its sulfur.**
  Part 05 section 6.1: take the outgassed mixture, remove the water by escape or condensation, keep the nitrogen inventory and the
  radiogenic argon. The first stage is `mixture_rocky.volcanic_gas`; the water is removed down to the share `WATER_RESIDUAL` of the
  hydrogen, and the sulfur the surface sulfates and the cloud keep is
  taken out down to `SULFUR_SINK`; the rest cools to the surface or quench temperature (`mixture_rocky.cool`) with the oxygen
  fugacity held at the body's redox, because the crust's sulfates and ferric iron buffer an old dry air (it is CO2 with 3 percent N2 and
  a few ppm of CO and water, as Venus is). A Mars-like body's carbon dioxide ice and carbonate sink is the freeze-out of the
  pressure bookkeeping (GEN.452), applied to this gas. A crust's buffer needs a crust: over a surface hot enough to melt its rock the air is held by the melt, at the
  body's own redox (`held_diw`, GEN.1936).
* **Abiotic oxygen (`j5`).** The outgassed gas, its carbon, nitrogen and sulfur rescaled to a carbon of `CARBON_PER_OCEAN_WATER` per molecule of the
  surface water of one ocean to 1 percent of the body's mass (`OCEAN_WATER_WT_PERCENT`) added to it; the
  hydrogen of the water escapes (the fraction `WATER_PHOTOLYSED`) and the oxygen it leaves behind stays in the closed gas, except for
  the share `OXYGEN_ESCAPE` that leaves with the hydrogen (GEN.1769 slice 1: 90 to 99 percent of the oxygen the photolysis makes is lost to space, [R3946]; the hydrogen drags it along, [R4774]; the O2 builds to tens or hundreds of bar around a late M dwarf only for the very wet bodies, [R2769]). Nothing holds the oxygen fugacity here: the gas is free to have O2. The
  magma ocean's uptake (at most 10 percent of the oxygen in [R3946], most of it in [R4774]) and the crust's iron and sulfur are the next slices of GEN.1769.
* **Titan-like (`j3`): nitrogen and methane at the methane's saturation.** The nitrogen is the balance, and it is the nitrogen of the
  body's ammonia ice (GEN.821): the share `AMMONIA_OUTGASSED` of the ammonia leaves the interior and the share `AMMONIA_TO_N2` of
  that is converted to N2 ([R1282], section 4.2), added to what the rocky inventory degasses; the methane is the
  surface's humidity `TITAN_HUMIDITY` of the saturation pressure at the surface temperature over the pressure of the air (the
  lakes and the damp ground are the reservoir), hydrogen a trace of the methane's photolysis (`TITAN_HYDROGEN`).
* **Frost equilibrium (`j4`, Pluto and Triton).** Each gas stands over the surface ice at the pressure of an ideal solution,
  `p_i = chi_i p_sat,i(T)` (Raoult), with nitrogen ice the balance of the ice; the nitrogen sets the total. The ice mixing
  ratios are open (`FROST_ICE`): Pluto's measured 3e-3 of methane in the nitrogen ice gives 1e-7 of methane in the gas at 40 K,
  where the air has 3e-3, so the methane that the air holds sits in methane-rich ice; the bracket spans both.
"""

import dataclasses

from planetgen.physics import mixture_oxygen, mixture_rocky, oxygen_fugacity, saturation, species_thermo, tidal_heating, tidal_rheology
from planetgen.physics.mixture_base import MixtureDraw, NotApplicable, atoms_of, bracket, finish, require

WATER_RESIDUAL = (1e-6, 1e-4, "log")
"""tuple: The share of the hydrogen a water-lost body keeps (Venus keeps 20 ppm of water in 96.5 percent carbon dioxide, TEST)."""

SULFUR_SINK = (1e-4, 1e-2, "log")
"""tuple: The share of the outgassed sulfur that stays in the air of a Venus-like or Mars-like body after the surface sulfates and the
cloud take the rest (Venus has 150 ppm of SO2 in CO2, a share of about 1e-4 of the BSE sulfur to carbon of 1.7; TEST); design."""

AIR_BUFFER_DIW = (9.1, 10.8, "uniform")
"""tuple: The oxygen fugacity a warm, dry, oxidized air holds, log10 units above iron-wuestite (GEN.1670). It is the crust's magnetite-hematite buffer,
not the mantle's: Venus's air at 0 km (735 K) holds 10^-21.7 to 10^-20.0 bar of oxygen, "indistinguishable, within the uncertainties of the
thermodynamic data, from the magnetite-hematite phase boundary" [R5251]; on the iron-wuestite fit of `oxygen_fugacity` at 735 K that is IW+9.1 to
IW+10.8, the bracket. Applied as a constant offset at the cooler surface temperatures too (the buffers run close to parallel; the
air above 0.7 km is more oxidizing still), which the source does not reach: tier 3, tweak level 1 (AM100). It is a buffer of solid rock: from the surface solidus of the
rock to its liquidus the held level falls to the body's own redox, and over a molten surface it is the body's own (`held_diw`, GEN.1936)."""

WATER_PHOTOLYSED = (0.3, 1.0, "uniform")
"""tuple: The share of the water an abiotic-oxygen world loses its hydrogen from (the tail of Luger and Barnes: up to ten oceans); design."""

OCEAN_WATER_WT_PERCENT = (0.0233, 1.0, "log")
"""tuple: The water an abiotic-oxygen world's surface holds before its hydrogen is lost, weight percent of the body: one Earth ocean (0.0233 percent of the
Earth's mass) up to 1 percent, about 43 oceans. The papers consider one to ten oceans [R2769]; the Boss asked for the range widened (GEN.1769 slice 2, 5:45 PM EST 11-20) so the water-rich rocky worlds an M dwarf's long
bright youth can dry are in it too. Above 1 percent the dry oxygen share does not change in the measured draws (the carbon and the steam that stay grow with the water). [Stand-in 6.7 AM4, tier T6, tweak L3.]"""

CARBON_PER_OCEAN_WATER = (0.01, 0.2, "log")
"""tuple: The carbon of an abiotic-oxygen world's gas per water molecule of its oceans, mole per mole: the Earth's atmosphere and carbonate
crust hold about 5e19 kg of carbon against 1.4e21 kg of ocean, 0.054 per molecule; a design bracket around it that GEN.481 replaces."""

OXYGEN_ESCAPE = (0.90, 0.99, "uniform")
"""tuple: The share of the oxygen the lost water leaves that escapes to space with the hydrogen instead of the air keeping it: "between 90 to 99 % of the total oxygen produced by photolysis of water vapor is lost to
space" ([R3946: Sec. 5.2], for both of its XUV models); the hydrogen escaping by the diffusion limit drags the oxygen with it while its share in the upper air is a few percent or less ([R4774: Sec. 3.1]). [Stand-in 6.7 AM6, tier T2 confident unverified, tweak L0.]"""

TITAN_HUMIDITY = (0.3, 1.0, "uniform")
"""tuple: The methane's relative humidity at the surface (Titan: 5.65 percent near the surface at 94 K against a saturation of 12 percent;
the measured humidity is about 0.5; [R3289])."""

TITAN_HYDROGEN = (3e-4, 3e-3, "log")
"""tuple: The hydrogen mole fraction of a methane atmosphere (Titan 1.0e-3 +/- 0.16e-3, [R3289], TEST); design bracket around it."""

AMMONIA_OUTGASSED = (0.0081, 0.048, "log")
"""tuple: The share of a body's ammonia that leaves its interior as a gas, epsilon of [R1282] (Planetary and Space Science, section
4.2, Table 2): 0.81 to 4.80 percent across the interior models of Fortes (methane clathrate, pure water ice, light and dense ocean, FeS and iron
core), for the nitrogen Titan's air holds."""

AMMONIA_PER_WATER = (0.002, 0.015, "log")
"""tuple: The ammonia in the ice of a body that drew none, mole per mole of its water: the 0.2 to 1.5 percent that [R1282] (section 4.2)
take from the comets (NH3/H2O of the cometary ice)."""

AMMONIA_TO_N2 = (0.1, 1.0, "log")
"""tuple: The share of the outgassed ammonia that ends as N2, xi of [R1282] (at most 1, the paper gives no best estimate; the 0.1 floor is
a design bound, registry row AM87)."""

NH3_G_MOL = 17.03052
"""float: The molar mass of ammonia, g/mol."""

FROST_ICE = {"CH4": (3e-3, 0.3, "log"), "CO": (1e-3, 0.1, "log")}
"""dict: The mole fraction of each minor gas in the surface ice (the rest is nitrogen), stand-ins for the research item on the ice
composition of cold bodies (part 05 section 6.2: the vapor-pressure relations of the ices are the Fray and Schmitt ones)."""

TITAN_MAX_METHANE = 0.5
"""float: The methane share the nitrogen-methane gas is held at when the saturation exceeds the pressure of the air."""

FAMILY_OF_ROW = {"j1": "venus", "j2": "mars", "j3": "titan", "j4": "frost", "j5": "abiotic-oxygen"}
"""dict: The `j` row -> the family the result records."""

FAMILIES = tuple(FAMILY_OF_ROW.values())


def _saturation_bar(formula, temperature_k):
    curve = saturation.saturation(formula, temperature_k)
    if curve.status == saturation.ABOVE_CRITICAL:
        raise NotApplicable(f"{formula} has no saturation pressure at {temperature_k} K (above its critical point)")
    return curve.pressure_pa / saturation.BAR_TO_PA


def _from_fractions(fractions, *, family, recipe, temperature_k, pressure_bar, inventory, constants):
    total = sum(fractions.values())
    return MixtureDraw(
        mole_fractions=dict(sorted(((formula, value / total) for formula, value in fractions.items() if value > 0.0),
                                   key=lambda item: -item[1])),
        family=family, drawn={group: drawn.name for group, drawn in recipe.groups.items()}, redox_diw=None,
        temperature_k=temperature_k, pressure_bar=pressure_bar, inventory=inventory, constants=constants)


def held_diw(redox_diw, crust_diw, surface_k):
    """
    The oxygen fugacity the surface holds an oxidized air at, log10 units above iron-wuestite (GEN.1936; registry row AM100).

    Under the solidus of the rock at the surface (`tidal_heating.solidus_k(0)`, 1,425 K) the crust holds it: its magnetite and hematite, at `crust_diw` (a draw of `AIR_BUFFER_DIW`), and
    never under the mantle's own `redox_diw`. A crust's buffer needs a crust. From the liquidus (`tidal_heating.liquidus_k(0)`, 1,875 K) the surface is melt, whose iron is the mantle's:
    the air is held at the body's own redox. Between the two the rock is part crust and part melt, and the held level goes from the one to the other with the melt share
    (`tidal_rheology.melt_fraction`, linear in the temperature), so nothing jumps where a surface starts to melt.

    Before GEN.1936 the crust's level was held at any temperature the gas is solved at (up to 5,000 K): at 3,268 K under 8,226 bar it asked for 10^8.6 bar of oxygen, the solve was
    held at nine tenths of the pressure (`gas_equilibrium.MAX_HELD_O2_SHARE`) and the body stored an air that was 81 percent oxygen, set by a crust it cannot have.

    Args:
        redox_diw (float): The body's own redox (`mixture_rocky.volcanic_gas`).
        crust_diw (float): The level of the crust's buffer.
        surface_k (float): The surface temperature, K.
    """
    melt = tidal_rheology.melt_fraction(surface_k, tidal_heating.solidus_k(0.0), tidal_heating.liquidus_k(0.0))
    return redox_diw + (1.0 - melt) * max(crust_diw - redox_diw, 0.0)


def _redox_oxygen_by_element(equilibrium):
    """
    `(hydrogen's, carbon's, sulfur's)` parts of the oxygen the gas of `equilibrium` holds beyond its water, carbon dioxide and sulfur dioxide, in atoms (negative for a reduced gas; GEN.2016): a species'
    oxygen goes to its carbon first (two per carbon), then to its sulfur, and the rest to its hydrogen (half an atom per hydrogen), so carbon monoxide's lack of oxygen is the carbon's, hydrogen sulfide's
    the sulfur's and molecular hydrogen's the hydrogen's. The three parts add to the gas's `O - H/2 - 2 C - 2 S`.
    """
    part_hydrogen = part_carbon = part_sulfur = 0.0
    for name, moles in equilibrium.moles.items():
        counts = species_thermo.SPECIES[name].elements
        oxygen, carbon, sulfur = counts.get("O", 0.0), counts.get("C", 0.0), counts.get("S", 0.0)
        to_carbon = min(oxygen, 2.0 * carbon)
        to_sulfur = min(oxygen - to_carbon, 2.0 * sulfur)
        part_carbon += moles * (to_carbon - 2.0 * carbon)
        part_sulfur += moles * (to_sulfur - 2.0 * sulfur)
        part_hydrogen += moles * (oxygen - to_carbon - to_sulfur - counts.get("H", 0.0) / 2.0)
    return part_hydrogen, part_carbon, part_sulfur


def evolved_oxidized(subject, recipe, row, supply=None):
    """
    The gas of a Venus-like (`j1`), Mars-like (`j2`) or abiotic-oxygen (`j5`) body.

    Args:
        subject (Subject): As `mixture_rocky.outgassed_mixture` reads.
        recipe (RecipeDraw): With the evolved row drawn in group `j`.
        row (str): `j1`, `j2` or `j5`.
        supply (callable, optional): The share of each element of the delivered inventory that the surface holds
            (`mixture_rocky.volcanic_gas`).
    """
    constants = {}
    volcanic, redox, inventory = mixture_rocky.volcanic_gas(subject, recipe, constants, supply)
    atoms = atoms_of(volcanic)
    held = None
    if row in ("j1", "j2"):
        atoms["H"] = atoms.get("H", 0.0) * bracket(constants, "water_residual", WATER_RESIDUAL)
        atoms["S"] = atoms.get("S", 0.0) * bracket(constants, "sulfur_sink", SULFUR_SINK)
        atoms.pop("O", None)
        # the crust buffers the oxygen: its magnetite and hematite, sulfates and ferric iron take what the lost water's oxygen leaves,
        # at the crust's buffer (`AIR_BUFFER_DIW`) and never below the mantle's redox; a molten surface has no crust and holds the air at the body's own (GEN.1936)
        held = held_diw(redox, bracket(constants, "air_buffer_diw", AIR_BUFFER_DIW), subject["ts_k"])
        constants["air_held_diw"] = held
    else:
        ocean = 2.0 * bracket(constants, "ocean_water_wt_percent", OCEAN_WATER_WT_PERCENT) / mixture_rocky.AMU_G_MOL["H2O"]
        carbon = ocean / 2.0 * bracket(constants, "carbon_per_ocean_water", CARBON_PER_OCEAN_WATER)
        # the oxygen the volcanic gas has beyond its water, carbon dioxide and sulfur dioxide is its redox (negative for a reduced gas); it stays per
        # carbon atom like the nitrogen and the sulfur, and the oxygen of the carbon and sulfur that replace the gas's follows them, so the old gas's oxygen
        # is not left free in the new one (GEN.1769 slice 2: it was 0.004 to 0.006 atoms per 100 g against 0.00005 to 0.0001 that the photolysis leaves)
        old_carbon, old_sulfur = atoms.get("C", 0.0), atoms.get("S", 0.0)
        part_hydrogen, part_carbon, part_sulfur = _redox_oxygen_by_element(volcanic)
        # GEN.2016: each element's part of the oxygen follows its own element (the whole excess multiplied by new over old carbon went to 2e13 times and negative when the carbon
        # sink had emptied the old gas of carbon, and the oxygen was dropped in silence); the hydrogen's part stays with the old hydrogen, which the row keeps, the carbon's follows the
        # carbon that replaces the gas's, the sulfur's the new sulfur (set below), and each is at most what its element can carry
        excess = part_hydrogen
        # GEN.1813: nitrogen and sulfur stay per carbon atom of the delivered inventory times the share the surface holds: `supply` carries the sulfate and
        # sulfide sinks of `sulfur_balance` (and the nitrogen's melt share), which the delivered ratio skipped (a 600 K ocean world kept 265 kPa of H2S whatever the
        # sinks did). The carbon is the ocean's, so its own share is not read.
        shares = {} if supply is None else supply(inventory)
        for symbol in ("N", "S"):
            atoms[symbol] = carbon * inventory[symbol] / inventory["C"] * min(shares.get(symbol, 1.0), 1.0)
        atoms["C"] = carbon
        excess += part_carbon * (carbon / old_carbon if old_carbon > 0.0 else 0.0) + part_sulfur * (atoms["S"] / old_sulfur if old_sulfur > 0.0 else 0.0)
        atoms["H"] = atoms.get("H", 0.0) + ocean
        atoms["O"] = excess + atoms["H"] / 2.0 + 2.0 * (atoms["C"] + atoms["S"])
        lost = atoms["H"] * bracket(constants, "water_photolysed", WATER_PHOTOLYSED)
        atoms["H"] -= lost
        atoms["O"] -= (lost / 2.0) * bracket(constants, "oxygen_escape", OXYGEN_ESCAPE)
    if subject.get("carbon_rock"):
        # GEN.1920: a body of carbon rock (silicon carbide and graphite) has no ferric silicate crust for the magnetite-hematite buffer, but graphite: the oxygen is held at
        # the graphite buffer of its carbon-oxide gas (`oxygen_fugacity.graphite_buffer_log_fo2`), ten orders of magnitude lower, and the oxygen of the gas is the buffer's
        temperature = min(max(subject["ts_k"], mixture_rocky.MIN_EQUILIBRIUM_K), mixture_rocky.MAX_EQUILIBRIUM_K)
        held = oxygen_fugacity.delta_iw(oxygen_fugacity.graphite_buffer_log_fo2(temperature, subject["pressure_bar"]), temperature)
        constants["graphite_buffer_diw"] = held
        atoms.pop("O", None)
    atoms = {symbol: value for symbol, value in atoms.items() if value > 0.0}
    result = mixture_rocky.cool(atoms, subject, constants, held_diw=held, quenched=False)
    draw_result = finish(result, family=FAMILY_OF_ROW[row], drawn={group: drawn.name for group, drawn in recipe.groups.items()},
                         redox_diw=redox, inventory=inventory, constants=constants, supplied=True)
    if row == "j5":
        capped = mixture_oxygen.cap_oxygen(draw_result.mole_fractions, mixture_oxygen.ABIOTIC_O2_MAX)
        # The oxygen over the cap is the crust's: the other gases keep their moles, so the air is what they make at the new shares.
        others = draw_result.moles * (1.0 - draw_result.mole_fractions.get("O2", 0.0))
        draw_result = dataclasses.replace(draw_result, mole_fractions=capped, moles=others / (1.0 - capped.get("O2", 0.0)))
    return draw_result


def _ammonia_nitrogen(subject, constants):
    """
    The nitrogen atoms per 100 g of mantle that the body's ammonia ice has outgassed as N2 (GEN.821; [R1282] equation 41, with the
    ammonia read off the body, or the cometary share of its water when the makeup holds none): `AMMONIA_OUTGASSED` times `AMMONIA_TO_N2` of the ammonia, one nitrogen atom per
    molecule. 0 for a body whose subject carries no ammonia or no rock.
    """
    rock = subject.get("rock_mass_fraction")
    if not rock or rock <= 0.0:
        return 0.0
    ammonia = subject.get("nh3_mass_fraction") or 0.0
    if ammonia <= 0.0:       # a body whose makeup drew no ices but water (a moon's): the ammonia is the cometary share of its water
        water = subject.get("water_mass_fraction") or 0.0
        ammonia = bracket(constants, "ammonia_per_water", AMMONIA_PER_WATER) * water * NH3_G_MOL / mixture_rocky.AMU_G_MOL["H2O"]
    if ammonia <= 0.0:
        return 0.0
    outgassed = bracket(constants, "ammonia_outgassed", AMMONIA_OUTGASSED)
    converted = bracket(constants, "ammonia_to_n2", AMMONIA_TO_N2)
    return 100.0 * outgassed * converted * ammonia / (NH3_G_MOL * rock)


def titan_like(subject, recipe, supply=None):
    """
    The nitrogen-methane gas of a cold body with a thick air (`j3`), from the surface temperature and the pressure of the air; its
    moles are the nitrogen the surface holds (`supply` of the delivered inventory, as for the rocky family) over the nitrogen's share.
    """
    require(subject, ("ts_k", "pressure_bar", "age_gy"))
    constants = {}
    inventory = mixture_rocky.rocky_inventory(subject, recipe, constants)
    nitrogen = mixture_rocky.surface_budget(inventory, supply).get("N", 0.0) + _ammonia_nitrogen(subject, constants)
    if nitrogen <= 0.0:
        raise NotApplicable("no nitrogen has reached the surface")
    temperature, pressure = subject["ts_k"], subject["pressure_bar"]
    humidity = bracket(constants, "methane_humidity", TITAN_HUMIDITY)
    saturation_bar = _saturation_bar("CH4", temperature)
    methane = min(humidity * saturation_bar / pressure, TITAN_MAX_METHANE)
    hydrogen = bracket(constants, "hydrogen_fraction", TITAN_HYDROGEN)
    constants["methane_saturation_bar"] = saturation_bar
    result = _from_fractions({"N2": 1.0 - methane - hydrogen, "CH4": methane, "H2": hydrogen}, family="titan", recipe=recipe,
                             temperature_k=temperature, pressure_bar=pressure, inventory=inventory, constants=constants)
    return dataclasses.replace(result, moles=0.5 * nitrogen / result.mole_fractions["N2"])


def frost_equilibrium(subject, recipe):
    """
    The gas over a surface of nitrogen, methane and carbon monoxide ice (`j4`): the partial pressure of each is its ice mole
    fraction times its saturation pressure at the surface temperature, and the nitrogen sets the pressure the air has.
    """
    require(subject, ("ts_k",))
    constants = {}
    temperature = subject["ts_k"]
    ice = {formula: bracket(constants, f"ice_{formula.lower()}", spec) for formula, spec in FROST_ICE.items()}
    ice["N2"] = 1.0 - sum(ice.values())
    if ice["N2"] <= 0.0:
        raise NotApplicable("the minor ices exceed the nitrogen ice")
    partial = {formula: share * _saturation_bar(formula, temperature) for formula, share in ice.items()}
    total = sum(partial.values())
    return _from_fractions(partial, family="frost", recipe=recipe, temperature_k=temperature, pressure_bar=total,
                           inventory=ice, constants=constants)


def draw(subject, recipe, family, supply=None):
    """The mixture of a body whose recipe drew an evolved or cold-body row (`family` is `FAMILY_OF_ROW`'s value for it)."""
    if family == "titan":
        return titan_like(subject, recipe, supply)
    if family == "frost":
        return frost_equilibrium(subject, recipe)
    row = recipe.groups["j"].name
    return evolved_oxidized(subject, recipe, row, supply)
