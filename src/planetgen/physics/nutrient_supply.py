# planetgen/physics/nutrient_supply.py

"""
The phosphorus a world's rock gives its life, and the oxygen that phosphorus can bury (stand-ins PSP1 to PSP18, report `reports/nutrient-supply-law-2026-12-26/`)
===========================================================================================================================================================

Net oxygen needs a net burial of organic carbon, and over geological time the carbon that can be buried is capped by the reactive phosphorus that reaches the sea (or whatever solvent reservoir the body has) times the carbon to
phosphorus ratio of what is buried. This module is that chain, in SI units, with no database and no Earth constant outside the ones the registry names (PSP7 and PSP12 are Earth-anchored and say so):

1. *Rock.* Phosphorus sits in apatite; the rock's phosphorus mass fraction `p_mass_fraction` is the caller's (the crust composition), as are its density and the apatite grain size.
2. *Denudation.* In a steady state the rock removed equals the rock raised, `D = U` (`mobile_lid_uplift_m_s` for plate tectonics; a stagnant lid's `U` is its resurfacing). It cannot pass what the rivers can carry,
   the stream power capacity `E_cap` (`stream_power_capacity_m_s`, shear stress `rho_w g R S`, so gravity enters as `(rho_w g)^1.5`, with the slope held under the rock's friction angle and the relief under the strength limit `sigma_c / (rho g)`).
   `denudation_m_s` is the smaller of the two; a dry world's capacity is nothing and so is its supply.
3. *Kinetics.* An apatite grain of radius `r` dissolves in `tau_diss = r / (R Vm)` (a shrinking sphere), with the rate `R` of the Arrhenius, acid-order law of Guidry and Mackenzie as printed by Hao et al.
   (`apatite_rate_mol_m2_s`: activation 34.7 kJ/mol, order 0.81 in H+, and `[H+] ~ sqrt(pCO2)`). The rock stays in the weathering zone `tau_res = h / D`, where the regolith depth `h` is the one at which soil production
   `P0 exp(-h / h0)` balances `D` (`regolith_depth_m`; bare rock when `D >= P0`). The fraction freed is `1 - exp(-tau_res / tau_diss)` (`released_fraction`). So fast erosion gives much rock and little release, slow erosion the
   reverse, and the flux of freed phosphorus per area peaks between: the supply-limited and kinetic-limited regimes of the weathering literature, arising and not drawn.
4. *Runoff cap.* The freed phosphorus leaves in the water that runs off; it cannot pass `q C_eq` per area (`dissolved_cap_mol_yr`). The phosphorus not dissolved, whether unreleased or over the cap (mass is kept), leaves as particles of which `PARTICLE_REACTIVE_SHARE` is reactive.
5. *The sea.* Of the reactive phosphorus the share buried with organic matter is the sinking share (`organic_burial_share`: the Martin curve `(z / z0)^-b` of the export that reaches the floor, so gravity and the water's depth
   enter) times `ORGANIC_BURIAL_SCALE`. The oxygen is the buried phosphorus times the carbon to phosphorus ratio of burial (`C_TO_P_BURIAL`), one mole of oxygen to a mole of carbon (`oxygen_source_mol_yr`).
6. *The floor.* Meteoritic phosphorus (`meteoritic_p_mol_yr`) is a supply on any body, and the only one of a body with no land.

Units: lengths m, times s unless a name ends `_yr` (then per year), amounts mol of P (or of C, O2 where named), fluxes mol per year. Every constant below carries its registry row (docs/design/research/gap-filling-plan.md
section 6.352), tier and tweak level. Nothing here is read by the generation yet (the wiring register names the item).
"""

import math

# --- apatite kinetics (PSP1 to PSP4) ------------------------------------------------------------------------------------

GAS_CONSTANT_J_MOL_K = 8.314462618
"""float: The gas constant, J per mol per K (CODATA; Hao et al. print 0.008 kJ/(mol K), a rounding)."""

APATITE_ACTIVATION_J_MOL = 34.7e3
"""float: The activation energy of apatite dissolution, J/mol (Guidry and Mackenzie as printed by Hao et al.; 8.3 kcal/mol in the dissertation's abstract; stand-in PSP1, tier T2, tweak L0)."""

APATITE_H_ORDER = 0.81
"""float: The reaction order in H+ of apatite dissolution for 2 < pH < 5.5 (the same source; stand-in PSP2, tier T2, tweak L0)."""

REFERENCE_TEMPERATURE_K = 298.15
"""float: The temperature of the reference rate, K (laboratory standard)."""

REFERENCE_PH = 4.0
"""float: The acidity of the reference rate (inside the order's range; a water in balance with about 0.3 bar of CO2; stand-in PSP3, tier T2, tweak L0)."""

REFERENCE_RATE_MOL_M2_S = 2.0e-9
"""float: The apatite dissolution rate at `REFERENCE_TEMPERATURE_K` and `REFERENCE_PH`, mol per square meter of grain surface per second. READ in the mixed-flow reactor rates of natural fluorapatite at 25 C (Chairat, Schott, Oelkers,
Lartigue and Harouiya): log r of -8.33 at pH 3.7 and -8.75 at pH 4.5 (their Table 1, 15 to 30 percent error), so about 3e-9 at pH 4 by interpolation, and 1.7e-9 from their fit `r = 6.61e-6 a(H+)^0.9`; 2e-9 sits between, bracket 1e-9 to 4e-9
(stand-in PSP3, tier T2, tweak L0). The order 0.9 of that fit and the 0.81 of `APATITE_H_ORDER` differ, both inside the bracket of PSP2. Replaced the first guess of 1e-10, which was too low by about 20."""

HENRY_CO2_MOL_L_BAR = 10 ** -1.47
"""float: The solubility of CO2 in water at 25 C, mol per litre per bar (textbook value, recalled; stand-in PSP4, tier T2, tweak L0)."""

CARBONIC_K1 = 10 ** -6.35
"""float: The first dissociation constant of carbonic acid at 25 C, mol per litre (textbook value, recalled; stand-in PSP4, tier T2, tweak L0)."""

APATITE_MOLAR_VOLUME_M3_MOL = 504.3e-3 / 3190.0
"""float: The molar volume of fluorapatite, Ca5(PO4)3F: molar mass 504.3 g/mol over a density of 3190 kg/m3 (mineral data, recalled; stand-in PSP5, tier T2, tweak L0)."""

SECONDS_PER_YEAR = 3.15576e7
"""float: Seconds in a Julian year (derived: 365.25 days of 86400 s)."""

PHOSPHORUS_MOLAR_MASS_KG_MOL = 30.974e-3
"""float: The molar mass of phosphorus, kg/mol (measured, IUPAC)."""

# --- relief and erosion (PSP6 to PSP9) -----------------------------------------------------------------------------------

WATER_DENSITY_KG_M3 = 1000.0
"""float: The density of the runoff, kg/m3 (measured, liquid water; a body whose rivers are another liquid passes its own density)."""

STREAM_POWER_AREA_EXPONENT = 0.5
"""float: `m` of the stream power law `E = k (rho g)^1.5 (q A)^m S^n` (the usual 0.5; recalled, not opened; stand-in PSP6, tier T3, tweak L0)."""

STREAM_POWER_SLOPE_EXPONENT = 1.0
"""float: `n` of the same law (the usual 1; stand-in PSP6, tier T3, tweak L0)."""

STREAM_POWER_COEFFICIENT = 1.0e-9
"""float: `k` of the stream power law in the units that make `E` m/s from SI inputs. NOT READ and the one hand-tuned erosion constant: it fixes the capacity only, which sets the denudation only on dry or flat bodies where
it is smaller than the uplift; bracket 1e-11 to 1e-7 (stand-in PSP7, tier T9, tweak L3)."""

FRICTION_ANGLE_DEG = 33.0
"""float: The angle of repose of the regolith, degrees, which holds the slope of any hillslope and channel; it does not depend on gravity (recalled; stand-in PSP8, tier T3, tweak L0)."""

ROCK_COMPRESSIVE_STRENGTH_PA = 2.0e8
"""float: The compressive strength of crustal rock, Pa, that sets the tallest relief `sigma_c / (rho g)` (educated guess from physics; stand-in PSP9, tier T6, tweak L1)."""

MOBILE_LID_UPLIFT_REFERENCE_M_S = 1.0e-4 / SECONDS_PER_YEAR
"""float: The mean uplift of a plate-tectonic body's land at the reference heat flow, m/s (0.1 mm a year). EARTH-ANCHORED: the order of the denudation of the continents; replaced by a plate speed model (stand-in PSP10, tier T7, tweak L3)."""

MOBILE_LID_HEAT_FLUX_REFERENCE_W_M2 = 0.087
"""float: The reference mantle heat flow of the uplift rate above, W/m2 (the Earth's mean surface heat flow, recalled; stand-in PSP10, tier T7, tweak L3)."""

MOBILE_LID_HEAT_EXPONENT = 2.0
"""float: Plate speed rises as the square of the heat flow in boundary layer theory (recalled; stand-in PSP10, tier T7, tweak L0)."""

# --- regolith and release (PSP11) ----------------------------------------------------------------------------------------

SOIL_PRODUCTION_MAX_M_S = 2.0e-4 / SECONDS_PER_YEAR
"""float: `P0` of the soil production law `P0 exp(-h / h0)`, m/s (0.2 mm a year; the humped law of the soil production literature, recalled; stand-in PSP11, tier T3, tweak L0)."""

SOIL_PRODUCTION_DEPTH_M = 0.4
"""float: `h0`, the depth that cuts the soil production by e, m (recalled; stand-in PSP11, tier T3, tweak L0)."""

MINIMUM_REGOLITH_M = 0.01
"""float: The thickness of the weathering rind of bare rock, m (about a grain; stand-in PSP11, tier T6, tweak L1)."""

APATITE_GRAIN_RADIUS_M = 5.0e-5
"""float: The radius of the accessory apatite grains of crustal rock, m (50 micrometers; recalled; stand-in PSP12, tier T3, tweak L0)."""

# --- the runoff cap and the particles (PSP13) --------------------------------------------------------------------------

EQUILIBRIUM_P_MOL_M3 = 1.0e-3
"""float: The dissolved phosphorus a water in balance with apatite holds, mol per cubic meter (1 micromolar). Educated guess from the solubility of apatite in weakly acid water, lowered from 10 micromolar so that the Earth analog lands in the band of Hao et al.'s
bioavailable phosphorus (so it is nudged inside its bracket, 1e-4 to 1e-1); Hao et al. give log K values whose reactions the fetch did not make clear (stand-in PSP13, tier T6, tweak L1)."""

PARTICLE_REACTIVE_SHARE = 0.1
"""float: The share of the apatite that leaves unreleased, as particles, that is reactive in the sea (educated guess; the detrital phosphorus of Hao et al.'s table is the biggest and least certain term; bracket 0.05 to 0.2;
stand-in PSP14, tier T6, tweak L3)."""

# --- the sea (PSP15, PSP16) ---------------------------------------------------------------------------------------------------

EXPORT_REFERENCE_DEPTH_M = 100.0
"""float: `z0` of the Martin curve, the depth at which the export is counted, m (recalled; stand-in PSP15, tier T3, tweak L0)."""

MARTIN_EXPONENT = 0.858
"""float: `b` of the Martin curve `(z / z0)^-b` of the share of the export that reaches depth `z` (Martin et al., recalled, not opened; stand-in PSP15, tier T3, tweak L0)."""

ORGANIC_BURIAL_SCALE = 6.0
"""float: The ratio of the phosphorus buried with organic matter to the phosphorus the Martin curve says reaches the floor, 23 Gmol a year of 92 over a floor share of 0.042 at 4 km. EARTH-ANCHORED, the one place the sea
is fitted to the modern Earth; replaced by a sedimentation and redox model (stand-in PSP16, tier T9, tweak L4)."""

MAXIMUM_ORGANIC_SHARE = 0.5
"""float: The most of the reactive phosphorus that the organic burial can take (educated guess; stand-in PSP16, tier T6, tweak L1)."""

C_TO_P_BURIAL = 250.0
"""float: The carbon to phosphorus ratio of buried organic matter, mol C per mol P (Redfield 106 raised by the preferential regeneration of phosphorus; bracket 106 to 1000, the stressed cells of Kipp and Stuekeen; recalled; stand-in PSP17,
tier T3, tweak L0)."""

METEORITIC_P_MASS_FRACTION = 1.0e-3
"""float: The phosphorus share of chondritic dust by mass (about 0.1 percent, Lodders, recalled; stand-in PSP18, tier T3, tweak L0)."""


def h_ion_mol_l(pco2_bar):
    """The H+ of pure water in balance with CO2 at `pco2_bar` (bar), mol per litre: `sqrt(K_H K1 p)` (derived: the first dissociation only; 0 for no CO2)."""
    return math.sqrt(HENRY_CO2_MOL_L_BAR * CARBONIC_K1 * max(pco2_bar, 0.0))


def apatite_rate_mol_m2_s(temperature_k, pco2_bar=None, ph=None):
    """
    The dissolution rate of apatite, mol per square meter of grain surface per second, at `temperature_k` and the acidity of CO2 at `pco2_bar` (or of `ph` when it is given, for an acid other than carbonic).
    `R = R_ref exp(-Ea / Rg (1 / T - 1 / T_ref)) ([H+] / [H+]_ref)^0.81`. 0 when neither acidity is given or the CO2 is nothing.
    """
    if ph is not None:
        h_ion = 10.0 ** -ph
    elif pco2_bar is not None:
        h_ion = h_ion_mol_l(pco2_bar)
    else:
        return 0.0
    if h_ion <= 0.0 or temperature_k <= 0.0:
        return 0.0
    arrhenius = math.exp(-APATITE_ACTIVATION_J_MOL / GAS_CONSTANT_J_MOL_K * (1.0 / temperature_k - 1.0 / REFERENCE_TEMPERATURE_K))
    return REFERENCE_RATE_MOL_M2_S * arrhenius * (h_ion / 10.0 ** -REFERENCE_PH) ** APATITE_H_ORDER


def grain_dissolution_time_s(rate_mol_m2_s, grain_radius_m=APATITE_GRAIN_RADIUS_M):
    """The time a sphere of apatite of `grain_radius_m` takes to dissolve at `rate_mol_m2_s` (derived: `dr/dt = -R Vm`, so `r / (R Vm)`); infinite at a rate of 0."""
    if rate_mol_m2_s <= 0.0:
        return math.inf
    return grain_radius_m / (rate_mol_m2_s * APATITE_MOLAR_VOLUME_M3_MOL)


def max_relief_m(gravity_m_s2, rock_density_kg_m3=2800.0, strength_pa=ROCK_COMPRESSIVE_STRENGTH_PA):
    """The tallest relief rock can hold, `sigma_c / (rho g)`, m (derived; falls with gravity)."""
    return strength_pa / (rock_density_kg_m3 * gravity_m_s2)


def stream_power_capacity_m_s(gravity_m_s2, runoff_m_s, catchment_area_m2, relief_m, channel_length_m, coefficient=STREAM_POWER_COEFFICIENT):
    """
    What the rivers of a catchment can carry away, m/s of rock lowered: `k (rho_w g)^1.5 (q A)^m S^n` with the channel slope `S = relief / length` held under the friction angle (the shear stress `rho_w g R S`; the
    discharge `q A` of the runoff over the catchment). 0 with no runoff, no relief or no channel (a dry world's capacity is nothing, and wind is not counted here).
    """
    if runoff_m_s <= 0.0 or relief_m <= 0.0 or channel_length_m <= 0.0 or catchment_area_m2 <= 0.0:
        return 0.0
    slope = min(relief_m / channel_length_m, math.tan(math.radians(FRICTION_ANGLE_DEG)))
    return coefficient * (WATER_DENSITY_KG_M3 * gravity_m_s2) ** 1.5 * (runoff_m_s * catchment_area_m2) ** STREAM_POWER_AREA_EXPONENT * slope ** STREAM_POWER_SLOPE_EXPONENT


def mobile_lid_uplift_m_s(heat_flux_w_m2):
    """The mean uplift of the land of a plate-tectonic body, m/s: the reference rising as the square of the mantle heat flow (plate speed; stand-in PSP10, Earth-anchored)."""
    return MOBILE_LID_UPLIFT_REFERENCE_M_S * (max(heat_flux_w_m2, 0.0) / MOBILE_LID_HEAT_FLUX_REFERENCE_W_M2) ** MOBILE_LID_HEAT_EXPONENT


def denudation_m_s(uplift_m_s, capacity_m_s):
    """The rock lowered, m/s: the uplift while the rivers can carry it, the capacity when they cannot (a steady state `D = U` until the capacity binds); never negative."""
    return max(min(uplift_m_s, capacity_m_s), 0.0)


def regolith_depth_m(denudation):
    """
    The regolith that stands at the depth where the soil production `P0 exp(-h / h0)` equals the denudation `denudation` (m/s): `h0 ln(P0 / D)`, at least the weathering rind; bare rock (the rind only) when the denudation
    reaches `P0`, and a depth of `inf` for a body that is not denuded (the deep soil of a quiet world, held at 100 `h0`).
    """
    if denudation <= 0.0:
        return 100.0 * SOIL_PRODUCTION_DEPTH_M
    if denudation >= SOIL_PRODUCTION_MAX_M_S:
        return MINIMUM_REGOLITH_M
    return max(SOIL_PRODUCTION_DEPTH_M * math.log(SOIL_PRODUCTION_MAX_M_S / denudation), MINIMUM_REGOLITH_M)


def released_fraction(denudation, tau_dissolution_s):
    """The share of the apatite the rock frees before it leaves the weathering zone: `1 - exp(-tau_res / tau_diss)` with `tau_res = h / D`. 0 for a rock that is not denuded and not dissolving, 1 for one that sits for ever."""
    if denudation <= 0.0:
        return 1.0 if math.isfinite(tau_dissolution_s) else 0.0
    if not math.isfinite(tau_dissolution_s):
        return 0.0
    return 1.0 - math.exp(-regolith_depth_m(denudation) / denudation / tau_dissolution_s)


def rock_phosphorus_mol_yr(denudation, land_area_m2, p_mass_fraction, rock_density_kg_m3=2700.0):
    """The phosphorus in the rock lowered, mol P a year: `D rho x_P A / M_P` (derived)."""
    return denudation * SECONDS_PER_YEAR * rock_density_kg_m3 * p_mass_fraction * land_area_m2 / PHOSPHORUS_MOLAR_MASS_KG_MOL


def dissolved_cap_mol_yr(runoff_m_s, land_area_m2, equilibrium_mol_m3=EQUILIBRIUM_P_MOL_M3):
    """The most dissolved phosphorus the runoff can carry, mol P a year: `q A C_eq` (derived: the water leaves at most in balance with the mineral)."""
    return max(runoff_m_s, 0.0) * SECONDS_PER_YEAR * land_area_m2 * equilibrium_mol_m3


def reactive_phosphorus_mol_yr(denudation, land_area_m2, p_mass_fraction, temperature_k, runoff_m_s, pco2_bar=None, ph=None, rock_density_kg_m3=2700.0,
                               grain_radius_m=APATITE_GRAIN_RADIUS_M):
    """
    The reactive phosphorus the land gives the sea, mol P a year: the freed phosphorus held under the runoff cap, plus the reactive share of all the rest of the rock's phosphorus, which leaves as particles (steps 2 to 4 of the module's docstring).
    A land of 0 area or a rock of no phosphorus gives 0.
    """
    rock = rock_phosphorus_mol_yr(denudation, land_area_m2, p_mass_fraction, rock_density_kg_m3)
    if rock <= 0.0:
        return 0.0
    tau = grain_dissolution_time_s(apatite_rate_mol_m2_s(temperature_k, pco2_bar, ph), grain_radius_m)
    freed = released_fraction(denudation, tau)
    dissolved = min(rock * freed, dissolved_cap_mol_yr(runoff_m_s, land_area_m2))
    return dissolved + (rock - dissolved) * PARTICLE_REACTIVE_SHARE


def organic_burial_share(ocean_depth_m):
    """The share of the reactive phosphorus that the sea buries with organic matter: the Martin curve `(z / z0)^-b` of the export that reaches the floor at `ocean_depth_m` times `ORGANIC_BURIAL_SCALE`, at most `MAXIMUM_ORGANIC_SHARE`; 0 with no sea."""
    if ocean_depth_m <= 0.0:
        return 0.0
    reaching = min((ocean_depth_m / EXPORT_REFERENCE_DEPTH_M) ** -MARTIN_EXPONENT, 1.0)
    return min(ORGANIC_BURIAL_SCALE * reaching, MAXIMUM_ORGANIC_SHARE)


def oxygen_source_mol_yr(reactive_p_mol_yr, ocean_depth_m, c_to_p=C_TO_P_BURIAL):
    """The net oxygen the buried phosphorus supports, mol O2 a year: the reactive phosphorus times the organic share times the carbon to phosphorus ratio of burial, one O2 to each carbon buried (derived: CO2 + H2O -> CH2O + O2)."""
    return reactive_p_mol_yr * organic_burial_share(ocean_depth_m) * c_to_p


def meteoritic_p_mol_yr(infall_kg_yr, p_mass_fraction=METEORITIC_P_MASS_FRACTION):
    """The phosphorus the infall of dust and small bodies brings, mol P a year: `M_infall x_P / M_P` (derived), a supply on any surface, the only one of a body with no land."""
    return max(infall_kg_yr, 0.0) * p_mass_fraction / PHOSPHORUS_MOLAR_MASS_KG_MOL
