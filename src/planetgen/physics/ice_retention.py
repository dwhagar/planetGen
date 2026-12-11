# planetgen/physics/ice_retention.py

"""
How much of its water ice a small body still holds, from its own size, its temperature and its age (GEN.1991; docs/design/composition/small-bodies-composition.md section 15).

`aqueous_alteration.ice_bearing_grains` gives a primitive or ice-rich body every solid the disk froze at its temperature. A body that has sat at a temperature for gigayears has lost the ice
that vapor could reach the surface from: the ice retreats from the surface inwards. Schorghofer and Hsieh [R5394] give the idealized model for a spherical airless body of radius `R` at a constant
mean temperature `T`, whose vapor leaves by diffusion through the dry regolith above the ice (Eq. 37), and its closed form:

* **`desiccation_time_s`** (Eq. 40) is `t_D = (R^2 / 6 D) (rho_i / rho_s)`: the time the ice of the whole body takes to sublimate, `D` the vapor diffusivity, `rho_s` the saturated vapor density of ice at `T`
  (Eq. 49, `ln p_s = b - m L / k_B T`) and `rho_i` the ice density. The porosity of the regolith divides out of the ratio of `D` and `rho_i` to leading order, so the paper's `D / phi` and `rho_i / phi` are used.
* **`ice_table_radius`** (Eq. 45) is the radius of the ice that is left after the time `t`: `r_i / R = 1/2 + cos[(1/3) arccos(2 t / t_D - 1) - 2 pi / 3]`, 1 at the start and 0 at `t_D`.
* **`retained_fraction`** is the share of the body's water ice (by volume, so by mass) that is left: `(r_i / R)^3`, 1 for a body that has not lost any and 0 once `t >= t_D`.
* **`retain`** takes that share of the water ice of a body's grains and leaves the rest (rock, organics and the other ices) as they are, renormalised.

The temperature is the disk's at the body's lit distance (`comet_ice_budget.disk_temperature_k`, the one law of GEN.1911), the effective temperature of the paper's Eq. 13 with no albedo or emissivity
of the body in it, and the mean surface temperature is `0.98882` times it (Eq. 19). A body of a few kilometres at 3 AU of a Sun-like star has `t_D` of gigayears; a hundred metres has lost its ice, which
is why the outer belt's bodies and the trojans keep their ice and small near-star bodies do not.

**Ice at the surface (GEN.2029).** The law above is for ice the body holds under dry regolith, its vapor leaving by diffusion. Ice that lies at the surface of a body with no air to hold the vapor (the ice and the
ice-covered ocean of `hydrosphere`, the ices of `surface_composition.ice_stable`) leaves at the Hertz-Knudsen rate, `p_s sqrt(m / (2 pi k T))` with the evaporation coefficient at its limit of 1, less what the
air's own partial pressure of the vapor sends back (`exposed_loss_rate_kg_m2_s`): 4 mm a year at 160 K and 115 m a year at 220 K for water. It stands while the loss over the body's age is under the ice's column
(`exposed_ice_stands`), the mass per area of that ice, `mass fraction x g / (4 pi G)`: 138 K for a body of 0.3 m/s^2 that holds a tenth of its mass as water for 4.5 Gyr, 150 K at Earth's gravity and 160 K at 25 m/s^2 with half its mass as water. The ices
the regolith law keeps (`retain`, the belt members' grains) are not read by these: a body can hold ice under bare ground, and the surface fields read the exposed law.

Limits (those of the paper unless noted). The model is spherical, a fast rotator with no axis tilt (an upper bound on the temperature, so the retention is conservative) and holds the regolith in place;
the latent heat of sublimation, which slows the loss above about 190 K, is left out (the water ice of a body is gone or made at a temperature well under that); the vapor's mean free path in the
regolith (`MEAN_FREE_PATH_M`) is the paper's assumption, 1 cm, not a measurement. Only water ice follows this law: the ammonium salt and hydrogen sulfide ice of `aqueous_alteration.ICE_ROWS` keep what
the disk gave (their vapor pressures have no law here). The comets' ice shortfall (refractory-to-ice 3 to 7, [R1476, R5396]) is a formation-time effect that this law does not give: a body at 30 AU
loses nothing here. [R5395] (a trojan's ice survives to under a hundred metres) is the check of the depth, not an input.
"""

import math

from planetgen.physics import constants, elements, saturation
from planetgen.util.checks import finite_domain

VAPOR_PRESSURE_LOG_INTERCEPT = 28.9
"""float: `b` of the saturation vapor pressure of water ice, `ln p_s = b - m L / k_B T` with `p_s` in pascal ([R5394: Eq. 49]; [R5395: Eq. 2] has the same law as `3.56e12 Pa exp(-6141.677 K / T)`).
[Stand-in 6.342 DO11, tier T2, tweak L0.]"""

VAPOR_PRESSURE_ENERGY_K = 6140.0
"""float: `m L / k_B` of the saturation vapor pressure of water ice, K ([R5394: Eq. 49]; 6141.677 in [R5395: Eq. 2]). [Stand-in 6.342 DO11, tier T2, tweak L0.]"""

ICE_DENSITY_OVER_POROSITY_KG_M3 = 927.0
"""float: `rho_i / phi`, the ice density over the regolith's porosity, kg/m^3 (the paper's choice, the density of ice 927 kg/m^3 at porosity 1: the factors of the porosity cancel to leading order in `t_D`, [R5394]).
[Stand-in 6.342 DO11, tier T2, tweak L0.]"""

MEAN_OVER_EFFECTIVE_TEMPERATURE = 0.98882
"""float: The mean surface temperature of a fast-rotating, zero-tilt sphere over its effective temperature ([R5394: Eq. 19]). [Stand-in 6.342 DO11, tier T2, tweak L0.]"""

MEAN_FREE_PATH_M = 0.01
"""float: `zeta`, the mean free path of the vapor in the regolith's pores, m: 1 cm, the value the paper assumes for the outer belt's regolith (grain and pore size are not measured for these bodies; the retention goes as
`zeta`, so a pore size of 1 mm gives a tenth of the retained time) [R5394]. [Stand-in 6.342 DO12, tier T3, tweak L1.]"""

WATER_FORMULA = "H2O"
ICE_ROW = "water_ice"
"""str: The row of the materials table the law acts on."""


@finite_domain()
def saturation_pressure_pa(temperature_k):
    """The saturation vapor pressure of water ice at `temperature_k`, Pa ([R5394: Eq. 49])."""
    if not temperature_k > 0.0:
        raise ValueError("the temperature must be positive")
    return math.exp(VAPOR_PRESSURE_LOG_INTERCEPT - VAPOR_PRESSURE_ENERGY_K / temperature_k)


def _log_desiccation_time_s(radius_m, effective_temperature_k):
    """The natural logarithm of `desiccation_time_s`: a body of a cold disk has a vapor density under what a float holds, and the time is beyond any age."""
    if not (radius_m > 0.0 and effective_temperature_k > 0.0):
        raise ValueError("the radius and the temperature must be positive")
    temperature_k = MEAN_OVER_EFFECTIVE_TEMPERATURE * effective_temperature_k
    mass_kg = elements.molar_mass(WATER_FORMULA) / constants.AVOGADRO
    thermal_speed = math.sqrt(8.0 * constants.BOLTZMANN * temperature_k / (math.pi * mass_kg))
    diffusivity = thermal_speed * MEAN_FREE_PATH_M / 3.0
    log_pressure = VAPOR_PRESSURE_LOG_INTERCEPT - VAPOR_PRESSURE_ENERGY_K / temperature_k
    log_density = log_pressure + math.log(mass_kg / (constants.BOLTZMANN * temperature_k))
    return 2.0 * math.log(radius_m) - math.log(6.0 * diffusivity) + math.log(ICE_DENSITY_OVER_POROSITY_KG_M3) - log_density


@finite_domain()
def desiccation_time_s(radius_m, effective_temperature_k):
    """
    The time the ice of the whole body of radius `radius_m` takes to sublimate at the effective temperature `effective_temperature_k`, s ([R5394: Eq. 40]): `(R^2 / 6 D) (rho_i / rho_s)` with
    `D = v_th zeta / 3` at the mean temperature (`MEAN_OVER_EFFECTIVE_TEMPERATURE` of the effective one). A body so cold that the time is beyond a float is refused (`retained_fraction` takes it as no loss).
    """
    return math.exp(_log_desiccation_time_s(radius_m, effective_temperature_k))


@finite_domain()
def ice_table_radius(time_over_desiccation):
    """The radius of the ice, over the body's radius, after `time_over_desiccation` of `t_D` ([R5394: Eq. 45]): 1 at 0, 0 from 1."""
    if time_over_desiccation < 0.0:
        raise ValueError("the time must be zero or more")
    if time_over_desiccation >= 1.0:
        return 0.0
    return 0.5 + math.cos(math.acos(2.0 * time_over_desiccation - 1.0) / 3.0 - 2.0 * math.pi / 3.0)


@finite_domain()
def retained_fraction(radius_m, effective_temperature_k, age_s):
    """The share of the water ice a body of radius `radius_m` at `effective_temperature_k` still holds after `age_s`: the cube of `ice_table_radius`."""
    if not age_s >= 0.0:
        raise ValueError("the age must be zero or more")
    if age_s == 0.0:
        return 1.0
    log_ratio = math.log(age_s) - _log_desiccation_time_s(radius_m, effective_temperature_k)
    return ice_table_radius(math.exp(log_ratio) if log_ratio < 700.0 else math.inf) ** 3


def retain(grains, fraction):
    """The grains (`{row: mass fraction}` adding to 1) of a body that kept `fraction` of its water ice: the water ice scaled, the rest as it was, renormalised. A body with no water ice is unchanged."""
    if not 0.0 <= fraction <= 1.0:
        raise ValueError("the retained fraction must be from 0 to 1")
    if ICE_ROW not in grains:
        return dict(grains)
    scaled = {row: value * (fraction if row == ICE_ROW else 1.0) for row, value in grains.items()}
    total = math.fsum(scaled.values())
    return {row: value / total for row, value in scaled.items() if value > 0.0}



def _saturation_of(formula, temperature_k):
    """The saturation vapor pressure of the ice of `formula` at `temperature_k`, Pa: water's is `saturation_pressure_pa` (the law of the retention, [R5394: Eq. 49]), any other ice's its own curve in `saturation`; None where no law is held."""
    if formula == WATER_FORMULA:
        return saturation_pressure_pa(temperature_k)
    return saturation.pressure_pa(formula, temperature_k) if saturation.has(formula) else None


@finite_domain()
def exposed_loss_rate_kg_m2_s(formula, temperature_k, partial_pa=0.0):
    """
    The mass an exposed ice of `formula` at `temperature_k` loses to the vacuum above it, kg per m^2 per second (GEN.2029): the Hertz-Knudsen flux `(p_s - p) sqrt(m / (2 pi k T))`, `p_s` the saturation vapor
    pressure of the ice and `p` the vapor's partial pressure in the air over it (0 in a vacuum; no net loss where the air holds as much as the ice's vapor pressure), `m` the mass of a molecule. The evaporation
    coefficient is taken as 1, the limit of the law. An ice with no vapor pressure law here loses nothing (the caller says whether it stands); above the ice's critical temperature there is no saturation pressure and the call is refused.
    """
    if not temperature_k > 0.0:
        raise ValueError("the temperature must be positive")
    if partial_pa < 0.0:
        raise ValueError("the partial pressure must be zero or more")
    vapor_pa = _saturation_of(formula, temperature_k)
    if vapor_pa is None:
        return 0.0
    mass_kg = elements.molar_mass(formula) / constants.AVOGADRO
    return max(vapor_pa - partial_pa, 0.0) * math.sqrt(mass_kg / (2.0 * math.pi * constants.BOLTZMANN * temperature_k))


def surface_column_kg_m2(mass_fraction, gravity_m_s2):
    """The mass per area of the share `mass_fraction` of a body's mass on its surface, kg/m^2: `fraction x g / (4 pi G)` (the whole body's column is `M / (4 pi R^2) = g / (4 pi G)`)."""
    if not mass_fraction >= 0.0 or not gravity_m_s2 > 0.0:
        raise ValueError("the mass fraction must be zero or more and the gravity positive")
    return mass_fraction * gravity_m_s2 / (4.0 * math.pi * constants.G)


@finite_domain()
def exposed_ice_stands(formula, temperature_k, column_kg_m2, age_s, partial_pa=0.0):
    """Whether an exposed ice of `formula` with `column_kg_m2` of mass per area at `temperature_k` is still there after `age_s` (GEN.2029): the loss of `exposed_loss_rate_kg_m2_s` over the age is under the column. An ice with no vapor pressure law here does not stand."""
    if not (column_kg_m2 >= 0.0 and age_s >= 0.0):
        raise ValueError("the column and the age must be zero or more")
    vapor_pa = _saturation_of(formula, temperature_k)
    if vapor_pa is None or not math.isfinite(vapor_pa):       # no law, or above the ice's critical point: no solid stands
        return False
    return exposed_loss_rate_kg_m2_s(formula, temperature_k, partial_pa) * age_s <= column_kg_m2
