# planetgen/physics/wind_erosion.py

"""
Stellar wind and CME erosion of an air a field does not shield (GEN.2216; gaps G4 and G7, piece P5 of reports/atmosphere-loss-coverage-2026-12-26/report.md)
=============================================================================================================================================================

A pure module that reads no body and draws nothing. `ion_escape` carries off ions the XUV made at the top of the air; this is the other half of what a star does without capturing a body: the wind's own momentum and the
coronal mass ejections that ride it sputter and strip the gas the wind reaches. The wind's pressure at the planet is the model `magnetism.wind_pressure_at` already gives (the momentum flux of `stellar_wind.wind`), and the
share of the surface it reaches is the open share of the field (`ion_escape.open_share`, from `magnetism`'s magnetopause): a world with a dipole is closed to the wind except at its polar caps, one with no field is open all over.

1. **Power** (`wind_power_w`). The wind's kinetic power on the surface it reaches: `(1/2) P_ram v` over `open_share x pi R^2` (the dayside disk of the planet, `R` the radius of the gas the wind reaches), with `P_ram`
   the ram pressure (`rho v^2`) and `v` the wind's speed.
2. **Rate** (`erosion_kg_s`). The share `WIND_EFFICIENCY` of that power lifts gas out of the well at the energy per kilogram `G M / R`: `eta (1/2) P_ram v open_share pi R^2 / (G M / R)` (stand-in WE1, the ion channel's own efficiency: the
   same kind of coupling, one number until a source is read) times the mean boost of the ejections (`cme_factor`, stand-in WE2).
3. **What leaves** (`erosion_mol`). The gas at the top of the air, species by the mass share of the air there (`fractions`, the caller's exobase mix), held to what the air holds; so a light gas leaves first only as it is more
   of the top of the air, and the diffusion limit of `air_loss` is not repeated here.

Not here: the star's wind history (the caller passes the ram pressure and speed at each step: `magnetism.wind_pressure_at` and `stellar_wind.wind` at the age), the flare-by-flare structure of the ejections, and the wiring
into the integrator (slice E7e of docs/design/composition/epoch-stepped-air-e7-plan.md). Nothing reads this module yet, so no stored output moves.

Every constant carries its registry row (docs/design/research/gap-filling-plan.md section 6.358).
"""

import math

from planetgen.physics import constants, ion_escape

WIND_EFFICIENCY = ion_escape.ION_ESCAPE_EFFICIENCY
"""float: The share of the wind's power on the surface it reaches that lifts gas out of the well: the ion channel's efficiency (`ion_escape.ION_ESCAPE_EFFICIENCY`, 1.2e-5, stand-in ION1), the same kind of coupling. Stand-in WE1, tier T7, tweak L0."""

CME_MEAN_POWER_FACTOR = 1.2
"""float: The mean power of the wind plus its ejections over the quiet wind's, for the Sun (an ejection mass of about a tenth of the wind's by mass and a speed above it: the mean ram power rises by about a fifth, recalled). Scaled by
`cme_factor` with the star's activity ratio. Stand-in WE2, tier T6, tweak L0."""

_G = constants.G


def cme_factor(activity_ratio=1.0):
    """The mean boost of the ejections over the quiet wind: `1 + (CME_MEAN_POWER_FACTOR - 1) activity_ratio`, `activity_ratio` the star's ejection rate over the Sun's now (1 for the Sun)."""
    return 1.0 + (CME_MEAN_POWER_FACTOR - 1.0) * max(activity_ratio, 0.0)


def wind_power_w(ram_pressure_pa, wind_speed_m_s, radius_m, magnetopause_rp=None):
    """The wind's kinetic power on the surface it reaches, W: `(1/2) P_ram v open_share pi R^2`."""
    if ram_pressure_pa <= 0.0 or wind_speed_m_s <= 0.0:
        return 0.0
    return 0.5 * ram_pressure_pa * wind_speed_m_s * ion_escape.open_share(magnetopause_rp) * math.pi * radius_m ** 2


def erosion_kg_s(ram_pressure_pa, wind_speed_m_s, radius_m, mass_kg, magnetopause_rp=None, activity_ratio=1.0, efficiency=WIND_EFFICIENCY):
    """The mass the wind and the ejections carry off, kg/s: the module's rate."""
    power = wind_power_w(ram_pressure_pa, wind_speed_m_s, radius_m, magnetopause_rp)
    if power <= 0.0:
        return 0.0
    return efficiency * cme_factor(activity_ratio) * power * radius_m / (_G * mass_kg)


def erosion_mol(kg, fractions, molar_mass_kg_mol, held_mol):
    """What leaves, `{species: mol}`: `kg` split by the mass share of `fractions` (the air at the top, mole fractions), each held to `held_mol`."""
    mass = {species: share * molar_mass_kg_mol[species] for species, share in fractions.items() if share > 0.0}
    total = sum(mass.values())
    if total <= 0.0 or kg <= 0.0:
        return {}
    return {species: min(kg * m / total / molar_mass_kg_mol[species], held_mol.get(species, 0.0)) for species, m in mass.items()}
