# planetgen/physics/roche_overflow.py

"""
Roche-lobe overflow: a body whose gas reaches its lobe loses that gas to the star (GEN.2214; piece P2 of reports/atmosphere-loss-coverage-2026-12-26/report.md)
==================================================================================================================================================================

A pure module that reads no body and draws nothing. The star's pull takes a body's air once the gas reaches the body's Roche lobe, **whether or not the star could capture the body itself** (Boss, 12-26): the lobe is the
Eggleton radius of the body about its star (`roche.roche_lobe_radius_au`), the same geometry the star pairs use. This is the mass-transfer half of the star pull; the energy-limited half, with the Hill-sphere factor and the
hand-off to this module at a filled lobe, is `air_loss`.

1. **Rate** (`overflow_rate_kg_s`). Gas above the lobe falls to the star on the dynamical time of the body's gas, `t_dyn = sqrt(R^3 / (G M))`, as a power of the excess radius plus one scale height over the radius, `(M_gas / t_dyn) ((R - R_L + H) / R)^n` with
   `n = OVERFLOW_EXPONENT` (3, the polytropic law of a convective gas of index 3/2: stand-in ROV1). Under the lobe the photosphere's gas still leaks, at an exponential tail of one pressure scale height `H`:
   `(M_gas / t_dyn) (H / R)^n exp(-(R_L - R) / H)`, the same value at the lobe from both sides, so the rate is continuous in the radius.
2. **Strip** (`strip`). The gas is followed through the time the star's light lets it, the radius coming from the caller's structure law at each step (a callable, so a rocky body with a thin air, a sub-Neptune and a giant
   each give theirs, and the radius falls as the gas goes). The step is the smaller of a few percent of the gas and the time to the end, so a fast overflow is followed and not jumped over. It ends in a **core** (the gas is
   gone down to `BARE_BELOW` of the body: a stripped giant of at least 5 Earth masses is a terrestrial class by its conditions, Boss 10-24) or, when the core itself fills the lobe, in **disruption** (nothing is left).
3. **What leaves** (`split_moles`). The gas leaves by its mass share, every species as it is in the air, because the layer that fills the lobe is the whole outer envelope (the hand-off to a species-by-species law
   of the outer layer is GEN.2216's mixing and is not here).

Not here: the orbit's response to the mass that moves (conservative transfer widens the orbit; the planet's spiral-in is GEN.2215), and the wiring into `air_loss`'s filled-lobe branch, which waits for the swap
(slice E7e of docs/design/composition/epoch-stepped-air-e7-plan.md). Nothing reads this module yet, so no stored output moves.

Every constant carries its registry row (docs/design/research/gap-filling-plan.md section 6.356).
"""

import math
from dataclasses import dataclass

from planetgen.physics import constants, roche

OVERFLOW_EXPONENT = 3.0
"""float: The power of the excess radius over the radius in the rate above the lobe: the polytropic law of a convective gas of index 3/2 (recalled, tier T2, not opened). Stand-in ROV1, tier T2, tweak L0."""

OVERFLOW_SCALE = 1.0
"""float: The prefactor of the rate in gas masses per dynamical time (1: the gas above the lobe falls in about one free-fall time of the gas). Stand-in ROV2, tier T6, tweak L0."""

BARE_BELOW = 0.002
"""float: A gas under this fraction of the body's mass is gone and the body is a bare core (`envelope_escape.BARE_BELOW`, the one cut of a rocky body's envelope, [R2741]; stand-in registered there)."""

ENVELOPE_STEP = 0.03
"""float: The largest share of the gas one step may remove (derived: numerical, as `envelope_escape.ENVELOPE_STEP`)."""

MAX_STEPS = 4000
"""int: A bound on the steps of one strip (derived: numerical; a body that has not settled by then is stripped)."""

_G = constants.G


@dataclass
class Strip:
    """
    The outcome of one strip.

    Attributes:
        gas_kg (float): The gas left, kg (0 for a core or a disrupted body).
        lost_kg (float): The gas that went to the star, kg.
        core_kg (float): The mass of the core that is left, kg (0 when disrupted).
        filled (bool): The gas reached the lobe at some step.
        core (bool): The gas fell under `BARE_BELOW`: a bare core is left.
        disrupted (bool): The core itself fills the lobe: nothing is left.
        steps (int): The steps taken.
    """
    gas_kg: float
    lost_kg: float
    core_kg: float
    filled: bool
    core: bool
    disrupted: bool
    steps: int


def lobe_radius_m(separation_m, body_mass_kg, star_mass_kg):
    """The Roche-lobe radius of the body about its star, m (Eggleton, `roche.roche_lobe_fraction`)."""
    return separation_m * roche.roche_lobe_fraction(body_mass_kg, star_mass_kg)


def dynamical_time_s(mass_kg, radius_m):
    """The free-fall time of the body's gas, s: `sqrt(R^3 / (G M))`."""
    return math.sqrt(radius_m ** 3 / (_G * mass_kg))


def scale_height_m(temperature_k, mean_molar_mass_kg_mol, gravity_m_s2):
    """The pressure scale height of the photosphere, m: `R T / (mu g)`."""
    return constants.R * temperature_k / (mean_molar_mass_kg_mol * gravity_m_s2)


def overflow_rate_kg_s(gas_kg, body_mass_kg, radius_m, lobe_m, scale_height):
    """
    The mass the star takes at one radius, kg/s: `OVERFLOW_SCALE (M_gas / t_dyn) ((R - R_L + H) / R)^n` above the lobe and `(H / R)^n exp(-(R_L - R) / H)` under it. Continuous at `R = R_L`.
    """
    if gas_kg <= 0.0:
        return 0.0
    base = OVERFLOW_SCALE * gas_kg / dynamical_time_s(body_mass_kg, radius_m)
    if radius_m > lobe_m:
        return base * ((radius_m - lobe_m + scale_height) / radius_m) ** OVERFLOW_EXPONENT
    return base * (scale_height / radius_m) ** OVERFLOW_EXPONENT * math.exp(-(lobe_m - radius_m) / scale_height)


def strip(core_kg, gas_kg, years, separation_m, star_mass_kg, radius_of, scale_height_of, core_radius_m):
    """
    The gas of a body after `years` at `separation_m` from its star, and what the star took.

    Args:
        core_kg, gas_kg (float): The core and the gas at the start.
        years (float): How long the body stays at this separation.
        separation_m, star_mass_kg (float): The orbit's size and the star's mass.
        radius_of (callable): `(total_mass_kg, gas_kg) -> radius_m` of the body's gas photosphere, from the caller's structure law.
        scale_height_of (callable): `(total_mass_kg, gas_kg, radius_m) -> H` the photosphere's scale height, m.
        core_radius_m (float): The core's own radius: a core that fills the lobe is disrupted.
    """
    lost = 0.0
    filled = False
    t, end = 0.0, years * constants.SECONDS_PER_YEAR
    steps = 0
    while steps < MAX_STEPS and t < end and gas_kg > 0.0:
        steps += 1
        total = core_kg + gas_kg
        lobe = lobe_radius_m(separation_m, total, star_mass_kg)
        if core_radius_m >= lobe_radius_m(separation_m, core_kg, star_mass_kg):
            return Strip(0.0, lost + gas_kg + core_kg, 0.0, True, False, True, steps)
        radius = radius_of(total, gas_kg)
        filled = filled or radius >= lobe
        rate = overflow_rate_kg_s(gas_kg, total, radius, lobe, scale_height_of(total, gas_kg, radius))
        if rate <= 0.0:
            break
        step = min(ENVELOPE_STEP * gas_kg / rate, end - t)
        taken = min(rate * step, gas_kg)
        gas_kg -= taken
        lost += taken
        t += step
        if gas_kg <= BARE_BELOW * (core_kg + gas_kg):
            lost += gas_kg
            return Strip(0.0, lost, core_kg, filled, True, False, steps)
    return Strip(gas_kg, lost, core_kg, filled, False, False, steps)


def split_moles(lost_kg, held_mol, molar_mass_kg_mol):
    """What the star took, `{species: mol}`, by each species' mass share of the gas held (`held_mol`, `molar_mass_kg_mol` by species); held to what is held."""
    mass = {species: moles * molar_mass_kg_mol[species] for species, moles in held_mol.items() if moles > 0.0}
    total = sum(mass.values())
    if total <= 0.0 or lost_kg <= 0.0:
        return {}
    share = min(lost_kg / total, 1.0)
    return {species: held_mol[species] * share for species in mass}
