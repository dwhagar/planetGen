# planetgen/physics/icy_tide.py

"""
The tide in an ice shell (GEN.960)
==================================

An icy body's tide heats its ice shell, not its whole volume (the ocean beneath moves with the tide and dissipates almost nothing). This replaces the one
`k2/Q` of 3e-4 that was tuned to Europa's 1.4e11 W (`tidal_heating.ICY_K2_OVER_Q`) with the shell's own rheology (`tidal_rheology.ICE`, Andrade, the viscosity
pinned at its melting point), after a standard treatment (recalled): the heat is made where the ice is warm enough that its relaxation time
is near the tide's period, a thin layer just above the shell's base, so it depends on the shell's thickness and the shell's thickness depends on the heat.

**The shell.** From the surface at `top_k` to the base at the melting point `base_k` the ice conducts a heat flux `F` (`k = A / T`, as `hydrosphere.ice_shell_thickness_km`),
so `T(z) = top exp(F z / A)` and `dz = A dT / (F T)`: the thickness is `D = (A / F) ln(base / top)`. The flux is the body's own (`F_own`, radiogenic from its rock) plus
the tide's: `F = F_own + P / (4 pi R^2)`.

**The dissipation.** The shell is strained by the tide through the whole of its thickness, by `epsilon` of the tide's amplitude over the radius, and the ice loses
`(1/2) omega epsilon^2 Im(mu(T, omega))` per volume, with `mu` the complex rigidity of `tidal_rheology.compliance` at the local temperature. For an eccentricity tide at
the orbital rate `n` the strain is `epsilon = 3 e (1 + k2) (M_h / M) (R / a)^3` (the amplitude of the tide's change over an orbit, `3 e h2` times the equilibrium bulge, with
`h2 = 1 + k2` and `k2` of a homogeneous ice sphere, `tidal_rheology.ice_response`), and for the semi-diurnal tide of a spinning body (`dissipation`) the same bulge with the
factor `sqrt(9/14)` that makes the two agree for the same `k2/Q` (the 21/2 of [R3464] against the 3/2 of the despinning torque). The power is

    P = 4 pi R^2 (1/2) omega epsilon^2 (A / F) I(omega),        I(omega) = integral of Im(mu) dT / T from top to base

and `I` does not depend on `F` (the profile only sets where in the shell each temperature is), so `F = F_own + c / F` with `c = (1/2) omega epsilon^2 A I`:
`F = (F_own + sqrt(F_own^2 + 4 c)) / 2`, one root, the shell in equilibrium with its own tide. Nothing is tuned: Europa comes out at 5e11 W and a 31 km shell, Enceladus
at 1e11 W (6 km), Callisto at 3e10 W; the observed figures are Europa 1e11 to 1e12 W and a shell of 10 to 30 km, Enceladus 1.6e10 W. Stand-ins are IC1 to IC5
of `docs/design/research/gap-filling-plan.md` section 6.23.
"""

import math

from scipy import integrate, optimize

from planetgen.physics import aquifers, constants, hydrosphere, tidal_rheology

STRAIN_FACTOR = 1.0
"""float: The strain in the shell as a multiple of the tide's amplitude over the body's radius (the shell follows the ocean under it, which follows the equilibrium tide). Source tier
T6, tweak level L1 (an order-of-one choice; Europa's strain of 1e-5 to 1e-4 is the range it gives)."""
ENERGY_RATIO = 9.0 / 7.0
"""float: Three times the strain energy of the eccentricity tide over the standard law of its power: the shell loses `(1/2) n (3 e h2 B)^2` per unit of `A I / F` over its surface (`B` the
bulge over the radius) where a body of `k2/Q` loses `(21/2) (k2/Q) K n e^2` [R3464], so the shell's `k2/Q` carries `(9/2) / (21/2) = 3/7`, the `(1/3) (9/7)` of `k2_over_q`. The value does
not depend on the torque law: the semi-diurnal tide of a spinning body takes the same `k2/Q` at its own frequency in `spin_torques` (`P_s = N sigma / 2 = (3/4) K sigma k2/Q` with the torque's
3/2, `spin_torques.GRAVITATIONAL_TORQUE_FACTOR`), which is the same bulge strained by `sqrt(9/14)` of its height (GEN.1928: the text had the torque's old 3 here). Source tier T5, tweak level L0."""
LOVE_TEMPERATURE_K = 250.0
"""float: The temperature at which the ice sphere's `k2` is taken for `h2` of the tide (a body with an ocean under its shell is flexed as a fluid one is; the homogeneous sphere's
value varies from 0.25 to 0.5 over the shell's temperatures). Source tier T6, tweak level L1."""
TOP_FALLBACK_K = 100.0
"""float: The surface temperature of an icy body whose climate is not yet known (an icy moon's orbit is circularised before its air and climate are made). Source tier T6, tweak
level L1 (the cold end of the Galilean moons, 90 to 130 K)."""
MAX_K2_OVER_Q = 1.5
"""float: The most `k2/Q` a body can have: the fluid Love number over a quality factor of 1. A very thin hot shell would otherwise return more. Source tier T5, tweak level L0."""
OWN_FLUX_FALLBACK_W_M2 = 1.0e-3
"""float: The heat flux of an icy body whose rock's heat is not known (the radiogenic flux of the icy moons is 1e-3 to 1e-2 W/m2). Source tier T6, tweak level L1."""
MIN_FLUX_W_M2 = 1.0e-6
"""float: The least heat flux the shell is given, W/m2 (`hydrosphere` uses the same floor)."""

MEMBRANE_FACTOR = 2.0
"""float: `8 (1 + nu) / (5 + nu)` of the membrane parameter of a thin shell on an ocean ([R5376: Eq. 71] and Table 5, read in the arXiv text), for the Poisson ratio `nu = 1/3` of cold ice: 2. Source tier T1, tweak level L0."""
MIN_SHELL_FLUX_W_M2 = MIN_FLUX_W_M2
"""float: The flux below which the shell's thickness is not worked out (it is thicker than the body, and `membrane_parameter` takes the whole radius)."""


def membrane_parameter(mass_kg, radius_m, flux_w_m2, top_k, base_k=aquifers.WATER_MELTING_K):
    """
    `Lambda` of a shell on an ocean, the stiffness of the shell against the tide (GEN.1877): `8 (1 + nu) / (5 + nu) * mu / (rho g R) * d / R`, with `mu` the rigidity of ice, `rho` the body's mean density, `g`
    its surface gravity, and `d` the thickness of the shell the flux `flux_w_m2` makes (`(A / F) ln(base / top)`, as `hydrosphere.ice_shell_thickness_km`), never more than the radius. A shell that is thin
    and soft against the body's gravity (`Lambda` near 0) follows the ocean, as the old treatment assumed for every body; a small body, with a gravity far under a moon's, has a shell that bends little under
    its tide (`Lambda` of 1 or more).
    """
    if top_k >= base_k:
        return 0.0
    thickness_m = min(hydrosphere.ICE_CONDUCTIVITY_A_W_M / max(flux_w_m2, MIN_SHELL_FLUX_W_M2) * math.log(base_k / top_k), radius_m)
    density = mass_kg / (4.0 / 3.0 * math.pi * radius_m ** 3)
    gravity = constants.G * mass_kg / radius_m ** 2
    return MEMBRANE_FACTOR * tidal_rheology.ICE.rigidity_pa / (density * gravity * radius_m) * thickness_m / radius_m


def tide_response(h2, parameter):
    """The radial Love number of a shell of membrane parameter `parameter` on an ocean whose fluid response is `h2`: `h2 / (1 + h2 Lambda)` ([R5376], the static membrane limit)."""
    return h2 / (1.0 + h2 * parameter)


_ICE_ETA0_PA_S = tidal_rheology.arrhenius_prefactor(tidal_rheology.ICE_MELTING_VISCOSITY_PA_S, tidal_rheology.ICE_MELTING_K, tidal_rheology.ICE_ACTIVATION_J_MOL)
"""float: The prefactor of the ice's Arrhenius viscosity, pinned at its melting point (the same number for every call of `loss_modulus_pa`)."""


def loss_modulus_pa(temperature_k, frequency_rad_s):
    """`Im(mu)` of ice at `temperature_k` flexed at `frequency_rad_s`, Pa: the part of the complex rigidity out of phase with the strain."""
    viscosity = tidal_rheology.viscosity_pa_s(temperature_k, _ICE_ETA0_PA_S, tidal_rheology.ICE_ACTIVATION_J_MOL)
    compliance = tidal_rheology.compliance(frequency_rad_s, tidal_rheology.ICE.rigidity_pa, viscosity, tidal_rheology.ICE)
    return (1.0 / compliance).imag


def dissipation_integral_pa(top_k, base_k, frequency_rad_s):
    """`I(omega)`: the integral of `Im(mu) dT / T` from `top_k` to `base_k`, Pa; 0 when the surface is at or above the melting point (no shell)."""
    if top_k >= base_k:
        return 0.0
    value, _ = integrate.quad(lambda ln_t: loss_modulus_pa(math.exp(ln_t), frequency_rad_s), math.log(top_k), math.log(base_k), epsabs=0.0, epsrel=1.0e-6, limit=200)
    return max(value, 0.0)


def love_k2(mass_kg, radius_m, frequency_rad_s):
    """`k2` of the homogeneous ice sphere at `LOVE_TEMPERATURE_K`, which gives the tide's `h2 = 1 + k2`."""
    return tidal_rheology.ice_response(mass_kg, radius_m, frequency_rad_s, LOVE_TEMPERATURE_K).k2


CORE_ROCK_DENSITY_KG_M3 = 2500.0
"""float: The bulk density of the rocky core of a small icy body ([R5377: supplement Table S1]: 2500 kg/m3, a porous silicate rubble). Source tier T1, tweak level L0."""
CORE_SHELL_DENSITY_KG_M3 = 1000.0
"""float: The mean density of what lies over the core, the ice shell and the ocean (925 and 1030 kg/m3 in [R5377], supplement Table S1), used to find the core's radius from the body's mean density. Source tier T2, tweak level L0."""
CORE_RIGIDITY_PA = 1.6e7
"""float: The effective shear modulus of an unconsolidated rocky core at the central pressure `CORE_REFERENCE_PRESSURE_PA` ([R5377: supplement]: `mu_eff` fixed to 1.6e7 Pa, "an equivalent result" for 0.3 GPa). Source tier T1, tweak level L0."""
CORE_DISSIPATION = 0.5
"""float: The inverse quality factor of that core, `1 / Q` ([R5377: supplement]: fixed to 0.5, a very dissipative core with 0.2 to 0.8 explored). Source tier T1, tweak level L0."""
CORE_REFERENCE_PRESSURE_PA = 3.0e7
"""float: The central pressure of Enceladus's core, `(2 pi / 3) G rho^2 R^2` for 2500 kg/m3 and 186 km ([R5377: supplement Table S1]), where `CORE_RIGIDITY_PA` holds; a rubble's shear modulus grows as the cube root of the confining pressure (Hertz-Mindlin contacts). Source tier T5, tweak level L0."""
CORE_CONSOLIDATION_PA = 1.0e8
"""float: The central pressure at which a silicate rubble core is compacted and welded into rock, taking its tide out of this model (a core of a Europa's size, 1e9 Pa, is rock): the rubble's share falls as `exp(-P / this)`, the form of Athy's compaction law for porosity. Source tier T6, tweak level L1 (compaction of silicate rubble begins at tens of MPa and is complete by a few hundred)."""
CORE_COUPLING = 0.37
"""float: The share of the dissipation of an isolated sphere of that rigidity and quality factor the core keeps under an ocean and a shell, which flex with it and share its tide (an isolated Enceladus core of 186 km at e = 0.0047 dissipates 6.9e10 W; Choblet's model with the same two numbers makes "about 20 GW" in the whole body). Source tier T6, tweak level L2 (set to that one result)."""


def core_k2_over_q(mass_kg, radius_m):
    """
    The `k2/Q` the unconsolidated rocky core of a small icy body adds to the body's own, referred to the body's radius (GEN.1886): the core as a homogeneous sphere of the radius its share of the body's mean density gives, `k2 = (3/2) / (1 + 19 mu / (2 rho g R_c))` of its
    rubble rigidity `mu` (`CORE_RIGIDITY_PA` scaled as the cube root of the core's central pressure) and `1/Q` of `CORE_DISSIPATION`, times `(R_c / R)^5`, `CORE_COUPLING`, and the rubble's share left at that pressure. 0 for a body
    whose mean density is no more than the shell's (it has no core to speak of) and for a core that is rock.
    """
    mean_density = mass_kg / (4.0 / 3.0 * math.pi * radius_m ** 3)
    if mean_density <= CORE_SHELL_DENSITY_KG_M3:
        return 0.0
    rock_mass_fraction = (1.0 / CORE_SHELL_DENSITY_KG_M3 - 1.0 / mean_density) / (1.0 / CORE_SHELL_DENSITY_KG_M3 - 1.0 / CORE_ROCK_DENSITY_KG_M3)
    core_radius = radius_m * min(rock_mass_fraction * mean_density / CORE_ROCK_DENSITY_KG_M3, 1.0) ** (1.0 / 3.0)
    gravity = 4.0 / 3.0 * math.pi * constants.G * CORE_ROCK_DENSITY_KG_M3 * core_radius
    pressure = 2.0 * math.pi / 3.0 * constants.G * CORE_ROCK_DENSITY_KG_M3 ** 2 * core_radius ** 2
    rubble = math.exp(-pressure / CORE_CONSOLIDATION_PA)
    rigidity = CORE_RIGIDITY_PA * (pressure / CORE_REFERENCE_PRESSURE_PA) ** (1.0 / 3.0)
    k2 = 1.5 / (1.0 + 19.0 * rigidity / (2.0 * CORE_ROCK_DENSITY_KG_M3 * gravity * core_radius))
    return CORE_COUPLING * rubble * k2 * CORE_DISSIPATION * (core_radius / radius_m) ** 5


def core_power_w(mass_kg, radius_m, host_mass_kg, semi_major_axis_m, eccentricity):
    """The tidal power the core of `core_k2_over_q` makes on an orbit of `eccentricity` about a host of `host_mass_kg`, W: the standard eccentricity-tide law `(21/2) (k2/Q) G M_h^2 R^5 n e^2 / a^6` (`tidal_heating.peale_power_w`). It rises through the shell as the body's own heat does."""
    if eccentricity <= 0.0:
        return 0.0
    rate = math.sqrt(constants.G * host_mass_kg / semi_major_axis_m ** 3)
    return 10.5 * core_k2_over_q(mass_kg, radius_m) * constants.G * host_mass_kg ** 2 * radius_m ** 5 * rate * eccentricity ** 2 / semi_major_axis_m ** 6


def flux_from_tide(mass_kg, radius_m, host_mass_kg, semi_major_axis_m, eccentricity, own_flux_w_m2, top_k, base_k=aquifers.WATER_MELTING_K):
    """
    `(F, P)`: the heat flux the shell conducts, W/m2, and the power its tide makes, W, for a body on an orbit of `eccentricity` about a host of `host_mass_kg`, with `own_flux_w_m2` of
    its own heat coming up into the shell. The tide's flux is `F - own_flux_w_m2`: the shell's own tide and, for a small body with an unconsolidated core, the core's (`core_power_w`, GEN.1886), which comes up through
    the shell and sets its thickness with the rest.
    """
    own = max(own_flux_w_m2, MIN_FLUX_W_M2)
    if eccentricity <= 0.0 or top_k >= base_k:
        return own, 0.0
    core_flux = core_power_w(mass_kg, radius_m, host_mass_kg, semi_major_axis_m, eccentricity) / (4.0 * math.pi * radius_m ** 2)       # GEN.1886: the core's tide comes up through the shell with the body's own heat
    own_without_core = own
    own = own + core_flux
    rate = math.sqrt(constants.G * host_mass_kg / semi_major_axis_m ** 3)
    fluid_h2 = 1.0 + love_k2(mass_kg, radius_m, rate)
    integral = dissipation_integral_pa(top_k, base_k, rate)

    def power_term(flux):
        """`c` of the shell that a flux `flux` makes: the strain is the ocean's tide as far as the shell, as thick as that flux makes it, lets it bend (GEN.1877)."""
        h2 = tide_response(fluid_h2, membrane_parameter(mass_kg, radius_m, flux, top_k, base_k))
        strain = STRAIN_FACTOR * 3.0 * eccentricity * h2 * (host_mass_kg / mass_kg) * (radius_m / semi_major_axis_m) ** 3
        return 0.5 * rate * strain ** 2 * hydrosphere.ICE_CONDUCTIVITY_A_W_M * integral

    # the shell thins as the flux rises, so it stiffens less: F = own + c(F) / F has its root between `own` and the root for the c of a shell that never stiffens, where c(upper) is at most that c
    unstiffened = 0.5 * rate * (STRAIN_FACTOR * 3.0 * eccentricity * fluid_h2 * (host_mass_kg / mass_kg) * (radius_m / semi_major_axis_m) ** 3) ** 2 * hydrosphere.ICE_CONDUCTIVITY_A_W_M * integral
    upper = own + 2.0 * unstiffened / (own + math.sqrt(own ** 2 + 4.0 * unstiffened))
    if upper - own <= 1.0e-12 * upper:
        return own, 4.0 * math.pi * radius_m ** 2 * (own - own_without_core)

    def residual(flux):
        return flux - own - power_term(flux) / flux

    # a shell too soft to stiffen has its root at `upper` to rounding, and one whose tide is far under its own flux at `own`: the bracket's ends can be the root
    if residual(upper) <= 0.0:
        flux = upper
    elif residual(own) >= 0.0:
        flux = own
    else:
        flux = optimize.brentq(residual, own, upper, xtol=1.0e-12 * upper, rtol=1.0e-10)
    return flux, 4.0 * math.pi * radius_m ** 2 * (flux - own_without_core)


def k2_over_q(mass_kg, radius_m, frequency_rad_s, flux_w_m2, top_k, base_k=aquifers.WATER_MELTING_K):
    """
    The effective `k2/Q` of the shell for a tide of `frequency_rad_s` (the semi-diurnal frequency of a spinning body, or the orbital rate of an eccentricity tide) with the shell
    conducting `flux_w_m2`: the dissipation the strain above makes, over what a body of that `k2/Q` would make in the torque law (`spin_torques.Torques.gravitational`),
    `(4 pi / 3) (9/7) (1 + k2)^2 R^3 A I / (F G M^2)`, plus the core's of a small body (`core_k2_over_q`, GEN.1886), never more than `MAX_K2_OVER_Q` (IC5). 0 when there is no shell.
    """
    integral = dissipation_integral_pa(top_k, base_k, frequency_rad_s)
    if integral <= 0.0:
        return 0.0
    flux = max(flux_w_m2, MIN_FLUX_W_M2)
    h2 = tide_response(1.0 + love_k2(mass_kg, radius_m, frequency_rad_s), membrane_parameter(mass_kg, radius_m, flux, top_k, base_k))      # GEN.1877: the shell bends as far as its stiffness lets it
    shell = (4.0 * math.pi / 3.0 * ENERGY_RATIO * STRAIN_FACTOR ** 2 * h2 ** 2 * radius_m ** 3 * hydrosphere.ICE_CONDUCTIVITY_A_W_M * integral
             / (flux * constants.G * mass_kg ** 2))
    return min(shell + core_k2_over_q(mass_kg, radius_m), MAX_K2_OVER_Q)
