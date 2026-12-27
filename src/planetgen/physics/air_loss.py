# planetgen/physics/air_loss.py

"""
The one air-loss law: what a star takes from a body's air, per species, at every mass (GEN.2213, GEN.2204; slice E7d of docs/design/composition/epoch-stepped-air-e7-plan.md)
============================================================================================================================================================================

A pure module on the flux library of the epoch-stepped air (`air_fluxes`: Jeans rate, diffusion cap, ledger flux) and `thermosphere` (the energy-limited mass the XUV can lift). It reads no body and no star, draws nothing and changes no
stored output; the integrator calls `loss_step` (or `escape` for the ledger flux) once per step and species, and the caller passes SI numbers. It replaces the draw rows d1 to d5 of the atmosphere recipes (GEN.2204) and the cut at 20
Earth masses of `envelope_capture` (G1 of reports/atmosphere-loss-coverage-2026-12-26/report.md): there is no mass in this law beyond the one the body has.

**Three channels, summed for each species** (hydrogen, helium and every heavier gas stay separate, so hydrogen leaves before helium and the helium share rises with no ratio set by hand):

1. *Star pull* (`tidal_factor`, `hill_radius_m`, `roche_filling`). The star's tide lowers the potential at the planet's Hill sphere, so the XUV energy lifts gas out of a shallower well: the energy-limited mass is divided by
   `K(xi) = 1 - 3 / (2 xi) + 1 / (2 xi^3)` with `xi` the Hill radius over the XUV-absorbing radius [R1280]. As `xi` falls to 1 the well is gone and the gas above the lobe leaves on the dynamical time
   (`overflow_loss_mol`); the full mass transfer past that point, and the planet's spiral in, are GEN.2214 and GEN.2215 and are not here.
2. *Hydrodynamic outflow* (`hydrodynamic_loss_mol`). The XUV energy-limited mass, times the share a thermosphere of that temperature can carry (`flow_factor`, stand-in AL4), (`thermosphere.energy_limited_mass_loss_kg_s`, with the XUV flux the star really puts out: no 4.9 times Earth ceiling) goes first to the lightest species, up to what the air holds of it. The most the rest of the air can diffuse up to it
   (`air_fluxes.diffusion_cap_mol_yr`, `F_cap`) is the flux at which the rest just stands still; a lighter species that flows faster carries the rest with it. A heavier species that is lighter than the crossover mass `m_c = m_L + (m_rest - m_L) F_L / F_cap` is dragged along, at
   `F_i = (X_i / X_L) F_cap (m_c - m_i) / (m_rest - m_L)`, the crossover-mass law of diffusion-limited escape (recalled, tier T2, not opened; stand-in AL2): helium leaves with hydrogen only while hydrogen carries it. Where the whole air is
   in bulk outflow (the escape parameter of its mean mass at the exobase is under `LAMBDA_BLOWOFF`, stand-in AL1) every species leaves in proportion to its share, which the drag law also reaches as `m_c` grows past every mass.
3. *Thermal (Jeans) escape* (`air_fluxes.jeans_rate_mol_yr`). The fast tail of each species at the exobase, at its own number density there, held to the diffusion cap and, with the other channels, to the energy budget.

The energy budget is one: Jeans loss is taken from it first, the hydrodynamic channel gets what is left, so the total mass that leaves in a step never exceeds the energy-limited mass (`ENERGY_EFFICIENCY` is the registry's, stand-in AL3).
A species can lose no more than the air holds; the step reports what was lost, and the ledger (`escape`) moves it to `air_state.LOST`, so kept plus lost is the starting inventory by construction (`integrate`).

Units: moles, kilograms, metres, seconds and Kelvin; times of a step in years. Every constant carries its registry row (docs/design/research/gap-filling-plan.md section 6.353).
"""

import math
from dataclasses import dataclass, field

from planetgen.physics import air_fluxes, air_state, constants, elements, thermosphere

LAMBDA_BLOWOFF = 2.5
"""float: The escape parameter `G M m / (k T r)` of the air's mean mass at the exobase under which the air leaves as one fluid (bulk outflow) and not by diffusion through a bound heavier gas. Parker's blow-off sits
at about 2 to 3 (recalled, not opened). Stand-in AL1, tier T6, tweak L0."""

LAMBDA_FLOW = 10.0
"""float: The scale of the escape parameter of the lightest species at the exobase over which the XUV no longer drives an outflow: the energy-limited mass is multiplied by `exp(-(lambda_L / LAMBDA_FLOW)^2)`, so a thermosphere the
XUV has heated until its lightest gas is nearly unbound (lambda under about 5) flows at the energy limit, one at lambda 10 at a third of it and one at lambda 20 or more (nitrogen at Earth's exobase, a giant at 5 AU) not at all.
The form is a Gaussian fall-off steeper than the Jeans exponential's reach into the hydrodynamic regime (a Parker wind's flux falls as `lambda^2 exp(-lambda)` from the sonic point); the scale is argued from where planets are seen to
lose their envelopes (those with a Jeans parameter of a few) and not to: stand-in AL4, tier T6, tweak L0. The radius valley and the survival time of hot Jupiters are what falsify it."""

CROSSOVER_DRAG = 1.0
"""float: The share of the crossover-mass drag law a heavier species gets (1 is the law as written). Stand-in AL2, tier T2, tweak L0; the law is recalled and unread."""

ENERGY_EFFICIENCY = thermosphere.ENERGY_LIMITED_EFFICIENCY
"""float: The share of the absorbed XUV that lifts gas (`thermosphere.ENERGY_LIMITED_EFFICIENCY`, 0.15): the one efficiency of every thermal channel. Stand-in AL3, tier T5, tweak L0 (it is the registered value, not a second one)."""

BISECTION_ROUNDS = 80
"""int: Rounds of the bisection that finds the hydrogen flux which spends the energy budget (derived: 2^-80 of the interval, below the precision of a float)."""

_G = constants.G
_K = constants.BOLTZMANN
_YEAR_S = constants.SECONDS_PER_YEAR


@dataclass(frozen=True)
class Body:
    """
    What the law reads of the planet and its star, all fixed over the history.

    Attributes:
        mass_kg (float): The planet's mass (core plus envelope for a giant: `G M` is the well the gas is in).
        xuv_radius_m (float): The radius at which the XUV is absorbed, m (for a rocky body the exobase's neighbourhood; for an envelope the radius of the law of `bulk_structure`).
        exobase_radius_m (float): The exobase radius, m.
        host_mass_kg (float): The star's mass; 0 for a body with no star (a rogue planet: no star pull and no XUV, so only the Jeans channel).
        semi_major_axis_m (float): The orbit's size (the circle of the same mean flux); 0 with no host.
    """
    mass_kg: float
    xuv_radius_m: float
    exobase_radius_m: float
    host_mass_kg: float = 0.0
    semi_major_axis_m: float = 0.0


@dataclass(frozen=True)
class Step:
    """
    What the star and the air do over one step.

    Attributes:
        years (float): The length of the step.
        xuv_w_m2 (float): The star's XUV flux at the planet, W/m2 (0 for none), with no ceiling.
        exobase_k (float): The temperature at the exobase.
        homopause_k (float): The temperature the species diffuse through (the mesopause of the thermosphere model).
        exobase_density_m3 (float): The number density at the exobase of the air as it is at the start of the step (it follows the moles held through the step).
        fit_rate_kg_s (float, optional): A mass-loss rate of a fit with a stated validity (`thermosphere.hydro_based_mass_loss_g_s` inside its box) that stands for the energy-limited mass in a hydrogen envelope; None takes
            the energy-limited mass.
    """
    years: float
    xuv_w_m2: float
    exobase_k: float
    homopause_k: float
    exobase_density_m3: float
    fit_rate_kg_s: float = None


@dataclass
class Loss:
    """
    One step's loss.

    Attributes:
        mol (dict): Species -> moles lost, the sum of the three channels.
        jeans (dict): Species -> moles lost by thermal escape.
        hydrodynamic (dict): Species -> moles lost by outflow (drag or bulk).
        overflow (dict): Species -> moles lost over the lobe.
        budget_kg (float): The energy-limited mass of the step.
        used_kg (float): The mass that left.
        tidal_factor (float): `K(xi)` of the step (1 with no star).
        lobe_filled (bool): The XUV radius reached the Hill sphere (GEN.2214 takes over from here).
        bulk (bool): The air left as one fluid.
    """
    mol: dict = field(default_factory=dict)
    jeans: dict = field(default_factory=dict)
    hydrodynamic: dict = field(default_factory=dict)
    overflow: dict = field(default_factory=dict)
    budget_kg: float = 0.0
    used_kg: float = 0.0
    tidal_factor: float = 1.0
    lobe_filled: bool = False
    bulk: bool = False


def _mass_mol_kg(species):
    return elements.molar_mass(species)


def hill_radius_m(mass_kg, host_mass_kg, semi_major_axis_m):
    """The Hill radius of the planet around its star, m: `a (m / (3 M))^(1/3)`."""
    if host_mass_kg <= 0.0 or semi_major_axis_m <= 0.0:
        return math.inf
    return semi_major_axis_m * (mass_kg / (3.0 * host_mass_kg)) ** (1.0 / 3.0)


def roche_filling(xuv_radius_m, hill_m):
    """`xi`, the Hill radius over the XUV-absorbing radius: 1 or less means the gas the XUV heats reaches the lobe."""
    return hill_m / xuv_radius_m


def tidal_factor(xi):
    """The factor `K(xi) = 1 - 3 / (2 xi) + 1 / (2 xi^3)` the energy-limited mass is divided by [R1280]: 1 for no star pull (`xi` infinite), 0 at `xi` 1 (the well at the lobe is gone)."""
    if math.isinf(xi):
        return 1.0
    if xi <= 1.0:
        return 0.0          # the cubic term of the formula turns up again under 1: the formula holds for a Hill radius outside the gas
    return 1.0 - 1.5 / xi + 0.5 / xi ** 3


def energy_budget_kg(body, step):
    """The most mass the step's XUV can lift, kg: the energy-limited mass divided by the star pull's factor (`fit_rate_kg_s` standing for it where the caller has a fit inside its validity box); `math.inf` at a filled lobe,
    where the dynamical time sets the loss (`overflow_loss_mol`) and not the energy."""
    if step.xuv_w_m2 <= 0.0 and not step.fit_rate_kg_s:
        return 0.0
    factor = tidal_factor(roche_filling(body.xuv_radius_m, hill_radius_m(body.mass_kg, body.host_mass_kg, body.semi_major_axis_m)))
    if factor <= 0.0:
        return math.inf
    rate = step.fit_rate_kg_s if step.fit_rate_kg_s else thermosphere.energy_limited_mass_loss_kg_s(step.xuv_w_m2, body.xuv_radius_m, body.mass_kg, ENERGY_EFFICIENCY) / factor
    return rate * step.years * _YEAR_S


def dynamical_time_s(mass_kg, radius_m):
    """The free-fall time of the gas at `radius_m`, s: `sqrt(r^3 / (G M))`, the fastest the gas can leave."""
    return math.sqrt(radius_m ** 3 / (_G * mass_kg))


def overflow_loss_mol(body, step, held_mol):
    """What a filled lobe takes over the step, `{species: mol}`: all that is held, at the dynamical time of the XUV radius, `n (1 - exp(-dt / t_dyn))`. Empty while the lobe is not filled."""
    xi = roche_filling(body.xuv_radius_m, hill_radius_m(body.mass_kg, body.host_mass_kg, body.semi_major_axis_m))
    if tidal_factor(xi) > 0.0:
        return {}
    share = -math.expm1(-step.years * _YEAR_S / dynamical_time_s(body.mass_kg, body.xuv_radius_m))
    return {species: moles * share for species, moles in held_mol.items() if moles > 0.0}


def _fractions(held_mol):
    total = sum(m for m in held_mol.values() if m > 0.0)
    return {species: m / total for species, m in held_mol.items() if m > 0.0} if total > 0.0 else {}


def flow_factor(body, step, species):
    """`exp(-(lambda / LAMBDA_FLOW)^2)` for `species` (the lightest of the air) at the exobase: the share of the energy-limited mass an XUV-heated thermosphere of that temperature can carry (stand-in AL4)."""
    parameter = _G * body.mass_kg * _mass_mol_kg(species) / constants.AVOGADRO / (_K * step.exobase_k * body.exobase_radius_m)
    return math.exp(-(parameter / LAMBDA_FLOW) ** 2)


def escape_parameter(body, step, fractions):
    """`G M m / (k T r)` of the mean mass of the air at the exobase."""
    mean = sum(share * _mass_mol_kg(species) for species, share in fractions.items()) / constants.AVOGADRO
    return _G * body.mass_kg * mean / (_K * step.exobase_k * body.exobase_radius_m)


def jeans_loss_mol(body, step, held_mol, fractions, caps):
    """The thermal loss of each species over the step, `{species: mol}`: `air_fluxes.jeans_rate_mol_yr` at the species' own density at the exobase, held to its diffusion cap (`caps`, mol per year, `math.inf` for none)."""
    gravity = _G * body.mass_kg / body.exobase_radius_m ** 2
    loss = {}
    for species, share in fractions.items():
        rate = air_fluxes.jeans_rate_mol_yr(species, share * step.exobase_density_m3, step.exobase_k, gravity, body.exobase_radius_m)
        moles = min(rate, caps.get(species, math.inf)) * step.years
        if moles > 0.0:
            loss[species] = min(moles, held_mol[species])
    return loss


def _scale_to_budget(loss, budget_kg):
    mass = sum(moles * _mass_mol_kg(species) for species, moles in loss.items())
    if mass <= budget_kg or mass <= 0.0:
        return loss
    scale = budget_kg / mass
    return {species: moles * scale for species, moles in loss.items()}


def hydrodynamic_loss_mol(body, step, held_mol, fractions, budget_kg, jeans_mol, bulk):
    """
    The outflow of the step, `{species: mol}`, from `budget_kg` (the energy-limited mass left after the Jeans loss).

    In bulk outflow every species leaves in proportion to its share. Otherwise the lightest species leaves at the flux that spends the budget, held to the diffusion cap and to what is held, and each heavier species lighter than the
    crossover mass is dragged (see the module's text); the flux is found by bisection since the mass that leaves grows with it.
    """
    if budget_kg <= 0.0 or not fractions:
        return {}
    room = {species: max(held_mol[species] - jeans_mol.get(species, 0.0), 0.0) for species in fractions}
    if bulk:
        mean = sum(share * _mass_mol_kg(species) for species, share in fractions.items())
        total = budget_kg / mean
        return {species: min(total * share, room[species]) for species, share in fractions.items() if room[species] > 0.0}
    order = sorted(fractions, key=_mass_mol_kg)
    light = order[0]
    heavier = order[1:]
    area = 4.0 * math.pi * body.exobase_radius_m ** 2
    gravity = _G * body.mass_kg / body.exobase_radius_m ** 2
    m_light = _mass_mol_kg(light)
    top = room[light]
    if not heavier:
        return {light: min(budget_kg / m_light, top)} if top > 0.0 else {}
    others = {species: share for species, share in fractions.items() if species != light}
    rest_total = sum(others.values())
    m_rest = sum(share * _mass_mol_kg(species) for species, share in others.items()) / rest_total
    full_cap = air_fluxes.diffusion_cap_mol_yr(light, fractions, gravity, step.homopause_k, area) * step.years       # the flux at which the rest of the air just stands still

    def drag(flux):
        if math.isinf(full_cap) or full_cap <= 0.0:
            return {}
        crossover = m_light + (m_rest - m_light) * flux / full_cap
        out = {}
        for species in heavier:
            lift = crossover - _mass_mol_kg(species)
            if lift > 0.0:
                moles = CROSSOVER_DRAG * fractions[species] / fractions[light] * full_cap * lift / (m_rest - m_light)
                out[species] = min(moles, room[species])
        return out

    def spent(flux):
        return flux * m_light + sum(moles * _mass_mol_kg(species) for species, moles in drag(flux).items())

    if spent(top) <= budget_kg:
        flux = top
    else:
        low, high = 0.0, top
        for _ in range(BISECTION_ROUNDS):
            mid = 0.5 * (low + high)
            low, high = (mid, high) if spent(mid) <= budget_kg else (low, mid)
        flux = low
    loss = {species: moles for species, moles in drag(flux).items() if moles > 0.0}
    if flux > 0.0:
        loss[light] = flux
    return loss


def loss_step(body, step, held_mol):
    """
    The loss of every species over one step, as a `Loss`.

    Args:
        body (Body): The planet and its star.
        step (Step): The step's XUV, temperatures and exobase density.
        held_mol (dict): Species -> moles the air holds at the start (the exobase density of the step is that air's).
    """
    loss = Loss()
    held = {species: moles for species, moles in held_mol.items() if moles > 0.0}
    fractions = _fractions(held)
    if not fractions:
        return loss
    loss.tidal_factor = tidal_factor(roche_filling(body.xuv_radius_m, hill_radius_m(body.mass_kg, body.host_mass_kg, body.semi_major_axis_m)))
    overflow = overflow_loss_mol(body, step, held)
    if overflow:
        loss.lobe_filled = True
        loss.overflow = overflow
        loss.mol = dict(overflow)
        loss.used_kg = sum(moles * _mass_mol_kg(species) for species, moles in overflow.items())
        return loss
    area = 4.0 * math.pi * body.exobase_radius_m ** 2
    gravity = _G * body.mass_kg / body.exobase_radius_m ** 2
    caps = {species: air_fluxes.diffusion_cap_mol_yr(species, fractions, gravity, step.homopause_k, area) for species in fractions}
    jeans = jeans_loss_mol(body, step, held, fractions, caps)
    budget = energy_budget_kg(body, step)
    loss.budget_kg = budget
    jeans = _scale_to_budget(jeans, budget if step.xuv_w_m2 > 0.0 or step.fit_rate_kg_s else math.inf)   # with no XUV the exobase is as warm as the lower air makes it and Jeans loss is not an XUV budget
    jeans_kg = sum(moles * _mass_mol_kg(species) for species, moles in jeans.items())
    loss.jeans = jeans
    loss.bulk = step.xuv_w_m2 > 0.0 and escape_parameter(body, step, fractions) < LAMBDA_BLOWOFF
    flow = 1.0 if loss.bulk else flow_factor(body, step, min(fractions, key=_mass_mol_kg))
    hydro = hydrodynamic_loss_mol(body, step, held, fractions, max(budget * flow - jeans_kg, 0.0), jeans, loss.bulk)
    loss.hydrodynamic = hydro
    for species in set(jeans) | set(hydro):
        loss.mol[species] = min(jeans.get(species, 0.0) + hydro.get(species, 0.0), held[species])
    loss.used_kg = sum(moles * _mass_mol_kg(species) for species, moles in loss.mol.items())
    return loss


def escape(state, body, step, name="escape"):
    """The ledger `Flux` of one step of the law on the air of `state` (`air_state.AIR`): the call the integrator makes once per step."""
    held = {species: state.held(air_state.AIR, species) for species in _air_species(state)}
    return air_fluxes.escape_flux(state, loss_step(body, step, held).mol, name)


def _air_species(state):
    return [species for species, moles in state.in_place(air_state.AIR).items() if moles > 0.0]


def integrate(body, steps, held_mol, max_share=0.05):
    """
    The air left after a history of steps and what went (GEN.2204: the share kept is what the integral leaves, with no draw).

    Each step is cut so no species falls by more than `max_share` of what it holds in one piece (numerical), the exobase density following the moles held. Returns `(kept, lost)`, both `{species: mol}`; kept plus lost is
    the starting inventory for every species.
    """
    kept = {species: moles for species, moles in held_mol.items() if moles > 0.0}
    lost = {species: 0.0 for species in kept}
    total0 = sum(kept.values())
    for step in steps:
        remaining = step.years
        guard = 0
        while remaining > 0.0 and sum(kept.values()) > 1e-12 * total0 and guard < 200:
            guard += 1
            total = sum(kept.values())
            piece = Step(remaining, step.xuv_w_m2, step.exobase_k, step.homopause_k, step.exobase_density_m3 * total / total0, step.fit_rate_kg_s)
            result = loss_step(body, piece, kept)
            worst = max((result.mol.get(species, 0.0) / kept[species] for species in kept if kept[species] > 0.0), default=0.0)
            if worst > max_share:
                remaining_piece = remaining * max_share / worst
                piece = Step(remaining_piece, piece.xuv_w_m2, piece.exobase_k, piece.homopause_k, piece.exobase_density_m3, piece.fit_rate_kg_s)
                result = loss_step(body, piece, kept)
                remaining -= remaining_piece
            else:
                remaining = 0.0
            for species, moles in result.mol.items():
                moles = min(moles, kept[species])
                kept[species] -= moles
                lost[species] += moles
            if not result.mol:
                break
    return kept, lost
