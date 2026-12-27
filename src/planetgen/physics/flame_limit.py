# planetgen/physics/flame_limit.py

"""
The oxygen limit of fire without a fixed diluent (GEN.2242, slice E6; design: docs/design/composition/epoch-stepped-air.md, section 4.5)
===========================================================================================================================================

The present air path caps the oxygen of a living world at 35.5 kPa (`mixture_oxygen.BIOTIC_O2_PRESSURE_MAX_PA`), a number that comes from Earth's air with nitrogen as the diluent. Fire does not know the name of the diluent; it knows
its heat capacity. This module is the criterion of the design: **the adiabatic flame temperature of an organic fuel burning in the air's oxygen and diluent**, from the NASA heat capacities of the gases (`species_thermo`).

**The flame.** A premixed charge of one mole of air at `T0` with oxygen share `x`, and organic fuel (`CH2O`, the empirical formula of cellulose and of biomass in general) in the proportion that takes up all the oxygen,
`CH2O + O2 -> CO2 + H2O`. The heat released is `OXYGEN_CONSUMPTION_J_MOL` per mole of oxygen taken up (oxygen consumption calorimetry holds this to within about 5 percent for nearly every organic fuel, the oxygen consumption principle of calorimetry (paper not yet registered; recalled; tier C)), and it heats the products, the carbon dioxide and water the fuel makes and the whole diluent, from `T0` to `T`: `x Q = sum n_i (H_i(T) - H_i(T0))`, `H` the enthalpy of the NASA fit. `flame_temperature_k` solves it by
bisection. A diluent of lower heat capacity (monatomic argon, 20.8 J/mol/K, against 29.1 for dinitrogen) gives a hotter flame at the same oxygen share, so **the oxygen share at which the flame reaches a given temperature is lower in
an argon air** (`oxygen_share_at`).

**The two limits.** `LEAN_LIMIT_K` is the flame temperature under which no flame sustains itself (the limit flame temperature of the combustion literature, near 1600 K for hydrocarbons, Zabetakis and the combustion literature (paper not yet registered; recalled; tier M): `lean_limit_share` is
the lowest oxygen share at which fuel burns in a diluent. `CAP_K` is the flame temperature over which fire returns faster than a biosphere's fuel regrows, so the oxygen a living world's air can hold stops rising (the fire feedback
of the sources of [R5252]): `oxygen_cap_share` is the oxygen share at that temperature, `oxygen_cap_pa` its pressure among the other gases. `CAP_K` is a registered stand-in (FL1, tier G, tweak level L3): no research puts a number on
the temperature, so it is the flame temperature of 35.5 kPa of oxygen in 65 kPa of dinitrogen at 288 K, the cap the present path holds; the new part is the **diluent dependence**, which is physics (the heat capacities), and the value of the
cap for a nitrogen air, which stays where it was. Nothing reads this module yet (the swap is slice E7), so the stored output of a run is the one it was; `tests/test_oxygen_edge_clear_of_cap.py` couples the Class M edge to the old cap and
is rewritten with the swap.
"""

from planetgen.physics import constants, elements, species_thermo

OXYGEN_CONSUMPTION_J_MOL = 4.19e5
"""float: Heat released per mole of oxygen taken up by an organic fuel, J/mol (13.1 MJ per kg of oxygen, the oxygen consumption principle of calorimetry, paper not yet registered; recalled; stand-in FL3, tier C, tweak level L0; the constant of oxygen consumption calorimetry, within about 5 percent for nearly every organic fuel)."""
LEAN_LIMIT_K = 1600.0
"""float: The flame temperature under which a flame does not sustain itself, K (the limit flame temperature of hydrocarbon fuels, Zabetakis, paper not yet registered; recalled; tier M, stand-in FL2, tweak level L0)."""
CAP_K = 2825.6
"""float: The flame temperature over which fire returns faster than fuel regrows, K: STAND-IN FL1, tier G, tweak level L3, the flame temperature of 35.5 kPa of oxygen in dinitrogen at 288 K by `flame_temperature_k` (no research gives the temperature; the diluent dependence is the physics of the module)."""
AMBIENT_K = 288.0
"""float: The temperature the charge starts at, K (defined by the reference of the cap, the Earth's mean surface temperature of the present path's stand-in; the flame temperature rises with it by under a third of a kelvin per kelvin)."""

_DILUENT_FIT_MAX_K = 3000.0
"""float: The highest flame temperature the solve searches, K (defined by the range of the NASA fits of carbon dioxide, water and the diluents, which cover 200 to 6000 K)."""


def _sensible_j_mol(formula, temperature_k, start_k):
    species = species_thermo.gas(formula)
    return constants.GAS_CONSTANT * (species.h_over_rt(temperature_k) * temperature_k - species.h_over_rt(start_k) * start_k)


def flame_temperature_k(oxygen_share, diluent, start_k=AMBIENT_K):
    """
    The adiabatic flame temperature, K, of a charge of one mole with `oxygen_share` of oxygen and the rest `diluent` (`{formula: mole fraction}`, summing to 1 less the oxygen share, or to 1: it is renormalised), the fuel
    taking up all the oxygen. `start_k` is the temperature of the charge.
    """
    total = sum(diluent.values())
    rest = 1.0 - oxygen_share
    heat = oxygen_share * OXYGEN_CONSUMPTION_J_MOL
    moles = {formula: rest * share / total for formula, share in diluent.items()}
    moles["CO2"] = moles.get("CO2", 0.0) + oxygen_share
    moles["H2O"] = moles.get("H2O", 0.0) + oxygen_share

    def absorbed(temperature_k):
        return sum(amount * _sensible_j_mol(formula, temperature_k, start_k) for formula, amount in moles.items())

    low, high = start_k, _DILUENT_FIT_MAX_K
    if absorbed(high) < heat:
        return high
    for _ in range(60):
        mid = 0.5 * (low + high)
        if absorbed(mid) < heat:
            low = mid
        else:
            high = mid
    return 0.5 * (low + high)


def oxygen_share_at(flame_k, diluent, start_k=AMBIENT_K):
    """The oxygen share (mole fraction of the air, 0 to 1) at which the flame in `diluent` reaches `flame_k`: the flame temperature rises with the oxygen share, so this is found by bisection; 1 if even pure oxygen stays cooler, 0 if none is needed."""
    low, high = 0.0, 1.0
    if flame_temperature_k(high, diluent, start_k) <= flame_k:
        return 1.0
    for _ in range(50):
        mid = 0.5 * (low + high)
        if flame_temperature_k(mid, diluent, start_k) < flame_k:
            low = mid
        else:
            high = mid
    return 0.5 * (low + high)


def lean_limit_share(diluent, start_k=AMBIENT_K):
    """The lowest oxygen share at which fuel burns in `diluent` (the flame reaches `LEAN_LIMIT_K`)."""
    return oxygen_share_at(LEAN_LIMIT_K, diluent, start_k)


def oxygen_cap_share(diluent, start_k=AMBIENT_K):
    """The oxygen share at which the flame in `diluent` reaches `CAP_K`: the most oxygen a living world's air holds, as a share of its molecules."""
    return oxygen_share_at(CAP_K, diluent, start_k)


def oxygen_cap_pa(other_partials_pa, start_k=AMBIENT_K):
    """The oxygen partial pressure, Pa, at the cap among the other gases of the air (`{formula: Pa}`): `x / (1 - x)` of their pressure, `x` from `oxygen_cap_share` at their shares."""
    rest = sum(other_partials_pa.values())
    if rest <= 0.0:
        return 0.0
    share = oxygen_cap_share({formula: pascal / rest for formula, pascal in other_partials_pa.items()}, start_k)
    return share / (1.0 - share) * rest
