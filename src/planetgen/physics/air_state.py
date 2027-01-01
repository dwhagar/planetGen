# planetgen/physics/air_state.py

"""
The state and the ledger of an epoch-stepped air (GEN.2237, slice E1; design: docs/design/composition/epoch-stepped-air.md)
=============================================================================================================================

The air of a world is today solved once, at its star's present age. The coupled model of the design steps one state through a body's epochs by fluxes, each a law of the body's own light, heat, gravity, chemistry
and life. This module is the first part of it: **the state that is stepped** (`AirState`) and **the ledger that keeps it honest** (`Flux`, `check_balanced`, `apply`). It holds no flux law, reads no body and no star,
draws nothing and is read by nothing yet, so the stored output of a run is the one it was.

**The state.** The moles of every species in every reservoir (`Place`): the air, the ocean (dissolved gas, carbonate carbon, sulfate), the crust and sediment (carbonate, buried organic carbon, buried nitrogen),
the mantle (its volatiles), the core (nitrogen kept by the metal), the molten surface (a magma ocean or lava sea, the reservoir the vapor over a Class O body comes from: GEN.2291), what has escaped to space (`LOST`) and what has fallen on the body from outside (`DELIVERED`, kept as a negative inventory so that a delivery is a
move from there to the body and not a creation). No species is "the inert one": nitrogen, argon and carbon dioxide are rows like the others, and the largest is the dominant gas (`Reading.dominant`).

**The two conserved quantities.** `elements` counts the moles of each element over all places; `electrons` counts the **reducing equivalents** of the state (the electrons its species could give to take every
redox-active element to its fully oxidized form: hydrogen +1, oxygen -2, carbon +4, nitrogen 0 (N2, the form it keeps in an air), sulfur +6, iron +3; `SPECIES` lists the oxidation state each species holds each element in). Over all places, including
`LOST` and `DELIVERED`, both stay exactly what they were under any `Flux` that balances: `check_balanced` refuses a flux whose terms do not conserve every element and the reducing equivalents, and `apply` refuses a step that
would leave any reservoir with less than nothing. A flux that moves matter from one place to another while rewriting its species (a reaction) is a set of `Term`s whose atoms and electrons cancel; the ledger does not know
which gas is inert, which is Earth's, or in what order a world's chemistry runs.

**The readings** (`read`): the state's own labels, computed from the finished state and never entered: the mole fractions and partial pressures of the air at the body's gravity and radius (`P = n m g / (4 pi R^2)`,
the column of `air_history` and `surface_pressure`), the dominant gas, the mean molar mass, and `redox` (the reducing equivalents of the air per mole of its atoms: positive "reduced", negative "oxidized").
"""

import math
from dataclasses import dataclass, field

from planetgen.physics import elements

AIR, OCEAN, CRUST, MANTLE, CORE, LOST, DELIVERED, MELT = "air", "ocean", "crust", "mantle", "core", "lost", "delivered", "melt"
PLACES = (AIR, OCEAN, CRUST, MANTLE, CORE, LOST, DELIVERED, MELT)
"""tuple: The reservoirs of the state, in the order of the design (section 4.1): the air, the surface water with what it holds, the solid crust and its sediment, the mantle's volatiles, the core, the loss to space and the supply from outside."""

REFERENCE_OXIDATION = {"H": 1, "O": -2, "C": 4, "N": 0, "S": 6, "Fe": 3, "Na": 1, "K": 1, "Mg": 2, "Si": 4}
"""dict: The reference state of each redox-active element the ledger follows, as an oxidation number: the form it rests in under free oxygen in an air (water, carbon dioxide, dinitrogen, sulfate, ferric iron). A reducing equivalent is one electron a species could give on the way to it; any fixed reference conserves, this one makes the sign of the reading mean reduced or oxidized. (defined by the choice of the reference form of each element; chemistry, not a fitted value)"""

SPECIES = {
    "H2": {"H": 0},
    "He": {},
    "Ne": {},
    "Ar": {},
    "N2": {"N": 0},
    "O2": {"O": 0},
    "O3": {"O": 0},
    "H2O": {"H": 1, "O": -2},
    "CO2": {"C": 4, "O": -2},
    "CO": {"C": 2, "O": -2},
    "CH4": {"C": -4, "H": 1},
    "CH2O": {"C": 0, "H": 1, "O": -2},
    "NH3": {"N": -3, "H": 1},
    "N2O": {"N": 1, "O": -2},
    "HNO3": {"H": 1, "N": 5, "O": -2},
    "H2S": {"S": -2, "H": 1},
    "SO2": {"S": 4, "O": -2},
    "CaSO4": {"S": 6, "O": -2},
    "S": {"S": 0},
    "CaCO3": {"C": 4, "O": -2},
    "FeO": {"Fe": 2, "O": -2},
    "Fe2O3": {"Fe": 3, "O": -2},
    "Fe": {"Fe": 0},
    "SiO2": {"Si": 4, "O": -2},
    "SiO": {"Si": 2, "O": -2},
    "Na": {"Na": 0},
    "K": {"K": 0},
    "Mg": {"Mg": 0},
    "MgSiO3": {"Mg": 2, "Si": 4, "O": -2},
    "CaSiO3": {"Si": 4, "O": -2},
}
"""dict: The species the state may hold, each with the oxidation number of every atom the ledger follows in it (an element not listed, such as calcium or silicon, is held at its one state and carries no electrons). The set is the reservoirs of the
design's section 4.1 plus the oxidized and reduced forms the fluxes of its section 4.2 move matter between; a species not listed is refused, not guessed. (oxidation numbers by the rules of chemistry, per species formula)"""

GAS_SPECIES = ("H2", "He", "Ne", "N2", "O2", "O3", "Ar", "CO2", "CO", "CH4", "NH3", "N2O", "H2O", "H2S", "SO2", "SiO", "Na", "K", "Fe", "Mg")
"""tuple: The species an air holds as gas (the gases of the design's section 4.1, and the metal and silicon monoxide vapors over a melt; every other gas of the gas table is a trace diagnostic of the equilibrium modules, not carried here)."""


class LedgerError(ValueError):
    """A state or a flux that breaks the conservation of an element or of the reducing equivalents, or names a place or species the ledger does not hold."""


def atoms(species):
    """The atoms of a species of `SPECIES` as `{symbol: count}`.

    Raises:
        LedgerError: The species is not one the state holds.
    """
    if species not in SPECIES:
        raise LedgerError(f"{species!r} is not a species of the air state")
    return elements.parse_formula(species)


def reducing_equivalents(species):
    """The reducing equivalents of one mole of a species: the electrons it could give to take every redox-active atom to `REFERENCE_OXIDATION` (negative for an oxidant such as O2).

    Raises:
        LedgerError: The species is not one the state holds, or the oxidation numbers listed for it do not make it neutral.
    """
    held = atoms(species)
    states = SPECIES[species]
    charge = sum(held[symbol] * (states[symbol] if symbol in states else _fixed_state(symbol)) for symbol in held)
    if charge != 0:
        raise LedgerError(f"{species!r}: the oxidation numbers listed sum to {charge}, not 0")
    return sum(held[symbol] * (REFERENCE_OXIDATION[symbol] - states[symbol]) for symbol in states if symbol in REFERENCE_OXIDATION)


def _fixed_state(symbol):
    """The one oxidation number of an element the ledger does not follow in a species that lists no state for it: calcium, +2; the noble gases, 0."""
    if symbol in ("He", "Ne", "Ar"):
        return 0
    if symbol == "Ca":
        return 2
    raise LedgerError(f"the oxidation number of {symbol!r} is not listed for a species that holds it")


@dataclass(frozen=True)
class Term:
    """One line of a flux: `moles` of `species` added to `place` (negative: taken from it)."""

    place: str
    species: str
    moles: float


@dataclass(frozen=True)
class Flux:
    """A change of state over one step: the `Term`s of the moves and reactions of one law, per step (moles, not mol/yr), named for the law that wrote it."""

    name: str
    terms: tuple


@dataclass
class AirState:
    """
    The moles of every species in every place.

    Attributes:
        moles (dict): `{(place, species): mol}`; `DELIVERED` holds the negative of what has been delivered, every other place is never negative.
        age_gyr (float or None): The age of the body at the start of the step the state is read in (set by `air_integrator.run`), for the laws that read a clock; `None` outside a run.
    """

    moles: dict = field(default_factory=dict)
    age_gyr: object = None

    def get(self, place, species):
        """The moles of `species` in `place`; 0 for a pair not held."""
        return self.moles.get((place, species), 0.0)

    def held(self, place, species):
        """The moles a flux may take from a pair: what it holds (`get`). The integrator's iterate answers with the start of the step instead, so a law is held to what the reservoir had and not to the guess of the Newton iteration."""
        return self.get(place, species)

    def copy(self):
        return AirState(dict(self.moles), self.age_gyr)

    def add(self, place, species, moles):
        """Adds `moles` (negative: takes) to a pair, refusing an unknown place or species and a reservoir (any place but `DELIVERED`) that would go below zero by more than rounding."""
        if place not in PLACES:
            raise LedgerError(f"{place!r} is not a place of the air state")
        atoms(species)
        if place == AIR and species not in GAS_SPECIES:
            raise LedgerError(f"{species!r} is not a gas the air holds")
        value = self.get(place, species) + moles
        if place != DELIVERED and value < 0:
            if value < -ROUNDING * max(abs(moles), abs(value - moles)):
                raise LedgerError(f"{place} {species}: {value:.6g} mol is below zero")
            value = 0.0
        self.moles[(place, species)] = value

    def in_place(self, place):
        """`{species: mol}` of one place."""
        return {species: value for (where, species), value in self.moles.items() if where == place and value != 0.0}

    def elements(self):
        """The moles of each element over all places, `DELIVERED` and `LOST` included: the first conserved quantity."""
        total = {}
        for (_, species), value in self.moles.items():
            for symbol, count in atoms(species).items():
                total[symbol] = total.get(symbol, 0.0) + count * value
        return total

    def electrons(self):
        """The reducing equivalents over all places, `DELIVERED` and `LOST` included: the second conserved quantity."""
        return math.fsum(value * reducing_equivalents(species) for (_, species), value in self.moles.items())

    def gas_moles(self):
        """`{species: mol}` of the air."""
        return self.in_place(AIR)


ROUNDING = 1.0e-12
"""float: The share of a term a reservoir may be found below zero by, from the rounding of the sums of a step, before the step is refused; below it the reservoir is set to zero. (defined by the rounding of double precision: it carries 1e-16, and a sum of a few hundred terms loses at most a few digits)"""
BALANCE_TOLERANCE = 1.0e-9
"""float: The share of its largest term by which a flux may miss an element or the reducing equivalents before `check_balanced` refuses it (the design's conservation test, section 12: inventory to 1e-9). (defined by the design's conservation test)"""


def check_balanced(flux, tolerance=BALANCE_TOLERANCE):
    """Raises `LedgerError` unless the terms of `flux` add up to nothing in every element and in the reducing equivalents (what is taken from one place and species is put, atom for atom and electron for electron, into others).

    Returns:
        dict: the largest absolute term of the flux per ledger line, for the caller's report.
    """
    sums, scale = {}, {}
    for term in flux.terms:
        if term.place not in PLACES:
            raise LedgerError(f"{flux.name}: {term.place!r} is not a place of the air state")
        lines = {symbol: count * term.moles for symbol, count in atoms(term.species).items()}
        lines["electrons"] = reducing_equivalents(term.species) * term.moles
        for line, value in lines.items():
            sums[line] = sums.get(line, 0.0) + value
            scale[line] = max(scale.get(line, 0.0), abs(value))
    for line, value in sums.items():
        if abs(value) > tolerance * max(scale[line], 1.0e-300):
            raise LedgerError(f"{flux.name}: the flux leaves {value:.6g} mol of {line} unaccounted for")
    return scale


def apply(state, flux, tolerance=BALANCE_TOLERANCE):
    """The state after `flux`: a new `AirState`; the one given is not changed. A flux that does not balance, or that would take more of a species from a place than it holds, raises `LedgerError` and changes nothing."""
    check_balanced(flux, tolerance)
    after = state.copy()
    for term in flux.terms:
        after.add(term.place, term.species, term.moles)
    return after


def delivery(species, moles, place=AIR, name="delivery"):
    """The `Flux` of `moles` of `species` falling on the body from outside into `place`."""
    return Flux(name, (Term(DELIVERED, species, -moles), Term(place, species, moles)))


def loss(species, moles, name="escape"):
    """The `Flux` of `moles` of `species` leaving the air for space."""
    return Flux(name, (Term(AIR, species, -moles), Term(LOST, species, moles)))


@dataclass(frozen=True)
class Reading:
    """
    The labels of a finished state, computed and never entered.

    Attributes:
        total_mol (float): The moles of gas in the air.
        pressure_pa (float): The surface pressure of that air at the body's gravity and radius, Pa.
        fractions (dict): `{species: mole fraction}` of the air.
        partial_pa (dict): `{species: partial pressure, Pa}`.
        dominant (str or None): The species with the largest mole fraction; `None` for an air of nothing.
        mean_molar_mass (float or None): kg/mol of the air.
        redox (float or None): The reducing equivalents of the air per mole of the atoms in it: above 0 reduced, below 0 oxidized.
    """

    total_mol: float
    pressure_pa: float
    fractions: dict
    partial_pa: dict
    dominant: object
    mean_molar_mass: object
    redox: object


def read(state, gravity_m_s2, radius_m):
    """The `Reading` of the air of `state` on a body of that gravity and radius (`P = n m g / (4 pi R^2)`)."""
    gas = state.gas_moles()
    total = math.fsum(gas.values())
    if total <= 0:
        return Reading(0.0, 0.0, {}, {}, None, None, None)
    mass = math.fsum(value * elements.molar_mass(species) for species, value in gas.items())
    pressure = mass * gravity_m_s2 / (4.0 * math.pi * radius_m ** 2)
    fractions = {species: value / total for species, value in gas.items()}
    atom_count = math.fsum(count * value for species, value in gas.items() for count in atoms(species).values())
    redox = math.fsum(value * reducing_equivalents(species) for species, value in gas.items()) / atom_count
    return Reading(total, pressure, fractions, {species: pressure * share for species, share in fractions.items()},
                   max(fractions, key=lambda species: (fractions[species], species)), mass / total, redox)
