# planetgen/physics/life_air.py

"""
The gases a life class puts into the air besides oxygen (GEN.891, GEN.857, GEN.858, GEN.859)
================================================================================================

`physics/biogenic_oxygen.py` gives the air the oxygen of a class that splits water. This module gives it the rest of the class's ledger
(`physics/data/life_ledger.json`, docs/design/habitability/life-classes.md section 4): the methane that anoxygenic, hydrogen-eating and
(before the oxygen rise) oxygenic life makes, and the hydrogen the hydrogen-eaters draw down.

**Reactions.** Every class variant also lists its balanced reactions (GEN.1743, `REACTIONS`): what it takes and gives off, the energy it
runs on, what limits its flux (`REACTION_FLUXES`) and whether it changes the air. The loader refuses a reaction that does not balance every element and the
charge (`imbalance`), so no class can give off a gas without taking what it is made of. The air, and the air history (GEN.1745), read the class rows below; the reactions are the ledger the tests hold the
class rows to (what a class eats and gives off, and the gases its row draws down and makes), GEN.1820.

**Methane.** A class's flux is its fuel supply (a share of Earth's, `physics/life_supply.py`; for the oxygenic class the organic carbon its
photosynthesis buries, `biogenic_oxygen.productivity`) times the area over Earth's times the flux Earth's supply gives
(`earth_donor_methane_tmol_yr`: the food web of the anoxygenic photoferrotrophs, 10 Tmol a year, inside the 9 to 67 Tmol of the published
Archean model; `earth_h2_tmol_yr` over `h2_per_methane` for the hydrogen-eaters). The air holds the flux times the life of methane in an air with
no free oxygen (`methane_lifetime_yr`), at most `methane_max_share` of its molecules, and the carbon of that methane comes out of the air's
own carbon dioxide, of which (with the methane) `carbon_left_share` stays carbon dioxide at least: methane cannot be made from carbon the world does not have.

**Hydrogen and hydrogen sulfide.** An air where hydrogen-eating life lives holds no more than `hydrogen_max_share` of hydrogen, and one where
sulfur eaters or acid eaters live no more than `h2s_max_share` of hydrogen sulfide (GEN.894). What the life makes of the gas it takes is the
row's `products`: the acid eaters of Classes 5 and 9 turn the hydrogen sulfide into the same moles of sulfur dioxide, the hydrogenators of Class 7
turn two thirds of a mole of methane out of each mole of hydrogen (the acetylene they also take is not an air gas).

**Stage.** A class's gases begin when its producers do (the second step of the schedule) and a class whose methane ends at the oxygen rise
(`until: "oxygen"`) gives none to a world whose air has risen: the oxygen has burned it (`biogenic_oxygen.burn`). Before the producers, and
for a world that has no life, the air is the abiotic one.

What this does not do: the haze's cooling of the ground (the haze itself, its ultraviolet shield and its colour are redrawn from the new air
by `generation.life`), the sulfate, sulfur and silica the sulfur and acid classes leave in the water and rock (not air gases), and the hydrosphere: a world that the new air
moves across the freezing point keeps its stored state of water, as it does after the oxygen. Every number is a stand-in with its tier and
tweak level in the ledger file.
"""

import json
import os
from dataclasses import dataclass

from planetgen.physics import biogenic_oxygen, constants, elements, habitability_world, life_supply, trial_copy

DATA_FILE = os.path.join(elements.DATA_DIRECTORY, "life_ledger.json")
TMOL = 1.0e12
FUELS = ("burial", "donor_supply", "h2_supply")
"""tuple: What a methane row's fuel may be: the carbon buried (`burial`) or a supply of `physics/life_supply.py`."""
BURIAL_FUELS = ("donor_supply", "h2_supply")
"""tuple: What a burial row's carbon is fixed on (GEN.1821): a supply of `physics/life_supply.py`."""
BURIAL_YIELDS = ("ceiling", "growth")
"""tuple: What share of a burial row's electrons end in carbon (GEN.1821): `ceiling` (one carbon to four electrons, the light-fed class) or `growth` (`life_supply.json` number `sealed_fuel_efficiency`, the chemical classes)."""
STATUSES = ("built", "pending")
DRAW_DOWN_CAPS = {"H2": "hydrogen_max_share", "H2S": "h2s_max_share"}
"""dict: Each gas a class may draw down and the ledger number that caps its share of the air's molecules where that life lives."""
REACTION_FLUXES = ("burial", "donor_supply", "h2_supply", "food", "air_stock", "deposition", "sea_sulfate", "oxidant_supply", "recycled")
"""tuple: What may limit a reaction's flux (GEN.1743): the carbon buried, a supply of `physics/life_supply.py`, the food the producers make, the air's own
stock drawn down to a cap, a deposition velocity into the sea, the sea's sulfate, the oxidant the classes before it made, or nothing (a cycle whose net is
another reaction's)."""
REACTION_ENERGIES = ("light", "chemical")
"""tuple: What a reaction runs on."""
PROTON_DIFFERENCES = ({"H": 1, "charge": 1}, {"H": -1, "charge": -1}, {"H": 1, "O": 1, "charge": -1}, {"H": -1, "O": -1, "charge": 1})
"""tuple: What two species of one acid-base pool differ by (GEN.2128): a proton (NH3 and NH4+, H2S and HS-) or a hydroxide (CO2 and HCO3-), either way round."""
HISTORY_MINIMUM_KPA = 1.0e-4
"""float: A gas the Life and air chart draws is above this partial pressure, kPa, at some age (0.1 Pa)."""


class LifeLedgerError(ValueError):
    """A ledger file that is refused."""


def _check_entry(owner, entry):
    elements.check_rule_entry(owner, entry, LifeLedgerError)


def species_atoms(species):
    """
    The atoms and the charge of a species of a reaction (GEN.1743) as `{symbol: count}` with the charge under `"charge"`: a formula of
    `elements.parse_formula`, with its charge after a caret (`"SO4^2-"`, `"H^+"`, `"Fe^2+"`).
    """
    formula, _, charge = species.partition("^")
    atoms = dict(elements.parse_formula(formula))
    if charge:
        magnitude, sign = charge[:-1], charge[-1:]
        if sign not in "+-" or (magnitude and not magnitude.isdigit()):
            raise LifeLedgerError(f"{species!r}: a charge is written as ^2- or ^+")
        atoms["charge"] = (int(magnitude) if magnitude else 1) * (1 if sign == "+" else -1)
    return atoms


def imbalance(reaction):
    """`{element or "charge": what the products have more than the reactants}` of a reaction, for the ones that differ (empty: it balances)."""
    totals = {}
    for side, sign in (("takes", -1.0), ("gives", 1.0)):
        for species, count in reaction[side].items():
            for symbol, number in species_atoms(species).items():
                totals[symbol] = totals.get(symbol, 0.0) + sign * count * number
    return {symbol: total for symbol, total in totals.items() if abs(total) > 1e-9}


def _check_reaction(name, reaction, numbers):
    _check_entry(f"reaction {name}", reaction)
    if not reaction.get("classes") or not reaction.get("takes") or not reaction.get("gives"):
        raise LifeLedgerError(f"reaction {name}: it needs the classes it belongs to and what it takes and gives")
    if reaction.get("flux") not in REACTION_FLUXES or reaction.get("energy") not in REACTION_ENERGIES or not isinstance(reaction.get("air"), bool):
        raise LifeLedgerError(f"reaction {name}: the flux is one of {REACTION_FLUXES}, the energy one of {REACTION_ENERGIES} and `air` true or false")
    for used in reaction.get("uses", ()):
        if used not in numbers:
            raise LifeLedgerError(f"reaction {name}: it uses {used!r}, which is not a ledger number")
    try:
        left = imbalance(reaction)
    except ValueError as error:
        raise LifeLedgerError(f"reaction {name}: {error}") from error
    if left:
        raise LifeLedgerError(f"reaction {name} does not balance: {left}")


def _load():
    with open(DATA_FILE, encoding="utf-8") as handle:
        document = json.load(handle)
    for name, entry in document["numbers"].items():
        _check_entry(name, entry)
        if "value" not in entry:
            raise LifeLedgerError(f"{name}: a number needs a value")
    for number, row in document["classes"].items():
        _check_entry(f"class {number}", row)
        if row.get("status") not in STATUSES:
            raise LifeLedgerError(f"class {number}: the status is one of {STATUSES}")
        methane = row.get("methane")
        if row["status"] == "built" and methane and methane.get("fuel") not in FUELS:
            raise LifeLedgerError(f"class {number}: the methane fuel is one of {FUELS}")
        burial = row.get("burial")
        if burial and (burial.get("fuel") not in BURIAL_FUELS or burial.get("yield") not in BURIAL_YIELDS or burial.get("electrons_tmol_yr") not in document["numbers"]
                       or not burial.get("electrons_per_unit", 0) > 0):
            raise LifeLedgerError(f"class {number}: a burial row has a fuel of {BURIAL_FUELS}, a yield of {BURIAL_YIELDS}, a ledger number of Earth's electrons and the electrons each unit of the supply gives")
        for gas in row.get("draws_down", ()):
            if gas not in DRAW_DOWN_CAPS:
                raise LifeLedgerError(f"class {number}: a gas drawn down is one of {tuple(DRAW_DOWN_CAPS)}, got {gas!r}")
        for gas, product in (row.get("products") or {}).items():
            if gas not in row.get("draws_down", ()) or product.get("per") not in document["numbers"] or not product.get("gas"):
                raise LifeLedgerError(f"class {number}: a product is of a gas the class draws down, a gas and a ledger number per mole, got {gas!r}: {product!r}")
    for name, reaction in document["reactions"].items():
        _check_reaction(name, reaction, document["numbers"])
    _check_cycles(document)
    return document


def _check_cycles(document):
    """The closing tables of the ledger (GEN.2128): acid-base aliases, the abiotic supply of every input no reaction makes, the abiotic reactions and the loops left open by design."""
    for species, alias in document["aliases"].items():
        _check_entry(f"alias {species}", alias)
        left, right = species_atoms(species), species_atoms(alias["with"])
        difference = {symbol: right.get(symbol, 0) - left.get(symbol, 0) for symbol in set(left) | set(right) if right.get(symbol, 0) != left.get(symbol, 0)}
        if difference not in PROTON_DIFFERENCES:
            raise LifeLedgerError(f"alias {species}: {alias['with']!r} must differ from it by a proton or a hydroxide, got {difference}")
    for species, supply in document["abiotic_supplies"].items():
        _check_entry(f"abiotic supply {species}", supply)
        species_atoms(species)
        if supply.get("supply") not in life_supply.QUANTITIES and supply.get("supply") not in document["numbers"]:
            raise LifeLedgerError(f"abiotic supply {species}: {supply.get('supply')!r} is neither a supply of life_supply.py nor a ledger number")
    for name, reaction in document["abiotic_reactions"].items():
        _check_entry(f"abiotic reaction {name}", reaction)
        if not reaction.get("takes") or not reaction.get("gives"):
            raise LifeLedgerError(f"abiotic reaction {name}: it needs what it takes and gives")
        if reaction.get("lifetime") is not None and reaction["lifetime"] not in document["numbers"]:
            raise LifeLedgerError(f"abiotic reaction {name}: its lifetime {reaction['lifetime']!r} is not a ledger number")
        left = imbalance(reaction)
        if left:
            raise LifeLedgerError(f"abiotic reaction {name} does not balance: {left}")
    for species, entry in document["open_by_design"].items():
        _check_entry(f"open loop {species}", entry)
        species_atoms(species)


DOCUMENT = _load()
NUMBERS = DOCUMENT["numbers"]
CLASSES = DOCUMENT["classes"]
REACTIONS = DOCUMENT["reactions"]
ALIASES = DOCUMENT["aliases"]
ABIOTIC_SUPPLIES = DOCUMENT["abiotic_supplies"]
ABIOTIC_REACTIONS = DOCUMENT["abiotic_reactions"]
OPEN_BY_DESIGN = DOCUMENT["open_by_design"]
VERSION = DOCUMENT["version"]


@dataclass(frozen=True)
class Living:
    """
    A life class that lives on a body (GEN.1213): the class (`life_classes.LifeClass`), its `share` of the body's food production (0 to 1; the shares of the
    classes on one body add up to 1, and a body with one class gives it 1), and the age, Gyr, its producers began (`producers_gyr`; `None` reads the body's own
    `life_age_first_producers_gyr`, the headline class's second step).
    """

    life_class: object
    share: float = 1.0
    producers_gyr: float | None = None

    def started(self, body):
        """The age, Gyr, this class's producers began on `body`, or `None`."""
        return self.producers_gyr if self.producers_gyr is not None else getattr(body, "life_age_first_producers_gyr", None)


def species_graph():
    """
    Who makes and who eats every species of the ledger (GEN.2127, GEN.2128): `{species: {"made_by": [...], "eaten_by": [...]}}` over the class reactions and the abiotic reactions
    (named `abiotic:<name>`), with an acid-base pair counted as one species: a maker or eater of either member of an alias is a maker or eater of both. An abiotic supply of a species
    is a maker named `supply:<name>`, an open loop an eater named `open:by design`.
    """
    pool = {}
    for species, alias in ALIASES.items():
        pool[species] = alias["with"]
        pool[alias["with"]] = species
    graph = {}

    def entry(species):
        return graph.setdefault(species, {"made_by": [], "eaten_by": []})

    sources = [(name, reaction) for name, reaction in REACTIONS.items()] + [(f"abiotic:{name}", reaction) for name, reaction in ABIOTIC_REACTIONS.items()]
    for name, reaction in sources:
        for species in reaction["gives"]:
            entry(species)["made_by"].append(name)
        for species in reaction["takes"]:
            entry(species)["eaten_by"].append(name)
    for species, supply in ABIOTIC_SUPPLIES.items():
        entry(species)["made_by"].append(f"supply:{supply['supply']}")
    for species in OPEN_BY_DESIGN:
        entry(species)["eaten_by"].append("open:by design")
    for species, partner in pool.items():
        if species in graph and partner in graph:
            for side in ("made_by", "eaten_by"):
                shared = sorted(set(graph[species][side]) | set(graph[partner][side]))
                graph[species][side] = shared
                graph[partner][side] = shared
    return graph


def orphans(graph=None):
    """`(products no reaction eats, inputs nothing makes)` of `species_graph()`, as sorted lists (the C0 orphan report of GEN.2127; empty both when the ledger is closed)."""
    graph = species_graph() if graph is None else graph
    products = sorted(species for species, row in graph.items() if row["made_by"] and not row["eaten_by"])
    inputs = sorted(species for species, row in graph.items() if row["eaten_by"] and not row["made_by"])
    return products, inputs


def number(name):
    """The value of the ledger's number `name`."""
    return NUMBERS[name]["value"]


def row_of(life_class):
    """The ledger row of a `life_classes.LifeClass` (by its class number)."""
    return CLASSES[str(life_class.number)]


def methane_flux_mol_yr(body, life_class, supplies=None):
    """
    The methane, mol a year, the class makes on `body` (0 for a class with no methane row, a pending row, a body without radius or a fuel it
    does not have). `supplies` is `life_supply.supplies` of the body, worked out if not given.
    """
    row = row_of(life_class)
    methane = row.get("methane")
    if row["status"] != "built" or not methane or not getattr(body, "radius", None) or not getattr(body, "gravity", None):
        return 0.0
    area_ratio = biogenic_oxygen.area_m2(body) / biogenic_oxygen.EARTH_AREA_M2
    fuel = methane["fuel"]
    if fuel == "burial":
        return number("methane_per_buried_carbon") * biogenic_oxygen.productivity(body, biogenic_oxygen.area_m2(body), biogenic_oxygen.band_of(life_class))
    if supplies is None:
        supplies = life_supply.supplies(habitability_world.values_from_body(body))
    share = supplies.get(fuel, 0.0)
    if fuel == "donor_supply":
        return share * area_ratio * number("earth_donor_methane_tmol_yr") * TMOL
    return share * area_ratio * number("earth_h2_tmol_yr") * TMOL / number("h2_per_methane")


def methane_target_mol(flux_mol_yr, moles, total_mol=None):
    """The methane, mol, an air of `moles` (formula to mol) holds at that flux: the flux over its life, within `methane_max_share` of the
    air's molecules (making methane out of carbon dioxide keeps their number; `total_mol` is the molecules when they are not the sum of `moles`, the air
    once its water has settled) and within the carbon the air has (`carbon_left_share` of its carbon dioxide and methane stays carbon dioxide)."""
    steady = flux_mol_yr * number("methane_lifetime_yr")
    share = number("methane_max_share")
    carbon = moles.get("CO2", 0.0) + moles.get("CH4", 0.0)
    total = sum(moles.values()) if total_mol is None else total_mol
    return min(steady, share * total, (1.0 - number("carbon_left_share")) * carbon)


def _oxygenic(body, living, forever=False):
    """The `Living` of the oxygenic classes whose producers have begun by the star's age (`forever`: whatever the star's age), as `(age_gyr, share, band)` tuples: the class's `band` is the light it eats (GEN.1744)."""
    star_age = getattr(getattr(body, "star", None), "age", None)
    pairs = []
    for one in living:
        started = one.started(body)
        if one.life_class.releases_oxygen and started is not None and (forever or (star_age is not None and started <= star_age)):
            pairs.append((started, one.share, biogenic_oxygen.band_of(one.life_class)))
    return pairs


def standing_methane_mol(body, living, age_gyr):
    """The methane, mol, the classes of `living` that have begun by `age_gyr` and whose methane the oxygen ends hold in the oxygen-free air of `body` (the
    steady amount of their summed flux, `methane_target_mol`); the oxygen of the rise has to burn it first (GEN.1213)."""
    moles = biogenic_oxygen.air_moles(body)
    if not moles:
        return 0.0
    flux = summed_methane_flux_mol_yr(body, living, lambda one: row_of(one.life_class)["methane"].get("until") == "oxygen" and one.started(body) is not None
                                      and one.started(body) <= age_gyr)
    return methane_target_mol(flux, moles) if flux > 0.0 else 0.0


def summed_methane_flux_mol_yr(body, living, counts=None):
    """
    The methane, mol a year, the classes of `living` make together on `body` (GEN.1213, GEN.1252). `counts(one)` says which classes count (all if not given). A row
    whose fuel is the buried carbon of the food (`burial`) is a slice of the food, so it goes with the class's share of the body's production; a row limited by its
    own fuel (the donor supply of the anoxygenic eaters, the hydrogen supply of the hydrogen eaters) is not limited by the food, so each fuel's flux is counted once
    however many classes burn it and whatever their shares.
    """
    supplies = None
    burial = 0.0
    fuels = {}
    for one in living:
        row = row_of(one.life_class)
        if row["status"] != "built" or not row.get("methane") or (counts is not None and not counts(one)):
            continue
        fuel = row["methane"]["fuel"]
        if fuel == "burial":
            burial += one.share * methane_flux_mol_yr(body, one.life_class)
            continue
        if supplies is None:
            supplies = life_supply.supplies(habitability_world.values_from_body(body))
        fuels[fuel] = max(fuels.get(fuel, 0.0), methane_flux_mol_yr(body, one.life_class, supplies))
    return burial + sum(fuels.values())


def oxygen_rise_gyr(body, living):
    """
    The age, Gyr, at which the oxygen of the oxygenic classes of `living` first rises on `body` (GEN.1213), whatever the star's age (`None`: it never
    does, or the air it would make is under `biogenic_oxygen.MINIMUM_PA`). The oxygenic classes' producers carry their summed share of the food
    production, so the source is that share of the body's (`biogenic_oxygen.productivity`); the store the first oxygen fills holds, besides the ocean's iron
    and the crust's reductants, the oxygen the methane of the classes before the rise takes (`standing_methane_mol`, two moles of oxygen to a mole of
    methane). The oxygen rises at the first producers' age plus the time the surplus takes to fill that store (`biogenic_oxygen.rise_age_gyr`).
    """
    pairs = _oxygenic(body, living, forever=True)
    if not pairs:
        return None
    rise = biogenic_oxygen.rise_age_gyr(body, pairs)
    if rise is None:
        return None
    extra = 2.0 * standing_methane_mol(body, living, rise)
    if extra > 0.0:
        rise = biogenic_oxygen.rise_age_gyr(body, pairs, extra)
        if rise is None:
            return None
    profile = biogenic_oxygen.profile_of(body, extra_store_mol=extra, producers=[(share, band) for _, share, band in pairs])
    return rise if profile.delay_gyr is not None else None


def oxygen_state(body, living):
    """
    The oxygen the classes of `living` have made on `body` by the star's age (GEN.1213): `(rise_gyr, target_mol)`, `(None, 0.0)` when none has: the rise
    of `oxygen_rise_gyr` is older than the star, or never comes. Then the air holds the plateau, or the balance of the summed source and the sinks once the reductant sink has fallen far enough (`biogenic_oxygen.stage_target_mol`, GEN.1707).
    """
    star_age = getattr(getattr(body, "star", None), "age", None)
    rise = oxygen_rise_gyr(body, living)
    if rise is None or star_age is None or rise > star_age:
        return None, 0.0
    pairs = _oxygenic(body, living)
    extra = 2.0 * standing_methane_mol(body, living, rise)
    profile = biogenic_oxygen.profile_of(body, extra_store_mol=extra, producers=[(share, band) for _, share, band in pairs])
    return rise, biogenic_oxygen.stage_target_mol(body, profile)


def _producing(body, living, rose, age_gyr=None):
    """Whether the class has producers by `age_gyr` (the star's age if not given) and its gases have not ended (`rose`: the oxygen has risen on this world)."""
    methane = row_of(living.life_class).get("methane") or {}
    started = living.started(body)
    star_age = getattr(getattr(body, "star", None), "age", None) if age_gyr is None else age_gyr
    if started is None or star_age is None or star_age < started:
        return False
    return not (rose and methane.get("until") == "oxygen")


SETTLE_PASSES = 4
"""int: The most times the caps of `apply_gases` are worked again for the water the new air leaves (a new air has a new temperature and the water above its saturation freezes out, GEN.1564)."""
SETTLE_TOLERANCE = 1.0e-9
"""float: The share by which the gases of two passes of the caps may differ for the air to count as settled."""


def _settled_water_mol(body, moles):
    """The water vapor, mol, the air `moles` holds once it is stored on `body`: stored on a trial copy (`trial_copy`, which shares the bodies a planet holds), whose new temperature freezes out what stands above saturation (`biogenic_oxygen.store_air`)."""
    trial = trial_copy.trial_copy(body)
    air = biogenic_oxygen.partials_pa(trial, moles)
    if not air:
        return 0.0
    biogenic_oxygen.store_air(trial, air)
    return biogenic_oxygen.air_moles(trial).get("H2O", 0.0)


def _with_ledger_gases(body, living, rose, moles, water_mol=None, age_gyr=None):
    """
    `(new moles, changed)`: the air `moles` with the gases of the ledger rows of `living` (see `apply_gases`). The shares the caps hold are of the air's molecules; `water_mol` is
    the water vapor the air will hold once stored (None: the water it holds now), so a cap holds in the air that is kept and not in the one before its water settled (a body on a
    climate cliff cools tens of kelvin under its first methane and loses most of its vapor, which put the share of the stored air 0.2 percent over its cap).
    `age_gyr` is the age the classes are counted at (the star's age if not given, GEN.1745 slice 2b).
    """
    changed = False
    new = dict(moles)

    def total(gases):
        wet = sum(gases.values())
        return wet if water_mol is None else wet - gases.get("H2O", 0.0) + water_mol

    oxygen_free = moles.get("O2", 0.0) <= number("oxygen_max_share") * sum(moles.values())
    flux = summed_methane_flux_mol_yr(body, living, lambda one: _producing(body, one, rose, age_gyr))
    if oxygen_free and flux > 0.0:
        have = moles.get("CH4", 0.0)
        wanted = methane_target_mol(flux, moles, total(moles))
        pascal_per_mol = body.atmospheric_pressure / sum(moles.values())
        if wanted > have * number("apply_rise") and (wanted - have) * pascal_per_mol >= biogenic_oxygen.MINIMUM_PA:
            new["CH4"] = wanted
            new["CO2"] = moles["CO2"] - (wanted - have)
            changed = True
    for one in living:
        row = row_of(one.life_class)
        if row["status"] != "built" or not row["draws_down"] or not _producing(body, one, False, age_gyr):
            continue
        for gas in row["draws_down"]:
            share = number(DRAW_DOWN_CAPS[gas])
            limit = share / (1.0 - share) * (total(new) - new.get(gas, 0.0))
            have = new.get(gas, 0.0)
            if have <= limit * (1.0 + 1e-9):
                continue
            new[gas] = limit
            changed = True
            product = (row.get("products") or {}).get(gas)
            if product:      # what the life makes of the gas it takes: sulfur dioxide from hydrogen sulfide, methane from hydrogen
                new[product["gas"]] = new.get(product["gas"], 0.0) + (have - limit) * number(product["per"])
    return new, changed


def ledger_air(body, living, rose, moles, age_gyr=None):
    """
    `(new moles, changed)`: the air `moles` of `body` with the gases of the ledger rows of the classes in `living` that have begun by `age_gyr` (the star's age if not given), as `apply_gases`
    gives the air at the star's age (GEN.1213), with its water settled: the caps are of the molecules of the air that is kept, the new air has a new temperature, and the water of an air with an ocean
    settles at it, so the water is found by storing the air on a copy and the caps are worked again with it, until the gases stop moving (`SETTLE_PASSES`). `rose` says the oxygen of a class that
    splits water has risen by then (a row that ends there gives no methane). Nothing on `body` changes.
    """
    new, changed = _with_ledger_gases(body, living, rose, moles, age_gyr=age_gyr)
    if not changed:
        return moles, False
    if moles.get("H2O", 0.0) > 0.0:
        for _ in range(SETTLE_PASSES):
            water = _settled_water_mol(body, {formula: amount for formula, amount in new.items() if amount > 0.0})
            again, _ = _with_ledger_gases(body, living, rose, moles, water, age_gyr)
            settled = all(abs(again.get(formula, 0.0) - new.get(formula, 0.0)) <= SETTLE_TOLERANCE * max(new.get(formula, 0.0), 1.0) for formula in set(new) | set(again))
            new = again
            if settled:
                break
    return {formula: amount for formula, amount in new.items() if amount > 0.0}, True


def apply_gases(body, living, rose):
    """
    Gives the air of `body` the gases of the ledger rows of the classes in `living` (a list of `Living`) at the star's age (GEN.1213): the methane their
    fluxes hold together (each class's flux times its share of the food production, so the fuel they share is counted once; the carbon dioxide it is made
    from taken out) and the hydrogen, hydrogen sulfide and the like each draws down, class by class. `rose` says the oxygen of a class that splits water has
    risen on this world (`biogenic_oxygen.apply` returned true): a row that ends there gives no methane. Applying it twice changes nothing more. Returns
    whether the air changed; the doses, aerosols, colour and score that read the air are the caller's to make again (`generation.life`). The air is `ledger_air`.
    """
    if getattr(body, "body_type", "t") == "g":
        return False
    moles = biogenic_oxygen.air_moles(body)
    if not moles:
        return False
    new, changed = ledger_air(body, living, rose, moles)
    if not changed:
        return False
    air = biogenic_oxygen.partials_pa(body, new)
    if not air:
        return False
    biogenic_oxygen.store_air(body, air)
    return True


HISTORY_GASES = (("O2", "Oxygen"), ("CO2", "Carbon dioxide"), ("CH4", "Methane"))
"""tuple: The gases the Life and air chart draws (`air_history`): the ones the oxygen and the methane rows of the ledger move."""


def _kpa(body, moles):
    """The partial pressures, kPa, of `moles` on `body` (formula to kPa)."""
    return {formula: pascal / 1000.0 for formula, pascal in biogenic_oxygen.partials_pa(body, moles).items()}


def _contributions(body, living, formula, flux_of):
    """
    How much of the change life made in the gas `formula` each class of `living` made (GEN.1213), as `[{"life_class", "variant", "share"}, ...]` with the shares
    adding up to 1, or `[]` when none made any: the methane and the carbon dioxide it is made from by each class's methane flux (`flux_of`, mol a year, in the
    order of `living`), the oxygen by each oxygenic class's share of the food production (the source the rise sums). A class that made none is left out.
    """
    if formula in ("CH4", "CO2"):
        weights = list(flux_of)
    elif formula == "O2":
        oxygenic = {id(one) for one in living if one.life_class.releases_oxygen and one.started(body) is not None}
        weights = [one.share if id(one) in oxygenic else 0.0 for one in living]
    else:
        return []
    total = sum(weights)
    if total <= 0.0:
        return []
    return [{"life_class": one.life_class.number, "variant": one.life_class.variant or None, "share": round(weight / total, 6)}
            for one, weight in zip(living, weights) if weight > 0.0]


def air_history(body, living, stage_ages):
    """
    The air of `body` through the age of its star, as far as the life on it changed it (UX.237, GEN.1213, docs/design/habitability/life-classes.md section 6.2):
    worked backwards from the air it holds now, on demand, with nothing stored, as the sum of the classes in `living` (a list of `Living`, each with its
    share of the food production and the age its producers began). One step in time for each age something changed it: before the first producers the
    air as the life found it (the air now less what the ledger put in: the methane taken out, its carbon back in the carbon dioxide, and the oxygen taken out);
    from each class's producers on, the air with the methane the classes begun hold together (the summed flux, `methane_flux_mol_yr`, `methane_target_mol`)
    and no oxygen; and from the oxygen rise on (`oxygen_state`: the rise of the oxygenic classes' summed source, only if the star is old enough), the air
    now. The sulfur gases, the hydrogen the hydrogen-eaters draw down and the reduced gases the rise burned are not in it (the reductants of an abiotic air
    are not stored).

    Args:
        body: A rocky planet or moon with the life of `living` and the stored air.
        living (list): The `Living` classes of the body.
        stage_ages (dict): The age, Gyr, of each milestone by key (`evolution.MILESTONE_KEYS`), `None` for one never reached.

    Returns:
        dict or None: `age_gyr` (the star's age), `producers_gyr` (the first producers' age), `rose_gyr` (the age of the oxygen rise or `None`), `classes` (a
            list of `{"life_class", "variant", "share", "producers_gyr", "producer_step"}`, one for each class; `producer_step` is the class's own words for what its first producers do, GEN.1976), `gases` (a list of `{"formula", "name", "steps": [[age_gyr,
            kPa], ...], "by_class": [{"life_class", "variant", "share"}, ...]}`, each value holding until the next age and `by_class` the share of what life changed in the gas that each class made, only the gases that are ever above `HISTORY_MINIMUM_KPA`), `stages` (the `stage_ages` the
            star is old enough for, sorted by age) and `speculative` (the ledger's tier and tweak level for a class with `tweak` L3 or L4, else `None`).
            `None` when the body is a giant, has no air, no producers, or the air never differs from one age to another (nothing to draw).
    """
    star_age = getattr(getattr(body, "star", None), "age", None)
    begun = sorted((one.started(body), index) for index, one in enumerate(living) if one.started(body) is not None)
    if getattr(body, "body_type", "t") == "g" or not begun or not star_age or begun[0][0] >= star_age:
        return None
    now = biogenic_oxygen.air_moles(body)
    if not now:
        return None
    rise, _ = oxygen_state(body, living)
    if rise is not None and now.get("O2", 0.0) <= 0.0:
        rise = None
    supplies = None
    flux_of = []
    for one in living:
        row = row_of(one.life_class)
        fuel = (row.get("methane") or {}).get("fuel")
        if fuel and fuel != "burial" and supplies is None:
            supplies = life_supply.supplies(habitability_world.values_from_body(body))
        flux_of.append(one.share * methane_flux_mol_yr(body, one.life_class, supplies) if row["status"] == "built" and row.get("methane") else 0.0)
    if rise is not None:
        base = dict(now)
        base.pop("O2", None)
    else:
        base = dict(now)
    found = dict(base)                          # the air as the life found it: the methane's carbon back in the carbon dioxide
    methane_here = found.pop("CH4", 0.0)
    found["CO2"] = found.get("CO2", 0.0) + methane_here
    airs = [(0.0, found)]
    ages = sorted({age for age, _ in begun if age < star_age and (rise is None or age < rise)})
    for position, age in enumerate(ages):
        if rise is None and position == len(ages) - 1:
            airs.append((age, now))             # everything has begun and the oxygen has not risen: the air now
            continue
        flux = sum(flux_of[index] for started, index in begun if started <= age)
        air = dict(found)
        wanted = methane_target_mol(flux, air) if flux > 0.0 else 0.0
        if wanted > 0.0 and wanted * body.atmospheric_pressure / sum(air.values()) >= biogenic_oxygen.MINIMUM_PA:
            air["CH4"] = wanted
            air["CO2"] = max(air.get("CO2", 0.0) - wanted, 0.0)
        airs.append((age, air))
    if rise is not None:
        airs.append((rise, now))
    gases = []
    for formula, name in HISTORY_GASES:
        steps = [[age, round(_kpa(body, moles).get(formula, 0.0), 6)] for age, moles in airs]
        if max(value for _, value in steps) >= HISTORY_MINIMUM_KPA:
            gases.append({"formula": formula, "name": name, "steps": steps})
    if not gases or all(len({value for _, value in gas["steps"]}) == 1 for gas in gases):
        return None
    tuned = [row_of(one.life_class) for one in living if row_of(one.life_class)["tweak"] in ("L3", "L4")]
    for gas in gases:
        gas["by_class"] = _contributions(body, living, gas["formula"], flux_of)
    return {"age_gyr": star_age, "producers_gyr": begun[0][0], "rose_gyr": rise,
            "classes": [{"life_class": one.life_class.number, "variant": one.life_class.variant or None, "share": round(one.share, 6), "producers_gyr": one.started(body),
                         "producer_step": one.life_class.producer_step}
                        for one in living],
            "gases": gases,
            "stages": sorted(({"key": key, "age_gyr": age} for key, age in stage_ages.items() if age is not None and age <= star_age), key=lambda stage: stage["age_gyr"]),
            "speculative": {"tier": tuned[0]["tier"], "tweak": tuned[0]["tweak"]} if tuned else None}
