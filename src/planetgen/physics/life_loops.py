# planetgen/physics/life_loops.py

"""
Loops of the life ledger: who feeds whom, round a circle, and how many of the circles close (GEN.2132, slice C5 of the life cycles)
================================================================================================================================

`life_air.species_graph` says which reaction makes and which eats each species. This module reads the same ledger as a graph of the reactions themselves and reports what
a biosphere's regulation hangs on:

* **Feeding links.** Reaction `A` feeds reaction `B` when `A` gives a species `B` takes (an acid-base pair of `life_air.ALIASES` is one species). The link's gain is the
  moles `A` gives of a species for each mole `B` takes of it, per mole of reaction: the most of the species they share (each is a supply of its own).
* **Loops.** A simple cycle of feeding links (`loops`): one reaction's waste is the next one's food, round to the first. Its gain is the product of its links' gains, the
  moles of the first reaction one turn of the loop can run: 1 for a balanced return (photosynthesis and respiration), over 1 where the loop makes more than it takes, under
  1 where it leaks. Every link of feeding is a reinforcing one (more of the maker, more food for the eater), so a loop of feeding alone is a reinforcing loop; the sign of the
  climate's answer to it is not the ledger's to give, so `loops` takes it as `climate_sign` (+1 or -1, the product of the signs of the climate's links, 1 until GEN.2094 reads
  them) and multiplies it into the loop's sign.
* **Competition.** Two reactions that take the same species with nothing else linking them compete for it (`competitors`); each is a negative link of the other's rate.
* **Connectivity** (`connectivity`): the share of the reactions in the largest strongly connected group (the biosphere's one big loop), and the density of the feeding links
  against all the pairs. A set of reactions with a high share regulates itself through shared species; one that is a chain with no return fails when its first link does. The
  published measure the plan names is the link density of the species graph; both are reported.

Nothing here draws a random number or reads a world: it takes the reactions (the ledger's, or the subset a world's living classes run) and returns numbers, so the per-world
summary of C5 is these functions over the reactions the world's classes run. Bistability is reported as the reinforcing loops it comes from, never forced (Boss, 12-19).
(derived: the graph is read from the ledger's own stoichiometry, no number of its own.)
"""

from planetgen.physics import life_air


def _pool():
    """`{species: its acid-base partner}` for both members of every alias of the ledger."""
    pool = {}
    for species, alias in life_air.ALIASES.items():
        pool[species] = alias["with"]
        pool[alias["with"]] = species
    return pool


def _same(species):
    """The species and its partner, as a set: either member of an acid-base pair is the same food."""
    return {species, _pool().get(species, species)}


def _links(reactions):
    """`{(feeder, eater): gain}` over every ordered pair of different reactions of `reactions` (`name -> reaction` with `takes` and `gives`)."""
    pool = _pool()
    links = {}
    for feeder, made in reactions.items():
        for eater, eaten in reactions.items():
            if feeder == eater:
                continue
            gain = 0.0
            for species, amount in made["gives"].items():
                for wanted in (species, pool.get(species, species)):
                    if wanted in eaten["takes"]:
                        gain = max(gain, amount / eaten["takes"][wanted])      # each shared species is a supply of its own; the best one sets how many moles of the eater the feeder can carry
                        break
            if gain > 0.0:
                links[(feeder, eater)] = gain
    return links


def feeding_links(reactions):
    """The feeding links of `reactions` as `{(feeder, eater): gain}`, the moles the feeder gives for each mole the eater takes of what they share."""
    return _links(reactions)


def loops(reactions, max_length=6, climate_sign=1):
    """
    The simple cycles of the feeding links of `reactions`, each as `{"reactions": (names, the first the least by name), "gain": product of its links' gains, "sign": climate_sign}`,
    up to `max_length` reactions, ordered by length then by names. Each cycle is listed once. `climate_sign` (+1 or -1) is the sign of the climate's answer to the loop, 1 until
    GEN.2094 reads it.
    """
    links = _links(reactions)
    onward = {}
    for (feeder, eater) in links:
        onward.setdefault(feeder, []).append(eater)
    found = []

    def walk(start, path):
        for step in sorted(onward.get(path[-1], ())):
            if step == start:
                found.append(tuple(path))
            elif step > start and step not in path and len(path) < max_length:
                walk(start, path + [step])

    for start in sorted(reactions):
        walk(start, [start])
    result = []
    for cycle in found:
        gain = 1.0
        for here, there in zip(cycle, cycle[1:] + cycle[:1]):
            gain *= links[(here, there)]
        result.append({"reactions": cycle, "gain": gain, "sign": climate_sign})
    return sorted(result, key=lambda row: (len(row["reactions"]), row["reactions"]))


def competitors(reactions):
    """The pairs of reactions of `reactions` that take a species in common, as sorted `(first, second, species)` triples (the species is the common one, the acid-base partners the same)."""
    pool = _pool()
    found = []
    names = sorted(reactions)
    for i, first in enumerate(names):
        for second in names[i + 1:]:
            for species in sorted(reactions[first]["takes"]):
                if species in reactions[second]["takes"] or pool.get(species) in reactions[second]["takes"]:
                    found.append((first, second, species))
    return found


def _components(names, links):
    """The strongly connected groups of the graph (Kosaraju): lists of names."""
    onward, back = {name: [] for name in names}, {name: [] for name in names}
    for feeder, eater in links:
        onward[feeder].append(eater)
        back[eater].append(feeder)
    order, seen = [], set()
    for root in names:
        if root in seen:
            continue
        stack = [(root, iter(onward[root]))]
        seen.add(root)
        while stack:
            node, children = stack[-1]
            for child in children:
                if child not in seen:
                    seen.add(child)
                    stack.append((child, iter(onward[child])))
                    break
            else:
                order.append(node)
                stack.pop()
    groups, assigned = [], set()
    for root in reversed(order):
        if root in assigned:
            continue
        group, pending = [], [root]
        assigned.add(root)
        while pending:
            node = pending.pop()
            group.append(node)
            for parent in back[node]:
                if parent not in assigned:
                    assigned.add(parent)
                    pending.append(parent)
        groups.append(sorted(group))
    return groups


def connectivity(reactions):
    """
    `{"reactions", "links", "density", "largest_group", "share_in_loop"}` for `reactions`: the number of reactions and feeding links, the links over all ordered pairs, the
    names in the largest strongly connected group, and the share of the reactions in it (0 for an empty set, 1 for a set that is one great loop).
    """
    names = sorted(reactions)
    links = _links(reactions)
    count = len(names)
    groups = _components(names, links) if names else []
    biggest = max(groups, key=len) if groups else []
    return {"reactions": count, "links": len(links), "density": len(links) / (count * (count - 1)) if count > 1 else 0.0,
            "largest_group": biggest if len(biggest) > 1 else [], "share_in_loop": len(biggest) / count if count and len(biggest) > 1 else 0.0}
