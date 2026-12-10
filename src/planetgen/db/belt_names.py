# planetgen/db/belt_names.py

"""
GEN.1508: the number a belt is shown with. A belt has no stored name; it is numbered among the belts of its own star by its place out from the star, closest first, from 1
(only the belts that exist count, so there are no gaps, and a lone belt is `Asteroid belt 1`). `orbital_index` is the belt's slot among all the star's bodies (planets and belts), so it is
used only to put the belts of a star in order, never as the number. A wide pair's belt belongs to the star it orbits (`star_id`); every other belt of a system shares the one count.
"""

from planetgen.names import bodies

label = bodies.belt_label
"""The name a belt of a number is shown with (`names.bodies.belt_label`: `Asteroid belt 2`)."""

number_of = bodies.belt_number
"""The number of one belt among the rows of its system (`names.bodies.belt_number`), for a reader that holds those rows already."""


def numbers_for_belts(conn, belt_ids):
    """`{belt id: number}` for the belts `belt_ids`, each counted as `numbers_for_systems` counts it; a trojan region is left out."""
    belt_ids = list(belt_ids)
    if not belt_ids:
        return {}
    marks = ", ".join("?" * len(belt_ids))
    systems = sorted({row["star_system_id"] for row in conn.execute(f"SELECT star_system_id FROM asteroid_belts WHERE id IN ({marks})", tuple(belt_ids)).fetchall()})
    wanted = set(belt_ids)
    return {belt_id: number for belt_id, number in numbers_for_systems(conn, systems).items() if belt_id in wanted}


def numbers_for_systems(conn, system_ids):
    """
    `{belt id: number}` for every belt of the systems `system_ids`, counted among the belts of its own star (the module docstring).

    A trojan region takes no number (GEN.1150) and is left out.
    """
    system_ids = list(system_ids)
    if not system_ids:
        return {}
    marks = ", ".join("?" * len(system_ids))
    rows = [dict(row) for row in conn.execute(
        f"SELECT id, star_system_id, star_id, orbital_index, lagrange_point FROM asteroid_belts WHERE star_system_id IN ({marks}) ORDER BY star_system_id, orbital_index, id", tuple(system_ids)).fetchall()]
    count, found = {}, {}
    for row in rows:
        if row["lagrange_point"]:
            continue                      # a trojan region has a name of its own and takes no number (GEN.1150)
        key = (row["star_system_id"], row["star_id"])
        count[key] = count.get(key, 0) + 1
        found[row["id"]] = count[key]
    return found


def names_for_belts(conn, belt_ids):
    """`{belt id: name}` for the belts `belt_ids`: `Asteroid belt N` for a belt, `<host> L4 trojan region` for a giant's trojan region (GEN.1150, the host's name read from its row)."""
    belt_ids = list(belt_ids)
    if not belt_ids:
        return {}
    numbers = numbers_for_belts(conn, belt_ids)
    marks = ", ".join("?" * len(belt_ids))
    regions = {row["id"]: row for row in conn.execute(
        f"SELECT b.id, b.lagrange_point, p.name AS host_name FROM asteroid_belts b LEFT JOIN planets p ON p.id = b.parent_id WHERE b.id IN ({marks}) AND b.lagrange_point IS NOT NULL",
        tuple(belt_ids)).fetchall()}
    return {belt_id: (bodies.region_label(regions[belt_id]["host_name"], regions[belt_id]["lagrange_point"]) if belt_id in regions else label(numbers[belt_id])) for belt_id in belt_ids}
