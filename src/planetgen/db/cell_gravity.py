# planetgen/db/cell_gravity.py

"""
The cell gravity table (DB.155, `galaxy_cell_gravity`): the pull of unbuilt space, one point mass to a 0.25 pc cell
=================================================================================================================

A planned sector keeps its full tables, and each body there is its own point of mass. Space nothing has been built in holds only the objects the scatter placed: the black holes,
neutron stars and other massive phenomena of `phenomenon_scatter` not yet built, and the bright stars of `bright_stars` no system was built around. This table gives each 0.25 pc cell of
that space the pull of its contents as one point mass (Boss, 9:09 PM EST 2026-12-22: "gravitational vectors for each cell where at least 1 object with mass exists"; the way
`block_lights` stores light), so the motion of stars and other objects can include it (GEN.2208) without reading the scatter rows.

A row is one cell, keyed by the Morton `cell_key` of `galaxy/cellkey.py` that both object tables already hold as a generated column (and index), so a cell is the same cell everywhere. It holds the
`source_count` and the count of each kind (`neutron_star_count`, `black_hole_count`, `other_count`), the summed `mass_solar`, the mass-weighted center in milliparsecs (`center_*_mpc`) and the
`epoch_unix` the positions hold at. Only objects not yet built are counted, so a cell's mass and the mass of a built sector's tables are never counted twice. `summary_of` turns a row into the
`CellSummary` of `physics/gravity_tree` (mu in m^3/s^2, the center in meters), the record the field evaluator reads, and `merge` of those is the summary of a bigger cell.

* `rebuild` makes every row from the two object tables, grouping by `cell_key` with the covering index, and commits each batch of cells: it is the backfill (GEN.2207) and the proof the
  incremental writers are held against;
* `check` counts the table against the object tables and says which cells differ.

(derived: a cell's point mass is the sum of its members' masses at their mass-weighted center, the same record `gravity_tree.summarize` makes.)
"""

import math

from planetgen.galaxy import cellkey
from planetgen.physics import constants, gravity_tree

KINDS = {"neutron-star": "neutron_star_count", "black-hole": "black_hole_count"}
"""dict: The scatter kinds that have a count of their own; every other massive kind is counted in `other_count`."""

COLUMNS = ("cell_key", "source_count", "neutron_star_count", "black_hole_count", "other_count", "mass_solar", "center_x_mpc", "center_y_mpc", "center_z_mpc", "epoch_unix")
"""tuple: The table's columns in the order `rows` writes them."""

INSERT = f"INSERT INTO galaxy_cell_gravity ({', '.join(COLUMNS)}) VALUES ({', '.join('?' for _ in COLUMNS)})"
"""str: The statement that writes one row."""

_BATCH = 20000
"""int: Cells a `rebuild` batch writes and commits. (a numerical setting: an engineering size, it changes no result)"""

_STAR_MASS_SOLAR = f"mass_kg / {constants.SOLAR_MASS_TO_KG!r}"
"""str: A bright star's mass in solar masses, as SQL."""
_STARS_WHERE = "star_system_id IS NULL AND cell_key IS NOT NULL AND mass_kg > 0"
"""str: A pre-placed star nothing was built from, with a position inside the key's box and a mass."""
_POINTS_WHERE = "built_at IS NULL AND cell_key IS NOT NULL AND mass_solar > 0"
"""str: A scattered phenomenon not yet built into its sector, with a position inside the key's box and a mass."""


def _group(mass):
    """SQL for the sums of a cell's members: the mass and the mass times each position (mpc)."""
    return f"SUM({mass}) AS mass, SUM(({mass}) * position_x_mpc) AS mx, SUM(({mass}) * position_y_mpc) AS my, SUM(({mass}) * position_z_mpc) AS mz"


def cell_groups(conn, where_key=""):
    """
    The unbuilt massive objects of both tables grouped by cell: `{cell_key: [count, neutron stars, black holes, other, mass, mass*x, mass*y, mass*z]}`, `where_key` a condition on `cell_key` (a range, to take the
    table a slab of cells at a time).
    """
    found = {}
    condition = f" AND ({where_key})" if where_key else ""
    stars = conn.execute(f"SELECT cell_key, COUNT(*) AS n, {_group(_STAR_MASS_SOLAR)} FROM bright_stars WHERE {_STARS_WHERE}{condition} GROUP BY cell_key").fetchall()
    for row in stars:
        found[int(row["cell_key"])] = [int(row["n"]), 0, 0, int(row["n"]), float(row["mass"]), float(row["mx"]), float(row["my"]), float(row["mz"])]
    points = conn.execute(
        f"SELECT cell_key, COUNT(*) AS n, SUM(kind = 'neutron-star') AS ns, SUM(kind = 'black-hole') AS bh, {_group('mass_solar')} FROM phenomenon_scatter "
        f"WHERE {_POINTS_WHERE}{condition} GROUP BY cell_key").fetchall()
    for row in points:
        into = found.setdefault(int(row["cell_key"]), [0, 0, 0, 0, 0.0, 0.0, 0.0, 0.0])
        n, ns, bh = int(row["n"]), int(row["ns"] or 0), int(row["bh"] or 0)
        into[0] += n
        into[1] += ns
        into[2] += bh
        into[3] += n - ns - bh
        into[4] += float(row["mass"])
        into[5] += float(row["mx"])
        into[6] += float(row["my"])
        into[7] += float(row["mz"])
    return found


def row_of(cell_key, sums, epoch_unix):
    """The table row (in `COLUMNS` order) of a cell with `sums` (a list of `cell_groups`): the center is the mass-weighted mean position."""
    count, neutron, black, other, mass, mx, my, mz = sums
    return (int(cell_key), int(count), int(neutron), int(black), int(other), float(mass), mx / mass, my / mass, mz / mass, float(epoch_unix))


def summary_of(row):
    """
    The `gravity_tree.CellSummary` of a stored cell (`row` a mapping with the table's columns): `mu = G M` in m^3/s^2, the center in meters from the galaxy's origin, the edge the cell's own 0.25 pc.
    """
    mu = constants.G * row["mass_solar"] * constants.SOLAR_MASS_TO_KG
    center = tuple(float(row[name]) * constants.MILLIPARSEC_M for name in ("center_x_mpc", "center_y_mpc", "center_z_mpc"))
    return gravity_tree.CellSummary(int(row["source_count"]), float(mu), center, cellkey.CELL_PC * constants.PARSEC_M)


def rebuild(conn, epoch_unix, progress=None):
    """
    Makes every row of `galaxy_cell_gravity` from the unbuilt massive objects of `bright_stars` and `phenomenon_scatter` (`cell_groups`), at `epoch_unix`, in slabs of cell keys, committing each slab.
    The table is emptied first. Returns the rows written.
    """
    conn.execute("DELETE FROM galaxy_cell_gravity")
    conn.commit()
    written = 0
    for low, high in _slabs(conn):
        groups = cell_groups(conn, f"cell_key >= {low} AND cell_key < {high}")
        rows = [row_of(key, groups[key], epoch_unix) for key in sorted(groups) if groups[key][4] > 0.0]
        for start in range(0, len(rows), _BATCH):
            conn.executemany(INSERT, rows[start:start + _BATCH])
        conn.commit()
        written += len(rows)
        if progress is not None:
            progress(written)
    return written


_SLAB_BITS = 36
"""int: A slab is the cells whose keys share all but their low this many bits: 2^36 cells, a cube of 2^12 on a side (1,024 pc), so a slab holds the cells of one region the Morton order keeps together. (a numerical setting: an engineering size)"""


def _slabs(conn):
    """The `(low, high)` key ranges, one per slab, that hold an unbuilt massive object."""
    seen = set()
    for table, where in (("bright_stars", _STARS_WHERE), ("phenomenon_scatter", _POINTS_WHERE)):
        for row in conn.execute(f"SELECT DISTINCT (cell_key >> {_SLAB_BITS}) AS slab FROM {table} WHERE {where}").fetchall():
            seen.add(int(row["slab"]))
    return [(slab << _SLAB_BITS, (slab + 1) << _SLAB_BITS) for slab in sorted(seen)]


def check(conn, epoch_unix=None):
    """
    The cells whose row is not what the object tables give: `{"missing": [keys], "extra": [keys], "different": [keys]}` (a mass or count off, the center to a relative 1e-9 of a cell edge). A table that is
    current gives three empty lists. It reads the object tables (`cell_groups`); `rebuild` is its repair.
    """
    stored = {int(r["cell_key"]): r for r in conn.execute(f"SELECT {', '.join(COLUMNS)} FROM galaxy_cell_gravity").fetchall()}
    missing, different = [], []
    seen = set()
    for low, high in _slabs(conn):
        for key, sums in cell_groups(conn, f"cell_key >= {low} AND cell_key < {high}").items():
            if sums[4] <= 0.0:
                continue
            seen.add(key)
            row = stored.get(key)
            if row is None:
                missing.append(key)
                continue
            want = row_of(key, sums, 0.0)
            same = (row["source_count"], row["neutron_star_count"], row["black_hole_count"], row["other_count"]) == want[1:5] and math.isclose(row["mass_solar"], want[5], rel_tol=1e-12)
            same = same and all(math.isclose(row[name], value, rel_tol=0.0, abs_tol=1e-9 * 250.0 + 1e-12 * abs(value)) for name, value in zip(("center_x_mpc", "center_y_mpc", "center_z_mpc"), want[6:9]))
            if not same:
                different.append(key)
    return {"missing": sorted(missing), "extra": sorted(set(stored) - seen), "different": sorted(different)}
