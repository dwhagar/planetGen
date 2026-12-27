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
* `check` counts the table against the object tables and says which cells differ;
* `sync_keys` makes the rows of some cells what the object tables hold for them now: a sector was built, deleted or pruned (GEN.2207), so only the cells it touched are read again. `keys_where` names the
  cells of the objects a delete is about to remove, so they can be synced after it;
* `make` is the stage the scatters end with: it makes the table again from the scatter (the scatter writers drop the cell index while they write, so a row's cell is read once the scatter is whole).

(derived: a cell's point mass is the sum of its members' masses at their mass-weighted center, the same record `gravity_tree.summarize` makes.)
"""

import math
import time

from planetgen.galaxy import cellkey
from planetgen.physics import constants, gravity_tree, unit_registry
from planetgen.util.format import format_duration_seconds
from planetgen.util.ticker import Ticker

TABLES = ("bright_stars", "phenomenon_scatter")
"""tuple: The object tables the cells are counted from."""

KINDS = {"neutron-star": "neutron_star_count", "black-hole": "black_hole_count"}
"""dict: The scatter kinds that have a count of their own; every other massive kind is counted in `other_count`."""

COLUMNS = ("cell_key", "source_count", "neutron_star_count", "black_hole_count", "other_count", "mass_solar", "center_x_mpc", "center_y_mpc", "center_z_mpc", "compact_mass_solar", "compact_center_x_mpc", "compact_center_y_mpc", "compact_center_z_mpc", "epoch_unix")
"""tuple: The table's columns in the order `rows` writes them."""

INSERT = f"INSERT INTO galaxy_cell_gravity ({', '.join(COLUMNS)}) VALUES ({', '.join('?' for _ in COLUMNS)})"
"""str: The statement that writes one row."""

_BATCH = 20000
"""int: Cells a `rebuild` batch writes and commits. (a numerical setting: an engineering size, it changes no result)"""

_msun_to_kg = unit_registry.converter("Msun", "kg")

_STAR_MASS_SOLAR = f"mass_kg / {_msun_to_kg(1.0)!r}"
"""str: A bright star's mass in solar masses, as SQL."""
_STARS_WHERE = "star_system_id IS NULL AND cell_key IS NOT NULL AND mass_kg > 0"
"""str: A pre-placed star nothing was built from, with a position inside the key's box and a mass."""
_POINTS_WHERE = "built_at IS NULL AND cell_key IS NOT NULL AND mass_solar > 0"
"""str: A scattered phenomenon not yet built into its sector, with a position inside the key's box and a mass."""


def _group(mass):
    """SQL for the sums of a cell's members: the mass and the mass times each position (mpc)."""
    return f"SUM({mass}) AS mass, SUM(({mass}) * position_x_mpc) AS mx, SUM(({mass}) * position_y_mpc) AS my, SUM(({mass}) * position_z_mpc) AS mz"


def cell_groups(conn, where_key="", tables=TABLES):
    """
    The unbuilt massive objects of both tables grouped by cell: `{cell_key: [count, neutron stars, black holes, other, mass, mass*x, mass*y, mass*z, compact mass, compact mass*x, *y, *z]}` (the compact objects are the neutron stars and black holes), `where_key` a condition on `cell_key` (a range, to take the
    table a slab of cells at a time).
    """
    found = {}
    condition = f" AND ({where_key})" if where_key else ""
    stars = conn.execute(f"SELECT cell_key, COUNT(*) AS n, {_group(_STAR_MASS_SOLAR)} FROM bright_stars WHERE {_STARS_WHERE}{condition} GROUP BY cell_key").fetchall() \
        if "bright_stars" in tables else []
    for row in stars:
        found[int(row["cell_key"])] = [int(row["n"]), 0, 0, int(row["n"]), float(row["mass"]), float(row["mx"]), float(row["my"]), float(row["mz"]), 0.0, 0.0, 0.0, 0.0]
    compact = "IF(kind IN ('neutron-star', 'black-hole'), mass_solar, 0)"
    points = conn.execute(
        f"SELECT cell_key, COUNT(*) AS n, SUM(kind = 'neutron-star') AS ns, SUM(kind = 'black-hole') AS bh, {_group('mass_solar')}, "
        f"SUM({compact}) AS cm, SUM({compact} * position_x_mpc) AS cmx, SUM({compact} * position_y_mpc) AS cmy, SUM({compact} * position_z_mpc) AS cmz FROM phenomenon_scatter "
        f"WHERE {_POINTS_WHERE}{condition} GROUP BY cell_key").fetchall() if "phenomenon_scatter" in tables else []
    for row in points:
        into = found.setdefault(int(row["cell_key"]), [0, 0, 0, 0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0])
        n, ns, bh = int(row["n"]), int(row["ns"] or 0), int(row["bh"] or 0)
        into[0] += n
        into[1] += ns
        into[2] += bh
        into[3] += n - ns - bh
        into[4] += float(row["mass"])
        into[5] += float(row["mx"])
        into[6] += float(row["my"])
        into[7] += float(row["mz"])
        into[8] += float(row["cm"] or 0.0)
        into[9] += float(row["cmx"] or 0.0)
        into[10] += float(row["cmy"] or 0.0)
        into[11] += float(row["cmz"] or 0.0)
    return found


def row_of(cell_key, sums, epoch_unix):
    """The table row (in `COLUMNS` order) of a cell with `sums` (a list of `cell_groups`): the center is the mass-weighted mean position."""
    count, neutron, black, other, mass, mx, my, mz, compact, cx, cy, cz = sums
    center = (cx / compact, cy / compact, cz / compact) if compact > 0.0 else (None, None, None)
    return (int(cell_key), int(count), int(neutron), int(black), int(other), float(mass), mx / mass, my / mass, mz / mass, float(compact), *center, float(epoch_unix))


def summary_of(row):
    """
    The `gravity_tree.CellSummary` of a stored cell (`row` a mapping with the table's columns): `mu = G M` in m^3/s^2, the center in meters from the galaxy's origin, the edge the cell's own 0.25 pc.
    """
    mu = constants.G * _msun_to_kg(row["mass_solar"])
    center = tuple(float(row[name]) * constants.MILLIPARSEC_M for name in ("center_x_mpc", "center_y_mpc", "center_z_mpc"))
    return gravity_tree.CellSummary(int(row["source_count"]), float(mu), center, cellkey.CELL_PC * constants.PARSEC_M)


def compact_summary_of(row):
    """
    The `gravity_tree.CellSummary` of the neutron stars and black holes of a stored cell alone, or `None` when it holds none: what the gravity map adds for space nothing was built in (MAP.443), the stars of the
    smooth galaxy being already in its potential.
    """
    if not row["compact_mass_solar"] or row["compact_center_x_mpc"] is None:
        return None
    mu = constants.G * _msun_to_kg(row["compact_mass_solar"])
    center = tuple(float(row[name]) * constants.MILLIPARSEC_M for name in ("compact_center_x_mpc", "compact_center_y_mpc", "compact_center_z_mpc"))
    return gravity_tree.CellSummary(int(row["neutron_star_count"]) + int(row["black_hole_count"]), float(mu), center, cellkey.CELL_PC * constants.PARSEC_M)


def rebuild(conn, epoch_unix, progress=None, tables=TABLES):
    """
    Makes every row of `galaxy_cell_gravity` from the unbuilt massive objects of `bright_stars` and `phenomenon_scatter` (`cell_groups`), at `epoch_unix`, in slabs of cell keys, committing each slab.
    The table is emptied first. `tables` names the object tables it counts (both; a clear about to empty one makes the table without it before the table is emptied). Returns the rows written.
    """
    conn.execute("DELETE FROM galaxy_cell_gravity")
    conn.commit()
    written = 0
    for low, high in _slabs(conn, tables):
        groups = cell_groups(conn, f"cell_key >= {low} AND cell_key < {high}", tables)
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


def _slabs(conn, tables=TABLES):
    """The `(low, high)` key ranges, one per slab, that hold an unbuilt massive object."""
    seen = set()
    for table, where in (("bright_stars", _STARS_WHERE), ("phenomenon_scatter", _POINTS_WHERE)):
        if table not in tables:
            continue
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
            same = same and math.isclose(row["compact_mass_solar"], want[9], rel_tol=1e-12) and all(
                (row[name] is None) == (value is None) and (value is None or math.isclose(row[name], value, rel_tol=0.0, abs_tol=1e-9 * 250.0 + 1e-12 * abs(value)))
                for name, value in zip(("compact_center_x_mpc", "compact_center_y_mpc", "compact_center_z_mpc"), want[10:13]))
            if not same:
                different.append(key)
    return {"missing": sorted(missing), "extra": sorted(set(stored) - seen), "different": sorted(different)}


_SYNC_KEYS = 500
"""int: Cells a `sync_keys` statement reads and writes. (a numerical setting: an engineering size, it changes no result)"""


def sync_keys(conn, keys, epoch_unix):
    """
    Makes the row of each cell in `keys` what the unbuilt massive objects of the two tables give for it now (`cell_groups`): the old rows are deleted, a cell with no such object keeps none. It works
    `_SYNC_KEYS` cells at a time and does not commit. Returns the rows written.
    """
    cells = sorted({int(key) for key in keys if key is not None})
    written = 0
    for start in range(0, len(cells), _SYNC_KEYS):
        chunk = cells[start:start + _SYNC_KEYS]
        marks = ", ".join(str(key) for key in chunk)
        conn.execute(f"DELETE FROM galaxy_cell_gravity WHERE cell_key IN ({marks})")
        groups = cell_groups(conn, f"cell_key IN ({marks})")
        rows = [row_of(key, groups[key], epoch_unix) for key in sorted(groups) if groups[key][4] > 0.0]
        if rows:
            conn.executemany(INSERT, rows)
        written += len(rows)
    return written


def keys_where(conn, table, where, params=()):
    """
    The cells of the unbuilt massive objects of `table` (`bright_stars` or `phenomenon_scatter`) that `where` picks: what a delete or a build of those rows is about to change, to be given to `sync_keys`
    once it is done.
    """
    mass = _STARS_WHERE if table == "bright_stars" else _POINTS_WHERE
    return [int(row["cell_key"]) for row in conn.execute(f"SELECT DISTINCT cell_key FROM {table} WHERE {mass} AND ({where})", params).fetchall()]


def keys_of_ids(conn, table, ids):
    """The cells of the unbuilt massive objects of `table` with these ids (`keys_where`), a few hundred at a time."""
    ids = [int(value) for value in ids]
    found = []
    for start in range(0, len(ids), _SYNC_KEYS):
        chunk = ids[start:start + _SYNC_KEYS]
        found.extend(keys_where(conn, table, "id IN (" + ", ".join("?" for _ in chunk) + ")", chunk))
    return found


def keys_of_address(conn, address):
    """The cells of the unbuilt massive objects of both tables in one sector cell `(shell, band, wedge)`."""
    where = "shell_index = ? AND band_index = ? AND wedge_index = ?"
    return keys_where(conn, "bright_stars", where, tuple(address)) + keys_where(conn, "phenomenon_scatter", where, tuple(address))


def make(conn, epoch_unix, say=None):
    """
    The stage a scatter, a clear or a repair ends with (GEN.2207): makes the table again from the scatter (`rebuild`), saying the cells written every `tuning.PROGRESS_LOG_SECONDS` and how long it took.
    Returns the rows written.
    """
    begun = time.monotonic()
    ticker = Ticker("Making the cell gravity table", total=None, say=say) if say is not None else None
    written = rebuild(conn, epoch_unix, progress=(lambda count: ticker.tick(count)) if ticker is not None else None)
    if say is not None:
        say(f"Cell gravity: {written:,} cells written in {format_duration_seconds(time.monotonic() - begun)}.")
    return written


def present(conn):
    """
    Whether the table can be trusted to exist at all (GEN.2207): it holds a row exactly when an unbuilt massive object waits. It reads one row of each table (`LIMIT 1`), so the stage that makes the block
    light totals can be skipped for a galaxy whose table is whole and made for one scattered before the table existed; `check` is the full proof.
    """
    held = conn.execute("SELECT 1 AS one FROM galaxy_cell_gravity LIMIT 1").fetchone() is not None
    waiting = any(conn.execute(f"SELECT 1 AS one FROM {table} WHERE {where} LIMIT 1").fetchone() is not None
                  for table, where in (("bright_stars", _STARS_WHERE), ("phenomenon_scatter", _POINTS_WHERE)))
    return held == waiting
