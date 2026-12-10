"""Spherical shell sectors (DB.32, docs/design/galaxy/spherical-sector-coordinates.md).

Schema v91. A sector's address `(ring_index, layer_index, ring_slot_index)` becomes `(shell_index, band_index,
wedge_index)` in `sectors`, `bright_stars`, `sector_stats` and `phenomenon_scatter`; `galaxy_shape.outer_ring_index`
becomes `outer_shell_index`; `galaxy_layer` and `galaxy_column` are replaced by `galaxy_shell`; `galaxy_block_stats` goes.

The database is CONVERTED, nothing is deleted. Every address means something else on the new grid, so the data moves:

* Every star system, phenomenon and facility keeps its place in the galaxy, its velocity and its epoch. A system's
  stored offset is worked out again from its place and its new sector's centre.
* The sector rows are rebuilt on shells: one for every cell that holds an object, and one for every cell whose centre
  lay inside a sector that was generated (so a generated, empty sector stays generated). The objects, and the planets,
  moons and belts under their stars, are linked to the new sector that holds them. A new sector takes the name of the
  old sector holding its centre (the second and later ones in the same old sector get " 2", " 3" ...); a system's
  location text takes the new sector's name.
* Object IDs are renumbered for the new birth sector (generated serials by system then phenomenon id; run-time births,
  and field clouds, which are now run-time births, from the new sector's counter). Body numbers inside a system are
  kept. The sector IDs are the new designations.
* The pre-placed bright stars and phenomenon scatter get the address of the cell holding their position. A star built
  into a system takes that system's cell. `sector_stats` is rebuilt for the generated sectors from their stars; the
  untouched and partly backfilled rows are dropped (a cell with no row is untouched), as a new scatter does.
* `sector_paths` of the old sectors go with them and come back with the next orbit update; `nearest_systems` follow
  their objects; `sector_system_counts` is counted again; the timing history of a deleted sector loses its sector.
* The outline (`galaxy_shell`) is built again from the stored shape.

The statements are in two groups: the table changes, which are safe to run again, and the conversion, which runs as one
transaction (it is skipped once `galaxy_layer` is gone, which is its last step) so a failure leaves the database as it was.
The old cylindrical grid is repeated here (`_old_*`) so the revision keeps meaning what it meant when it was written.
"""

import math

import sqlalchemy as sa
from alembic import op

from planetgen.db import alembic_runner

revision = "0091"
down_revision = "0090"
branch_labels = None
depends_on = None

_PHENOMENA = ("black_holes", "neutron_stars", "nebulae", "supernova_remnants", "quasars", "rogue_planets",
              "interstellar_comets", "asteroid_fields")
"""tuple: The eight phenomenon tables: placed by the center they store, and given IDs after the systems in
this order."""
_BODIES = ("stars", "planets", "moons", "asteroid_belts", "comets")
"""tuple: The tables of a system's bodies, whose IDs keep their body number under their system's new ID."""
_CHUNK = 20000
"""int: How many rows one read or one batch of inserts takes, and how many ids one ranged update spans."""
_READDRESS_CHUNK = 100000
"""int: How many rows of `bright_stars` or `phenomenon_scatter` `readdress` reads at a time."""
_SOLAR_LUMINOSITY_W = 3.828e26
"""float: The Sun's luminosity in watts (the IAU nominal value), which turns the stars' watts into the solar
units of `sector_stats`."""

# The object ID layout of galaxy/object_uid.py: 12/12/16 bits of sector, 28 of serial (2 of kind), 12 of body.
_BAND_BIAS = 1 << 11
"""int: What a band index is stored plus, so that a negative band fits its 12 bits."""
_SERIAL_COUNT_BITS = 26
"""int: The bits of the serial, below the 2 bits of the kind."""
_GENERATED, _RUNTIME = 0, 1
"""int: The two kinds of an ID: placed by a sector's generation, or born at run time."""
_NO_SECTOR = (0, 0, 0)
"""tuple: The address in the ID of an object that has no sector."""


def _designation(shell, band, wedge):
    """The sector's designation as v91 wrote it: shell, biased band and wedge in 12, 12 and 16 bits, as uppercase hex.
    (A copy of what `spherical.provisional_sector_designation` did then; 0093 widens it.)"""
    return f"{(((shell << 12) | (band + _BAND_BIAS)) << 16) | wedge:X}"


# ---------------------------------------------------------------------------------------------------------------------
# The old cylindrical grid (galaxy/geometry.py as of v90), only what the conversion asks of it.

def _old_master_count(ring):
    """The master count of `ring` on the old grid: 3, doubled while the circumference of the ring's middle in sector
    edges (`2 pi (ring + 0.5)`) is at least 16 times it."""
    c = 2 * math.pi * (ring + 0.5)
    master = 3
    while c >= 2 * master * 8:
        master *= 2
    return master


def _old_slot_count(ring):
    """The slots of `ring` on the old grid: the multiple of its master count nearest the circumference of its middle
    in sector edges, and at least the master count."""
    master = _old_master_count(ring)
    return max(master, master * round(2 * math.pi * (ring + 0.5) / master))


def _old_settle(value, guess, bounds):
    """`guess` moved by one where rounding put `value` outside it: `bounds(guess)` is the index's `(low, high)`, and
    `value` below `low` gives `guess - 1`, at or above `high` gives `guess + 1`."""
    low, high = bounds(guess)
    if value < low:
        return guess - 1
    if value >= high:
        return guess + 1
    return guess


def _old_address_at(point, edge):
    """The old address `(ring, layer, slot)` of galactic `point` (x, y, z in parsecs) on the grid of edge `edge`
    parsecs: the ring by distance from the axis, the layer by height (layer 0 is centered on the plane), the slot by
    longitude from +x among the ring's `_old_slot_count` equal slots."""
    x, y, z = point
    radius = math.sqrt(x * x + y * y)
    ring = _old_settle(radius, int(math.floor(radius / edge)), lambda i: (i * edge, (i + 1) * edge))
    layer = _old_settle(z, int(math.floor(z / edge + 0.5)), lambda j: ((j - 0.5) * edge, (j + 0.5) * edge))
    n = _old_slot_count(ring)
    step = 2 * math.pi / n
    theta = math.atan2(y, x) % (2 * math.pi)
    slot = min(n - 1, int(theta * n / (2 * math.pi)))
    if slot > 0 and theta < slot * step:
        slot -= 1
    elif slot < n - 1 and theta >= (slot + 1) * step:
        slot += 1
    return ring, layer, slot


# The local axes of a sector (galaxy/frame.py): +X radially outward, +Y toward increasing longitude, +Z galactic north.

def _axes(center):
    """The three unit axes of the sector centered at galactic `center`, as the comment above gives them; a center on
    the axis takes the galactic x, y and z."""
    r = math.hypot(center[0], center[1])
    if r < 1e-12:
        return (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0)
    c, s = center[0] / r, center[1] / r
    return (c, s, 0.0), (-s, c, 0.0), (0.0, 0.0, 1.0)


def _to_galaxy(center, offset):
    """The galactic point at `offset` along the axes of the sector centered at `center`, in the units of both."""
    ax, ay, az = _axes(center)
    return tuple(center[i] + offset[0] * ax[i] + offset[1] * ay[i] + offset[2] * az[i] for i in range(3))


def _to_local(center, point):
    """The offset of galactic `point` from `center` along the axes of the sector centered there, in their units."""
    delta = tuple(point[i] - center[i] for i in range(3))
    return tuple(sum(delta[i] * axis[i] for i in range(3)) for axis in _axes(center))


# ---------------------------------------------------------------------------------------------------------------------
# Small helpers

def _has_column(connection, table, column):
    """The count of columns named `column` in `table` (0 or 1), from `information_schema`."""
    return connection.execute(sa.text(
        "SELECT COUNT(*) FROM information_schema.COLUMNS WHERE TABLE_SCHEMA = DATABASE()"
        " AND TABLE_NAME = :t AND COLUMN_NAME = :c"), {"t": table, "c": column}).scalar()


def _has_table(connection, table):
    """The count of tables named `table` in the database (0 or 1)."""
    return connection.execute(sa.text(
        "SELECT COUNT(*) FROM information_schema.TABLES WHERE TABLE_SCHEMA = DATABASE() AND TABLE_NAME = :t"),
        {"t": table}).scalar()


def _touch(connection, table):
    """`, modified_at = modified_at` for a table that has the column: an UPDATE then leaves the time alone."""
    return ", modified_at = modified_at" if _has_column(connection, table, "modified_at") else ""


def _has_index(connection, table, index):
    """Whether `table` has an index named `index` (a count from `information_schema`, 0 when it has none)."""
    return connection.execute(sa.text(
        "SELECT COUNT(*) FROM information_schema.STATISTICS WHERE TABLE_SCHEMA = DATABASE()"
        " AND TABLE_NAME = :t AND INDEX_NAME = :i"), {"t": table, "i": index}).scalar()


_ADDRESS_INDEXED = ("bright_stars", "phenomenon_scatter")
"""tuple: The two big tables whose address index is dropped for the conversion and built again after it."""


def _drop_address_indexes(connection):
    """The two big tables' address indexes are dropped for the bulk update and built again after (far cheaper than
    keeping them up to date row by row); a DDL statement ends the conversion's transaction, so both are outside it."""
    for table in _ADDRESS_INDEXED:
        if _has_index(connection, table, f"idx_{table}_address"):
            connection.execute(sa.text(f"ALTER TABLE {table} DROP INDEX idx_{table}_address"))


def _add_address_indexes(connection):
    """Builds the address index `(shell_index, band_index, wedge_index)` of each table of `_ADDRESS_INDEXED` that
    lacks it."""
    for table in _ADDRESS_INDEXED:
        if not _has_index(connection, table, f"idx_{table}_address"):
            connection.execute(sa.text(
                f"ALTER TABLE {table} ADD KEY idx_{table}_address (shell_index, band_index, wedge_index)"))


def _id_ranges(connection, table, where=""):
    """`(first, last)` id ranges of `table`, `_CHUNK` ids wide (so at most `_CHUNK` rows each), from its lowest id to
    its highest, for updates in pieces; `where` (a `WHERE` clause) narrows the rows they span. An empty table yields
    none."""
    low, high = connection.execute(sa.text(f"SELECT MIN(id), MAX(id) FROM {table} {where}")).fetchone()
    if low is None:
        return
    for first in range(low, high + 1, _CHUNK):
        yield first, min(first + _CHUNK - 1, high)


# ---------------------------------------------------------------------------------------------------------------------
# Table changes

def _change_tables(connection):
    """The table changes, safe to run again: renames the ring, layer and slot columns of the four address tables to
    shell, band and wedge (NULL-able INTs in `sectors`; elsewhere NOT NULL, the band a SMALLINT), renames
    `galaxy_shape.outer_ring_index`, and creates the empty `galaxy_shell`."""
    for table, kind, band_type in (("sectors", "NULL", "INT"), ("bright_stars", "NOT NULL", "SMALLINT"),
                                   ("sector_stats", "NOT NULL", "SMALLINT"),
                                   ("phenomenon_scatter", "NOT NULL", "SMALLINT")):
        if _has_column(connection, table, "ring_index"):
            connection.execute(sa.text(
                f"ALTER TABLE {table} CHANGE ring_index shell_index INT {kind},"
                f" CHANGE layer_index band_index {band_type} {kind},"
                f" CHANGE ring_slot_index wedge_index INT {kind}"))
    if _has_column(connection, "galaxy_shape", "outer_ring_index"):
        connection.execute(sa.text("ALTER TABLE galaxy_shape CHANGE outer_ring_index outer_shell_index INT NOT NULL"))
    connection.execute(sa.text(
        "CREATE TABLE IF NOT EXISTS galaxy_shell ("
        " shell_index INT NOT NULL PRIMARY KEY, high_band_index INT NOT NULL, cell_count BIGINT UNSIGNED NOT NULL)"
        " ENGINE=InnoDB DEFAULT CHARSET=utf8mb4 COLLATE=utf8mb4_unicode_ci"))


# ---------------------------------------------------------------------------------------------------------------------
# The conversion

class _Conversion:
    """One run of the conversion on `connection`; see the module docstring."""

    def __init__(self, connection, edge_pc):
        """`connection` runs every statement and `edge_pc` is the sector edge in parsecs. The new grid is today's
        `planetgen.galaxy.spherical` (imported when a conversion runs), not a copy as the old grid is; `done` counts
        the steps reported."""
        from planetgen.galaxy import spherical

        self.c = connection
        self.edge = edge_pc
        self.spherical = spherical
        self.done = 0

    def sql(self, text, params=None):
        """Runs the statement `text` with `params` (a dict, or a list of dicts, one a row) and returns the result."""
        return self.c.execute(sa.text(text), params or {})

    def step(self, label):
        """Reports "Converting to shells: `label`" as `done` of 12 steps and counts it (`run` reports 13 times, the
        last, "done", at 12). `alembic_runner.report_progress` shows nothing when `legacy/bump_database_to_8_0.py`
        runs it: that script sets no progress display."""
        alembic_runner.report_progress(f"Converting to shells: {label}", self.done, 12)
        self.done += 1

    # -- the old sectors --------------------------------------------------------------------------------------------

    def read_old_sectors(self):
        """Copies each old sector that has a center and an address into the temporary `old_sector` (its address as
        ring, layer and slot), notes the first id past every row of `sectors` (each new row's id is at least this),
        clears the old rows' addresses and IDs, and creates the empty temporary tables `new_cell` (each cell a sector
        is to be made for, with the old sector that names it) and `target` (each object's new address and offset)."""
        self.sql("CREATE TEMPORARY TABLE old_sector ("
                 " id BIGINT UNSIGNED NOT NULL PRIMARY KEY, name VARCHAR(255) NOT NULL,"
                 " x DOUBLE NOT NULL, y DOUBLE NOT NULL, z DOUBLE NOT NULL, ring INT NOT NULL, layer INT NOT NULL,"
                 " slot INT NOT NULL, wiki_url VARCHAR(2048), version_key CHAR(22), planetgen_version VARCHAR(32),"
                 " python_version VARCHAR(32), platform VARCHAR(64)) ENGINE=InnoDB")
        self.sql("INSERT INTO old_sector SELECT id, name, center_x_pc, center_y_pc, center_z_pc, shell_index,"
                 " band_index, wedge_index, wiki_url, version_key, planetgen_version, python_version, platform"
                 " FROM sectors WHERE center_x_pc IS NOT NULL AND shell_index IS NOT NULL")
        self.first_new_id = (self.sql("SELECT COALESCE(MAX(id), 0) + 1 FROM sectors").scalar())
        # The old rows give up their addresses and IDs, which the new rows are about to take.
        self.sql("UPDATE sectors s JOIN old_sector o ON o.id = s.id"
                 " SET s.shell_index = NULL, s.band_index = NULL, s.wedge_index = NULL, s.uid = NULL")
        self.sql("CREATE TEMPORARY TABLE new_cell ("
                 " shell INT NOT NULL, band INT NOT NULL, wedge INT NOT NULL, container BIGINT UNSIGNED NULL,"
                 " PRIMARY KEY (shell, band, wedge)) ENGINE=InnoDB")
        self.sql("CREATE TEMPORARY TABLE target ("
                 " tbl VARCHAR(24) NOT NULL, id BIGINT UNSIGNED NOT NULL, shell INT NOT NULL, band INT NOT NULL,"
                 " wedge INT NOT NULL, px DOUBLE NULL, py DOUBLE NULL, pz DOUBLE NULL, PRIMARY KEY (tbl, id))"
                 " ENGINE=InnoDB")

    # -- where every object goes ------------------------------------------------------------------------------------

    def _place(self, table, rows):
        """`rows` are `(id, old sector id, point or None, offset or None, old center)`; writes the targets and
        the cells they need.

        Only whether the fourth item is None is read: a row that stored an offset (a system that had one) gets a new
        offset from its point, in milliparsecs, and a row without keeps none. A row with no point goes where its old
        sector's center is. A new cell takes as its container the old sector of the first object placed in it
        (`cover_old_sectors` may change that).
        """
        targets, cells = [], {}
        for row_id, sector_id, point, offset, center in rows:
            address = self.spherical.sector_address_at(point if point is not None else center, self.edge)
            px = py = pz = None
            if offset is not None:
                new_center = self.spherical.sector_position_pc(*address, self.edge)
                px, py, pz = (round(v * 1000.0) for v in _to_local(new_center, point))
            targets.append({"t": table, "i": row_id, "a": address[0], "b": address[1], "w": address[2],
                            "x": px, "y": py, "z": pz})
            cells.setdefault(address, sector_id)
        if targets:
            self.sql("INSERT INTO target (tbl, id, shell, band, wedge, px, py, pz)"
                     " VALUES (:t, :i, :a, :b, :w, :x, :y, :z)", targets)
            self.sql("INSERT IGNORE INTO new_cell (shell, band, wedge, container) VALUES (:a, :b, :w, :c)",
                     [{"a": a[0], "b": a[1], "w": a[2], "c": s} for a, s in cells.items()])

    def place_systems(self):
        """Places every star system of an old sector, `_CHUNK` at a time in id order: one with a stored offset at its
        old sector's center plus that offset along the old axes (milliparsecs turned to parsecs), one without at its
        old sector's center."""
        last = 0
        while True:
            rows = self.sql(
                "SELECT ss.id, ss.sector_id, ss.position_x_mpc, ss.position_y_mpc, ss.position_z_mpc, o.x, o.y, o.z"
                " FROM star_systems ss JOIN old_sector o ON o.id = ss.sector_id WHERE ss.id > :last"
                " ORDER BY ss.id LIMIT :n", {"last": last, "n": _CHUNK}).fetchall()
            if not rows:
                return
            batch = []
            for row_id, sector_id, px, py, pz, x, y, z in rows:
                center = (x, y, z)
                if px is None or py is None or pz is None:
                    batch.append((row_id, sector_id, None, None, center))
                else:
                    batch.append((row_id, sector_id, _to_galaxy(center, (px / 1000.0, py / 1000.0, pz / 1000.0)),
                                  True, center))
            self._place("star_systems", batch)
            last = rows[-1][0]

    def place_centered(self, table, where=""):
        """Phenomena, and facilities that are not in a system: placed by the center they store.

        `where` adds to the `WHERE` clause (it starts with AND). A row with no stored center goes where its old
        sector's center is. `_CHUNK` rows at a time in id order.
        """
        last = 0
        while True:
            rows = self.sql(
                f"SELECT t.id, t.sector_id, t.center_x_pc, t.center_y_pc, t.center_z_pc, o.x, o.y, o.z"
                f" FROM {table} t JOIN old_sector o ON o.id = t.sector_id WHERE t.id > :last {where}"
                f" ORDER BY t.id LIMIT :n", {"last": last, "n": _CHUNK}).fetchall()
            if not rows:
                return
            batch = []
            for row_id, sector_id, cx, cy, cz, x, y, z in rows:
                point = None if cx is None or cy is None or cz is None else (cx, cy, cz)
                batch.append((row_id, sector_id, point, None, (x, y, z)))
            self._place(table, batch)
            last = rows[-1][0]

    def cover_old_sectors(self):
        """Every cell whose center lies in an old sector is a sector too, with that old sector as its container.

        The cells looked at are those whose centers `spherical.enumerate_sectors_within_radius` finds within 1.05
        edges of the old center, 2,000 old sectors at a time; a cell an object already made takes the covering old
        sector as its container instead of its object's.
        """
        self.sql("CREATE TEMPORARY TABLE IF NOT EXISTS cover_cell ("
                 " shell INT NOT NULL, band INT NOT NULL, wedge INT NOT NULL, container BIGINT UNSIGNED NULL,"
                 " PRIMARY KEY (shell, band, wedge)) ENGINE=InnoDB")
        last = 0
        while True:
            rows = self.sql("SELECT id, x, y, z, ring, layer, slot FROM old_sector WHERE id > :last ORDER BY id"
                            " LIMIT :n", {"last": last, "n": 2000}).fetchall()
            if not rows:
                return
            cells = []
            for old_id, x, y, z, ring, layer, slot in rows:
                for shell, band, wedge, cx, cy, cz, _distance in self.spherical.enumerate_sectors_within_radius(
                        (x, y, z), self.edge * 1.05, self.edge):
                    if _old_address_at((cx, cy, cz), self.edge) == (ring, layer, slot):
                        cells.append({"a": shell, "b": band, "w": wedge, "c": old_id})
            if cells:
                # TRUNCATE commits the transaction, even on a temporary table (MySQL 8.0): a later failure rolls back
                # only to here (see `run`).
                self.sql("TRUNCATE TABLE cover_cell")
                self.sql("INSERT INTO cover_cell (shell, band, wedge, container) VALUES (:a, :b, :w, :c)", cells)
                self.sql("UPDATE new_cell n JOIN cover_cell c ON c.shell = n.shell AND c.band = n.band"
                         " AND c.wedge = n.wedge SET n.container = c.container")
                self.sql("INSERT IGNORE INTO new_cell (shell, band, wedge, container)"
                         " SELECT shell, band, wedge, container FROM cover_cell")
            last = rows[-1][0]

    # -- the new sectors --------------------------------------------------------------------------------------------

    def insert_sectors(self):
        """Inserts a `sectors` row for each cell of `new_cell`, `_CHUNK` at a time in address order: its center and its
        distance from the galactic center on the new grid, its designation as its `uid`, and the name, wiki link and
        version stamps of its container. The first cell of a container takes the container's name and wiki link, the
        later ones the name with " 2", " 3" ... and no link; a cell with no container is "Sector <designation>"."""
        spherical = self.spherical
        edge_mpc = round(self.edge * 1000.0)
        used = {}
        first = (-(2 ** 31), 0, 0)  # below every address; each read goes on after the last address read
        while True:
            rows = self.sql(
                "SELECT n.shell, n.band, n.wedge, n.container, o.name, o.wiki_url, o.version_key,"
                " o.planetgen_version, o.python_version, o.platform FROM new_cell n"
                " LEFT JOIN old_sector o ON o.id = n.container"
                " WHERE (n.shell, n.band, n.wedge) > (:a, :b, :w) ORDER BY n.shell, n.band, n.wedge LIMIT :n",
                {"a": first[0], "b": first[1], "w": first[2], "n": _CHUNK}).fetchall()
            if not rows:
                return
            batch = []
            for shell, band, wedge, container, name, wiki, key, version, python, platform in rows:
                x, y, z = spherical.sector_position_pc(shell, band, wedge, self.edge)
                designation = _designation(shell, band, wedge)
                count = used.get(container, 0)
                used[container] = count + 1
                if name is None:
                    name = f"Sector {designation}"
                elif count:
                    name = f"{name} {count + 1}"
                batch.append({"name": name, "edge": edge_mpc, "x": x, "y": y, "z": z, "r": math.sqrt(x * x + y * y + z * z),
                              "a": shell, "b": band, "w": wedge, "wiki": wiki if not count else None,
                              "uid": int(designation, 16), "key": key, "ver": version, "py": python, "pl": platform})
            self.sql("INSERT INTO sectors (name, edge_mpc, center_x_pc, center_y_pc, center_z_pc, galactic_radius_pc,"
                     " shell_index, band_index, wedge_index, wiki_url, uid, version_key, planetgen_version,"
                     " python_version, platform) VALUES (:name, :edge, :x, :y, :z, :r, :a, :b, :w, :wiki, :uid,"
                     " :key, :ver, :py, :pl)", batch)
            first = tuple(rows[-1][:3])

    # -- linking ----------------------------------------------------------------------------------------------------

    def relink(self):
        """Moves every object to its new sector. A system takes its sector, its new offset and the sector's name in
        its location text (keeping a " -- nearest: ..." tail); phenomena and the facilities outside systems take
        their sector, and a facility in a system takes its system's. Then `nearest_systems` rows follow their
        objects, `sector_system_counts` is counted again and the timing rows of an old sector lose it. The object
        tables are updated in id ranges, keeping `modified_at`."""
        join = ("JOIN target t ON t.tbl = '{table}' AND t.id = x.id"
                " JOIN sectors s ON s.shell_index = t.shell AND s.band_index = t.band AND s.wedge_index = t.wedge")
        for first, last in _id_ranges(self.c, "star_systems"):
            self.sql(
                "UPDATE star_systems x " + join.format(table="star_systems") +
                " SET x.sector_id = s.id, x.position_x_mpc = t.px, x.position_y_mpc = t.py, x.position_z_mpc = t.pz,"
                " x.location = IF(x.location IS NULL, NULL, IF(LOCATE(' -- nearest: ', x.location) > 0,"
                " CONCAT(s.name, SUBSTRING(x.location, LOCATE(' -- nearest: ', x.location))), s.name)),"
                " x.modified_at = x.modified_at WHERE x.id BETWEEN :a AND :b", {"a": first, "b": last})
        for table in _PHENOMENA + ("facilities",):
            touch = _touch(self.c, table).replace("modified_at = modified_at", "x.modified_at = x.modified_at")
            for first, last in _id_ranges(self.c, table):
                self.sql(f"UPDATE {table} x " + join.format(table=table) +
                         f" SET x.sector_id = s.id{touch} WHERE x.id BETWEEN :a AND :b", {"a": first, "b": last})
        # A facility in a system is in the system's sector.
        self.sql("UPDATE facilities f JOIN star_systems ss ON ss.id = f.star_system_id"
                 " SET f.sector_id = ss.sector_id, f.modified_at = f.modified_at"
                 " WHERE f.sector_id IS NOT NULL AND ss.sector_id IS NOT NULL")
        # Rows that follow their object.
        self.sql("UPDATE nearest_systems n JOIN star_systems ss ON n.object_table = 'star_systems'"
                 " AND n.object_id = ss.id SET n.sector_id = ss.sector_id WHERE ss.sector_id IS NOT NULL")
        for table in _PHENOMENA:
            self.sql(f"UPDATE nearest_systems n JOIN {table} x ON n.object_table = '{table}' AND n.object_id = x.id"
                     " SET n.sector_id = x.sector_id WHERE x.sector_id IS NOT NULL")
        self.sql("DELETE FROM sector_system_counts")
        self.sql("INSERT INTO sector_system_counts (sector_id, system_count)"
                 " SELECT sector_id, COUNT(*) FROM star_systems WHERE sector_id IS NOT NULL GROUP BY sector_id")
        self.sql("UPDATE object_timing_stats t JOIN old_sector o ON o.id = t.sector_id SET t.sector_id = NULL")
        self.sql("UPDATE object_timing_samples t JOIN old_sector o ON o.id = t.sector_id SET t.sector_id = NULL")

    def forget_old_sectors(self):
        """Deletes the old rows, after checking nothing that is not rebuilt data still points at one.

        Raises RuntimeError when a system, facility or phenomenon is still in an old sector (its message says nothing
        was changed, which the TRUNCATEs before it have made untrue: see `run`). The old sectors' `sector_paths` and
        `nearest_systems` rows go with them, and every new sector's name is registered as its own base name in
        `sector_name_registry` (a row that clashes with one already there is skipped).
        """
        for table in ("star_systems", "facilities") + _PHENOMENA:
            left = self.sql(f"SELECT COUNT(*) FROM {table} x JOIN old_sector o ON o.id = x.sector_id").scalar()
            if left:
                raise RuntimeError(f"{left} rows of {table} are still in an old sector; nothing was changed")
        self.sql("DELETE sp FROM sector_paths sp JOIN old_sector o ON o.id = sp.sector_id")
        self.sql("DELETE n FROM nearest_systems n JOIN old_sector o ON o.id = n.sector_id")
        self.sql("DELETE s FROM sectors s JOIN old_sector o ON o.id = s.id")
        # Every name is its own base name now; an old sector's registration went with its row.
        self.sql("INSERT IGNORE INTO sector_name_registry (base_name, occurrence_count, first_sector_id)"
                 " SELECT name, 1, id FROM sectors WHERE id >= :first", {"first": self.first_new_id})

    # -- scatter and stats ------------------------------------------------------------------------------------------

    def readdress(self, table):
        """Gives every row of `table` (`bright_stars` or `phenomenon_scatter`) the address of the cell holding its
        stored position (milliparsecs), `_READDRESS_CHUNK` rows at a time through the temporary table `moved`."""
        self.sql("CREATE TEMPORARY TABLE IF NOT EXISTS moved (id BIGINT UNSIGNED NOT NULL PRIMARY KEY,"
                 " shell INT NOT NULL, band INT NOT NULL, wedge INT NOT NULL) ENGINE=InnoDB")
        last = 0
        while True:
            rows = self.sql(f"SELECT id, position_x_mpc, position_y_mpc, position_z_mpc FROM {table}"
                            " WHERE id > :last ORDER BY id LIMIT :n", {"last": last, "n": _READDRESS_CHUNK}).fetchall()
            if not rows:
                break
            moved = []
            for row_id, px, py, pz in rows:
                address = self.spherical.sector_address_at((px / 1000.0, py / 1000.0, pz / 1000.0), self.edge)
                moved.append({"i": row_id, "a": address[0], "b": address[1], "w": address[2]})
            # commits the transaction too (see `cover_old_sectors`)
            self.sql("TRUNCATE TABLE moved")
            self.sql("INSERT INTO moved (id, shell, band, wedge) VALUES (:i, :a, :b, :w)", moved)
            self.sql(f"UPDATE {table} t JOIN moved m ON m.id = t.id"
                     " SET t.shell_index = m.shell, t.band_index = m.band, t.wedge_index = m.wedge")
            last = rows[-1][0]
        self.sql("DROP TEMPORARY TABLE moved")

    def link_bright_stars(self):
        """Gives every bright star built into a system its system's new sector address."""
        self.sql("UPDATE bright_stars b JOIN star_systems ss ON ss.id = b.star_system_id"
                 " JOIN sectors s ON s.id = ss.sector_id"
                 " SET b.shell_index = s.shell_index, b.band_index = s.band_index, b.wedge_index = s.wedge_index")

    def rebuild_stats(self):
        """Deletes every row of `sector_stats` and writes one for each new sector from its systems' stars: the counts
        of systems and stars, the mean temperature, luminosity and age, the total luminosity (luminosities in solar
        units), bright level 0, level before fill -1, and the time now as `filled_at`."""
        self.sql("DELETE FROM sector_stats")
        self.sql(
            "INSERT INTO sector_stats (shell_index, band_index, wedge_index, bright_level_sol, level_before_fill_sol,"
            " actual_systems, actual_stars, mean_temperature_k, mean_luminosity_sol, mean_age_gy,"
            " total_luminosity_sol, filled_at)"
            " SELECT s.shell_index, s.band_index, s.wedge_index, 0, -1, COUNT(DISTINCT ss.id), COUNT(st.id),"
            " AVG(st.temperature_k), AVG(st.luminosity_w) / :lum, AVG(st.age_gy), SUM(st.luminosity_w) / :lum,"
            " CURRENT_TIMESTAMP(3) FROM sectors s LEFT JOIN star_systems ss ON ss.sector_id = s.id"
            " LEFT JOIN stars st ON st.star_system_id = ss.id"
            " WHERE s.id >= :first AND s.shell_index IS NOT NULL GROUP BY s.id",
            {"lum": _SOLAR_LUMINOSITY_W, "first": self.first_new_id})

    # -- object IDs -------------------------------------------------------------------------------------------------

    def renumber(self):
        """New IDs for every object (see the module docstring); returns nothing.

        Systems, then phenomena, then facilities, each in id order, take the next serial of their new sector (no
        sector: `_NO_SECTOR`). A row keeps its old ID's kind where it had an ID and a sector, any kind but generated
        counting as run-time; a facility, or a row without an old ID or a sector, is a run-time birth. Generated and
        run-time serials are counted apart. A body keeps its body number under its system's new ID; a body without
        an ID keeps none. The map is built in the temporary `uid_map`, then every `uid` is cleared and written from
        it.
        """
        self.sql("CREATE TEMPORARY TABLE uid_map (tbl VARCHAR(24) NOT NULL, id BIGINT UNSIGNED NOT NULL,"
                 " old_uid BINARY(10) NULL, uid BINARY(10) NOT NULL, PRIMARY KEY (tbl, id)) ENGINE=InnoDB")
        generated, runtime = {}, {}
        for table in ("star_systems",) + _PHENOMENA + ("facilities",):
            last = 0
            while True:
                rows = self.sql(
                    f"SELECT x.id, x.uid, s.shell_index, s.band_index, s.wedge_index FROM {table} x"
                    " LEFT JOIN sectors s ON s.id = x.sector_id WHERE x.id > :last ORDER BY x.id LIMIT :n",
                    {"last": last, "n": _CHUNK}).fetchall()
                if not rows:
                    break
                batch = []
                for row_id, old, shell, band, wedge in rows:
                    address = _NO_SECTOR if shell is None else (shell, band, wedge)
                    kind = _RUNTIME
                    if table != "facilities" and old is not None and shell is not None:
                        kind = (int.from_bytes(bytes(old), "big") >> 12 >> _SERIAL_COUNT_BITS) & 3
                    if kind == _GENERATED:
                        serial = generated.get(address, 0)
                        generated[address] = serial + 1
                    else:
                        kind, serial = _RUNTIME, runtime.get(address, 0)
                        runtime[address] = serial + 1
                    batch.append({"t": table, "i": row_id, "o": old, "u": _pack(address, kind, serial)})
                self.sql("INSERT INTO uid_map (tbl, id, old_uid, uid) VALUES (:t, :i, :o, :u)", batch)
                last = rows[-1][0]
        for table in _BODIES:
            last = 0
            while True:
                rows = self.sql(
                    f"SELECT b.id, b.uid, m.uid FROM {table} b JOIN uid_map m ON m.tbl = 'star_systems'"
                    " AND m.id = b.star_system_id WHERE b.id > :last AND b.uid IS NOT NULL ORDER BY b.id LIMIT :n",
                    {"last": last, "n": _CHUNK}).fetchall()
                if not rows:
                    break
                batch = []
                for row_id, old, parent in rows:
                    body = int.from_bytes(bytes(old), "big") & 0xFFF
                    batch.append({"t": table, "i": row_id, "o": old,
                                  "u": ((int.from_bytes(bytes(parent), "big") & ~0xFFF) | body).to_bytes(10, "big")})
                self.sql("INSERT INTO uid_map (tbl, id, old_uid, uid) VALUES (:t, :i, :o, :u)", batch)
                last = rows[-1][0]
        for table in ("star_systems",) + _BODIES + _PHENOMENA + ("facilities",):
            touch = _touch(self.c, table)
            self.sql(f"UPDATE {table} SET uid = NULL{touch}")
            self.sql(f"UPDATE {table} x JOIN uid_map m ON m.tbl = '{table}' AND m.id = x.id"
                     f" SET x.uid = m.uid{touch.replace('modified_at = modified_at', 'x.modified_at = x.modified_at')}")
        # A stored field cloud keeps pointing at its nebula.
        self.sql("UPDATE nebula_field f JOIN uid_map m ON m.tbl = 'nebulae' AND m.old_uid = f.uid SET f.uid = m.uid"
                 " WHERE f.uid IS NOT NULL")
        # Counters: a system's follows it to its new ID, a sector's start again past the run-time IDs just given.
        self.sql("CREATE TEMPORARY TABLE kept_counter (scope VARBINARY(16) NOT NULL PRIMARY KEY,"
                 " next_value BIGINT UNSIGNED NOT NULL) ENGINE=InnoDB")
        self.sql("INSERT INTO kept_counter SELECT m.uid, c.next_value FROM id_counters c JOIN uid_map m"
                 " ON m.tbl = 'star_systems' AND m.old_uid = c.scope WHERE c.kind = 'system'")
        self.sql("DELETE FROM id_counters WHERE kind IN ('system', 'sector')")
        self.sql("INSERT INTO id_counters (kind, scope, next_value) SELECT 'system', scope, next_value FROM kept_counter")
        self.sql("INSERT INTO id_counters (kind, scope, next_value) VALUES ('sdel', '', 1)"
                 " ON DUPLICATE KEY UPDATE next_value = next_value + 1")
        counters = [{"s": _sector_scope(address), "n": count} for address, count in runtime.items()]
        for first in range(0, len(counters), _CHUNK):
            self.sql("INSERT INTO id_counters (kind, scope, next_value) VALUES ('sector', :s, :n)",
                     counters[first:first + _CHUNK])

    # -- the outline ------------------------------------------------------------------------------------------------

    def rebuild_outline(self):
        """Rebuilds `galaxy_shell` from the stored `galaxy_shape` with today's `planetgen.galaxy.skeleton`: every
        shell's highest band and candidate cell count, and the outermost shell into `outer_shell_index`. Without a
        stored shape it does nothing."""
        from planetgen.galaxy import skeleton
        from planetgen.galaxy.density import GalaxyShape

        row = self.sql("SELECT * FROM galaxy_shape WHERE id = 1").mappings().fetchone()
        if row is None:
            return
        shape = GalaxyShape(
            disk_scale_length_pc=row["disk_scale_length_pc"], disk_scale_height_pc=row["disk_scale_height_pc"],
            bulge_scale_radius_pc=row["bulge_scale_radius_pc"], bulge_amplitude=row["bulge_amplitude"],
            arm_count=row["arm_count"], pitch_angle_rad=row["pitch_angle_rad"], arm_amplitude=row["arm_amplitude"],
            # no nuclear structures, as 0099 leaves every older galaxy; the stored `core_amplitude` (ADM.49's
            # Gaussian core, gone since GEN.280) is not read
            arm_level=row["arm_level"], nuclear_amplitude=0.0,
            spiral_reference_radius_pc=row["spiral_reference_radius_pc"],
            spiral_reference_angle_rad=row["spiral_reference_angle_rad"], k_norm=row["k_norm"])
        # a cell can qualify where its center's relative density reaches 1 / (the systems a sector holds at density 1)
        extents, outer, _confirmed = skeleton.build_shell_extents(
            shape, row["edge_pc"], 1.0 / row["expected_system_count_at_density_1"])
        self.sql("DELETE FROM galaxy_shell")
        rows = [{"s": shell, "h": high, "n": count} for shell, high, count in skeleton.shell_candidate_counts(extents)]
        for first in range(0, len(rows), _CHUNK):
            self.sql("INSERT INTO galaxy_shell (shell_index, high_band_index, cell_count) VALUES (:s, :h, :n)",
                     rows[first:first + _CHUNK])
        self.sql("UPDATE galaxy_shape SET outer_shell_index = :o WHERE id = 1", {"o": outer})

    # -- all of it --------------------------------------------------------------------------------------------------

    def run(self):
        """Runs the conversion's steps in order, reporting each as it starts.

        It is not one transaction, though the module docstring says so: each TRUNCATE (in `cover_old_sectors` and
        `readdress`) commits the work before it, even on a temporary table, so a later failure keeps that work. Once
        the first has committed, the old sectors have lost their addresses and a second run finds none to convert.
        """
        self.step("reading the old sectors")
        self.read_old_sectors()
        self.step("placing systems")
        self.place_systems()
        self.step("placing phenomena and facilities")
        for table in _PHENOMENA:
            self.place_centered(table)
        self.place_centered("facilities", "AND t.star_system_id IS NULL")
        self.step("covering the generated sectors")
        self.cover_old_sectors()
        self.step("making the new sectors")
        self.insert_sectors()
        self.step("linking objects")
        self.relink()
        self.step("removing the old sectors")
        self.forget_old_sectors()
        self.step("bright stars")
        self.readdress("bright_stars")
        self.link_bright_stars()
        self.step("phenomenon scatter")
        self.readdress("phenomenon_scatter")
        self.step("sector stats")
        self.rebuild_stats()
        self.step("object IDs")
        self.renumber()
        self.step("outline")
        self.rebuild_outline()
        self.step("done")


def _sector_scope(address):
    """The 5 bytes of `address`'s sector part (shell, biased band, wedge): the scope of its row in `id_counters`."""
    shell, band, wedge = address
    return ((((shell << 12) | (band + _BAND_BIAS)) << 16) | wedge).to_bytes(5, "big")


def _pack(address, kind, serial):
    """The 10 bytes of the ID of `address` (shell, band, wedge), `kind` and `serial`, body number 0 (the object
    itself)."""
    shell, band, wedge = address
    sector = (((shell << 12) | (band + _BAND_BIAS)) << 16) | wedge
    return ((((sector << 28) | (kind << _SERIAL_COUNT_BITS) | serial) << 12)).to_bytes(10, "big")


def upgrade():
    """Makes the table changes; then, while `galaxy_layer` (the old grid) is still there, drops the two address
    indexes and converts the data, taking the sector edge from `galaxy_shape` or else from a sector row (with
    neither there is nothing to convert); then drops `galaxy_layer`, `galaxy_column` and `galaxy_block_stats` and
    builds the address indexes again.
    """
    connection = op.get_bind()
    _change_tables(connection)
    if _has_table(connection, "galaxy_layer"):
        _drop_address_indexes(connection)
        edge = connection.execute(sa.text("SELECT edge_pc FROM galaxy_shape WHERE id = 1")).scalar()
        if edge is None:
            # no stored shape: the edge of any placed sector (stored in milliparsecs)
            edge = connection.execute(sa.text(
                "SELECT edge_mpc / 1000 FROM sectors WHERE center_x_pc IS NOT NULL LIMIT 1")).scalar()
        if edge is not None:
            _Conversion(connection, float(edge)).run()
    for table in ("galaxy_layer", "galaxy_column", "galaxy_block_stats"):
        connection.execute(sa.text(f"DROP TABLE IF EXISTS {table}"))
    _add_address_indexes(connection)
