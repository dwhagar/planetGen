# planetgen/db/fingerprint.py

"""
A galaxy's fingerprint (GEN.58)
===============================

A canonical SHA-256 digest of each sector's generated content, and one for
a region, so two builds can be compared in the sense
`docs/design/generation/reproducible-galaxies.md` section 2 defines: every generated
object has the same address, position, properties and name.

A sector's content is its `sectors` row, every object filed in it (star
systems with their stars, planets, moons, belts, comets and facilities;
phenomena; stand-alone facilities), those objects' child rows
(compositions, spectra, nebula shape balls), and the
address-keyed rows of its cell (`bright_stars`, `phenomenon_scatter`).

Left out, as the design says: row ids and timestamps; each row's clock
(`epoch_unix`, `next_update_due`, GEN.106), which records when it was
last moved, not what was made; and what is rebuilt from positions
(`nearest_systems`, the `location` text written from it, sector paths,
sector stats). Population data (species, polities, owners) is rebuilt
later, so it is left out too, as are bookkeeping tables (run history, id
blocks, name registries).

A foreign key would carry a row id, so it is replaced by what it points
at: a sector by its address, an object by its unique ID (`uid`, GEN.170), a
system configuration by the digest of its content. Each row becomes one
value (a table name and its columns) that `util.fingerprint_encoding` writes
canonically (GEN.304: keys sorted, floats to nine significant digits, -0.0
as 0.0, integers exact, bytes in hex), and a sector's digest is the SHA-256
of its rows in the order that module gives them, so the order rows were
saved in doesn't count. A region's digest is the SHA-256 of its sectors'
digests, in address order, with the plan's (the `galaxy_*` tables) first for
the whole galaxy. `sector_sections` gives the digests of a sector's named
sections (`SECTIONS`) in their structural, float and full forms, to
localize a difference.

This is the galaxy as stored now. Replaying the settings file's edits and
regenerations onto a rebuild before comparing (GEN.59) comes later; the
same functions back GEN.57's order test, TEST.77 and OPS.12.
"""

from dataclasses import dataclass

from planetgen.db import kind_tables
from planetgen.names import uniqueness
from planetgen.util import fingerprint_encoding

SECTOR_TABLES = kind_tables.tables("sector_filed")
"""tuple: Tables whose rows are filed in a sector by `sector_id`."""

SYSTEM_TABLES = kind_tables.tables("system_filed")
"""tuple: Tables whose rows belong to a star system by `star_system_id`."""

STAR_TABLES = kind_tables.tables("star_filed")
"""tuple: Tables whose rows can belong to a star by `star_id` (a compact
remnant in a system) with no `sector_id` of their own."""

CHILD_TABLES = (
    ("planet_reflection_spectrum", "planet_id", "planets"),
    ("moon_reflection_spectrum", "moon_id", "moons"),
    ("planet_interior_layers", "planet_id", "planets"),
    ("moon_interior_layers", "moon_id", "moons"),
    ("planet_deposit_types", "planet_id", "planets"),
    ("planet_isotopes", "planet_id", "planets"),
    ("moon_deposit_types", "moon_id", "moons"),
    ("moon_isotopes", "moon_id", "moons"),
    ("planet_gases", "planet_id", "planets"),
    ("moon_gases", "moon_id", "moons"),
    ("planet_life_class_scores", "planet_id", "planets"),
    ("moon_life_class_scores", "moon_id", "moons"),
    ("planet_life", "planet_id", "planets"),
    ("planet_life_ages", "planet_id", "planets"),
    ("planet_adaptations", "planet_id", "planets"),
    ("planet_exosphere", "planet_id", "planets"),
    ("moon_life", "moon_id", "moons"),
    ("moon_life_ages", "moon_id", "moons"),
    ("moon_adaptations", "moon_id", "moons"),
    ("moon_exosphere", "moon_id", "moons"),
    ("rogue_planet_reflection_spectrum", "rogue_planet_id", "rogue_planets"),
    ("rogue_planet_interior_layers", "rogue_planet_id", "rogue_planets"),
    ("rogue_planet_deposit_types", "rogue_planet_id", "rogue_planets"),
    ("rogue_planet_isotopes", "rogue_planet_id", "rogue_planets"),
    ("rogue_planet_gases", "rogue_planet_id", "rogue_planets"),
    ("rogue_planet_life_class_scores", "rogue_planet_id", "rogue_planets"),
    ("asteroid_belt_composition", "belt_id", "asteroid_belts"),
    ("belt_members", "belt_id", "asteroid_belts"),
    ("irregular_sets", "planet_id", "planets"),
    ("irregular_moons", "planet_id", "planets"),
    ("comet_composition", "comet_id", "comets"),
    ("comet_coma", "comet_id", "comets"),
    ("interstellar_comet_composition", "comet_id", "interstellar_comets"),
    ("interstellar_comet_coma", "comet_id", "interstellar_comets"),
    ("asteroid_field_composition", "field_id", "asteroid_fields"),
    ("field_members", "field_id", "asteroid_fields"),
    ("orbit_nodes", "star_system_id", "star_systems"),
    ("dark_members", "star_system_id", "star_systems"),
)
"""tuple: `(table, foreign key, parent table)` of the child rows of an
object a sector holds."""

BODY_CHILD_SUFFIXES = tuple(table[len("planet_"):] for table, _column, parent in CHILD_TABLES
                            if parent == "planets" and (f"moon_{table[len('planet_'):]}", "moon_id", "moons") in CHILD_TABLES)
"""tuple: The child tables every body kind has (`planet_<name>`, `moon_<name>`, `rogue_planet_<name>`), in `CHILD_TABLES` order: the rows
`store.body_child_rows` writes for a body, and an edit of a body deletes first."""

ADDRESS_TABLES = ("bright_stars", "phenomenon_scatter")
"""tuple: Tables keyed by a sector address (`shell_index`, `band_index`,
`wedge_index`) rather than a sector row."""

PLAN_TABLES = ("galaxy_shape", "galaxy_shell")
"""tuple: The galaxy's plan, compared for the whole galaxy."""

CONTENT_TABLES = frozenset(SECTOR_TABLES + SYSTEM_TABLES + STAR_TABLES + ADDRESS_TABLES + PLAN_TABLES
                           + tuple(table for table, _fk, _parent in CHILD_TABLES) + ("sectors",))
"""frozenset: Every table a fingerprint reads."""

SECTIONS = {
    "sector": ("sectors",),
    "system": ("star_systems", "orbit_nodes", "dark_members"),
    "star": ("stars", *STAR_TABLES),
    "planet": ("planets", "planet_reflection_spectrum", "planet_interior_layers", "planet_deposit_types", "planet_isotopes", "planet_gases", "planet_life_class_scores", "planet_life", "planet_life_ages", "planet_adaptations", "planet_exosphere", "irregular_sets", "irregular_moons",
               "rogue_planets", "rogue_planet_reflection_spectrum", "rogue_planet_interior_layers", "rogue_planet_deposit_types", "rogue_planet_isotopes", "rogue_planet_gases", "rogue_planet_life_class_scores"),
    "moon": ("moons", "moon_reflection_spectrum", "moon_interior_layers", "moon_deposit_types", "moon_isotopes", "moon_gases", "moon_life_class_scores", "moon_life", "moon_life_ages", "moon_adaptations", "moon_exosphere"),
    "belt": ("asteroid_belts", "asteroid_belt_composition", "belt_members", "asteroid_fields", "asteroid_field_composition", "field_members"),
    "comet": ("comets", "comet_composition", "comet_coma", "interstellar_comets", "interstellar_comet_composition", "interstellar_comet_coma"),
    "phenomenon": ("nebulae", "supernova_remnants", "quasars", "bright_stars",
                   "phenomenon_scatter"),
    "population": ("facilities",),
    "plan": PLAN_TABLES,
}
"""dict: The named sections the digests are kept over: each content table is in exactly one."""

_SECTION_OF = {table: name for name, tables in SECTIONS.items() for table in tables}
"""dict: The section of each content table (`SECTIONS` the other way round)."""

LEFT_OUT_TABLES = frozenset({
    "galaxy_block_light_parts",    # the sums the scatter writers kept for the block light stage (GEN.1476): derived from the scatter, which the fingerprint reads
    "galaxy_cell_gravity",    # the point mass of each 0.25 pc cell of unbuilt massive objects (DB.155): derived from the scatter and the bright stars, which the fingerprint reads
    "engine_items",    # the job engine's ledger row of a job (OPS.215): which attempt ran and where it stopped, no galaxy data
    "engine_piece_results",    # what the finished pieces of a job returned (OPS.219), kept so a unit that stopped starts after them: no galaxy data
    "body_numbers",    # the number each slot of a system has had (DB.75): the ID of a body, kept so it is stable, decides no result
    "body_history",    # the numbers a body's history left, kept for the stored galaxy (GEN.1497); the fingerprint reads the results they produced
    "fallen_moons",    # the moons a planet's tide brought inside its Roche limit and when (GEN.1874), kept so its rings can be made again for a restored planet; the fingerprint reads the results
    "lost_moons",    # the moons a planet's history took away, kept so that history can run again for a restored planet (GEN.1753); the fingerprint reads the results it produced
    "sector_directives", "sector_directive_minimums",    # what a run asked of a sector and how the draw came out (GEN.179): a record of the run's directive, which changes no result, so a fingerprint reads the sector it made
    "effect_ledger",    # the effect ledger records what the effect code computed and changes no result (GEN.1465), so a fingerprint reads the results and not the record
    "system_summary", "chart_ledger", "designations",    # the ledger says which run charted a cell and when; the designation history is what edits retired, not what a run made
    "schema_migrations", "alembic_version", "orbit_simulation_state", "nearest_systems", "sector_paths",
    "sector_path_knots", "sector_stats", "sector_name_registry", "system_name_registry", "generation_runs", "scatter_epochs",
    "generation_run_arguments", "id_blocks", "id_counters", "phenomenon_scatter_classes", "scatter_members", "scatter_nodes", "sector_system_counts", "system_interests", "nebula_field", "galaxy_components", "object_timing_stats", "object_timing_samples", "species", "facility_types", "facility_type_fields", "facility_field_values", "polities", "system_owners", "population_state",
    "system_configs", "system_config_slots", "galaxy_block_stats", "galaxy_block_lights", "region_stats", "object_index", "galaxy_containers", "vessels", "constellations", "request_comments", "request_notifications", "region_density_overrides", "object_locks", "sky_tier_draws", "change_plans", "change_plan_ops", "edit_journal", "sector_tree_nodes", "species_limit_values", "galaxy_shape_pins", "nebula_block_stats", "nebula_block_classes", "nebula_block_state", "orbital_events", "orbital_event_bodies",
    "galaxy_totals", "sector_facets",    # DB.121: counts derived from sector_stats, not what a run made
})
"""frozenset: Tables a fingerprint doesn't read as content (see the module
docstring; a system configuration counts through the systems that use
it)."""

_PARENT_TABLES = {"star": "stars", "planet": "planets", "system": "star_systems", "rogue_planet": "rogue_planets"}
"""dict: The table a body's `parent_id` names for each `parent_type` (GEN.289, DB.73): not a foreign key, so named here.
A `node` parent is the `node_no` of the row's own system and a `free` one has no id; neither is a row id, so both are
written as they are."""

ROW_ID_COLUMNS = {("planets", "lagrange_host_id"): "planets", ("phenomenon_scatter", "cluster_id"): "galaxy_components"}
"""dict: `(table, column)` to the table it names a row of, for a column that holds another row's id but is no declared foreign key (GEN.1827): `planets.lagrange_host_id`
(GEN.1151) is the giant a trojan planet shares its orbit with and `phenomenon_scatter.cluster_id` (GEN.163) the globular cluster a scattered object was drawn in (a plain column, not a foreign key: a cluster row may be replaced). Left as the raw id it carried the id the row got in that
run, so two runs that charted the same sectors in another order read as two galaxies."""

LEFT_OUT_COLUMNS = frozenset({"id", "cell_key", "epoch_unix", "next_update_due"})
"""frozenset: Columns left out of every table: the row id and the clocks."""

LEFT_OUT_TABLE_COLUMNS = {
    "star_systems": frozenset({"location"}),
    "stars": frozenset({"initial_mass_sol", "phase_end_age_gy"}),
    "sectors": frozenset({"leaf_digest", "content_leaf"}),
    "galaxy_shape": frozenset({"version_key", "planetgen_version", "python_version", "platform", "generator_epoch",
                               "fp_spec", "battery_digest", "battery_cases"}),
}
"""dict: Columns left out of one table: `stars.initial_mass_sol` and `stars.phase_end_age_gy` are the numbers the population model drew the star from, kept so a restored star starts from them (DB.133;
the fingerprint reads the results they produced); `location` is written from the
nearest systems, a sector's `leaf_digest` is a digest of the sector (GEN.305), and the galaxy shape's version record
(OPS.58) says what made the galaxy, not what it holds: it changes with every release, so it would change the plan's
digest with it."""

_TIME_TYPES = frozenset({"datetime", "timestamp", "date", "time"})
"""frozenset: The column types a fingerprint skips in every table: a date or a time says when a row was written, not
what was made."""

_IN_BATCH = 1000
"""int: The most ids one `IN (...)` list of `select_in` holds."""


def _digest(lines):
    """The full digest of `lines` joined by newlines (`fingerprint_encoding.text_digest`): a region's digest."""
    return fingerprint_encoding.text_digest("full", "\n".join(lines))


@dataclass
class Fingerprint:
    """A region's fingerprint: `sectors` is `[(label, digest)]` in address
    order (a placed sector's label is `"shell band wedge"`, an unplaced
    one's `"unplaced <name>"`), `plan` the plan's digest (the whole galaxy
    only, else `None`), `region` the digest over both."""
    sectors: list
    plan: object
    region: str

    def lines(self):
        """The printed form, one line a sector, then the plan and region."""
        out = [f"{label} {digest}" for label, digest in self.sectors]
        if self.plan is not None:
            out.append(f"plan {self.plan}")
        out.append(f"region {self.region} ({len(self.sectors)} sector(s))")
        return out


def select_in(select, table, column, ids):
    """The rows `select(table, where, params)` gives whose `column` is one of `ids` (distinct, ascending), `_IN_BATCH` ids a query so
    no statement outgrows the server's limits; `storage_checksum`'s reader shares it."""
    ids = sorted(set(ids))
    rows = []
    for first in range(0, len(ids), _IN_BATCH):
        chunk = ids[first:first + _IN_BATCH]
        rows.extend(select(table, f"`{column}` IN ({', '.join('?' * len(chunk))})", chunk))
    return rows


class _Reader:
    """Reads and canonicalizes rows of one database, caching the schema's
    columns and foreign keys and the keys of the rows they point at."""

    def __init__(self, conn, plain_names=False):
        self.conn = conn
        self.plain_names = plain_names
        # Per table, the columns it compares (`columns`); under `("all", table)`, the set of all its columns (`_all_columns`).
        self._columns = {}
        # Every declared foreign key of the schema, `{table: {column: referenced table}}`, read once (`foreign_keys`).
        self._foreign = None
        # `(table, row id)` -> the stable key `key` worked out for that row, so a row named again costs no query.
        self._keys = {}

    def columns(self, table):
        """The columns of `table` a fingerprint compares, in table order: every column but the ones left out
        (`LEFT_OUT_COLUMNS`, `LEFT_OUT_TABLE_COLUMNS`) and the ones of a date or time type (`_TIME_TYPES`)."""
        if table not in self._columns:
            rows = self.conn.execute(
                "SELECT column_name AS name, data_type AS type FROM information_schema.columns"
                " WHERE table_schema = DATABASE() AND table_name = ? ORDER BY ordinal_position", (table,)).fetchall()
            skipped = LEFT_OUT_COLUMNS | LEFT_OUT_TABLE_COLUMNS.get(table, frozenset())
            self._columns[table] = [row["name"] for row in rows
                                    if row["name"] not in skipped and row["type"].lower() not in _TIME_TYPES]
        return self._columns[table]

    def foreign_keys(self, table):
        """`{column: referenced table}` of `table`."""
        if self._foreign is None:
            self._foreign = {}
            for row in self.conn.execute(
                    "SELECT table_name AS t, column_name AS c, referenced_table_name AS r"
                    " FROM information_schema.key_column_usage"
                    " WHERE table_schema = DATABASE() AND referenced_table_name IS NOT NULL").fetchall():
                self._foreign.setdefault(row["t"], {})[row["c"]] = row["r"]
        return self._foreign.get(table, {})

    def select(self, table, where, params=()):
        """The rows of `table` matching `where`: the compared columns, and
        `id` when the table has one (to tell rows apart, never compared)."""
        names = [f"`{c}`" for c in self.columns(table)]
        if "id" in self._all_columns(table):
            names.insert(0, "id")
        return self.conn.execute(f"SELECT {', '.join(names)} FROM `{table}` WHERE {where}", tuple(params)).fetchall()

    def _all_columns(self, table):
        """The names of all the columns of `table`, the left-out ones too, as a set."""
        key = ("all", table)
        if key not in self._columns:
            self._columns[key] = {row["name"] for row in self.conn.execute(
                "SELECT column_name AS name FROM information_schema.columns"
                " WHERE table_schema = DATABASE() AND table_name = ?", (table,)).fetchall()}
        return self._columns[key]

    def select_in(self, table, column, ids):
        """The module's `select_in` over this reader's `select`."""
        return select_in(self.select, table, column, ids)

    def row_value(self, table, row):
        """`row` of `table` as the value the encoder writes, foreign keys
        replaced by the keys of what they point at."""
        foreign = self.foreign_keys(table)
        canon = {}
        for column in self.columns(table):
            value = row[column]
            if column in foreign:
                # A declared foreign key: the key of the row it names, never that row's id.
                value = None if value is None else self.key(foreign[column], value)
            elif (table, column) in ROW_ID_COLUMNS:
                # Another row's id in a column no foreign key declares (GEN.1827): the key of that row, too.
                value = None if value is None else self.key(ROW_ID_COLUMNS[(table, column)], value)
            elif column == "parent_id" and "parent_type" in row.keys():
                # A body's parent: a row of the table its `parent_type` names; a `node` or `free` parent stays as it is.
                if value is not None and row["parent_type"] in _PARENT_TABLES:
                    value = self.key(_PARENT_TABLES[row["parent_type"]], value)
            elif self.plain_names and isinstance(value, str) and column.endswith("name"):
                # A name without its collision decoration (`region_fingerprint`'s `plain_names`).
                value = uniqueness.strip_decoration(value)
            canon[column] = value
        return {"table": table, "row": canon}

    def key(self, table, row_id):
        """A stable key for row `row_id` of `table`: never its id."""
        cache_key = (table, row_id)
        if cache_key in self._keys:
            return self._keys[cache_key]
        if table == "sectors":
            # A sector by its address (an unplaced one by its name).
            row = self.conn.execute("SELECT shell_index, band_index, wedge_index, name FROM sectors WHERE id = ?",
                                    (row_id,)).fetchone()
            key = None if row is None else "sector:" + _sector_label(row)
        elif table == "system_configs":
            # A system configuration by the digest of what it holds.
            key = "config:" + self._config_digest(row_id)
        elif "uid" in self._all_columns(table):
            # An object by its Object ID.
            row = self.conn.execute(f"SELECT uid FROM `{table}` WHERE id = ?", (row_id,)).fetchone()
            key = None if row is None else f"{table}:{_uid_text(row['uid'])}"
        else:
            # A table with no Object ID gives no stable key: every row of it reads the same.
            key = f"{table}:unkeyed"
        self._keys[cache_key] = key
        return key

    def forget_rows(self):
        """Lets go of the keys of the rows read so far, the sectors' and configs' kept (a config's key is a digest that takes a query to make, and every system of a kind shares one): a row's key is the uid it
        was primed with, and one the next sector needs again costs one query (PERF.286)."""
        self._keys = {key: value for key, value in self._keys.items() if key[0] in ("sectors", "system_configs")}

    def prime(self, table, rows):
        """Caches the keys of `rows` of `table` (read with their `id`), so a
        sector's own references cost no extra query."""
        if "uid" not in self._all_columns(table):
            return
        for row in rows:
            if "id" not in row:
                continue
            self._keys[(table, row["id"])] = f"{table}:{_uid_text(row['uid'])}"

    def _config_digest(self, config_id):
        """The full digest of one system configuration: its `system_configs` row and its `system_config_slots`
        rows, taken as a set."""
        rows = [self.row_value("system_configs", row) for row in self.select("system_configs", "id = ?", (config_id,))]
        rows += [self.row_value("system_config_slots", row)
                 for row in self.select("system_config_slots", "config_id = ?", (config_id,))]
        return fingerprint_encoding.row_set_digests(rows).full


def _uid_text(uid):
    """An Object ID as text: the hex of its bytes (a binary column) or of its number; `"none"` when there is none."""
    if uid is None:
        return "none"
    if isinstance(uid, (bytes, bytearray, memoryview)):
        return bytes(uid).hex()
    return format(int(uid), "x")


def _sector_label(row):
    """A sector's label: `"shell band wedge"`, or `"unplaced <name>"` for a sector with no address."""
    if row["shell_index"] is None:
        return f"unplaced {row['name']}"
    return f"{row['shell_index']} {row['band_index']} {row['wedge_index']}"


def _read_sector(reader, sector_id, address):
    """The rows of one sector's content, `{table: {id: row}}`: `sector_id` its row's
    id (or `None` for a cell with only address-keyed rows), `address`
    `(shell, band, wedge)` (or `None` when unplaced)."""
    owned = {}

    def keep(table, rows):
        # A facility is found by its sector and its system, a compact
        # remnant by its sector and its star: keep each row once.
        kept = owned.setdefault(table, {})
        for row in rows:
            # A row of a table with no `id` is kept under its place in the list.
            kept[row.get("id", ("row", len(kept)))] = row
        if table != "sectors":
            reader.prime(table, rows)

    if sector_id is not None:
        keep("sectors", reader.select("sectors", "id = ?", (sector_id,)))
        for table in SECTOR_TABLES:
            keep(table, reader.select(table, "sector_id = ?", (sector_id,)))
        systems = list(owned.get("star_systems", {}))
        for table in SYSTEM_TABLES:
            keep(table, reader.select_in(table, "star_system_id", systems))
        stars = list(owned.get("stars", {}))
        for table in STAR_TABLES:
            keep(table, reader.select_in(table, "star_id", stars))
        # DB.73: a moon of a rogue planet has no system or planet; it is filed with the rogue planet it orbits.
        keep("moons", reader.select_in("moons", "rogue_planet_id", owned.get("rogue_planets", {})))
        for table, column, parent in CHILD_TABLES:
            keep(table, reader.select_in(table, column, owned.get(parent, {})))
    if address is not None:
        for table in ADDRESS_TABLES:
            keep(table, reader.select(table, "shell_index = ? AND band_index = ? AND wedge_index = ?", address))
    return owned


def _sector_rows(reader, sector_id, address):
    """The encoder values of one sector's content, `(table, value)` (`_read_sector`'s rows, canonicalized)."""
    owned = _read_sector(reader, sector_id, address)
    return [(table, reader.row_value(table, row)) for table, rows in owned.items() for row in rows.values()]


def _sector_digest(reader, sector_id, address):
    """
    The digest of one sector: the SHA-256 of its rows' values in canonical order (PERF.286: streamed). Each table's rows are encoded and let go before the next table's, and the reader forgets
    the keys of the rows it read when the sector is done, so what the fingerprint holds is a sector's rows and the two texts of each, never a galaxy's.
    """
    owned = _read_sector(reader, sector_id, address)
    pairs = []
    # Table by table in any order: `row_set_full_digest` sorts the rows itself.
    while owned:
        table, rows = owned.popitem()
        for row in rows.values():
            value = reader.row_value(table, row)
            pairs.append((fingerprint_encoding.encode(value, floats=False), fingerprint_encoding.encode(value)))
        del rows
    reader.forget_rows()
    return fingerprint_encoding.row_set_full_digest(pairs)


def _resolve_sector(conn, sector_id, address):
    """`(sector id or None, address or None)`, each filled from the other when the sector has a row."""
    if sector_id is None and address is None:
        raise ValueError("give a sector id or an address")
    if sector_id is None:
        row = conn.execute("SELECT id FROM sectors WHERE shell_index = ? AND band_index = ? AND wedge_index = ?",
                           tuple(address)).fetchone()
        sector_id = None if row is None else row["id"]
    elif address is None:
        row = conn.execute("SELECT shell_index, band_index, wedge_index FROM sectors WHERE id = ?",
                           (sector_id,)).fetchone()
        if row is not None and row["shell_index"] is not None:
            address = (row["shell_index"], row["band_index"], row["wedge_index"])
    return sector_id, address


def sector_digest(conn, sector_id=None, address=None):
    """
    The fingerprint of one sector: its row `sector_id`, or the cell at
    `address` `(shell, band, wedge)` (with its sector row, if there is one).

    Returns:
        str: The hex SHA-256 of the sector's rows in canonical order.
    """
    sector_id, address = _resolve_sector(conn, sector_id, address)
    return _sector_digest(_Reader(conn), sector_id, address)


def sector_sections(conn, sector_id=None, address=None):
    """
    The digests of one sector's named sections (`SECTIONS`, the plan excepted), to localize a difference between two
    sectors: the section whose structural digest differs changed shape, the section whose float digest differs only
    changed a number.

    Returns:
        dict: Section name -> `fingerprint_encoding.Digests`, for the sections the sector has rows in.
    """
    sector_id, address = _resolve_sector(conn, sector_id, address)
    grouped = {}
    for table, value in _sector_rows(_Reader(conn), sector_id, address):
        grouped.setdefault(_SECTION_OF[table], []).append(value)
    return {section: fingerprint_encoding.row_set_digests(rows) for section, rows in grouped.items()}


def plan_digest(conn):
    """The fingerprint of the galaxy's plan (`PLAN_TABLES`)."""
    reader = _Reader(conn)
    rows = [reader.row_value(table, row) for table in PLAN_TABLES for row in reader.select(table, "1 = 1")]
    return fingerprint_encoding.row_set_digests(rows).full


def _cells(conn, shells=None, addresses=None):
    """`[(label, sector id or None, address or None)]` of every sector and
    address-keyed cell in the region, in address order (unplaced sectors
    last, by name)."""
    cells = {}
    # Keys that sort the cells: `(0, shell, band, wedge)` for a placed sector, before `(1, name, id)` for an unplaced one.
    for row in conn.execute("SELECT id, shell_index, band_index, wedge_index, name FROM sectors").fetchall():
        if row["shell_index"] is None:
            cells[(1, row["name"] or "", row["id"])] = (_sector_label(row), row["id"], None)
        else:
            address = (row["shell_index"], row["band_index"], row["wedge_index"])
            cells[(0,) + address] = (_sector_label(row), row["id"], address)
    # An address that holds address-keyed rows but no sector row is a cell too, labeled by its address.
    for table in ADDRESS_TABLES:
        for row in conn.execute(f"SELECT DISTINCT shell_index, band_index, wedge_index FROM `{table}`").fetchall():
            address = (row["shell_index"], row["band_index"], row["wedge_index"])
            cells.setdefault((0,) + address, (" ".join(str(n) for n in address), None, address))
    chosen = []
    for order in sorted(cells):
        label, sector_id, address = cells[order]
        # A region (shells or addresses given) holds only the placed cells it names: an unplaced sector is in none.
        if shells is not None or addresses is not None:
            if address is None:
                continue
            if not ((shells and address[0] in shells) or (addresses and address in addresses)):
                continue
        chosen.append((label, sector_id, address))
    return chosen


def region_fingerprint(conn, shells=None, addresses=None, on_progress=None, plain_names=False):
    """
    The fingerprint of a region: the sectors on `shells` and at `addresses`
    (`(shell, band, wedge)` tuples), or with neither the whole galaxy, plan
    included.

    Args:
        conn (Connection): An open connection.
        shells (iterable of int, optional): Whole shells to include.
        addresses (iterable of tuple, optional): Single sectors to include.
        on_progress (callable, optional): `on_progress(label, done, total)`
            after each sector.
        plain_names (bool): Compare names without their collision
            decoration, which depends on which of two colliding systems
            saved first (until GEN.57 makes a sector's content independent
            of order).

    Returns:
        Fingerprint: The per-sector digests, the plan's and the region's.
    """
    shells = None if shells is None else set(shells)
    addresses = None if addresses is None else {tuple(a) for a in addresses}
    reader = _Reader(conn, plain_names)
    cells = _cells(conn, shells, addresses)
    sectors = []
    for done, (label, sector_id, address) in enumerate(cells, start=1):
        sectors.append((label, _sector_digest(reader, sector_id, address)))
        if on_progress is not None:
            on_progress("sectors", done, len(cells))
    plan = plan_digest(conn) if shells is None and addresses is None else None
    # The region's digest is over these lines, the plan's first (`Fingerprint.lines` prints it after the sectors).
    lines = ([f"plan {plan}"] if plan is not None else []) + [f"{label} {digest}" for label, digest in sectors]
    return Fingerprint(sectors=sectors, plan=plan, region=_digest(lines))
