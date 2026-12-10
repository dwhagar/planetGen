# planetgen/db/__init__.py

"""
The content database (MySQL): writing, reading, migrating and checking it.

`store.py` is the one place generated objects are converted and saved
(connections, schema version, inserts, `load_sector`); `models.py` describes
every table as SQLAlchemy `Table` objects (written from `schema.sql` by
`scripts/generate_db_models.py`, never by hand), `alembic_runner.py` applies the
migrations in `db/migrations/` and `login.py` logs in to MySQL. Reads are
`query.py` (lists and display detail), `near.py` (what is near a place),
`corridor.py` and `stones.py` (what lies along a course and the stops in
unknown space), `sector_paths.py` (saved paths through a sector),
`block_stats.py` (the Galaxy Map's block aggregates), `countcache.py` (counts
too big for a request), `species_fit.py` (which species could live where)
and `stats.py` (statistics for the admin page); `render.py` renders a
stored system's text and `edits.py` writes an admin's edits back. `check.py`
is the database check, `fingerprint.py` a galaxy's digest. `docs/reference/database-schema.md`
describes the tables.

Declared once and shared by every writer: `kind_tables.py` (which table holds
each kind of object), `object_rows.py` (one insert for every kind),
`body_fields.py` (the columns of the three body tables), `point_columns.py`
(an object's stored point), `column_units.py` (the unit of each numeric
column) and `precision.py` (how far out each length column must hold, and the
smallest body it can then place).

Kept beside the rows so that no read adds them up again: `system_summary.py`
(what each system adds up to), `galaxy_counts.py` (running galaxy totals),
`sector_mass.py`, `region_stats.py`, `block_lights.py`, `nebula_blocks.py`,
`objectindex.py` (the object index, which `objectlist.py` reads) and
`fingerprint_tree.py` (each sector's leaf digest and the nodes above them).

Guarding the stored galaxy against damage (DB.44 to DB.48):
`storage_checksum.py` (each sector's checksum and the flag that says it is out
of date), `sector_export.py` (a sector as bytes, and back), `parity_file.py`
and `parity.py` (parity over groups of sectors), `repair.py` (a damaged sector
made again from the parity) and `table_rebuild.py` (a table the server can no
longer read).

Running statements: `batched.py` (long statements in batches that count),
`contention.py` (one transaction that the job engine may run again),
`connection_loss.py` (why MySQL dropped a connection) and `statementmark.py`
(which statement this process is waiting on).

The other modules each serve one reader, which their own docstrings name.
"""
