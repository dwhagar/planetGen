#!/usr/bin/env python3
# planetgen.cli.reset

"""
Wipes every generated row out of the configured planetGen database, leaving it empty and ready for a new galaxy.

It runs `TRUNCATE TABLE` (not `DROP DATABASE`/`DROP TABLE`) against every real
table of the database except the bookkeeping tables (`_EXCLUDED_TABLES`:
`schema_migrations`, the id counters `id_blocks` and `id_counters`, and the
job engine's own `engine_items` and `engine_piece_results`), so:

  - The schema itself (tables, indexes, foreign keys, the `sector_objects`
    view) is left completely intact -- nothing needs re-creating
    afterward, and `schema_migrations`'s own bookkeeping (this database's
    current DDL version) is untouched, so a later `planetgen.cli.migrate` run still
    correctly sees "already current" instead of re-running migrations
    against a database whose schema is current.
  - `id_blocks` (the id counters writers reserve blocks of ids from,
    PERF.13) is kept too (DB.3). Another process that is still running
    (the web app, a generation worker) may hold a block of ids it reserved
    before the reset and go on using it; if the counters restarted at 1,
    a process starting after the reset would be handed the same ids and
    one of them would fail on a duplicate primary key. Kept, they carry
    on past every block ever handed out, so the new galaxy's ids start
    where the old one's stopped rather than at 1.
  - The table list is discovered live from `information_schema.tables`
    (every `BASE TABLE` of the database, less `_EXCLUDED_TABLES`), not
    hand-maintained here -- a future schema change that adds a new content
    table is picked up automatically, and a view (`sector_objects`) is
    never a `BASE TABLE` so it's excluded for free, no special-casing
    needed.
  - A table that holds no row and whose id counter was never used is not
    truncated at all: there is nothing in it to clear (OPS.254).

The wipe is a run of the job engine (the `reset-galaxy` command through the wrapper, OPS.196): one piece to a table and a last one that tidies, so a reset that
is stopped leaves the tables wiped so far wiped, and running it again finishes the rest.

Deliberately does NOT wipe the separate control schema
(`control_schema.sql` -- admin logins/sessions/API keys/audit log,
`planetgen.db.store.control_mysql_config`'s own database): resetting the
galaxy's content has no reason to also sign every admin out or forget
their accounts. (As a run of the job engine the reset does write there: the ledger of a run's jobs lives in the control database, `queue/planrows.py`.)

This is destructive and cannot be undone -- by default, prompts for the
exact database name to be typed back before doing anything (`--yes` skips
the prompt, for scripted/automated use only); `--dry-run` lists what would
be wiped without touching anything.

Usage:
    python3 -m planetgen.cli.reset [--mysql-host HOST] [--mysql-port PORT]
                           [--mysql-user USER] [--mysql-password PASSWORD]
                           [--mysql-database DATABASE]
                           [--yes] [--dry-run]

    Every `--mysql-*` flag defaults to the same `$PLANETGEN_MYSQL_*`
    environment variable (or `config.json`'s `mysql` section) every other
    entry point in this project reads -- see
    `planetgen.db.store.MySQLConfig`.
"""

import argparse
import sys
from collections import namedtuple

import pymysql

from planetgen.cli.stage_progress import StageProgress
from planetgen.db import dataversion
from planetgen.db.store import (
    SchemaTooNewError, add_mysql_connection_args, forget_id_blocks, get_connection, mysql_config_from_args, note_sector_deleted,
)
from planetgen.queue import commands, longsql, redisqueue, runrecord, units, wrapper
from planetgen.util import log, process
from planetgen.util.format import counted

_EXCLUDED_TABLES = {"schema_migrations", "id_blocks", "id_counters", "engine_items", "engine_piece_results"}       # engine_items: the reset is itself a job, and wiping its own fence row would end it "replaced" (OPS.217); engine_piece_results goes with its row
"""set: Real tables that exist in every fresh database but hold
bookkeeping, not galaxy content -- never truncated (`id_blocks`: see this
module's docstring, DB.3; `id_counters`, DB.20: a number is never given twice). `sector_objects` (a
VIEW) needs no equivalent entry here; the `BASE TABLE` filter of `_table_facts`
already excludes it."""


def _table_estimates(conn, database):
    """`{table: estimated_row_count}`; see `_table_facts`."""
    return {name: facts[0] for name, facts in _table_facts(conn, database).items()}


def _table_facts(conn, database):
    """The facts of every table to truncate: every `BASE TABLE` in `database` (which
    must be named, `information_schema` spanning every database on the server) except `_EXCLUDED_TABLES`, discovered
    live rather than hand-maintained (this module's docstring says why), in whatever order the query returns them
    (`FOREIGN_KEY_CHECKS` is off for the whole truncate pass, so order cannot matter). The estimate is `information_schema.tables.table_rows`, which
    InnoDB keeps from its statistics -- free, where an exact `COUNT(*)` reads
    the whole table (minutes across a galaxy's tables, the slow part of a
    reset before this).

    Returns:
        dict: `{table: (estimated_row_count, counter_moved)}`: `counter_moved` is whether the table's id counter (`AUTO_INCREMENT`) stands above 1, which a table that
            holds no row can still do once rows were made and deleted, and which only `TRUNCATE` puts back (OPS.254). The statistics are read fresh (`information_schema_stats_expiry`
            0), as a cached counter of 1 would let a moved one be left alone.
    """
    conn.execute("SET SESSION information_schema_stats_expiry = 0")
    rows = conn.execute(
        "SELECT table_name AS name, table_rows AS n, auto_increment AS counter FROM information_schema.tables "
        "WHERE table_schema = ? AND table_type = 'BASE TABLE'",
        (database,),
    ).fetchall()
    return {row["name"]: (int(row["n"] or 0), int(row["counter"] or 1) > 1) for row in rows if row["name"] not in _EXCLUDED_TABLES}


def _purge_page_cache(database):
    """Drops the shared page cache's answers for `database` from Redis: the wipe made them stale, and they would
    otherwise sit in its memory until they expire. Best effort; no Redis is nothing to purge."""
    try:
        from planetgen.queue import redisclient
        client = redisclient.client(retries=1)
        keys = list(client.scan_iter(match=f"planetgen:page:{database}:*", count=1000))
        for start in range(0, len(keys), 500):
            client.unlink(*keys[start:start + 500])
    except Exception as exc:  # noqa: BLE001 -- the cache expires by itself; the wipe is done
        log.swallowed("cli/reset", "_purge_page_cache", exc)


def _confirm(database, host, total_rows):
    """
    Prompts for the exact database name before a real (non-`--dry-run`)
    reset -- the standard "type the name back" confirmation for a
    destructive, unrecoverable operation, rather than a bare y/n a
    fat-fingered Enter could pass.

    Returns:
        bool: Whether the operator confirmed.
    """
    print(f"About to permanently wipe about {total_rows:,} row(s) of galaxy content from:")
    print(f"  database: {database}")
    print(f"  host:     {host}")
    print()
    print("This cannot be undone. Admin logins/sessions (the separate control")
    print("schema) are not affected.")
    print()
    try:
        typed = input(f"Type the database name ({database}) to confirm, or anything else to cancel: ")
    except EOFError:
        return False
    return typed.strip() == database


EXACT_COUNT_BELOW = 200_000
"""int: A table the database's statistics put under this many rows is counted exactly before it is wiped (`COUNT(*)` reads it in a
moment, and the statistic of a small or fresh table is the one that is wrong: "about 1 row" for an empty database, UX.164); a larger
table keeps the statistic, which counting row by row would take minutes to replace."""


def _rows_held(conn, table, estimate):
    """`(rows, exact)`: the rows `table` holds, counted when its statistic `estimate` says it is small (`EXACT_COUNT_BELOW`), else the
    statistic itself."""
    if estimate >= EXACT_COUNT_BELOW:
        return estimate, False
    return int(conn.execute(f"SELECT COUNT(*) AS n FROM {table}").fetchone()["n"]), True


class Wiped(namedtuple("Wiped", "tables with_rows exact_rows estimated_rows")):
    """What a wipe did (UX.164): `tables` (the names), `with_rows` (how many held any row), `exact_rows` (rows counted before the tables
    holding them were wiped) and `estimated_rows` (the database's statistic for the large tables, which are not counted row by row)."""

    __slots__ = ()

    def text(self, database):
        """The line that says what the wipe did, with real counts: the tables cleared, how many held rows, the rows removed, and the
        large tables' share as a statistic."""
        tables = f"{len(self.tables)} {counted('table', len(self.tables))}"
        if not self.with_rows:
            return f"Wiped {tables} from '{database}' (all were already empty)."
        held = f"{self.with_rows} {counted('table', self.with_rows)} held rows"
        removed = f"{self.exact_rows:,} {counted('row', self.exact_rows)} removed"
        if self.estimated_rows:
            removed = (f"{self.exact_rows:,} {counted('row', self.exact_rows)} counted and about {self.estimated_rows:,} more by the "
                       f"database's statistics in its large tables removed")
        return f"Wiped {tables} from '{database}' ({held}, {removed})."


class _Tally:
    """What a wipe has counted so far, table by table: `with_rows`, `exact_rows` and `estimated_rows` as `Wiped` has them."""

    def __init__(self):
        """Nothing counted yet; `_wipe_table` adds each table it wipes."""
        self.with_rows = self.exact_rows = self.estimated_rows = 0


def _wipe_table(conn, config, table, facts, number, tally):
    """
    Wipes one table of a wipe (OPS.196: the piece of `reset-galaxy`; `wipe` loops over the same): counts what it holds into `tally` and truncates it as one long statement named for the beat, `number`
    of `len(facts)`; a table with no row and an id counter never used has nothing to clear (OPS.254). `FOREIGN_KEY_CHECKS` must be off on `conn` (`wipe` and `_wipe_facts` turn it off).
    """
    held, exact = _rows_held(conn, table, facts[table][0])
    tally.with_rows += 1 if held else 0
    if exact:
        tally.exact_rows += held
    else:
        tally.estimated_rows += held
    if held or facts[table][1]:
        longsql.run(conn, f"TRUNCATE TABLE {table}", f"Emptying {table} ({held:,}{'' if exact else ' or so'} rows), table {number} of {len(facts)}", config=config)


def _tidy_after_wipe(conn, config):
    """What a wipe does when every table is truncated: foreign keys on again, every cache of the old galaxy stale (PERF.38), the id blocks this process holds dropped, and the pages and the page cache told (UX.161)."""
    conn.execute("SET FOREIGN_KEY_CHECKS = 1")
    note_sector_deleted(conn)  # PERF.38: every cache of the old galaxy is stale
    conn.commit()
    # This process starts fresh blocks (past every old one, since
    # id_blocks is kept); not needed for safety, just tidy.
    forget_id_blocks(config._key())
    # The pages read the empty galaxy at once, not at the page cache's next look at the content stamp (UX.161).
    dataversion.record(config.database, "everything")
    _purge_page_cache(config.database)


def wipe(config, report=None):
    """
    Truncates every content table in `config.database` and tidies after it: every cache of the old galaxy is stale
    (PERF.38), the id blocks this process holds are dropped, the pages read the empty galaxy at once (UX.161) and the page
    cache's answers for the database go.

    Args:
        config (MySQLConfig): The database to wipe; nothing else on the server is touched.
        report (callable, optional): `report(done, total)` as each table is wiped.

    Returns:
        Wiped: The tables wiped and the rows they held (UX.164).
    """
    conn = get_connection(config)
    try:
        facts = _table_facts(conn, config.database)
        tally = _Tally()
        conn.execute("SET FOREIGN_KEY_CHECKS = 0")
        try:
            for number, table in enumerate(facts, start=1):
                _wipe_table(conn, config, table, facts, number, tally)
                if report is not None:
                    report(number, len(facts))
        finally:
            conn.execute("SET FOREIGN_KEY_CHECKS = 1")
        _tidy_after_wipe(conn, config)
        return Wiped(list(facts), tally.with_rows, tally.exact_rows, tally.estimated_rows)
    finally:
        conn.close()


def expand_reset_galaxy(params):
    """The `reset-galaxy` command's stage: one unit, the whole wipe."""
    return commands.Expansion([(params, 1.0)], {})


TIDY_PIECE = "Tidying after the wipe"
"""str: The last piece of the `reset-galaxy` unit, after one piece to a table."""


def reset_galaxy_pieces(params, cursor):
    """The pieces of the `reset-galaxy` unit (OPS.196, the table at a time of PERF.119 and OPS.206): one to every table to wipe, as the database lists them now, and `TIDY_PIECE`."""
    from planetgen.generation import run_plan
    config = run_plan._mysql_config_of(params)
    conn = get_connection(config)
    try:
        return list(_table_facts(conn, config.database)) + [TIDY_PIECE]
    finally:
        conn.close()


def _wipe_facts(ctx):
    """The facts of the tables the unit wipes and what it has counted, read once for the unit and on the connection that wipes (`FOREIGN_KEY_CHECKS` off for it, until `TIDY_PIECE`)."""
    def make():
        """Reads the facts and turns the foreign key checks off on the unit's connection: run once, by the first piece that asks (`ctx.kept`)."""
        facts = _table_facts(ctx.db, ctx.config.database)
        ctx.db.execute("SET FOREIGN_KEY_CHECKS = 0")
        return facts

    return ctx.kept("facts", make), ctx.kept("tally", _Tally)


def reset_galaxy_do(params, piece, ctx):
    """
    One piece of the `reset-galaxy` command (PERF.119; pieces, OPS.196): wipes the table the piece names, or tidies after the last of them. It asks nothing: the typed confirmation belongs to whoever
    builds the run (`reset_database`, the Generate page).
    """
    facts, tally = _wipe_facts(ctx)
    if piece == TIDY_PIECE:
        ctx.phase(piece)
        _tidy_after_wipe(ctx.db, ctx.config)
        return
    if piece in facts:         # a table the database no longer has when its piece comes has nothing to wipe
        _wipe_table(ctx.db, ctx.config, piece, facts, list(facts).index(piece) + 1, tally)


def reset_galaxy_gather(params, results, ctx):
    """The `reset-galaxy` command's result: `database`, `tables` (how many were wiped), `with_rows`, `exact_rows` and `estimated_rows` as `Wiped` has them."""
    facts, tally = _wipe_facts(ctx)
    return {"database": ctx.config.database, "tables": len(facts), "with_rows": tally.with_rows,
            "exact_rows": tally.exact_rows, "estimated_rows": tally.estimated_rows}


def reset_database(config, dry_run=False, assume_yes=False):
    """
    Truncates every content table in `config.database`, after confirming
    unless `assume_yes`: a run of the `reset-galaxy` command through the wrapper.

    Args:
        config (MySQLConfig): Connection parameters -- `config.database`
            is the one database this wipes; nothing else on the server is
            touched.
        dry_run (bool): If `True`, only prints what would be truncated.
        assume_yes (bool): If `True`, skips the interactive confirmation
            prompt (for scripted/automated use -- the caller is asserting
            they already know exactly what this will do).

    Returns:
        bool: Whether a reset actually happened (`False` for `--dry-run`
            or a declined confirmation).
    """
    conn = get_connection(config)
    try:
        counts = _table_estimates(conn, config.database)
    finally:
        conn.close()
    tables = list(counts)
    if not tables:
        log.normal(f"'{config.database}' has no content tables to wipe (already empty schema).")
        return False

    total_rows = sum(counts.values())

    if dry_run:
        log.normal(f"Would truncate {len(tables)} table(s) in '{config.database}' (about {total_rows:,} row(s) total).")
        for table in sorted(tables):
            log.normal(f"{table}: about {counts[table]:,} row(s).")
        return False

    if not assume_yes and not _confirm(config.database, config.host, total_rows):
        log.normal("Canceled -- no changes made.")
        return False

    step = commands.Step("reset", "reset-galaxy", "Reset the galaxy", {"database": wrapper.database_args(config)})
    results = []
    with StageProgress(len(tables), kind="reset") as bar:
        wrapper.run("Reset the galaxy", [step], lambda index, plan: None, lambda index, unit, result: results.append(result),
                    lambda index, unit, done, estimate: bar.stage(f"Wiping tables ({done} of {estimate})"),
                    database=config.database, argv=sys.argv[1:])
    wiped = next((r for r in results if isinstance(r, dict) and "exact_rows" in r), None)
    log.normal(Wiped(tables, wiped["with_rows"], wiped["exact_rows"], wiped["estimated_rows"]).text(config.database) if wiped
               else f"Wiped {len(tables)} {counted('table', len(tables))} from '{config.database}'.")
    log.normal("Ready for a new galaxy: run `planetgen plan ...` to rebuild the density skeleton, then `planetgen galaxy ...` to generate sectors into it.")
    return True


def main():
    """
    Parses the command line and resets the database (`reset_database`), which asks first unless `--yes` or `--dry-run` is given.

    The process ends with status 0 after a reset or a dry run; 1 when nothing was wiped (the confirmation was declined, or the database has no content table), when the database could
    not be used (also one whose schema is newer than this code), when Redis did not answer, when another run holds the machine or when the run was stopped in the queue; and 143 when a
    SIGTERM stopped the reset (`process.Stopped`).
    """
    parser = argparse.ArgumentParser(
        description="Wipe every generated sector/system/galaxy row from the configured planetGen "
                     "database, leaving its schema and control (admin) schema intact.",
    )
    add_mysql_connection_args(parser)
    parser.add_argument('--yes', '-y', action='store_true',
                         help="Skip the interactive confirmation prompt. For scripted/automated use "
                              "only -- this is a destructive, unrecoverable operation.")
    parser.add_argument('--dry-run', action='store_true',
                         help="List every table (and its row count) that would be wiped, without "
                              "changing anything.")
    log.add_debug_arguments(parser)
    args = parser.parse_args()
    log.apply_debug_arguments(args, parser, errors_to_stderr=True)

    config = mysql_config_from_args(args)
    process.interrupt_on_sigterm()
    try:
        did_reset = reset_database(config, dry_run=args.dry_run, assume_yes=args.yes)
    except (pymysql.MySQLError, SchemaTooNewError, redisqueue.Unavailable, runrecord.Busy, units.RunStopped) as exc:
        log.error(str(exc))
        sys.exit(1)
    except process.Stopped as stop:
        log.error(f"The reset was stopped by {stop.reason}.")
        log.normal("Tables wiped so far stay wiped, and running the reset again finishes the rest.")
        sys.exit(143)

    if not did_reset and not args.dry_run:
        sys.exit(1)


if __name__ == "__main__":
    main()
