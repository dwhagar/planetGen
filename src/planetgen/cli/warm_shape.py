#!/usr/bin/env python3
# planetgen.cli.warm_shape

"""
Works out, during the update, what building a galaxy's density shape needs for every stored cluster: the mean mass of a
system of its age (`generation.system_mass`). A galaxy of tens of thousands of clusters needs tens of thousands of them, a
minute or more, which a web request may not spend (the web daemon is stopped at 60 seconds), so the results are written
to the data cache folder (`system_mass.save_means`) and the web processes read them from there.

`update.sh` runs it after the migration. It never fails the update: a database without clusters, or without the
isochrone data, is skipped with a word.

Usage:
    python3 -m planetgen.cli.warm_shape [--mysql-host HOST] ...
"""

import argparse
import sys
import time

from planetgen.db import store
from planetgen.generation import system_mass
from planetgen.util import log
from planetgen.util.format import format_duration_seconds


def cluster_ages(config):
    """The distinct ages (Gy, to the millionth) of the stored clusters and satellites of every galaxy database."""
    ages = set()
    for _name, conn in store.galaxy_connections(config):
        if not conn.execute("SELECT 1 FROM information_schema.TABLES WHERE TABLE_SCHEMA = DATABASE() "
                            "AND TABLE_NAME = 'galaxy_components'").fetchone():
            continue
        ages.update(round(float(row["age_gy"]), 6) for row in conn.execute("SELECT DISTINCT age_gy FROM galaxy_components").fetchall()
                    if row["age_gy"] is not None)
    return sorted(ages)


def _save_with_bar(ages):
    """`system_mass.save_means` with a bar on a terminal (the age count and the time left), a line a minute without one."""
    if not sys.stdout.isatty():
        last = [time.monotonic()]

        def line(done, total):
            """Says how many ages are done, at most once a minute and at the last one."""
            if time.monotonic() - last[0] >= 60 or done == total:
                last[0] = time.monotonic()
                log.normal(f"{done} of {total} ages done.")
        return system_mass.save_means(ages, progress=line)
    from rich.progress import BarColumn, MofNCompleteColumn, Progress, TextColumn, TimeRemainingColumn
    with Progress(TextColumn("  cluster ages"), BarColumn(), MofNCompleteColumn(), TimeRemainingColumn()) as bar:
        task = bar.add_task("ages", total=len(ages))
        return system_mass.save_means(ages, progress=lambda done, total: bar.update(task, completed=done))


def main():
    """
    Works out and stores the mean system mass of every stored cluster age and says how many there were and how long it took; with no stored cluster there is nothing to do.

    A failure is said as a warning and ends the process with status 1; `update.sh` goes on after it (`warm_shape_means` in `scripts/deploy-common.sh`).
    """
    parser = argparse.ArgumentParser(description="Work out the mean system mass of every stored cluster age, once, for the web app.")
    store.add_mysql_connection_args(parser)
    log.add_debug_arguments(parser)
    args = parser.parse_args()
    log.apply_debug_arguments(args, parser, errors_to_stderr=True)
    config = store.mysql_config_from_args(args)
    try:
        ages = cluster_ages(config)
        if not ages:
            log.normal("No stored clusters: nothing to work out.")
            return
        started = time.perf_counter()
        log.normal(f"Working out the mean system mass of {len(ages)} cluster ages (a big galaxy takes a few minutes).")
        held = _save_with_bar(ages)
        log.normal(f"Mean system mass worked out for {len(ages)} cluster ages in {format_duration_seconds(time.perf_counter() - started)}; "
                   f"{held} ages are stored in {system_mass.STORE_FILE}.")
    except Exception as exc:  # noqa: BLE001 -- the update carries on
        log.warning(f"The mean system masses could not be worked out ({exc}); the web app works them out when asked.")
        sys.exit(1)


if __name__ == "__main__":
    main()
