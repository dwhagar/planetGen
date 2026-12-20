#!/usr/bin/env python3
# planetgen.cli.reset_jobs

"""
Resets every job and the queue: for the day a job is stuck somewhere and nothing else will go on.

    python3 -m planetgen.cli.reset_jobs [--yes] [--dry-run]

It stops what the update guard lists (Generate jobs, runs in the run record, queued jobs, registered command-line runs), asks the supervisor to stop every job process it forked and ends the
ledger's rows (OPS.234: `controls.stop_everything`, the rows ended here when no supervisor is alive), then removes what is left:

* **Redis**: every RQ key (`rq:*`: the queues, their registries, the jobs, the workers), every run record
  (`planetgen:run:*`, with the active-run keys and event streams) and the pause flag of the Queue page (the queues are
  un-paused). Every cache is kept.

It signals no process a Redis record names (SEC.70): the workers' records RQ left are removed with the other keys, and
nothing more. RQ is gone (OPS.235), the job processes are ended through the supervisor above, stop-all
(`update.sh --kill-all`) ends every planetgen process, and the site holds the Redis login, so a record there names no
process root may kill.

The databases and the Generate page's job directories are not touched. `update.sh --reset-jobs` runs this
first. It asks before it changes anything (`--yes` is the answer for a script); `--dry-run` only prints what
there is. It exits 0 when it finished (or has nothing to do) and 1 when it was canceled or failed.
"""

import argparse
import sys

from planetgen.admin import updateguard
from planetgen.queue import controls, pause, redisqueue, runrecord
from planetgen.util import log
from planetgen.util.format import format_duration_seconds

STOP_SECONDS = 20
"""int: How long the polite cancel of the running work is given before the rest is removed by force."""

KEY_PATTERNS = ("rq:*", f"{runrecord.PREFIX}:run:*")
"""tuple: The Redis keys removed: RQ's own and the runs' (records, units' results, event streams, the active-run keys); the pause flag (PERF.152) is removed with them (`pause.key`)."""


def _redis(url):
    """The Redis client, or `None` when no server answers."""
    try:
        connection = redisqueue.connect(url)
        connection.ping()
        return connection
    except Exception as exc:  # noqa: BLE001 -- no server: nothing is queued
        log.swallowed("cli/reset_jobs", "_redis", exc)
        return None


QUEUE_PREFIX, STARTED_PREFIX = "rq:queue:", "rq:wip:"
"""str: The names of the keys RQ left in Redis (the queue's list and its registry of started jobs). Read as keys, not through RQ: this command removes them all (`KEY_PATTERNS`), and
RQ is gone (OPS.235), and what a run of an older version left behind is still found and removed."""


def _count_queues(connection):
    """`{queue name: (waiting, running)}` for every queue Redis has a key for."""
    found = {}
    for key in connection.scan_iter(match=QUEUE_PREFIX + "*", count=500):
        name = runrecord._s(key)[len(QUEUE_PREFIX):]
        found[name] = (connection.llen(key), connection.zcard(STARTED_PREFIX + name))
    return found


def _redis_keys(connection):
    """Every key the reset removes: those of `KEY_PATTERNS` and the pause flag."""
    keys = []
    for pattern in (*KEY_PATTERNS, pause.key()):
        keys.extend(connection.scan_iter(match=pattern, count=500))
    return keys


def reset_jobs(redis_url=None, assume_yes=False, dry_run=False, sources=None, write=print, answer=input,
               stop_seconds=STOP_SECONDS):
    """
    Resets the jobs and the queue (the module's docstring says what that is).

    Args:
        redis_url (str): The Redis server (default the configured one).
        assume_yes (bool): Do not ask.
        dry_run (bool): Print what there is, change nothing.
        sources: What the update guard looks at (default `updateguard.default_sources()`).
        write, answer: Where the lines go and how a question is asked.
        stop_seconds (float): How long the running work is given to stop when asked, before what is left is removed by force (default `STOP_SECONDS`).

    Returns:
        bool: Whether it finished (a dry run counts); `False` when the operator said no.
    """
    sources = sources if sources is not None else updateguard.default_sources()
    connection = _redis(redis_url)
    running = updateguard.list_running(sources)
    queues = _count_queues(connection) if connection is not None else {}
    keys = _redis_keys(connection) if connection is not None else []

    write("Running or queued work the update guard sees:" if running else "The update guard sees no running or queued work.")
    for line in updateguard.describe(running):
        write(line)
    if connection is None:
        write("Redis: no server answers, so there are no queues to clear.")
    else:
        for name, (waiting, started) in sorted(queues.items()):
            write(f"Redis queue {name}: {waiting} waiting, {started} running")
        write(f"Redis: {len(keys)} key(s) of the queues")
    if dry_run:
        write("Dry run: nothing was changed.")
        return True
    if not (running or keys):
        write("Nothing to reset.")
        return True
    if not assume_yes:
        try:
            reply = answer("Stop all of this and remove it? [y/N] ")
        except EOFError:
            reply = ""
        if str(reply).strip().lower() not in ("y", "yes"):
            write("Canceled: nothing was changed.")
            return False

    if running:
        write("Asking the running work to stop...")
        updateguard.cancel_all(sources, running, write)
        left = updateguard.wait_until_idle(sources, timeout=stop_seconds, poll=0.5, write=write)
        if left:
            write(f"Still there after {format_duration_seconds(stop_seconds)}, removed by force below:")
            for line in updateguard.describe(left):
                write(line)
    if connection is not None:
        stopped = controls.stop_everything(connection, who="reset-jobs")
        if stopped["jobs"] or stopped["rows"]:
            write(f"The supervisor stopped {stopped['jobs']} job process(es); {stopped['rows']} job row(s) of the ledger ended.")
        keys = _redis_keys(connection)
        for start in range(0, len(keys), 500):
            connection.delete(*keys[start:start + 500])
        write(f"Redis: removed {len(keys)} key(s)")
    write("Jobs and queue reset. Anything that was canceled has to be started again.")
    return True


def main(argv=None):
    """
    Resets the jobs and the queue (`reset_jobs`), asking first unless `--yes` or `--dry-run` is given.

    Returns:
        int: 0 when it finished (a dry run and nothing to reset count), 1 when the operator said no, when there is no terminal to ask on and no `--yes`, or when it failed.
    """
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--yes", "-y", action="store_true", help="Do not ask.")
    parser.add_argument("--dry-run", action="store_true", help="Print what there is, change nothing.")
    log.add_debug_arguments(parser)
    args = parser.parse_args(argv)
    log.apply_debug_arguments(args, parser, errors_to_stderr=True)
    if not args.yes and not args.dry_run and not sys.stdin.isatty():
        log.error("There is no terminal to ask on, so add --yes to reset without asking.")
        return 1
    try:
        done = reset_jobs(assume_yes=args.yes, dry_run=args.dry_run)
    except Exception as exc:  # noqa: BLE001 -- said plainly; nothing half-reported
        log.error(f"The jobs could not be reset: {exc}")
        return 1
    return 0 if done else 1


if __name__ == "__main__":
    sys.exit(main())
