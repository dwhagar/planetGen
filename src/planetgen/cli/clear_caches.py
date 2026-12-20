#!/usr/bin/env python3
# planetgen.cli.clear_caches

"""
Wipes the caches that are made again from the database (OPS.329): `update.sh` runs it before the update starts, so a new version never reads what an older one stored.

    python3 -m planetgen.cli.clear_caches [--dry-run]

What it removes, and nothing else:

- every file in the Galaxy Map's node cache folder (`tile_cache.dir`, `/var/cache/planetgen/tiles`): the nodes, the skies beside them, and the staging, `.old-*` and dropped-database folders a
  killed whole-map build left. The folder itself stays, with its owner and mode.
- every file in the folder of the band tables (`generation/band_table_cache.py`, `/var/cache/planetgen/band-tables`), which the next run that needs them makes again.
- in Redis, the keys of data made from the database and stored for speed: `planetgen:page:*` (a page's answer), `planetgen:warmed:*` (what the warm-up built) and `planetgen:estimate:*` (the time and
  size estimates). Never the queue, the jobs, the locks, the sessions or the claims (`gate:*`, the tile prefetch's claims): an update can run while a job is paused, and those keys are its state.

It leaves the raw datasets (`/var/cache/planetgen/datasets`, static downloads made at setup) and numba's compiled code folder (it keys each file by the source it came from, so the update leaves nothing stale and a wipe
would only make the first start slow). It never follows a link, not even a folder swapped for one while it runs (each name is removed through the folder it was listed in, SEC.68), never removes a
folder it was not given, and refuses a folder that is not a plain absolute path at least three levels deep.

Exit codes: 0 done (a folder or Redis that is not there is said and skipped), 1 a removal failed.
"""

import argparse
import os
import stat
import sys

import redis

from planetgen._version import VersionAction, version_banner
from planetgen.util import log
from planetgen.util.format import format_bytes

REDIS_PATTERNS = ("planetgen:page:*", "planetgen:warmed:*", "planetgen:estimate:*")
"""tuple: The Redis keys that hold only what is made from the database again (page answers, warm-up records, estimates). Nothing the queue, a job, a lock or a session holds is among them."""

MIN_DEPTH = 3
"""int: The fewest levels a folder's path may have to be wiped (`/var/cache/x` is 3; `/` and `/var` are refused)."""


def cache_folders():
    """`[(label, path)]` of the folders this wipes: the node cache's (whether or not its budget is on) and the band tables'."""
    from planetgen.generation import band_table_cache
    from planetgen.web.lib import tilecache
    folders = [("map cache", tilecache._config().dir or tilecache.DEFAULT_CACHE_DIR)]
    tables = band_table_cache.root()
    if tables:
        folders.append(("band tables", tables))
    return folders


def refusal(path):
    """Why `path` is not wiped, or `None` when it may be."""
    if not path or not os.path.isabs(path):
        return "it is not an absolute path"
    if os.path.islink(path):
        return "it is a link"
    parts = [part for part in os.path.normpath(path).split(os.sep) if part]
    if len(parts) < MIN_DEPTH:
        return f"its path has fewer than {MIN_DEPTH} levels"
    return None


def clear_folder(path, dry_run=False):
    """
    Removes everything inside the folder `path` (not the folder), never following a link; returns `(files, bytes, failures)`.

    The folders are the web user's and this runs as root (update.sh), so every name is measured and removed through the
    descriptor of the folder it was listed in (SEC.68): `os.fwalk` opens each folder once and checks it is the one it
    listed (lstat, open, fstat), so a folder inside that is swapped for a link while the wipe runs is never followed, and
    no file outside `path` is removed. A path looked up again at each removal went through such a link. `shutil.rmtree`
    removes through descriptors the same way but cannot say what it removed, which `--dry-run` and the update's summary
    report.
    """
    files = size = failures = 0
    try:
        for _dirpath, dirnames, filenames, where in os.fwalk(path, topdown=False, follow_symlinks=False):
            links = [name for name in dirnames if _is_link(name, where)]       # a link to a folder is removed as a link, never taken for a folder
            for name in filenames + links:
                try:
                    size += os.stat(name, dir_fd=where, follow_symlinks=False).st_size
                    if not dry_run:
                        os.unlink(name, dir_fd=where)
                    files += 1
                except OSError:
                    failures += 1
            for name in dirnames:
                if name in links:
                    continue
                try:
                    if not dry_run:
                        os.rmdir(name, dir_fd=where)
                except OSError:
                    if not dry_run:
                        failures += 1
    except OSError:
        pass                    # the folder itself went away or can't be opened: nothing in it to remove, as os.walk said
    return files, size, failures


def _is_link(name, where):
    """Whether `name` in the folder opened as `where` is a link (`False` when it can't be looked at)."""
    try:
        return stat.S_ISLNK(os.stat(name, dir_fd=where, follow_symlinks=False).st_mode)
    except OSError:
        return False


def clear_redis(connection, dry_run=False):
    """Deletes the keys of `REDIS_PATTERNS`; returns how many there were."""
    count = 0
    for pattern in REDIS_PATTERNS:
        batch = []
        for key in connection.scan_iter(match=pattern, count=1000):
            batch.append(key)
            if len(batch) >= 500:
                count += len(batch)
                if not dry_run:
                    connection.delete(*batch)
                batch = []
        if batch:
            count += len(batch)
            if not dry_run:
                connection.delete(*batch)
    return count


def wipe(dry_run=False, say=print, connection=None):
    """Wipes the caches; says one line for each; returns the exit status."""
    status = 0
    verb = "would remove" if dry_run else "removed"
    for label, path in cache_folders():
        why = refusal(path)
        if why:
            say(f"{label}: {path} is left alone: {why}")
            continue
        if not os.path.isdir(path):
            say(f"{label}: {path} is not there")
            continue
        files, size, failures = clear_folder(path, dry_run)
        say(f"{label}: {verb} {files:,} file(s), {format_bytes(size)}, from {path}" + (f"; {failures} could not be removed" if failures else ""))
        status = 1 if failures else status
    try:
        if connection is None:
            from planetgen.queue import redisqueue
            connection = redisqueue.connect()
        keys = clear_redis(connection, dry_run)
        say(f"redis: {verb} {keys:,} cached key(s) ({', '.join(REDIS_PATTERNS)})")
    except (redis.exceptions.RedisError, OSError) as exc:   # a Redis that is down or unreachable only means its cache is already empty; any other error is a bug
        say(f"redis: left alone ({exc})")
    return status


def main(argv=None):
    """Wipes the caches (`wipe`), or with `--dry-run` only says what it would remove, one log line for each cache. Returns the exit status: 0, or 1 when something could not be removed."""
    parser = argparse.ArgumentParser(description="Wipe the generated caches (map nodes, band tables, cached Redis answers); never the datasets or the queue.")
    parser.add_argument("--dry-run", action="store_true", help="Say what would be removed and remove nothing.")
    parser.add_argument("--version", action=VersionAction, banner=version_banner("planetgen.cli.clear_caches"))
    log.add_debug_arguments(parser)
    args = parser.parse_args(argv)
    log.apply_debug_arguments(args, parser, errors_to_stderr=True)
    return wipe(args.dry_run, say=log.normal)


if __name__ == "__main__":
    sys.exit(main())
