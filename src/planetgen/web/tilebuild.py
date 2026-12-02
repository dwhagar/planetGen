# planetgen/web/tilebuild.py

"""
The whole-galaxy build of the Galaxy Map's node cache (PERF.233): every node of every level the database holds, built into a
new cache beside the live one and swapped in when it is complete, so visitors never meet an empty cache and a killed run
leaves the old cache serving. Its own nightly timer runs it through `planetgen.cli.tiles`
(`examples/maintenance/planetgen-tiles@.timer`, at 05:00, after the hour of the monthly orbital update).

A "tile" is a node (`planetgen.db.nodes`, `web/lib/tilecache.py`): one per block of each level of the ladder that holds a
generated sector or a pre-placed object, and one per generated sector. The map's address space is 23.9 billion cells, so
"the entire map" is the populated part: `nodes.all_node_keys`.

How it runs:

1. The nodes are counted per level, and a few of each level (`SAMPLE_PER_LEVEL`, spread over the level) are built first
   and their real size on disk measured: the projected size is the nodes of each level times what its sample took
   (`MEASURE_MARGIN`, never more than `SECTOR_NODE_BYTES` or `BLOCK_NODE_BYTES`, the p95 of
   reports/perf233-tile-cache-cost-2026-11-04.md, which stay the figure of a level with no sample). The run refuses to start
   unless twice the projected size is free (`DISK_MARGIN`) and the projection is no more than `CEILING_SHARE` of the drive
   (OPS.328), saying the figures (OPS.325: every node was once charged the p95, a whole-map projection of 798 GB where the
   live cache of the same galaxy averaged 216 bytes a file). The sample stays in the staging folder: it is part of the build.
2. The nodes are built into `<cache root>/.build/` (`tilecache.building_into`: the same layout as the live cache, no pruning
   while it runs and the budget not asked), a level at a time, coarsest first, `tile_cache.build_workers` processes at
   once, one progress line per level. A node already stored in the staging folder is not built again, so a run that was
   killed picks up where it was (the staging folder is removed by a swap, or when it is left 7 days, `STALE_BUILD_SECONDS`, and
   with the `.old-*` folders of a swap that was killed and the folder of a database that is gone by `sweep_leftovers`, OPS.326).
3. The staging cache is checked against the database's stamp (a change meanwhile deletes just the changed nodes, which the
   next pass builds), up to `MAX_PASSES` passes, and then swapped in: the live folder is renamed away and the staging one
   takes its name. A node request in the instant between is answered from the API and cached afresh (the cache fails
   open); nothing is ever served from half a cache.
"""

import concurrent.futures
import multiprocessing
import os
import re
import shutil
import time

from planetgen.db import nodes, store
from planetgen.util import log
from planetgen.util.settings import get_settings
from planetgen.web.lib import tilecache
from planetgen.util.format import format_bytes, format_duration_seconds

STAGING_NAME = ".build"
"""str: The folder under the cache root the new cache is built in."""

NODE_CHUNK = 64
"""int: Nodes one request builds at a time (the most `/galaxy/nodes` takes)."""

SECTOR_NODE_BYTES = 110_000
"""int: The most a sector's node takes on disk (p95 of reports/perf233-tile-cache-cost-2026-11-04.md: 107 KB)."""

BLOCK_NODE_BYTES = 45_000
"""int: The most a block's node takes on disk (p95: 44.6 KB at the finest block levels)."""

SAMPLE_PER_LEVEL = 16
"""int: How many nodes of each level are built and measured before the build's size is projected (OPS.325)."""

MEASURE_MARGIN = 1.5
"""float: The share added to the mean size a level's sample took, for the nodes of the level the sample was not (OPS.325). Stand-in: the sample is spread over the level, not drawn at random."""

CEILING_SHARE = 0.5
"""float: The most of the cache drive the whole map may take (OPS.328): the nodes built ahead are outside the cache's budget, so this is their bound; a build projected over it refuses. Stand-in."""

OLD_KEEP_SECONDS = 600
"""int: How long a `.old-*` folder (the live cache a swap renamed away and was killed before removing) is left before `sweep_leftovers` removes it (OPS.326)."""

STALE_BUILD_SECONDS = 7 * 86400
"""int: How long the staging folder of a build nobody continued is left before `sweep_leftovers` removes it (OPS.326)."""

DISK_MARGIN = 2.0
"""float: Free disk the run needs, as a multiple of the projected size: the live cache stays while the new one is built."""

MAX_PASSES = 3
"""int: How many times the build looks again for nodes a change in the database took away while it ran."""


class BuildRefused(Exception):
    """The build did not start, or could not finish; the message says why. The live cache was not touched."""


def levels_of(keys):
    """`{m: count}` of node keys, the biggest blocks first."""
    return {m: len(level_keys) for m, level_keys in _by_level(keys).items()}


def _by_level(keys):
    """`{m: [keys]}` of node keys, the biggest blocks first, each level's keys in their given order."""
    by_level = {}
    for key in keys:
        by_level.setdefault(int(key.split(".", 1)[0]), []).append(key)
    return dict(sorted(by_level.items(), reverse=True))


def projected_bytes(counts, measured=None):
    """
    The disk the new cache is expected to take, bytes: for each level the nodes it holds times `measured[m]` (what a sample of the
    level took on disk, OPS.325) where there is one, else `SECTOR_NODE_BYTES` a sector's node and `BLOCK_NODE_BYTES` a block's.
    """
    measured = measured or {}
    return sum(count * measured.get(m, SECTOR_NODE_BYTES if m == 1 else BLOCK_NODE_BYTES) for m, count in counts.items())


def sample_keys(level_keys):
    """Up to `SAMPLE_PER_LEVEL` of a level's keys, spread evenly over it (the same keys every time)."""
    count = len(level_keys)
    if count <= SAMPLE_PER_LEVEL:
        return list(level_keys)
    step = count / SAMPLE_PER_LEVEL
    return [level_keys[int(place * step)] for place in range(SAMPLE_PER_LEVEL)]


def stored_sizes(database, keys, staging):
    """`{key: bytes}` of the nodes of `keys` stored in the staging cache's current generation (a stat each)."""
    info = tilecache.current_stamp(database, staging)
    if not info.get("generation"):
        return {}
    generation_dir = os.path.join(tilecache._db_dir(staging, database), info["generation"])
    sizes = {}
    for key in keys:
        try:
            sizes[key] = os.stat(os.path.join(generation_dir, tilecache._node_filename(key))).st_size
        except OSError:
            continue
    return sizes


def measure_levels(database, by_level, staging):
    """
    `(measured, built, already)`: `{m: bytes a node of the level is projected to take}` from a sample of each level built into `staging` (`tilecache.building_into`
    is entered by the caller), and how many sample nodes were built and how many were already stored: the mean of what the sample took on disk times `MEASURE_MARGIN`, no more than the p95 figure of the
    level (`SECTOR_NODE_BYTES`, `BLOCK_NODE_BYTES`). A level whose sample stored nothing has no entry.
    """
    measured = {}
    built = already = 0
    for m, level_keys in by_level.items():
        sample = sample_keys(level_keys)
        cached, fresh = _build_level(database, sample, None)
        built += fresh
        already += cached
        sizes = list(stored_sizes(database, sample, staging).values())
        if sizes:
            ceiling = SECTOR_NODE_BYTES if m == 1 else BLOCK_NODE_BYTES
            measured[m] = min(ceiling, int(MEASURE_MARGIN * sum(sizes) / len(sizes)) + 1)
    return measured, built, already


def check_disk(root, counts, free_bytes=None, measured=None, total_bytes=None):
    """
    Raises `BuildRefused` unless `DISK_MARGIN` times the projected size is free under `root` and the projected size is no more than
    `CEILING_SHARE` of the drive (OPS.328); returns the projected bytes.
    """
    need = projected_bytes(counts, measured)
    os.makedirs(root, mode=0o750, exist_ok=True)
    usage = shutil.disk_usage(root)
    free = usage.free if free_bytes is None else free_bytes
    total = usage.total if total_bytes is None else total_bytes
    if need > CEILING_SHARE * total:
        raise BuildRefused(
            f"the whole map is projected at {format_bytes(need)} ({sum(counts.values())} nodes), more than {CEILING_SHARE:.0%} of the "
            f"{format_bytes(total)} drive under {root}, the most the nodes built ahead may take")
    if free < DISK_MARGIN * need:
        raise BuildRefused(
            f"the whole map is projected at {format_bytes(need)} ({sum(counts.values())} nodes) and the build needs "
            f"{DISK_MARGIN:.0f} times that free while the live cache stays, but {format_bytes(free)} is free under {root}")
    return need


def staging_root(root):
    """The folder the new cache is built in."""
    return os.path.join(root, STAGING_NAME)


def workers_setting():
    """How many processes build at once (`tile_cache.build_workers`; 0 is one per core less the places kept for the short and
    long job lanes, `queue.interactive_workers` and `queue.long_workers`, PERF.245)."""
    configured = get_settings().tile_cache.build_workers
    if configured > 0:
        return configured
    section = get_settings().queue
    return max(1, (os.cpu_count() or 1) - section.interactive_workers - section.long_workers)


_app = None
"""Flask or None: The app `_get_app` made for this process; `None` until it is first asked for."""


def _get_app():
    """The site's app the nodes are fetched through, made once per process."""
    global _app
    if _app is None:
        from planetgen.web import warmup
        _app = warmup.build_app()
    return _app


def _init_worker(root):
    """A pool process: builds into the staging cache."""
    tilecache.building_into(root).__enter__()
    _get_app()


def _build_chunk(database, chunk):
    """Builds one chunk of nodes through the map's own request (`tilecache.fetch_nodes`, marked built ahead); returns how many
    were already stored."""
    with _get_app().test_request_context("/"):
        return tilecache.fetch_nodes(database, chunk, ahead=True)["cached"]


def _build_level(database, keys, pool):
    """Builds `keys` (one level); returns `(already stored, built)`."""
    chunks = [keys[start:start + NODE_CHUNK] for start in range(0, len(keys), NODE_CHUNK)]
    cached = 0
    if pool is None:
        for chunk in chunks:
            cached += _build_chunk(database, chunk)
    else:
        futures = [pool.submit(_build_chunk, database, chunk) for chunk in chunks]
        for future in concurrent.futures.as_completed(futures):
            cached += future.result()
    return cached, len(keys) - cached


def missing_keys(database, keys, staging):
    """The `keys` with no stored node in the staging cache's current generation (a stat each, no node is read)."""
    info = tilecache.current_stamp(database, staging)
    if not info.get("generation"):
        return list(keys)
    generation_dir = os.path.join(tilecache._db_dir(staging, database), info["generation"])
    return [key for key in keys if not os.path.isfile(os.path.join(generation_dir, tilecache._node_filename(key)))]


def _folder_bytes(path):
    """The bytes of every file under `path` (a link counts as itself, not as what it points to); a file that cannot be read
    counts as nothing."""
    total = 0
    for dirpath, _dirnames, filenames in os.walk(path):
        for name in filenames:
            try:
                total += os.lstat(os.path.join(dirpath, name)).st_size
            except OSError:
                continue
    return total


def sweep_leftovers(root, databases=None, now=None):
    """
    Removes what a whole-map build leaves behind when it is killed or refused (OPS.326), under the cache `root`, and returns a line
    for each folder removed: a `.old-*` folder (the live cache a swap renamed away) after `OLD_KEEP_SECONDS`, the staging folder
    (`STAGING_NAME`) when nothing touched it for `STALE_BUILD_SECONDS`, and, when `databases` (the names of the databases that exist)
    is given, the folder of any other database (a folder named by 16 hex digits, the hash of a name, `tilecache._db_dir`), which nothing will ever read again. A folder that cannot be removed is said, not raised.
    """
    now = time.time() if now is None else now
    removed = []
    kept = None if databases is None else {os.path.basename(tilecache._db_dir(root, database)) for database in databases}      # a database's folder is named by a hash of its name
    try:
        names = sorted(os.listdir(root))
    except OSError:
        return removed
    for name in names:
        path = os.path.join(root, name)
        if os.path.islink(path) or not os.path.isdir(path):
            continue
        if name.startswith(".old-"):
            reason, due = "a swap that was killed left it", OLD_KEEP_SECONDS
        elif name == STAGING_NAME:
            reason, due = "a build nobody continued left it", STALE_BUILD_SECONDS
        elif kept is not None and re.fullmatch("[0-9a-f]{16}", name) and name not in kept:
            reason, due = "its database no longer exists", 0
        else:
            continue
        try:
            age = now - os.stat(path).st_mtime
        except OSError:
            continue
        if age < due:
            continue
        size = _folder_bytes(path)
        tilecache._remove_tree(path)
        if os.path.exists(path):
            removed.append(f"warning: could not remove {path} ({reason})")
        else:
            removed.append(f"swept {name}: {format_bytes(size)}, {reason}")
    return removed


def swap_in(root, database, staging=None):
    """
    Puts the staging cache in the live one's place: the live folder of `database` is renamed away, the staging one takes its
    name and the old one is removed. Returns the old folder's name when there was one.
    """
    staging = staging or staging_root(root)
    live = tilecache._db_dir(root, database)
    new = tilecache._db_dir(staging, database)
    if not os.path.isdir(new):
        raise BuildRefused("nothing was built to swap in")
    old = None
    if os.path.isdir(live):
        old = os.path.join(root, f".old-{os.getpid()}-{int(time.time())}")
        os.rename(live, old)
    os.rename(new, live)
    if old:
        tilecache._remove_tree(old)
    return old


def build_all(database, workers=None, force=False, swap=True, progress=None, keys=None, free_bytes=None, total_bytes=None, databases=None):
    """
    Builds every node of the whole galaxy into a new cache and swaps it in (see the module's note).

    Args:
        database (str): The database whose map is built.
        workers (int, optional): Processes to build in; `tile_cache.build_workers` when not given.
        force (bool): Build although the disk check refuses.
        swap (bool): Swap the finished cache in; `False` leaves it in the staging folder.
        progress (callable, optional): Called with each progress line.
        keys (list[str], optional): The nodes to build, instead of every node the database holds (for tests).
        free_bytes (int, optional): The free disk to check against, instead of the disk's own (for tests).
        total_bytes (int, optional): The size of the drive the ceiling is a share of, instead of the disk's own (for tests).
        databases (list[str], optional): The databases that exist: the cache folder of any other is swept (`sweep_leftovers`); `None` sweeps no database's folder.

    Returns:
        dict: `nodes`, `built`, `already`, `levels` (`{m: count}`), `seconds`, `swapped`.

    Raises:
        BuildRefused: The cache is off, the disk is too small, or the data changed under every pass.
    """
    say = progress or (lambda line: log.normal(line))
    started = time.monotonic()
    root = tilecache.cache_dir()
    if root is None or tilecache.budget_bytes() == 0:
        raise BuildRefused("the disk cache is off (cache.max_mb is 0 or no cache folder is writable)")
    if keys is None:
        conn = store.get_connection(store.MySQLConfig(database=database), ensure_schema=False)
        try:
            keys = nodes.all_node_keys(conn)
        finally:
            conn.close()
    counts = levels_of(keys)
    if not keys:
        raise BuildRefused("the database holds no generated sector and no placed object: there is no node to build")
    staging = staging_root(root)
    had_staging = os.path.isdir(staging)
    for line in sweep_leftovers(root, databases):
        say(line)
    by_level = _by_level(keys)
    with tilecache.building_into(staging):        # OPS.325: a sample of each level is built and measured before the size is projected
        measured, sample_built, sample_already = measure_levels(database, by_level, staging)
    projected = projected_bytes(counts, measured)
    try:
        check_disk(root, counts, free_bytes, measured, total_bytes)
    except BuildRefused as exc:
        if not force:
            if not had_staging:
                tilecache._remove_tree(staging)       # nothing but the sample is in it
            raise
        say(f"warning: {exc}; building anyway (--force)")
    workers = workers or workers_setting()
    say(f"whole-map build: {len(keys)} nodes in {len(counts)} levels, about {format_bytes(projected)}, {workers} process(es)")
    total_built, total_already = sample_built, sample_already
    pool = None
    try:
        if workers > 1:
            pool = concurrent.futures.ProcessPoolExecutor(
                max_workers=workers, mp_context=multiprocessing.get_context("spawn"),
                initializer=_init_worker, initargs=(staging,))
        with tilecache.building_into(staging):
            for m, level_keys in by_level.items():
                level_started = time.monotonic()
                cached, built = _build_level(database, level_keys, pool)
                cached -= len(sample_keys(level_keys))        # the sample was counted when it was built
                total_built += built
                total_already += cached
                say(f"level {m}: {len(level_keys)} nodes ({built} built, {cached} already stored) in "
                    f"{format_duration_seconds(time.monotonic() - level_started)}")
            # A change in the database meanwhile deletes just the nodes it touched (`current_stamp`): they are built again.
            for attempt in range(1, MAX_PASSES + 1):
                lost = missing_keys(database, keys, staging)
                if not lost:
                    break
                if attempt == MAX_PASSES:
                    raise BuildRefused(f"the data kept changing: {len(lost)} nodes are still missing after {MAX_PASSES} passes")
                say(f"{len(lost)} nodes were taken away by a change in the data while the build ran: building them again")
                _cached, built = _build_level(database, lost, pool)
                total_built += built
    finally:
        if pool is not None:
            pool.shutdown(wait=True, cancel_futures=True)
    swapped = False
    if swap:
        swap_in(root, database, staging)
        swapped = True
        say("swapped in: the new cache is live")
    seconds = time.monotonic() - started
    say(f"whole-map build done: {len(keys)} nodes ({total_built} built, {total_already} already stored) in {format_duration_seconds(seconds)}")
    return {"nodes": len(keys), "built": total_built, "already": total_already, "levels": counts,
            "seconds": seconds, "swapped": swapped}
