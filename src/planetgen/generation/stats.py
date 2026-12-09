# planetgen/generation/stats.py

"""
How fast this server generates and how much space it takes (PERF.10),
and the size and time estimate every bulk generation shows before it
writes anything (PERF.3).

Speed is kept per stellar density, because a dense sector costs much
more than a sparse one. Densities (`relative_density`, 1.0 = the Sun's
neighborhood) fall into log-scale buckets, `BUCKETS_PER_DECADE` to a
decade from `MIN_DENSITY` up, with no top edge: a denser sector than any
seen before simply opens a new bucket. Every sector a run fills adds its
time to its bucket as a decaying average (`DECAY`, the weight of each
new sector), so the numbers follow the server as it gets faster or
busier, for as long as the control database exists. A reset galaxy keeps
them: they describe the machine, not the galaxy.

Times are the wall time a worker spent on one task, so with several
workers a run takes about the sum of its tasks' times divided by the
worker count; the contention of running side by side is already in the
measured times.

Size is measured from the galaxy database itself (the data and index
bytes of the tables a fill writes, over its star systems), after every
run, per galaxy database. The galaxy-wide tables a plan or the
bright-star scatter writes (`GALAXY_WIDE_TABLES`) are left out: they
don't grow with the systems a run adds, and in a freshly planned galaxy
they would make the first few systems look enormous (PERF.26).

Everything here fails open: without the control database (not created
yet, or no grant on it) the estimate uses `DEFAULT_SECONDS_PER_SYSTEM`
and `DEFAULT_BYTES_PER_SYSTEM`, and nothing is recorded.
"""

import math
import os
import shutil
import time
from dataclasses import dataclass, field

from planetgen.galaxy.version_key import version_key as current_version_key
from planetgen.generation import object_timing
from planetgen.util import log
from planetgen.util.format import format_bytes, format_duration_seconds

MIN_DENSITY = 0.01
"""float: The bottom edge of bucket 0; anything sparser counts as 0."""

BUCKETS_PER_DECADE = 2
"""int: Buckets per factor of ten in density (half-decades)."""

DECAY = 0.05
"""float: The weight of each new sector in its bucket's decaying average
(about the last 20 sectors count for most of it)."""

SIZE_MARGIN = 0.10
"""float: Added to every size estimate (Boss: "+10%")."""

MAX_DISK_SHARE = 0.25
"""float: A run may not take more than this share of the disk's total."""

MIN_FREE_BYTES = 5 * 10 ** 9
"""int: A run may not leave less than this free (5 GB)."""

DEFAULT_SECONDS_PER_SYSTEM = 0.35
"""float: Worker time per star system before anything was measured.
Measured 2026-10-01 on a 4-core test server with MariaDB on the same
machine: 0.04 s with one worker, 0.17 s each with three (they wait on
the database); rounded up."""

DEFAULT_BYTES_PER_SYSTEM = 48 * 1024
"""int: Database bytes per star system before the galaxy has any.
Measured 2026-10-07 (PERF.26) on MariaDB 10.11 as the growth of every
table across a fill: 52 KB each in a sparse part of the galaxy (550 systems), 48 KB
in a mid-disk part (2,288), 37 KB in a dense inner part (3,120), 44 KB
in the test suite's small fill. Moons are about 40%, then planets,
`nearest_systems` and rogue planets. The old 70 KB (2026-10-01) counted
the whole database, galaxy-wide tables and empty ones included."""

GALAXY_WIDE_TABLES = frozenset({
    "bright_stars", "galaxy_shape", "galaxy_shape_pins", "galaxy_shell", "generation_runs", "id_blocks",
    "schema_migrations", "sector_stats",
    # PERF.178: the scatter's other tables (the log's 24 million black holes made a 33 GB estimate for 105 sectors)
    "phenomenon_scatter", "phenomenon_scatter_classes", "scatter_members", "scatter_nodes",
    "galaxy_block_stats", "galaxy_block_lights", "region_stats", "galaxy_components", "galaxy_containers",
})
"""frozenset: Tables a plan or the bright-star scatter fills for the
whole galaxy at once, left out of the size per system."""

STATS_ENV_VAR = object_timing.STATS_ENV_VAR
"""str: `0` keeps `planetgen` from reading or recording any stats (the
test suite sets it, so test runs never touch a real server's numbers)."""

FLUSH_SECONDS = 30
"""int: How often a run writes its new averages back while it runs."""


def recording_enabled():
    """Whether stage rows and speed stats are stored at all (`STATS_ENV_VAR`, off in the test suite)."""
    return object_timing.stats_enabled()


KINDS = ("sector", "scatter-mass", "scatter-bright", "phenomena", "phenomena-write")
"""tuple: What a bucket times: a sector's fill, (PERF.9) a run of shells of the
massive-star pass or of the bright-star pass of the scatter, each by its mean
density (PERF.54), (PERF.32) a run of shells of the phenomenon scatter, or the part of that run
that was writing its rows (the rest is drawing them). A benchmark's kinds start with
`BENCH_PREFIX`. Every other timed step records under a kind of its own (`steps.Step`); `steps.STEP_KINDS` names
them all, these five among them. No code reads this tuple."""

BENCH_PREFIX = "bench:"
"""str: Starts the kind of every row a benchmark (PERF.31) writes, so none
feeds a live estimate; `estimate` and `seconds_per_system` only read the
kind they are asked for."""


MAX_BUCKET = BUCKETS_PER_DECADE * 12
"""int: The top bucket (density 10^10 and up, infinite included): a
sector that dense is full long before its count, so they all time alike."""


def bucket_index(density):
    """The bucket `density` falls in (0 for anything below
    `MIN_DENSITY`, or not a number; `MAX_BUCKET` at most)."""
    if density is None or not density > MIN_DENSITY:
        return 0
    if not math.isfinite(density):
        return MAX_BUCKET
    index = math.floor(BUCKETS_PER_DECADE * (math.log10(density) - math.log10(MIN_DENSITY)) + 1e-9)
    return int(min(index, MAX_BUCKET))


def bucket_bounds(index):
    """`(low, high)` density edges of bucket `index`."""
    return (MIN_DENSITY * 10 ** (index / BUCKETS_PER_DECADE),
            MIN_DENSITY * 10 ** ((index + 1) / BUCKETS_PER_DECADE))


@dataclass
class Bucket:
    """One density bucket's decaying averages.

    Attributes:
        kind (str): One of `KINDS`, the kind of another timed step (`steps.STEP_KINDS`), or a benchmark's
            (`BENCH_PREFIX`).
        index (int): `bucket_index`.
        workers (int): The worker count of the runs it averages (rates
            at four workers are not rates at one).
        samples (int): Tasks counted, ever.
        seconds_per_task (float): Wall time of one task (a sector).
        seconds_per_system (float): That time over the systems it made
            (a sector with none counts as one).
        systems_per_task (float): Systems a task made.
        stars_per_system (float): Stars per system.
        max_density (float): The densest task seen in this bucket.
    """

    kind: str
    index: int
    workers: int = 1
    samples: int = 0
    seconds_per_task: float = 0.0
    seconds_per_system: float = 0.0
    systems_per_task: float = 0.0
    stars_per_system: float = 0.0
    max_density: float = 0.0

    def add(self, density, seconds, systems, stars):
        """Adds one finished task to the averages."""
        per_system = seconds / max(systems, 1)
        star_ratio = stars / systems if systems else None
        if self.samples == 0:
            self.seconds_per_task = seconds
            self.seconds_per_system = per_system
            self.systems_per_task = systems
            self.stars_per_system = star_ratio or 1.0
        else:
            self.seconds_per_task += DECAY * (seconds - self.seconds_per_task)
            self.seconds_per_system += DECAY * (per_system - self.seconds_per_system)
            self.systems_per_task += DECAY * (systems - self.systems_per_task)
            if star_ratio is not None:
                self.stars_per_system += DECAY * (star_ratio - self.stars_per_system)
        self.samples += 1
        self.max_density = max(self.max_density, density or 0.0)

    def as_dict(self):
        """The bucket as a row of the stats listing (`GenerationStats.rows`): its fields and its density edges."""
        low, high = bucket_bounds(self.index)
        return {
            "kind": self.kind, "workers": self.workers, "bucket": self.index,
            "density_low": low, "density_high": high,
            "samples": self.samples, "seconds_per_task": self.seconds_per_task,
            "seconds_per_system": self.seconds_per_system, "systems_per_task": self.systems_per_task,
            "stars_per_system": self.stars_per_system, "max_density": self.max_density,
        }


_COLUMNS = ("samples", "seconds_per_task", "seconds_per_system", "systems_per_task", "stars_per_system",
            "max_density")
"""tuple: The columns of `generation_stats` that hold a bucket's figures (beside its kind, workers and bucket), in the
order the queries name them."""


def _sampled(buckets, kind, workers=None):
    """The buckets of `kind` (and of `workers`, when given) that have counted a task, in the order of `buckets`
    (`GenerationStats.buckets`: `(kind, workers, index)` to `Bucket`)."""
    return [b for (k, w, _i), b in buckets.items() if k == kind and (workers is None or w == workers) and b.samples]


def _sample_weighted(rows, attribute):
    """`attribute` of the buckets `rows`, averaged with each bucket's samples as its weight."""
    return sum(getattr(b, attribute) * b.samples for b in rows) / sum(b.samples for b in rows)


class GenerationStats:
    """
    The stored buckets and sizes, loaded once and written back by
    `flush`. Without a control database it holds nothing and writes
    nothing.

    Args:
        control_config (MySQLConfig, optional): The control database.
    """

    def __init__(self, control_config=None):
        """Loads the stored rates and sizes at once when `control_config` is given (`_load`)."""
        self.control_config = control_config
        self.buckets = {}
        """dict: `(kind, workers, bucket index)` -> `Bucket`."""
        self.sizes = {}
        """dict: Galaxy database name -> its measured size: `bytes_per_system`, `systems` and `total_bytes`."""
        self._dirty = set()
        self._dirty_sizes = set()
        self._purged = False
        self._last_flush = time.monotonic()
        self.available = False
        if control_config is not None:
            self._load()

    def _connect(self):
        """A new connection to the control database."""
        from planetgen.db import store

        return store.get_control_connection(self.control_config)

    def _load(self):
        """Reads the stored rates and sizes (`read`); `available` says whether it could (with no control database, or a
        control schema older than v6, the defaults stand and nothing is written)."""
        try:
            conn = self._connect()
        except Exception as exc:  # noqa: BLE001 -- no control database: defaults only
            log.debug(f"Generation stats: no control database ({exc}); using defaults.")
            return
        try:
            self.read(conn)
            self.available = True
        except Exception as exc:  # noqa: BLE001 -- control schema older than v6
            log.debug(f"Generation stats: can't read them ({exc}); run update.sh. Using defaults.")
        finally:
            conn.close()

    def read(self, conn):
        """Loads the stored buckets of this version (`version_key`, PERF.32;
        rows of any other are left alone here and deleted by the first
        `flush`) and every size from an open control database connection
        (raises when the tables aren't there)."""
        for row in conn.execute(
                f"SELECT kind, workers, bucket, {', '.join(_COLUMNS)} FROM generation_stats WHERE version_key = ?",
                (current_version_key(),)).fetchall():
            bucket = Bucket(row["kind"], int(row["bucket"]), workers=int(row["workers"]),
                            **{name: (int(row[name]) if name == "samples" else float(row[name] or 0.0))
                               for name in _COLUMNS})
            self.buckets[(bucket.kind, bucket.workers, bucket.index)] = bucket
        for row in conn.execute("SELECT database_name, bytes_per_system, systems, total_bytes"
                                " FROM generation_size").fetchall():
            self.sizes[row["database_name"]] = {
                "bytes_per_system": float(row["bytes_per_system"]), "systems": int(row["systems"]),
                "total_bytes": int(row["total_bytes"]),
            }
        return self

    # -- recording --------------------------------------------------------

    def record(self, kind, density, seconds, systems=0, stars=0, workers=1):
        """Adds one finished task (a sector filled, a run of scatter shells) to
        its density's bucket for the run's `workers`, writing back every
        `FLUSH_SECONDS`."""
        if seconds is None or not math.isfinite(seconds) or seconds < 0:
            return
        workers = max(1, int(workers or 1))
        index = bucket_index(density)
        bucket = self.buckets.setdefault((kind, workers, index), Bucket(kind, index, workers=workers))
        bucket.add(density, seconds, systems, stars)
        self._dirty.add((kind, workers, index))
        if time.monotonic() - self._last_flush >= FLUSH_SECONDS:
            self.flush()

    def measure_size(self, galaxy_conn, database):
        """Measures `database`'s bytes per star system from its own
        tables (`information_schema`, `GALAXY_WIDE_TABLES` left out),
        when it holds any systems, and keeps it for the next estimate."""
        try:
            # MySQL 8 caches these sizes for a day by default, so a run's
            # growth wouldn't show.
            galaxy_conn.execute("SET SESSION information_schema_stats_expiry = 0")
        except Exception as swallowed_exc:  # noqa: BLE001
            log.swallowed("generation/stats", "GenerationStats.measure_size", swallowed_exc)
        excluded = sorted(GALAXY_WIDE_TABLES)
        try:
            systems = galaxy_conn.execute("SELECT COUNT(*) AS n FROM star_systems").fetchone()["n"]
            total = galaxy_conn.execute(
                "SELECT COALESCE(SUM(data_length + index_length), 0) AS b FROM information_schema.tables"
                f" WHERE table_schema = DATABASE() AND table_name NOT IN ({', '.join(['?'] * len(excluded))})",
                excluded,
            ).fetchone()["b"]
        except Exception as exc:  # noqa: BLE001 -- a size we can't read just isn't updated
            log.debug(f"Generation stats: can't measure the database's size ({exc}).")
            return None
        if not systems:
            return None
        size = {"bytes_per_system": float(total) / systems, "systems": int(systems), "total_bytes": int(total)}
        self.sizes[database] = size
        self._dirty_sizes.add(database)
        return size

    def flush(self):
        """Writes every changed bucket and size back (a no-op without the
        control database)."""
        self._last_flush = time.monotonic()
        if not self.available or not (self._dirty or self._dirty_sizes):
            self._dirty.clear()
            self._dirty_sizes.clear()
            return
        try:
            conn = self._connect()
        except Exception as exc:  # noqa: BLE001
            log.debug(f"Generation stats: not saved ({exc}).")
            return
        try:
            with conn:
                self._delete_other_versions(conn)
                for key in sorted(self._dirty):
                    b = self.buckets[key]
                    low, high = bucket_bounds(b.index)
                    conn.execute(
                        "REPLACE INTO generation_stats (kind, workers, bucket, version_key, density_low, density_high,"
                        f" {', '.join(_COLUMNS)}, updated_at) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, NOW(6))",
                        (b.kind, b.workers, b.index, current_version_key(), low, high)
                        + tuple(getattr(b, name) for name in _COLUMNS),
                    )
                for database in sorted(self._dirty_sizes):
                    size = self.sizes[database]
                    conn.execute(
                        "INSERT INTO generation_size (database_name, bytes_per_system, systems, total_bytes,"
                        " measured_at) VALUES (?, ?, ?, ?, NOW(6)) ON DUPLICATE KEY UPDATE"
                        " bytes_per_system = VALUES(bytes_per_system), systems = VALUES(systems),"
                        " total_bytes = VALUES(total_bytes), measured_at = NOW(6)",
                        (database, size["bytes_per_system"], size["systems"], size["total_bytes"]),
                    )
            self._dirty.clear()
            self._dirty_sizes.clear()
        except Exception as exc:  # noqa: BLE001 -- stats never stop a run
            log.debug(f"Generation stats: not saved ({exc}).")
        finally:
            conn.close()

    def _delete_other_versions(self, conn):
        """PERF.32: a rate measured by another release, Python, OS or
        architecture says nothing about this one, so the first write of a
        new version deletes them (once per run), logging how many."""
        if self._purged:
            return
        removed = conn.execute("DELETE FROM generation_stats WHERE version_key <> ?",
                               (current_version_key(),)).rowcount
        self._purged = True
        if removed:
            log.debug(f"Generation stats: deleted {removed} rate(s) measured by another version.")

    def reset(self, conn):
        """Deletes every stored rate (the Admin Reset stats button) through
        the open control connection `conn`, and forgets the loaded ones.

        Returns:
            int: Rows deleted.
        """
        self.buckets.clear()
        self._dirty.clear()
        with conn:
            return conn.execute("DELETE FROM generation_stats").rowcount

    # -- reading ----------------------------------------------------------

    def seconds_per_system(self, kind, density, workers=1):
        """The measured worker seconds per star system at `density` for a
        run of `workers`: the nearest measured density bucket among the
        rows for that worker count; with none for it, the rows of the
        neighboring worker counts blended by distance (the nearest one
        when only one side has any); else `DEFAULT_SECONDS_PER_SYSTEM`."""
        found = self._blend_by_workers(kind, workers, lambda count: self._nearest_bucket(kind, density, count))
        return DEFAULT_SECONDS_PER_SYSTEM if found is None else found

    def _blend_by_workers(self, kind, workers, value_at):
        """`value_at(count)`, a figure read from the `kind` buckets of one worker count, for a run of `workers`: the rows of that
        worker count when there are any; else the neighboring counts' figures blended by distance (the nearest one when only one
        side has any); `None` with nothing recorded for `kind`."""
        workers = max(1, int(workers or 1))
        counts = sorted({b.workers for b in _sampled(self.buckets, kind)})
        if not counts:
            return None
        if workers in counts:
            return value_at(workers)
        below = [w for w in counts if w < workers]
        above = [w for w in counts if w > workers]
        if below and above:
            low, high = below[-1], above[0]
            fraction = (workers - low) / (high - low)
            return (1 - fraction) * value_at(low) + fraction * value_at(high)
        return value_at((below or above)[-1 if below else 0])

    def _mean_for_workers(self, kind, workers, attribute):
        """`attribute` of the `kind` buckets at `workers`, averaged by their samples; with no rows for that
        worker count the neighboring counts' averages blended by distance (the nearest when one side has
        none); `None` with nothing recorded."""
        return self._blend_by_workers(kind, workers,
                                      lambda count: _sample_weighted(_sampled(self.buckets, kind, count), attribute))

    def pool_rate(self, kind, workers=1):
        """
        PERF.33: the units a second the whole pool of `workers` got through
        for `kind` (a unit is what `record` counted as `systems`: a system,
        or a star of a run of scatter shells), averaged over densities; `None` with
        nothing recorded.
        """
        seconds = self._mean_for_workers(kind, workers, "seconds_per_system")
        return max(1, int(workers or 1)) / seconds if seconds else None

    def seconds_per_task(self, kind, workers=1):
        """PERF.33: the wall seconds one task of `kind` takes a worker when `workers` run side by side,
        averaged over densities; `None` with nothing recorded."""
        return self._mean_for_workers(kind, workers, "seconds_per_task") or None

    def _nearest_bucket(self, kind, density, workers):
        """The seconds per system of the `kind` bucket of `workers` nearest `density` (the one with more samples on a tie)."""
        index = bucket_index(density)
        nearest = min(_sampled(self.buckets, kind, workers), key=lambda b: (abs(b.index - index), -b.samples))
        return nearest.seconds_per_system

    def bytes_per_system(self, database):
        """The measured bytes per star system of `database`, else `DEFAULT_BYTES_PER_SYSTEM`."""
        size = self.sizes.get(database)
        return size["bytes_per_system"] if size else DEFAULT_BYTES_PER_SYSTEM

    def rows(self, kind=None):
        """Every bucket as a dict, by kind, worker count, density."""
        return [b.as_dict() for (k, _w, _i), b in sorted(self.buckets.items()) if kind is None or k == kind]


@dataclass
class DiskSpace:
    """The drive the galaxy database's data directory lives on."""

    path: str
    """str: The data directory, as the database server reports it."""
    total_bytes: int
    """int: The size of the drive holding it, in bytes (`shutil.disk_usage`)."""
    free_bytes: int
    """int: The bytes free on that drive."""
    mount: str = None
    """str or None: The mount point holding `path`."""
    source: str = "data directory"
    """str: How it was measured: the server's `data directory` seen from here."""

    def where(self):
        """`"/mnt/data (data directory /mnt/data/mysql/)"`: the drive and the path measured."""
        if self.mount and self.mount != self.path:
            return f"{self.mount} (data directory {self.path})"
        return self.path


@dataclass
class Unmeasured:
    """The drive could not be measured, and why (shown instead of any number)."""

    reason: str
    """str: Why, as the estimate's `disk_note` gives it."""


def _mount_point(path):
    """The mount point holding `path`, symlinks and bind mounts resolved; `None` if unknown."""
    try:
        real = os.path.realpath(path)
        while not os.path.ismount(real):
            parent = os.path.dirname(real)
            if parent == real:
                break
            real = parent
        return real
    except OSError:
        return None


def database_disk(galaxy_conn, mysql_host, database=None):
    """
    The drive holding the MySQL server's data directory, asked of the
    server itself (`SELECT @@datadir`), never the boot drive: the
    directory is resolved to its mount (symlinks, bind mounts) and measured there. A server on this machine is
    measured at that path. A server on another machine is measured only if
    that path is really its data directory seen from here (the database's
    own folder is in it).

    Args:
        galaxy_conn (Connection): Any connection to the server.
        mysql_host (str): Its host, as configured.
        database (str, optional): The schema, to check a path on another
            machine is the same data directory.

    Returns:
        DiskSpace or Unmeasured: What to show; an `Unmeasured` says why
            (and nothing is refused for space then).
    """
    from planetgen.queue.work import _is_local_host

    try:
        datadir = galaxy_conn.execute("SELECT @@datadir AS d").fetchone()["d"]
    except Exception as exc:  # noqa: BLE001
        log.debug(f"Database disk: the server did not report its data directory ({exc}).")
        return Unmeasured("the server did not report its data directory")
    local = _is_local_host(mysql_host)
    visible = local or (bool(database) and os.path.isdir(os.path.join(datadir, database)))
    if visible:
        try:
            usage = shutil.disk_usage(datadir)
            disk = DiskSpace(datadir, usage.total, usage.free, mount=_mount_point(datadir))
            log.debug(f"Database disk: {disk.where()}, {format_bytes(usage.free)} of {format_bytes(usage.total)} free.")
            return disk
        except OSError as exc:
            log.debug(f"Database disk: can't read {datadir} ({exc}).")
    where = "its data directory isn't visible from this machine" if not local else f"can't read {datadir}"
    return Unmeasured(f"the database server's data directory ({datadir}) is not measurable here: {where}")


@dataclass
class Estimate:
    """
    What a bulk run is expected to make and take.

    Attributes:
        sectors (int): Sectors to fill.
        systems (float): Expected star systems.
        stars (float): Expected stars.
        bytes (int): Expected database growth, `SIZE_MARGIN` included.
        seconds (float): Expected wall time with `workers`.
        workers (int): Worker processes.
        disk (DiskSpace or None): The database's disk, when measurable.
        measured (bool): Whether the speed came from this server's own
            stored runs (otherwise defaults).
        sampled (int): How many sectors the figures were worked out from
            when the run is larger than `SAMPLE_ABOVE` (PERF.36), else 0.
        refusal (str or None): Why the run is refused for space (`check_disk`), or `None`.
        disk_note (str or None): Why the disk could not be measured (`check_disk`), when it could not.
    """

    sectors: int = 0
    systems: float = 0.0
    stars: float = 0.0
    bytes: int = 0
    seconds: float = 0.0
    workers: int = 1
    disk: DiskSpace = None
    measured: bool = False
    refusal: str = field(default=None)
    disk_note: str = None
    sampled: int = 0

    def as_dict(self):
        """The estimate as a dict ready for JSON, its one-line `summary` included."""
        return {
            "sectors": self.sectors, "systems": round(self.systems), "stars": round(self.stars),
            "bytes": self.bytes, "seconds": round(self.seconds, 1), "workers": self.workers,
            "measured": self.measured, "sampled": self.sampled, "refused": self.refusal is not None,
            "refusal": self.refusal,
            "disk": None if self.disk is None else {
                "path": self.disk.path, "mount": self.disk.mount, "where": self.disk.where(),
                "total_bytes": self.disk.total_bytes, "free_bytes": self.disk.free_bytes,
            },
            "disk_note": self.disk_note,
            "summary": self.summary(),
        }

    def time_text(self):
        """The time as the summary says it: the figure, and, when the speed was not measured on this server (the
        default per system, PERF.184), the range it lies within and that it is not timed yet (PERF.199)."""
        return time_text(self.seconds, self.measured)

    def summary(self):
        """One line for a person."""
        text = (f"About {format_bytes(self.bytes)} and {self.time_text()} for {self.sectors:,} "
                f"sector{'s' if self.sectors != 1 else ''} (~{round(self.systems):,} star systems, "
                f"~{round(self.stars):,} stars, {self.workers} worker{'s' if self.workers != 1 else ''}"
                f"{f', worked out from {self.sampled:,} sampled sectors' if self.sampled else ''}).")
        if self.disk is not None:
            text += (f" {format_bytes(self.disk.free_bytes)} free of {format_bytes(self.disk.total_bytes)} "
                     f"on {self.disk.where()}.")
        elif self.disk_note:
            text += f" Free space not measured: {self.disk_note}; nothing is refused for space."
        return text


def time_text(seconds, measured=True):
    """A time worked out from the server's recorded speed as one figure, or, from the default speed (PERF.184), as the
    range it lies within with the words "not timed yet" (PERF.199: never "a guess")."""
    if measured or seconds is None:
        return format_duration_seconds(seconds)
    low, high = seconds * UNMEASURED_LOW_FACTOR, seconds * UNMEASURED_HIGH_FACTOR
    return f"{format_duration_seconds(low)} to {format_duration_seconds(high)} (not timed yet on this server)"


UNMEASURED_LOW_FACTOR = 0.4
"""float: The low end, in times the figure, of the range given for a time worked out from `DEFAULT_SECONDS_PER_SYSTEM`
(`time_text`; `UNMEASURED_HIGH_FACTOR` is the high end)."""

UNMEASURED_HIGH_FACTOR = 3.0
"""float: The range, in times the figure, a time worked out from `DEFAULT_SECONDS_PER_SYSTEM` is a guess within (the
same as `queue.roughtime`'s); a speed measured on this server needs none."""

MAX_SYSTEMS_PER_SECTOR = 1e9
"""float: The most systems one sector counts for in an estimate (an
absurd or infinite `--density` fills its cube and stops well short)."""


SAMPLE_ABOVE = 20_000
"""int: A run of more sectors than this is estimated from `SAMPLE_SIZE` of them (PERF.36): resolving every sector
only to add up its expected systems costs more than the figure is worth."""

SAMPLE_SIZE = 200
"""int: How many sectors an estimate over `SAMPLE_ABOVE` sectors is worked out from: spread evenly through the run,
200 land within 1% of the full 7.455 million-system core."""


def sample_positions(count, size=None):
    """
    The places (0-based, ascending) of `size` (`SAMPLE_SIZE`) sectors spread evenly through a run of `count` sectors:
    the middle of each of `size` equal stretches. Every place when `count` is no larger than `size`.
    """
    size = size or SAMPLE_SIZE
    if count <= size:
        return list(range(count))
    return [int((k + 0.5) * count / size) for k in range(size)]


def estimate(sectors, stats, database, workers=1, kind="sector", total=None):
    """
    The size and time `sectors` will take, and whether it's refused.

    Args:
        sectors (iterable): `(density, expected_systems)` per sector to
            fill.
        stats (GenerationStats): The stored speeds and sizes.
        database (str): The galaxy database's name (its size per system).
        workers (int): Worker processes the run will use.
        kind (str): Which speeds to use.
        total (int or None): The size of the run when `sectors` holds only a sample of it
            (`sample_positions`, PERF.36): the figures are scaled up from the sample, and `sampled` says how many it held.

    Returns:
        Estimate: `disk` and `refusal` still unset (`check_disk`).
    """
    result = Estimate(workers=max(1, int(workers or 1)))
    worker_seconds = 0.0
    seen = 0
    stars_ratio = _stars_per_system(stats, kind)
    for density, expected in sectors:
        expected = min(max(float(expected or 0.0), 0.0), MAX_SYSTEMS_PER_SECTOR)
        seen += 1
        result.systems += expected
        worker_seconds += stats.seconds_per_system(kind, density, result.workers) * max(expected, 1.0)
    if total is not None and seen and total != seen:
        scale = total / seen
        result.systems *= scale
        worker_seconds *= scale
        result.sampled = seen
        result.sectors = int(total)
    else:
        result.sectors = seen
    result.stars = result.systems * stars_ratio
    result.bytes = int(math.ceil(round(result.systems * stats.bytes_per_system(database) * (1 + SIZE_MARGIN), 6)))
    result.seconds = worker_seconds / min(result.workers, max(result.sectors, 1))
    result.measured = bool(_sampled(stats.buckets, kind))
    return result


def fingerprint(conn):
    """
    A string that changes whenever a stored speed or size an estimate reads changes (PERF.109): the number of
    buckets of this version and the newest time one was written, then the number of sizes and the newest time
    one was measured. The Generate page's cached estimate (`web/lib/estimatecache.py`) is served only while it
    stays the same.

    Args:
        conn (Connection): An open control database connection.

    Raises:
        Exception: The control schema is not there (older than v6).
    """
    buckets = conn.execute("SELECT COUNT(*) AS n, MAX(updated_at) AS newest FROM generation_stats"
                           " WHERE version_key = ?", (current_version_key(),)).fetchone()
    sizes = conn.execute("SELECT COUNT(*) AS n, MAX(measured_at) AS newest FROM generation_size").fetchone()
    return f"{buckets['n']}@{buckets['newest']}/{sizes['n']}@{sizes['newest']}"


def _stars_per_system(stats, kind):
    """The stars per system the `kind` buckets recorded, averaged by their samples; 1.3 before any is recorded."""
    measured = [b for b in _sampled(stats.buckets, kind) if b.stars_per_system]
    return _sample_weighted(measured, "stars_per_system") if measured else 1.3


def check_disk(result, disk):
    """
    Sets `result.disk` and, when the run would take more than
    `MAX_DISK_SHARE` of the disk or leave less than `MIN_FREE_BYTES`
    free, `result.refusal` (why, and how much it needs).

    Returns:
        str or None: The refusal.
    """
    result.refusal = None
    result.disk_note = None
    if isinstance(disk, Unmeasured):
        result.disk, result.disk_note = None, disk.reason
        return None
    result.disk = disk
    if disk is None:
        return None
    if result.bytes > disk.total_bytes * MAX_DISK_SHARE:
        result.refusal = (
            f"Refused: this would take about {format_bytes(result.bytes)}, more than a quarter of the "
            f"database disk ({format_bytes(disk.total_bytes)} at {disk.where()}). Generate fewer sectors "
            f"(at most about {format_bytes(int(disk.total_bytes * MAX_DISK_SHARE))} worth)."
        )
    elif disk.free_bytes - result.bytes < MIN_FREE_BYTES:
        result.refusal = (
            f"Refused: this would take about {format_bytes(result.bytes)} and leave "
            f"{format_bytes(max(disk.free_bytes - result.bytes, 0))} free on the database disk ({disk.where()}); "
            f"at least {format_bytes(MIN_FREE_BYTES)} must stay free. It needs "
            f"{format_bytes(result.bytes + MIN_FREE_BYTES - disk.free_bytes)} more free space, or fewer sectors."
        )
    return result.refusal


# ---------------------------------------------------------------------
# Stage times (PERF.56)
# ---------------------------------------------------------------------

def stage_history(conn, stage_key=None, limit=200):
    """
    The recorded stage runs of this release, newest first (`generation_stage_runs`): one dict per run with
    `id`, `database_name`, `command`, `stage_key`, `stage_n`, `stage_total`, `label`, `skipped`,
    `skip_reason`, `finished_at`, `seconds`, `workers`, `settings` and `metrics` (both dicts).

    Args:
        conn: A control database connection.
        stage_key (str, optional): Only this stage.
        limit (int): The most rows.
    """
    import json
    where, params = ("WHERE version_key = ?", [current_version_key()])
    if stage_key:
        where += " AND stage_key = ?"
        params.append(stage_key)
    rows = conn.execute(
        f"SELECT id, database_name, command, stage_key, stage_n, stage_total, label, skipped, skip_reason,"
        f" UNIX_TIMESTAMP(finished_at) AS finished_at, seconds, workers, settings, metrics FROM generation_stage_runs {where}"
        f" ORDER BY id DESC LIMIT ?", (*params, int(limit))).fetchall()
    conn.rollback()
    history = []
    for row in rows:
        entry = dict(row)
        entry["skipped"] = bool(entry["skipped"])
        entry["settings"] = json.loads(entry["settings"] or "{}")
        entry["metrics"] = json.loads(entry["metrics"] or "{}")
        history.append(entry)
    return history


def _matching_mean(runs, settings):
    """The mean seconds of `runs` (the exact settings first, else those that match on every setting named in
    both, else all), `None` for no run."""
    if not runs:
        return None
    matching = [run for run in runs if all(run["settings"].get(name) == value
                                           for name, value in settings.items() if name in run["settings"])]
    exact = [run for run in runs if run["settings"] == settings]
    pool = exact or matching or runs
    return sum(run["seconds"] for run in pool) / len(pool)


def stage_seconds(conn, stage_key, settings, limit=50):
    """
    How long a stage is expected to take with `settings` (a dict as
    `generation.stages.stage_settings` makes): the mean seconds of the runs of
    that stage whose settings match on every setting named in both, the most
    specific match first, or the mean over all runs of the stage when none
    matches. A scatter stage (`generation.stages.SCATTER_KEYS`) never recorded
    takes the mean seconds of one scatter operation from the scatter total
    (`SCATTER_KEY`, matched the same way). `None` when neither is recorded.
    Skipped runs are ignored. This is the one reader every estimate and every
    progress bar uses.
    """
    from planetgen.generation import stages

    def usable(key):
        """Of the newest `limit` recorded runs of stage `key` (`stage_history`), those that ran (not skipped) and took time."""
        return [run for run in stage_history(conn, key, limit) if not run["skipped"] and run["seconds"] > 0]

    found = _matching_mean(usable(stage_key), settings)
    if found is None and stage_key in stages.SCATTER_KEYS:
        runs = usable(stages.SCATTER_KEY)
        for run in runs:
            run["seconds"] = run["seconds"] / max(int(run["metrics"].get("operations") or 1), 1)
        found = _matching_mean(runs, settings)
    return found
