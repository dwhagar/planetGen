# tests/rich_galaxy_cache.py

"""
One build of the rich test galaxy for every process and machine that tests the same code (TEST.788)
===================================================================================================

The `rich_galaxy` fixture builds its galaxy by running the real commands, which takes about half an hour, and each test process that uses it builds
it again: on a merge train three files (`test_db_column_round_trip`, `test_db_check_constraints`, `test_cellkey_motion`) do, on three machines, from the
same commit. With `PLANETGEN_RICH_GALAXY_CACHE` set to a folder every machine can reach, the first process to need the galaxy of a given code state builds it
and leaves a dump of its database there; the others load the dump (seconds) and read the same rows. The galaxy is the same galaxy, with the same systems:
nothing is made smaller, and a process without the variable builds as before.

The dump is named by a key over everything that decides what the build makes: every file of the package, the support modules the build runs through, the
list of the datasets it reads, the versions of the database server, Python, numpy and numba. A different commit, or a file changed for a test, is another key and builds its own;
a stale dump can only be found by a key that is the same.
"""

import contextlib
import gzip
import hashlib
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time

ENVIRONMENT_VARIABLE = "PLANETGEN_RICH_GALAXY_CACHE"
"""str: The folder that holds the dumps. Set to a folder every machine can reach, the dumps are shared by them; set but empty, no cache (TEST.807); unset, the folder of this machine (`default_folder`)."""

STALE_DUMP_DAYS = 3
"""float: A dump nobody has loaded for this long belongs to a code state that is gone (the key follows every file of the package, so each commit has its own) and is removed when a new one is kept (TEST.807)."""

LOCK_STALE_SECONDS = 3 * 3600
"""float: A lock older than this belongs to a build that died; the next process takes the build over."""

WAIT_SECONDS = 3 * 3600
"""float: The longest a process waits for another's build before it builds its own, without caching."""

POLL_SECONDS = 15.0

SUPPORT_FILES = ("rich_galaxy_support.py", "bughunt_support.py", "fuzz_support.py", "rich_galaxy_cache.py")
"""tuple: The modules of `tests/` the build runs through, in the key."""


def default_folder():
    """The folder a machine keeps the dumps in when `ENVIRONMENT_VARIABLE` is not set: `planetgen-rich-galaxy` in the machine's temporary folder."""
    return os.path.join(tempfile.gettempdir(), "planetgen-rich-galaxy")


def cache_folder(environ=None):
    """
    The folder the dumps are kept in, or `None` when the cache is switched off. TEST.807: unset, a machine keeps its own (`default_folder`), so the test files of a gate that
    each take the galaxy in a process of their own (a shard to a file, a train gate on one machine) build it once between them instead of once each, which was 38 of the 62 minutes of
    `test_cellkey_motion` on Train 51; a folder every machine reaches shares it between machines; set but empty switches the cache off.
    """
    value = (os.environ if environ is None else environ).get(ENVIRONMENT_VARIABLE)
    if value is None:
        return default_folder()
    return value.strip() or None


def prune(folder, now=time.time):
    """Removes the dumps of `folder` nobody has loaded for `STALE_DUMP_DAYS`, and the lock folders left by a build that died; what it cannot remove it leaves."""
    for name in os.listdir(folder):
        path = os.path.join(folder, name)
        limit = LOCK_STALE_SECONDS if name.endswith(".lock") else STALE_DUMP_DAYS * 86400
        with contextlib.suppress(OSError):
            if name.startswith("rich-") and now() - os.path.getmtime(path) > limit:
                if os.path.isdir(path):
                    os.rmdir(path)
                else:
                    os.remove(path)


MACHINE_VARIABLES = ("MYSQL", "REDIS", "CACHE", "DATA_DIR", "TEST_", "SCREENSHOTS", "WORKERS")
"""tuple: Parts of the names of `PLANETGEN_*` variables that say where a machine's servers and folders are, or where a test puts its screenshots (`PLANETGEN_A11Y_SCREENSHOTS`), or how many workers the run has (`PLANETGEN_WORKERS`: the full suite sets 1, the job that builds the galaxy sets none, and the galaxy is the same), and not what the generator makes; the others (settings the generator reads) are in the key."""

PLACE_ENDINGS = ("_DIR", "_FILE", "_DATABASE")
"""tuple: How the names of the other variables that only say where something is end (`PLANETGEN_LOG_DIR`, `PLANETGEN_MAINTENANCE_FILE`, `PLANETGEN_CONTROL_DATABASE`). The test suite gives every pytest process folders and databases of its own, so with them in the key no two processes
ever had the same key and the cache could not hit (TEST.807)."""


def key_of(config, package_root, tests_root, data_root=None, extra_files=(), environ=None):
    """
    The key of the galaxy a build of this code state makes: a hash of every file under `package_root` (name and bytes, `__pycache__` left out), the files of `SUPPORT_FILES` under
    `tests_root`, the `extra_files` the build reads (a system file, the site's `config.json`) where they exist, the names and sizes of the files under `data_root` (the datasets the generator reads),
    the `PLANETGEN_*` variables that are settings, and the versions of the server of `config`, Python, numpy and numba.
    """
    import numba
    import numpy
    import pymysql

    parts = {}
    listing = []
    digest = hashlib.sha256()
    segment = [hashlib.sha256()]

    def feed(data):
        digest.update(data)
        segment[0].update(data)

    def close_part(name):
        """Ends one part of the key: the digest of what it read alone is kept in `parts` (`last_parts`)."""
        parts[name] = segment[0].hexdigest()
        segment[0] = hashlib.sha256()

    def add_tree(root, names_only=False):
        for folder, folders, files in os.walk(root):
            folders[:] = sorted(name for name in folders if name != "__pycache__")
            for name in sorted(files):
                if name.endswith((".pyc", ".pyo")):
                    continue
                path = os.path.join(folder, name)
                feed(os.path.relpath(path, root).encode() + b"\0")
                if names_only:
                    feed(str(os.path.getsize(path)).encode())
                    listing.append(f"{os.path.relpath(path, root)} {os.path.getsize(path)}")
                else:
                    with open(path, "rb") as handle:
                        feed(hashlib.sha256(handle.read()).digest())

    add_tree(package_root)
    close_part("package")
    for name in SUPPORT_FILES:
        with open(os.path.join(tests_root, name), "rb") as handle:
            feed(name.encode() + hashlib.sha256(handle.read()).digest())
    close_part("support files")
    for path in extra_files:
        if os.path.isfile(path):
            with open(path, "rb") as handle:
                feed(os.path.basename(path).encode() + hashlib.sha256(handle.read()).digest())
    close_part("extra files")
    if data_root and os.path.isdir(data_root):
        add_tree(data_root, names_only=True)
    close_part("datasets")
    parts["datasets named"] = sorted(listing)
    settings = []
    for name, value in sorted((os.environ if environ is None else environ).items()):
        if name.startswith("PLANETGEN_") and not name.endswith(PLACE_ENDINGS) and not any(part in name for part in MACHINE_VARIABLES):
            feed(f"{name}={value}".encode())
            settings.append(f"{name}={value}")
    close_part("settings")
    parts["settings named"] = settings
    connection = pymysql.connect(host=config.host, port=config.port, user=config.user, password=config.password)
    try:
        with connection.cursor() as cursor:
            cursor.execute("SELECT VERSION()")
            server = cursor.fetchone()[0]
    finally:
        connection.close()
    versions = f"{server}|{sys.version}|numpy {numpy.__version__}|numba {numba.__version__}"
    feed(versions.encode())
    parts["versions named"] = versions
    last_parts.clear()
    last_parts.update(parts)
    return digest.hexdigest()[:32]


last_parts = {}
"""dict: The parts of the key `key_of` made last (the digest of each group of what the key reads, and the names of the settings and versions), so that a process that finds no dump can say which part
differs from the dump a build left (`report_miss`): on 12-25 the shards of the full suite found none, and nothing said why."""


def report_miss(folder, key):
    """On a miss, prints to stderr which parts of the key differ from those of each dump of `folder` (`rich-<key>.parts.json`, written beside it by `build_or_load`)."""
    import json

    try:
        names = sorted(os.listdir(folder))
    except OSError:
        return
    print(f"RICH GALAXY: no dump for key {key}; the folder holds {[n for n in names if n.endswith('.sql.gz')]}", file=sys.stderr)
    for name in names:
        if not name.endswith(".parts.json"):
            continue
        try:
            with open(os.path.join(folder, name), encoding="utf-8") as handle:
                other = json.load(handle)
        except (OSError, ValueError):
            continue
        order = list(last_parts) + [part for part in other if part not in last_parts]
        differ = [part for part in order if other.get(part) != last_parts.get(part)]
        print(f"RICH GALAXY: against {name} these parts differ: {differ}", file=sys.stderr)
        for part in differ:
            ours, theirs = last_parts.get(part), other.get(part)
            if isinstance(ours, list) and isinstance(theirs, list):
                print(f"RICH GALAXY:   {part}: only in the dump {sorted(set(theirs) - set(ours))[:20]}, only here {sorted(set(ours) - set(theirs))[:20]}", file=sys.stderr)
            elif not part.endswith(" named") or True:
                print(f"RICH GALAXY:   {part}: dump {theirs!r}  here {ours!r}"[:600], file=sys.stderr)


def _client_arguments(config):
    return [f"--host={config.host}", f"--port={config.port}", f"--user={config.user}", "--protocol=TCP"]


def _client_environment(config):
    return dict(os.environ, MYSQL_PWD=config.password or "")


_NEGATIVE_ZERO = re.compile(rb"'(?:[^'\\]|\\.)*'|(?<=[(,])-0(?=[,)])", re.S)
"""re.Pattern: A quoted string (left alone) or a bare `-0` between the separators of a row of an INSERT."""


def keep_negative_zero(line):
    """
    One line of a dump with every `-0` value of an INSERT written `-0e0`. `mysqldump` writes a DOUBLE or FLOAT of minus zero as `-0`, which loading reads as the integer 0 negated, plus zero; as `-0e0` it is
    a number with an exponent, a double, and loading keeps the sign, so the loaded rows are the built ones to the last bit.
    """
    if not line.startswith(b"INSERT INTO"):
        return line
    return _NEGATIVE_ZERO.sub(lambda found: found.group(0) if found.group(0).startswith(b"'") else b"-0e0", line)


def dump(config, path):
    """Writes the database of `config` as gzipped SQL (tables, rows, triggers, routines) to `path`, through a temporary file renamed at the end so that a reader never sees half a dump."""
    temporary = f"{path}.part{os.getpid()}"
    try:
        with gzip.open(temporary, "wb", compresslevel=3) as target:
            process = subprocess.Popen(["mysqldump", *_client_arguments(config), "--single-transaction", "--routines", "--triggers", "--no-tablespaces",
                                        "--skip-comments", "--hex-blob", "--default-character-set=utf8mb4", "--max-allowed-packet=512M", config.database],
                                       stdout=subprocess.PIPE, env=_client_environment(config))
            for line in process.stdout:
                target.write(keep_negative_zero(line))
            if process.wait() != 0:
                raise RuntimeError(f"mysqldump of {config.database} failed ({process.returncode})")
        os.replace(temporary, path)
    finally:
        if os.path.exists(temporary):
            os.remove(temporary)


def load(config, path):
    """Loads the dump at `path` into the (empty) database of `config`."""
    process = subprocess.Popen(["mysql", *_client_arguments(config), "--default-character-set=utf8mb4", "--max-allowed-packet=512M", config.database],
                               stdin=subprocess.PIPE, env=_client_environment(config))
    with gzip.open(path, "rb") as source:
        try:
            shutil.copyfileobj(source, process.stdin, 1 << 20)
        finally:
            process.stdin.close()
    if process.wait() != 0:
        raise RuntimeError(f"loading {path} into {config.database} failed ({process.returncode})")


@contextlib.contextmanager
def _lock(folder, key, sleep=time.sleep, now=time.time):
    """Takes the build of `key`: `True` when this process holds it (a folder made by `mkdir`, which one process can make), `False` when another does."""
    path = os.path.join(folder, f"rich-{key}.lock")
    try:
        os.mkdir(path)
    except FileExistsError:
        try:
            if now() - os.path.getmtime(path) > LOCK_STALE_SECONDS:
                os.rmdir(path)               # a build that died: take it over
                os.mkdir(path)
            else:
                yield False
                return
        except (FileNotFoundError, FileExistsError):
            yield False
            return
    try:
        yield True
    finally:
        with contextlib.suppress(OSError):
            os.rmdir(path)


def _keep_parts(folder, key):
    """Writes the parts of the key beside its dump, for `report_miss`."""
    import json

    with contextlib.suppress(OSError):
        with open(os.path.join(folder, f"rich-{key}.parts.json"), "w", encoding="utf-8") as handle:
            json.dump(last_parts, handle, indent=1, sort_keys=True)


def build_or_load(config, build, folder, key, sleep=time.sleep, now=time.time, wait_seconds=None):
    """
    Fills the empty database of `config` with the galaxy of `key`: loads the dump in `folder` when there is one; otherwise the process that takes the lock calls `build()` and leaves a dump
    for the others, and the others wait for it (up to `wait_seconds`, then they build without caching). Returns `"loaded"`, `"built and kept"` or `"built"`.
    """
    os.makedirs(folder, exist_ok=True)
    path = os.path.join(folder, f"rich-{key}.sql.gz")
    if not os.path.exists(path):
        report_miss(folder, key)
    deadline = now() + (WAIT_SECONDS if wait_seconds is None else wait_seconds)
    while True:
        if os.path.exists(path):
            load(config, path)
            with contextlib.suppress(OSError):
                os.utime(path)          # a dump in use is not stale
            return "loaded"
        with _lock(folder, key, sleep, now) as mine:
            if mine:
                if os.path.exists(path):          # another process finished between the look and the lock
                    load(config, path)
                    return "loaded"
                build()
                dump(config, path)
                _keep_parts(folder, key)
                prune(folder, now)
                return "built and kept"
        if now() > deadline:
            build()
            return "built"
        sleep(POLL_SECONDS)
