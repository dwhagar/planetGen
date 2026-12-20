# planetgen/util/logpaths.py

"""
Where planetGen's logs go (the stdlib-only part of the configuration)
=====================================================================

The debug switch and the two log locations, read straight from
`config.json` (or the environment) with the standard library alone. They
live apart from `planetgen.util.settings`, which holds every other option
as one validated Pydantic model, because `examples/apache/
log-locations.py` runs as root under the system's `python3 -I`, before any
virtual environment exists, and loads this file by its path: it can't
import Pydantic. These options are the settings model's `x-editable:
false` ones (file-only, restart to apply), so reading them here and
nowhere else never disagrees with the settings model; `settings.py` takes its
defaults for them from the constants below, and a test fails if the two
drift.

Precedence: the matching `PLANETGEN_*` environment variable, then
`config.json`, then the default.
"""

import importlib.util
import json
import os
import stat
import sys

# This file is src/planetgen/util/logpaths.py: four levels up is the repo
# root.
PROJECT_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

CONFIG_PATH = os.environ.get("PLANETGEN_CONFIG_FILE") or os.path.join(PROJECT_ROOT, "config.json")
"""str: Absolute path to the real config file, at the repo root -- a
sibling of `html/`, `db/`, and `src/`, deliberately outside `html/`'s
Apache `DocumentRoot`. See `docs/reference/config.md` for why the location
matters. `PLANETGEN_CONFIG_FILE` names another file (TEST.919: the test
suite points it at an empty one, so a program a test starts reads no site's
settings either); an install does not set it."""

DEFAULT_LOG_FILE = "/var/log/planetgen.log"
"""str: The debug log when `log_file` and `PLANETGEN_LOG_FILE` are unset."""

DEFAULT_LOG_ROTATION = "auto"
"""str: `log_rotation`'s default."""

DEFAULTS = {"log_file": DEFAULT_LOG_FILE, "log_dir": "", "log_rotation": DEFAULT_LOG_ROTATION}
"""dict: Each log option's default, for a tool that reports where a value
came from (`examples/apache/log-locations.py`)."""

LOG_ROTATION_MODES = ("auto", "system", "app")
"""tuple: What `log_rotation` accepts."""


def read_config_file(path=None):
    """
    `config.json` as a dict (empty when the file doesn't exist).

    Raises:
        ValueError: The file isn't valid JSON, or isn't a JSON object.
    """
    path = path or CONFIG_PATH
    if not os.path.isfile(path):
        return {}
    with open(path, "r", encoding="utf-8") as f:
        config = json.load(f)
    if not isinstance(config, dict):
        # Same failure mode as malformed JSON (json.JSONDecodeError is a
        # ValueError), with a message that says what's actually wrong.
        raise ValueError(f"{path} must contain a JSON object, not {type(config).__name__}")
    return config


_FALSE_STRINGS = ("", "0", "false", "no", "off")


def debug_enabled(config=None):
    """
    Whether this deployment's debug mode is on: the `PLANETGEN_DEBUG`
    environment variable when set (`0`/`false`/`no`/`off`/empty mean off,
    anything else on), else `config.json`'s `"debug"`, which defaults to
    off when missing (a string there is read the same way as the variable). Debug mode turns on the verbose debug log (see
    `planetgen.util.log`) and the web interface's traceback-in-page 500
    responses.

    Args:
        config (dict, optional): An already-loaded `read_config_file()` result,
            to skip re-reading the file.

    Returns:
        bool
    """
    env = os.environ.get("PLANETGEN_DEBUG")
    if env is not None:
        return env.strip().lower() not in _FALSE_STRINGS
    if config is None:
        config = read_config_file()
    value = config.get("debug")
    if isinstance(value, str):
        # "false"/"0"/"off"/"no" in config.json mean off, exactly as they
        # do for PLANETGEN_DEBUG -- bool("false") would be True.
        return value.strip().lower() not in _FALSE_STRINGS
    return bool(value)


def debug_areas(config=None):
    """
    The areas debug output is limited to (`planetgen.util.log.parse_areas`): `PLANETGEN_DEBUG_AREAS` when set, else
    `config.json`'s `"debug_areas"`, else empty, which is every area. Debug mode writes everything unless this
    narrows it.

    Raises:
        TypeError: `"debug_areas"` is not text.
    """
    env = os.environ.get("PLANETGEN_DEBUG_AREAS")
    if env is not None:
        return env
    if config is None:
        config = read_config_file()
    value = config.get("debug_areas")
    if value is not None and not isinstance(value, str):
        raise TypeError(f'"debug_areas" must be a string, not {type(value).__name__}')
    return value or ""


def log_file_path(config=None):
    """
    Where the debug log goes: `PLANETGEN_LOG_FILE` when set, else
    `config.json`'s `"log_file"`, else `/var/log/planetgen.log`.

    Args:
        config (dict, optional): An already-loaded `read_config_file()` result.

    Returns:
        str
    """
    env = os.environ.get("PLANETGEN_LOG_FILE")
    if env:
        return env
    if config is None:
        config = read_config_file()
    return config.get("log_file") or DEFAULT_LOG_FILE


ACTIVITY_LOG_NAME = "planetgen.log"
"""str: The activity log's file name inside `log_dir_path()`."""

SYSTEM_ROTATION_FILES = ("/etc/logrotate.d/planetgen-log", "/etc/newsyslog.d/planetgen-log.conf")
"""tuple: The rotation configs `examples/apache/setup-debug-log.sh`
installs for the activity log (Linux, macOS). While one exists, `"auto"`
rotation leaves the file to the system tool."""


def default_log_dir(platform=None):
    """
    The platform's standard folder for the activity log: `/var/log/
    planetgen` on Linux (and other Unix systems) and `/Library/Logs/planetgen`
    on macOS.

    Args:
        platform (str, optional): A `sys.platform` value (default this
            one's).
    """
    platform = platform or sys.platform
    if platform == "darwin":
        return "/Library/Logs/planetgen"
    return "/var/log/planetgen"


def log_dir_path(config=None):
    """
    The activity log's folder: `PLANETGEN_LOG_DIR` when set, else
    `config.json`'s `"log_dir"`, else `default_log_dir()`.
    """
    env = os.environ.get("PLANETGEN_LOG_DIR")
    if env:
        return env
    if config is None:
        config = read_config_file()
    value = config.get("log_dir")
    if value and not isinstance(value, str):
        raise TypeError(f'"log_dir" must be a string, not {type(value).__name__}')
    return value or default_log_dir()


ROOTPATHS = os.path.join(PROJECT_ROOT, "examples", "apache", "rootpaths.py")
"""str: The rule for which paths from config.json root's scripts may use (SEC.44); `refused` holds the program's own logs to it."""

_LOG_PATH_ENV = {"log_file": "PLANETGEN_LOG_FILE", "log_dir": "PLANETGEN_LOG_DIR"}
"""dict: The environment variable that, when set, places what each log setting places (the operator's choice, never checked)."""

_rootpaths = None


def _load_rootpaths():
    """`rootpaths.py`, loaded by its path the way `deploy-paths.py` and `log-locations.py` load it (it is not in the package)."""
    global _rootpaths
    if _rootpaths is None:
        spec = importlib.util.spec_from_file_location("planetgen_rootpaths", ROOTPATHS)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        _rootpaths = module
    return _rootpaths


def _config_as_it_is():
    """`(stat, config)` of `config.json` read through one descriptor, so who owns the file and what it says come from the same
    file; `(None, {})` when there is none. Never waits on a pipe left where the file should be."""
    try:
        fd = os.open(CONFIG_PATH, os.O_RDONLY | os.O_NONBLOCK | getattr(os, "O_CLOEXEC", 0))
    except FileNotFoundError:
        return None, {}
    with os.fdopen(fd, "r", encoding="utf-8") as handle:
        info = os.fstat(fd)
        if not stat.S_ISREG(info.st_mode):
            raise ValueError(f"{CONFIG_PATH} is not a regular file")
        config = json.load(handle)
    return info, config if isinstance(config, dict) else {}


def refused(label, config=None):
    """
    Why this process must not write the logs that `label` places where `config.json` puts them (`"log_file"`: the debug log;
    `"log_dir"`: the folder of the activity log, the job logs, `error.log` and `unit-debug`), or `None` when it may (SEC.64).

    `config.json` is the web server's user's file (the Settings page rewrites it, SEC.44), so a log path in it is that user's
    choice. A process may write where it says when the file is its own user's (and not everyone's to change), or root's and
    no one else's to change. Any other process, above all root's commands (update.sh runs several), writes there only where
    root's own scripts would: the path must pass `rootpaths.check` (`examples/apache/rootpaths.py`), judged against the
    file's owner and group, so it is never `/root/.bashrc` or another file of root's or someone else's, whatever the web
    user wrote. A path from the environment, or the default, is not asked about.

    `config` is the caller's own read of the file, the one its path comes from: the file is read again here through one
    descriptor, and a value that changed between the two reads is refused, so the path judged is the path used. A path
    that cannot be judged is refused too. Saying so is the caller's (`planetgen.util.log.log_path_refused`).
    """
    if os.environ.get(_LOG_PATH_ENV[label]):
        return None
    try:
        info, fresh = _config_as_it_is()
    except (OSError, ValueError, RecursionError) as exc:
        if config is not None and not config.get(label):
            return None
        return f"{label}: config.json could not be read to see whose file it is ({exc})"
    value = fresh.get(label) if config is None else config.get(label)
    if not value:
        return None
    if fresh.get(label) != value:
        return f"{label}: config.json changed while it was read, so its {value!r} is not used"
    mine = info.st_uid == os.geteuid() != 0 and not info.st_mode & 0o002
    roots = info.st_uid == 0 and not info.st_mode & 0o022
    if mine or roots:
        return None
    try:
        rootpaths = _load_rootpaths()
        try:
            rootpaths.check(os.path.abspath(value) if isinstance(value, str) else value, label, info.st_uid or None,
                            info.st_gid, extra_parents=(os.path.realpath(PROJECT_ROOT), PROJECT_ROOT))
        except rootpaths.UnsafePath as exc:
            return str(exc)
    except (OSError, ImportError, SyntaxError, ValueError, TypeError) as exc:     # no rule to judge it by: not used either
        return f"{label}: {value!r} could not be checked ({type(exc).__name__}: {exc})"
    return None


def activity_log_path(config=None):
    """
    The activity log file: `planetgen.log` in `log_dir_path()`, or
    `planetgen-activity.log` there when that would be the very file the
    debug log uses (`log_file_path()`), so the two never share a file.
    """
    if config is None:
        config = read_config_file()
    folder = os.path.abspath(log_dir_path(config))
    path = os.path.join(folder, ACTIVITY_LOG_NAME)
    if os.path.normcase(path) == os.path.normcase(os.path.abspath(log_file_path(config))):
        path = os.path.join(folder, "planetgen-activity.log")
    return path


WARMUP_LOG_NAME = "warmup.log"
"""str: The warm-up log's file name inside `log_dir_path()` (OPS.96)."""

TILES_LOG_NAME = "tiles.log"
"""str: The whole-map build's log, `planetgen tiles` (the nightly run), inside `log_dir_path()` (OPS.101)."""

ORBITS_LOG_NAME = "orbits.log"
"""str: The orbit update's log, `planetgen orbits` (the nightly run), inside `log_dir_path()` (OPS.101)."""

UPDATE_LOG_NAME = "update.log"
"""str: Every line `update.sh` prints, appended, inside `log_dir_path()` (OPS.101)."""

ERROR_LOG_NAME = "error.log"
"""str: The one log every error and crash is also written to, inside `log_dir_path()` (OPS.116), whatever raised it."""

JOB_LOG_NAMES = (WARMUP_LOG_NAME, TILES_LOG_NAME, ORBITS_LOG_NAME, UPDATE_LOG_NAME, ERROR_LOG_NAME)
"""tuple[str, ...]: The named logs of the folder (the long jobs', and `error.log`); each is a `*.log`, so the folder's one rotation rule covers it."""


def job_log_path(name, config=None):
    """
    The log of a long job: `name` (one of `JOB_LOG_NAMES`) in `log_dir_path()`, next to the activity log (OPS.96, OPS.101). Every run of the
    job appends to it, bracketed by a start and an end line; the logrotate rule of the folder (`*.log`) rotates it with the others.
    """
    if name not in JOB_LOG_NAMES:
        raise ValueError(f"no job log {name!r}; the job logs are {', '.join(JOB_LOG_NAMES)}")
    if config is None:
        config = read_config_file()
    return os.path.join(os.path.abspath(log_dir_path(config)), name)


def error_log_path(config=None):
    """The error log, `error.log` (`job_log_path`, OPS.116)."""
    return job_log_path(ERROR_LOG_NAME, config)


def warmup_log_path(config=None):
    """The warm-up log, `warmup.log` (`job_log_path`, OPS.96)."""
    return job_log_path(WARMUP_LOG_NAME, config)


def main(argv=None):
    """`python -m planetgen.util.logpaths update.log` prints the path of a job log, for the shell scripts (`update.sh` appends to `update.log`)."""
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 1 or argv[0] not in JOB_LOG_NAMES:
        raise SystemExit(f"usage: python -m planetgen.util.logpaths {{{'|'.join(JOB_LOG_NAMES)}}}")
    print(job_log_path(argv[0]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())


def log_rotation_mode(config=None):
    """
    How the activity log is rotated: `"system"` (logrotate or newsyslog
    moves the file; the program reopens it) or `"app"` (the program
    rotates it itself). `config.json`'s `"log_rotation"` picks one;
    `"auto"` (the default) means `"system"` where one of
    `SYSTEM_ROTATION_FILES` exists, else `"app"`.
    """
    if config is None:
        config = read_config_file()
    value = config.get("log_rotation")
    value = value.strip().lower() if isinstance(value, str) else "auto"
    if value in ("system", "app"):
        return value
    return "system" if any(os.path.exists(p) for p in SYSTEM_ROTATION_FILES) else "app"
