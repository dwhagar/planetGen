# planetgen/api/admin.py

"""
Admin-only endpoints behind the admin Stats page (`web/admin_pages.py`,
`/admin/stats`), all under `/api/admin`: server health and statistics about
one content database (`/stats`, `/duplicate-names`), the newest refused
sign-ins and the lockouts in force, with the route that lifts one
(`/login-failures`, `/lockouts`, `/lockouts/lift`), the recorded generation
rates and their reset (`/generation-stats`, `/generation-stats/reset`) and
the galaxy's naming key, read and changed (`/naming-key`). Every one requires
a logged-in admin past the forced credential change
(`require_admin(fresh=True)`), since table sizes and server details aren't
for public visitors. The routes about one database (`/stats`,
`/duplicate-names`, `/naming-key` and the object timings of
`/generation-stats`) take the same `?db=` every read route in `routes.py`
does.

The queries themselves live in `planetgen.db.stats` (one database's
figures), `planetgen.generation.stats` (the generation rates and the drive
the database is on), `planetgen.admin.auth` and `planetgen.admin.throttle`
(refused sign-ins and lockouts) and `planetgen.names.naming_key`.
"""

import os
import platform
import secrets
import sys
import time

import pymysql
from flask import Blueprint, current_app, g, jsonify, request

from planetgen.db import stats as adminStats
from planetgen.db import store as _db
from planetgen.admin import auth, throttle
from planetgen.generation import stats as generationStats
from planetgen.api import naming
from planetgen.names import naming_key
from planetgen.util import generator_epoch
from planetgen.util import log
from planetgen.web.lib import xfetch
from planetgen._version import __version__

from .authz import audit, require_admin
from .common import ApiError, get_control_db, iso_utc, require_json_body
from .loginguard import account_name, with_store
from .version import API_VERSION
from .schemas import LockoutLift, NamingKeyChange, parse_body
from .routes import _paginate, _resolve_requested_db_config, get_db

bp = Blueprint("admin", __name__, url_prefix="/api/admin")
"""flask.Blueprint: This module's routes, under `/api/admin` (registered by `planetgen/web/app.py`'s `create_app`).
`backups.py` adds its own routes under the same prefix."""

_STARTED_AT = time.time()
"""float: When this API process imported this module -- close enough to
process start for an uptime figure."""


def _memory_info():
    """Total/available memory from `/proc/meminfo`, in bytes, or `None` on
    a system without it."""
    try:
        with open("/proc/meminfo", encoding="ascii") as handle:
            fields = dict(line.split(":", 1) for line in handle if ":" in line)
        total_kb = int(fields["MemTotal"].split()[0])
        available_kb = int(fields["MemAvailable"].split()[0])
    except (OSError, KeyError, ValueError):
        return None
    return {"total_bytes": total_kb * 1024, "available_bytes": available_kb * 1024}


def _libraries_dir():
    """Where this process imports Flask from: apt's
    /usr/lib/python3/dist-packages, or /usr/local/.../dist-packages when
    pip installed it. Shows which libraries mod_wsgi really uses."""
    flask = sys.modules.get("flask")
    path = getattr(flask, "__file__", None)
    return os.path.dirname(os.path.dirname(path)) if path else None


def _api_process_info():
    """The `api` part of `GET /api/admin/stats`, about this process: the release and the API version, the Python
    version and prefix, where its libraries are imported from (`_libraries_dir`), its pid, its uptime in whole seconds
    since `_STARTED_AT`, the machine's load averages (`None` on a system that has none) and its memory (`_memory_info`)."""
    try:
        load = os.getloadavg()
    except (AttributeError, OSError):
        load = None
    return {
        "version": __version__,
        "api_version": API_VERSION,
        "python_version": platform.python_version(),
        "python_prefix": sys.prefix,
        "libraries_dir": _libraries_dir(),
        "pid": os.getpid(),
        "uptime_seconds": int(time.time() - _STARTED_AT),
        "load_average": list(load) if load is not None else None,
        "memory": _memory_info(),
    }


def _redis_health():
    """Redis's health for the stats page (`redishealth.redis_info`, ADM.54); never raises."""
    from planetgen.queue import redishealth

    try:
        return redishealth.redis_info()
    except Exception as exc:  # noqa: BLE001 -- the page still shows without it
        log.swallowed("api/admin", "_redis_health", exc)
        return {"url": None, "answering": False, "error": str(exc) or type(exc).__name__}


def _database_disk(conn, config):
    """The drive holding the database's data directory (never the boot drive, unless the data is there),
    for the stats page: `{"measured", "path", "mount", "where", "total_bytes", "free_bytes", "source", "note"}`.
    `where` is the drive and the path measured in words (`DiskSpace.where`). A drive that could not be measured
    answers `measured: false`, every figure `None` and the reason in `note`."""
    disk = generationStats.database_disk(conn, config.host, config.database)
    if isinstance(disk, generationStats.DiskSpace):
        return {"measured": True, "path": disk.path, "mount": disk.mount, "where": disk.where(),
                "total_bytes": disk.total_bytes, "free_bytes": disk.free_bytes, "source": disk.source, "note": None}
    return {"measured": False, "path": None, "mount": None, "where": None, "total_bytes": None,
            "free_bytes": None, "source": None, "note": disk.reason}


DATABASE_FIGURES_SECONDS = 30
"""int: How long the Stats page's figures about one database are kept when they were slow to make."""

_DATABASE_FIGURES = xfetch.AgedCache(DATABASE_FIGURES_SECONDS)
"""AgedCache: `_database_figures` per database name (PERF.110): kept only when the counts took half a second or
more (a big galaxy), and then made again by one request just before they go stale, so a burst of admins does
not all wait for them."""


def _database_figures(conn, config, db_name):
    """The `database` part of `GET /api/admin/stats` for a database that can be reached."""
    version = adminStats.schema_version(conn)
    tables = adminStats.table_stats(conn)
    return {
        "name": db_name,
        "reachable": True,
        "schema_version": version,
        "schema_expected": _db.SCHEMA_VERSION,
        "schema_current": version == _db.SCHEMA_VERSION,
        "generator_version": generator_epoch.generator_epoch(),
        "size_bytes": sum(t["data_bytes"] + t["index_bytes"] for t in tables),
        "disk": _database_disk(conn, config),
        "counts": adminStats.exact_counts(conn),
        "bright_stars": adminStats.bright_star_counts(conn),
        "sector_stats": adminStats.density_stats(conn),
        "tables": tables,
        "timestamps": adminStats.timestamp_stats(conn),
        "name_collisions": adminStats.name_collision_summary(conn),
    }


@bp.route("/stats")
@require_admin(fresh=True)
def stats():
    """
    `GET /api/admin/stats[?db=]` -- health of the API process and the
    MySQL server, plus statistics about the selected database: size and
    estimated rows per table, exact sector/system counts, bright-star
    placed/filled counts (`adminStats.bright_star_counts`), the per-sector
    density stats (`adminStats.density_stats`, PERF.11), schema version,
    newest/last-modified row times, and how many names the uniqueness
    rules had to decorate (the list itself is `/api/admin/duplicate-names`).

    `redis` is Redis's health (`queue.redishealth.redis_info`, ADM.54).

    A database that can't be reached still returns 200 with
    `database.reachable: false`, so the admin page can show what's wrong
    instead of an error page.
    """
    started = time.perf_counter()
    config = _resolve_requested_db_config()
    db_name = config.database
    body = {"api": _api_process_info(), "mysql": None, "database": {"name": db_name, "reachable": False},
            "redis": _redis_health()}

    try:
        conn = get_db()
        conn.execute("SELECT 1")
    except Exception as exc:
        log.swallowed("api/admin", "stats", exc)
        body["database"]["detail"] = str(exc)
        return jsonify(body)

    body["mysql"] = adminStats.server_info(conn)
    body["database"] = _DATABASE_FIGURES.get_or_build(db_name, lambda: _database_figures(conn, config, db_name))
    body["query_ms"] = round((time.perf_counter() - started) * 1000, 1)
    return jsonify(body)


LOGIN_FAILURES_DEFAULT_LIMIT = 20
"""int: How many refused sign-ins `GET /api/admin/login-failures` returns when no `limit` is given."""
LOGIN_FAILURES_MAX_LIMIT = 200
"""int: The largest `limit` that route accepts; a larger one is a 400."""


@bp.route("/login-failures")
@require_admin(fresh=True)
def login_failures():
    """
    `GET /api/admin/login-failures[?limit=]` -- the newest refused sign-ins
    (wrong username or password, a locked login, a wrong current password
    on change-credentials), newest first: `{"items": [{"action",
    "username", "ip", "created_at"}]}`. `limit` defaults to 20, at most
    200. Kept for `auth.LOGIN_FAILURE_RETENTION_DAYS` days.
    """
    raw = request.args.get("limit")
    limit = LOGIN_FAILURES_DEFAULT_LIMIT
    if raw not in (None, ""):
        try:
            limit = int(raw)
        except ValueError:
            raise ApiError("'limit' must be an integer")
        if not 1 <= limit <= LOGIN_FAILURES_MAX_LIMIT:
            raise ApiError(f"'limit' must be between 1 and {LOGIN_FAILURES_MAX_LIMIT}")
    rows = auth.recent_login_failures(get_control_db(), limit=limit)
    return jsonify({"items": [{
        **row,
        "created_at": iso_utc(row["created_at"]),
    } for row in rows]})


def _proxy_warning(locked, failures):
    """
    Whether the site looks like it sits behind a reverse proxy whose
    address isn't unwrapped (`proxy_fix.x_for` is 0): a private address is
    locked, or most recent failed sign-ins share one private or loopback
    address. Then every visitor shares that address, and a lockout of it
    would shut everyone out (SEC.1).
    """
    if (current_app.config.get("PROXY_FIX") or {}).get("x_for"):
        return False
    if any(row["scope"] == throttle.SCOPE_IP and throttle.is_private_address(row["subject"])
           for row in locked):
        return True
    addresses = [row["ip"] for row in failures if row["ip"]]
    if len(addresses) < 10:
        return False
    top = max(set(addresses), key=addresses.count)
    shared = throttle.is_private_address(top) or top in ("127.0.0.1", "::1")
    return shared and addresses.count(top) >= 0.9 * len(addresses)


@bp.route("/generation-stats")
@require_admin(fresh=True)
def generation_stats():
    """
    `GET /api/admin/generation-stats` -- how fast this server generates
    and how big a galaxy gets (PERF.10, `planetgen/generation/stats.py`):
    `{"buckets": [{"kind", "workers", "bucket", "density_low", "density_high",
    "samples", "seconds_per_task", "seconds_per_system",
    "systems_per_task", "stars_per_system", "max_density"}], "stages": the
    last 100 stage runs (PERF.56: `stage_key`, `label`, `skipped`,
    `skip_reason`, `seconds`, `settings`, `metrics`, `finished_at` ...), "sizes":
    {database: {"bytes_per_system", "systems", "total_bytes"}},
    "object_types": [{"kind", "objects", "total_seconds", "mean_seconds", "fastest_seconds", "slowest_seconds"}] (PERF.92, PERF.196),
    the kind that took the most time first,
    "available": bool}`. `available` is false (and both empty) when the
    control schema is older than v6.
    """
    stats = generationStats.GenerationStats()
    stages = []
    try:
        stats.read(get_control_db())
        available = True
    except Exception as exc:  # noqa: BLE001 -- update.sh not run yet
        log.swallowed("api/admin", "generation_stats", exc)
        available = False
    if available:
        try:
            stages = generationStats.stage_history(get_control_db(), limit=100)
        except Exception as exc:  # noqa: BLE001 -- the control schema is older than v14
            log.swallowed("api/admin", "generation_stats", exc)
            stages = []
    return jsonify({"buckets": stats.rows(), "sizes": stats.sizes, "available": available, "stages": stages,
                    "object_types": _object_type_means()})


def _object_type_means():
    """What each kind of object cost over every saved run (`object_timing.kind_summaries`, PERF.92), or `[]` when the
    galaxy database has none yet (before `update.sh` brings it to v85)."""
    from planetgen.generation import object_timing

    try:
        return object_timing.kind_summaries(get_db())
    except Exception as exc:  # noqa: BLE001 -- an older galaxy schema, or nothing generated yet
        log.swallowed("api/admin", "_object_type_means", exc)
        return []


@bp.route("/generation-stats/reset", methods=["POST"])
@require_admin(fresh=True)
def reset_generation_stats():
    """
    `POST /api/admin/generation-stats/reset` -- deletes every recorded
    generation rate (PERF.32); the next run records afresh and estimates
    from defaults until it has. Returns `{"deleted": n}`. Written to the
    audit and activity logs as `generation_stats.reset`.
    """
    deleted = generationStats.GenerationStats().reset(get_control_db())
    audit("generation_stats.reset", target="generation_stats", detail=f"deleted={deleted}")
    return jsonify({"deleted": deleted})


def _naming_view(database, stored):
    """The answer of both naming-key routes: `stored` is `naming_key.get`'s row for `database` (`None` before the galaxy
    is planned, when every stored field answers `null`), the two times as ISO text, plus the codec version this build
    writes (`current_codec_version`)."""
    stored = stored or {}
    return {
        "database": database, "key": stored.get("key"), "codec_version": stored.get("codec_version"),
        "current_codec_version": naming_key.CODEC_VERSION,
        "drawn_at": stored["drawn_at"].isoformat() if stored.get("drawn_at") else None,
        "changed_at": stored["changed_at"].isoformat() if stored.get("changed_at") else None,
        "changed_by": stored.get("changed_by"),
    }


@bp.route("/naming-key", methods=["GET"])
@require_admin(fresh=True)
def naming_key_get():
    """
    `GET /api/admin/naming-key` -- the galaxy's naming key (GEN.70,
    `planetgen/names/naming_key.py`): `{"database", "key", "codec_version",
    "current_codec_version", "drawn_at", "changed_at", "changed_by"}`.
    `key` is `null` before the galaxy is planned.
    """
    database = _resolve_requested_db_config().database
    return jsonify(_naming_view(database, naming_key.get(get_control_db(), database)))


@bp.route("/naming-key", methods=["POST"])
@require_admin(fresh=True)
def naming_key_set():
    """
    `POST /api/admin/naming-key` `{"key": "0123ABCD"}` sets the naming key
    (8 hex digits), or `{"draw": true}` draws a fresh random one. Every
    object the phoneme codec names takes a new name at once; no row is
    rewritten. 409 before the galaxy is planned. Written to the audit log as
    `naming-key.change`.
    """
    body = parse_body(NamingKeyChange, require_json_body())
    database = _resolve_requested_db_config().database
    key = secrets.token_hex(naming_key.KEY_DIGITS // 2).upper() if body.draw else body.key
    conn = get_control_db()
    try:
        naming_key.change(conn, database, key, g.admin_user["username"])
    except LookupError as exc:
        raise ApiError(str(exc), status_code=409) from exc
    naming.forget(database)
    g.naming_key = key
    audit("naming-key.change", target=database, detail=f"key={key}")
    return jsonify(_naming_view(database, naming_key.get(conn, database)))


@bp.route("/lockouts")
@require_admin(fresh=True)
def lockouts():
    """
    `GET /api/admin/lockouts` -- every address and username locked right
    now (SEC.1, SEC.21): `{"items": [{"scope", "subject", "retry_after",
    "locked_until", "level"}], "proxy_warning": bool}`. `scope` is `ip`
    (an IPv6 subject is a /64) or `user` (case-folded). `proxy_warning`
    says the site seems to be behind a reverse proxy without `proxy_fix`.
    """
    rows = with_store(throttle.locked_subjects)
    failures = auth.recent_login_failures(get_control_db(), limit=50)
    return jsonify({
        "items": [{
            "scope": row["scope"],
            "subject": row["subject"],
            "retry_after": row["retry_after"],
            "locked_until": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(row["locked_until"])),
            "level": row["level"],
        } for row in rows],
        "proxy_warning": _proxy_warning(rows, failures),
    })


@bp.route("/lockouts/lift", methods=["POST"])
@require_admin(fresh=True)
def lift_lockout():
    """
    `POST /api/admin/lockouts/lift` `{"scope": "ip"|"user", "subject": str}`
    lifts one lockout and forgets its count (an address's doubling level
    too); `{"all": true}` lifts every one. Returns `{"lifted": n}`.
    A username is lifted by any spelling that reaches its account, as it
    is counted (`loginguard.account_name`, SEC.58). Written to the audit
    and activity logs as `lockout.lift`.
    """
    body = parse_body(LockoutLift, require_json_body())
    if body.all is True:
        lifted = with_store(lambda store: store.lift())
        audit("lockout.lift", target="all", detail=f"lifted={lifted}")
        return jsonify({"lifted": lifted})
    scope, subject = body.scope, body.subject.strip()
    if scope == throttle.SCOPE_USER:
        subject = throttle.normalize_username(account_name(subject))
    lifted = with_store(lambda store: store.lift(scope, subject))
    audit("lockout.lift", target=f"{scope}:{subject}", detail=f"lifted={lifted}")
    return jsonify({"lifted": lifted})


@bp.route("/duplicate-names")
@require_admin(fresh=True)
def duplicate_names():
    """
    `GET /api/admin/duplicate-names[?db=&limit=&offset=]` -- one page of
    the base names that collided and were made unique (Alpha/Beta...,
    Little..., ...Kin), each with every sector, system, planet and moon
    now carrying a form of it. Paginated by base name with the same
    `limit`/`offset` rules as every other listing. See
    `adminStats.duplicate_names` for the response shape.
    """
    limit, offset = _paginate(request.args)
    try:
        result = adminStats.duplicate_names(get_db(), limit=limit, offset=offset)
    except pymysql.err.ProgrammingError as exc:
        # A database from before the v24 name registries has nothing to list.
        raise ApiError(f"could not read the name registries ({exc})", status_code=409)
    return jsonify(result)
