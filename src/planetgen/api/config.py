# planetgen/api/config.py

"""
Configuration for the planetGen API.

`MYSQL_CONFIG` is a `planetgen.db.store.MySQLConfig`, itself built from
the same `PLANETGEN_MYSQL_*` environment variables (or `config.json`'s
`mysql` section -- see `planetgen.util.settings` and `docs/reference/config.md`)
every other entry point in this project (`generation/run_sector.py`, `generation/run_system.py`,
`planetgen.db.query`) reads, so a WSGI deployment (see `wsgi.py`) points this API
at a specific database without editing code, set via the vhost's `SetEnv`
directives, the `gunicorn` service's environment file, or a single shared
`config.json`.

Every read and write in `routes.py` goes through this same connection --
`WRITE_MYSQL_CONFIG`/`CONTROL_MYSQL_CONFIG` both simply reuse
`MYSQL_CONFIG`, there's no separate write-capable account to configure.
Give this one account whatever grants the most demanding caller needs
(`INSERT`/`UPDATE`/`DELETE` on the content schemas and the control schema,
at minimum, once any write endpoint is reachable) -- see
`docs/deployment/README.md`'s "MySQL accounts" section.

`RATELIMIT_DEFAULT`/`RATELIMIT_STORAGE_URI` configure Flask-Limiter (see
`limiter.py`) -- applied to every route by default; `routes.py`'s write
endpoints additionally layer a stricter per-route limit on top. The
counts are kept on the Redis server (`redis.url`) unless
`ratelimit.storage_uri` (`PLANETGEN_RATELIMIT_STORAGE_URI`) names another
place (`ratelimit_storage_uri` below, SEC.30), so every worker of a
deployment shares them. `memory://` there counts in each process's own
memory, which suits a single-process deployment only (Flask's own dev
server, or `mod_wsgi`/`gunicorn` running exactly one worker): each worker
would otherwise track its own separate request counts, letting the true
request rate exceed the configured limit by roughly a factor of the
worker count (`planetgen/web/app.py` warns about that choice when the
app starts). While Redis can't be reached the limiter counts in memory
rather than failing requests (`RATELIMIT_IN_MEMORY_FALLBACK_ENABLED`).
"""


from planetgen.util import log, secret_key
from planetgen.db.store import MySQLConfig, control_mysql_config
from planetgen.util.settings import get_settings

_settings = get_settings()
"""Settings: The settings (`planetgen.util.settings`: `config.json` and the `PLANETGEN_*` environment) as they were
when this module was imported; `Config` below is built from them once."""


def _secret_key():
    """
    `secret_key` (`PLANETGEN_SECRET_KEY`), else the key kept in the state folder (made there
    when missing, `planetgen.util.secret_key`). `SECRET_KEY_IS_EPHEMERAL` is True only when
    the state folder can't be written. Signs the Flask-served pages' CSRF tokens.
    """
    key, kind = secret_key.ensure(_settings.secret_key, announce=lambda message: log.warning("%s", message))
    return key, kind == "ephemeral"


_SECRET_KEY, _SECRET_KEY_IS_EPHEMERAL = _secret_key()


RATELIMIT_KEY_PREFIX = "planetgen:limiter"
"""str: What Flask-Limiter's Redis keys and the login lockouts' (SEC.30)
start with; a test sets its own to keep its counts apart."""


def ratelimit_storage_uri(settings=None):
    """
    Where Flask-Limiter and the login lockouts (`loginguard.py`) count:
    `ratelimit.storage_uri`, and when that is empty the Redis server
    (`redis.url`), SEC.30.
    """
    settings = get_settings() if settings is None else settings
    return settings.ratelimit.storage_uri or settings.redis.url


class Config:
    """The Flask configuration of the site, `create_app`'s default `config_object`: Flask takes every uppercase name
    here (`app.config.from_object`). A test, or the cache warm-up, passes a subclass with its own values."""

    MYSQL_CONFIG = MySQLConfig()

    # No separate write-capable account -- the sector/system write
    # endpoints (`routes.py`'s write handlers) use this same
    # `MYSQL_CONFIG`. `CONTROL_MYSQL_CONFIG` reuses its host/user/password
    # against the separate control schema (`control_schema.sql`'s header
    # comment) that holds admin logins/sessions/API keys/audit log -- see
    # `auth.py`.
    WRITE_MYSQL_CONFIG = MYSQL_CONFIG
    CONTROL_MYSQL_CONFIG = control_mysql_config(WRITE_MYSQL_CONFIG)

    RATELIMIT_DEFAULT = _settings.ratelimit.default
    RATELIMIT_STORAGE_URI = ratelimit_storage_uri(_settings)
    # A Redis outage falls back to counting in memory instead of failing requests.
    RATELIMIT_IN_MEMORY_FALLBACK_ENABLED = True
    RATELIMIT_KEY_PREFIX = RATELIMIT_KEY_PREFIX
    RATELIMIT_HEADERS_ENABLED = True
    # Per-IP limits on the HTML pages and /api/health (`limiter.page_limit`):
    # `search`, `galaxy`, `galaxy_tiles`, `health`, and `other` for every
    # other page. An empty value turns that limit off.
    RATELIMIT_PAGES = _settings.ratelimit.pages.model_dump()
    # Per-address lockout and per-username backoff (`loginguard.py`).
    # Always on in a real deployment; only a test harness that fails many
    # logins on purpose turns it off.
    LOGIN_BACKOFF_ENABLED = True
    # Addresses and networks never locked out (loopback never is either):
    # `config.json`'s `login_allowlist`, or PLANETGEN_LOGIN_ALLOWLIST
    # (comma- or space-separated).
    LOGIN_ALLOWLIST = list(_settings.login_allowlist)

    # The admin session cookie (auth.py) is Secure by default -- never
    # sent over plain HTTP -- matching this project's documented
    # deployment (HTTPS in front of the app, docs/deployment/).
    # Only ever disable this for local development over plain HTTP (e.g.
    # `python src/html/wsgi.py` without TLS in front of it); a production
    # deployment must never set PLANETGEN_ADMIN_COOKIE_INSECURE or
    # config.json's admin_cookie_insecure.
    SESSION_COOKIE_SECURE = not _settings.admin_cookie_insecure

    # How many reverse proxies to trust for each `X-Forwarded-*` header
    # (`config.json`'s `proxy_fix`), applied by `planetgen/web/app.py`'s
    # `_apply_proxy_fix`. All 0 (the default) leaves the app as it is.
    PROXY_FIX = _settings.proxy_fix.model_dump()

    # The largest request body the app reads (SEC, TEST.47): a bigger one
    # is a 413 before any route parses it. The biggest real bodies are an
    # uploaded picture (at most `web/assets.MAX_BYTES`, 1 MiB, which is
    # about 1.4 MB as the base64 text it travels in) and a system's text
    # sent back for download (well under 1 MB); without a limit a
    # multi-megabyte JSON or form body would be read into memory whole.
    MAX_CONTENT_LENGTH = 2 * 1024 * 1024

    # See `_secret_key` above.
    SECRET_KEY = _SECRET_KEY
    SECRET_KEY_IS_EPHEMERAL = _SECRET_KEY_IS_EPHEMERAL

    # The one database the Flask-served pages (`planetgen/web/`) show. Empty
    # (the default) means `MYSQL_CONFIG.database`, i.e. `config.json`'s
    # `mysql.database` or `PLANETGEN_MYSQL_DATABASE` -- see
    # `web/helpers.db_name`. It never travels in a page URL.
    WEB_DATABASE = ""
