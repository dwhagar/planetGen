# planetgen/api/loginguard.py

"""
The checks around every password check (SEC.1, SEC.20, SEC.21): the
per-address lockout and the per-username backoff
(`planetgen/admin/throttle.py`), and the activity-log line and audit
row each refused sign-in writes.

A view builds one `LoginGuard` for the username being tried and the
request's client address, then:

    refused = guard.refusal()       # a 429 response while either is locked
    ... check the password ...
    guard.failed("login.failed")    # or guard.succeeded()

The counters live in Redis (`throttle.RedisStore`), on the server
Flask-Limiter counts requests on (`RATELIMIT_STORAGE_URI`, SEC.30). With a
`memory://` storage, or if Redis can't be reached, the guard counts in
this process's memory (`memory_store`) and, for an unreachable Redis,
says so once on stderr, rather than failing every login or dropping the
protection.

`LOGIN_BACKOFF_ENABLED = False` in the app config turns both counters off
(a test harness that fails many logins on purpose); the activity log
and audit rows are still written.
"""

from flask import current_app, jsonify, request

from planetgen.admin import activity_log, auth, throttle
from planetgen.util import log

from .common import get_control_db
from planetgen.util.format import format_duration_seconds

memory_store = throttle.MemoryStore()
"""MemoryStore: The counters for a `memory://` storage and the fallback
while Redis can't be reached (and what tests clear between runs)."""

REDIS_SCHEMES = ("redis://", "rediss://")
"""tuple: The storage URIs that name a Redis server the counters can use."""

_redis_stores = {}
"""dict: `(storage URI, key prefix) -> RedisStore`: one client for each rate-limit storage this process has used
(`redis_store`)."""
_warned = set()
"""set: The keys of the warnings this process has already given (`_warn_once`)."""


def _warn_once(key, message):
    """Writes `message` to the error log and to stderr the first time this process sees `key`, and nothing after."""
    if key not in _warned:
        _warned.add(key)
        log.error(message, stderr=True)


def allowlist():
    """The configured `login_allowlist` as networks; a bad entry is
    skipped with one warning."""
    networks, bad = throttle.parse_allowlist(current_app.config.get("LOGIN_ALLOWLIST") or ())
    for entry in bad:
        _warn_once(f"allowlist:{entry}", f"planetgen: ignoring login_allowlist entry {entry!r}: "
                                         f"not an address or network.")
    return networks


def redis_store():
    """The `RedisStore` on the app's rate-limit storage, or `None` when
    that storage isn't a Redis server."""
    uri = current_app.config.get("RATELIMIT_STORAGE_URI") or ""
    if not uri.startswith(REDIS_SCHEMES):
        return None
    prefix = current_app.config["RATELIMIT_KEY_PREFIX"]
    if (uri, prefix) not in _redis_stores:
        _redis_stores[uri, prefix] = throttle.RedisStore.from_url(uri, prefix)
    return _redis_stores[uri, prefix]


def with_store(operation):
    """Runs `operation(store)` against Redis, or against `memory_store`
    when the rate-limit storage is in memory or Redis can't be used."""
    store = redis_store()
    if store is None:
        return operation(memory_store)
    try:
        return operation(store)
    except Exception as exc:  # noqa: BLE001 -- never fail a login because of the counters
        log.swallowed("api/loginguard", "with_store", exc)
        _warn_once("store", f"planetgen: Redis can't be used for the login lockouts ({exc}); counting failed "
                            f"logins in memory per process until it can.")
        return operation(memory_store)


def account_name(username):
    """
    The name the per-username lock counts `username` under, before `throttle.normalize_username` folds it (SEC.58): the stored
    name of the account the accounts table finds for it (`auth.account_username`: the table is blind to case, accents and width,
    so `ädmîñ` signs in to `admin` and must add to `admin`'s count), or `username` itself when it names no account or the
    accounts can't be read (the sign-in's own check then says what is wrong with the database).
    """
    try:
        return auth.account_username(get_control_db(), username) or username
    except Exception as exc:  # noqa: BLE001 -- the count falls back to the typed name, folded
        log.swallowed("api/loginguard", "account_name", exc)
        return username


def wait_text(seconds):
    """`seconds` as words for a message, on the duration ladder (`format_duration_seconds`, UX.318), never under one second:
    `1s`, `40s`, `5m`, `3h`."""
    return format_duration_seconds(max(1, int(seconds)))


def record_failure_row(action, username, admin_user_id=None):
    """One `admin_audit_log` row for a refused sign-in; a database error is
    logged, never raised."""
    try:
        auth.record_login_failure(get_control_db(), action, username,
                                       ip=activity_log.clean_ip(request.remote_addr), admin_user_id=admin_user_id)
    except Exception as exc:  # noqa: BLE001
        log.error(f"Could not record {action} for {username!r} in admin_audit_log: {exc}", stderr=True)


class LoginGuard:
    """The lockout checks for one sign-in attempt by `username` from this
    request's address."""

    def __init__(self, username, admin_user_id=None, trusted_device=False):
        """
        Args:
            username (str): The name being tried, as it was typed.
            admin_user_id (int, optional): The admin's id when the caller is already signed in (a password typed
                again), for the audit rows.
            trusted_device (bool): The browser holds that username's device cookie (SEC.22).

        `enabled` is the app's `LOGIN_BACKOFF_ENABLED`. `ip` and `user` are the subjects counted
        (`throttle.ip_subject`; `throttle.normalize_username` of `account_name`, so every spelling that reaches one account
        is one count, SEC.58), each `None` when its lock does not apply to this attempt: both while the guard is off, `ip`
        for a loopback or allowlisted address, `user` for a trusted device.
        """
        self.username = username
        self.admin_user_id = admin_user_id
        self.enabled = current_app.config.get("LOGIN_BACKOFF_ENABLED", True)
        self.address = request.remote_addr
        self.ip = throttle.ip_subject(self.address, allowlist()) if self.enabled else None
        # A browser holding this admin's device cookie (SEC.22) is neither
        # held back nor counted by the per-username lock, so failures on
        # purpose from elsewhere can't lock the real admin out; the
        # per-address lock still applies to it.
        self.user = throttle.normalize_username(account_name(username)) if self.enabled and not trusted_device else None

    def refusal(self):
        """
        A 429 response while this address or username is locked (checked
        before the password, so a guess made during a lock learns
        nothing), after logging it as `login.locked`; `None` otherwise.
        """
        for scope, subject, what in ((throttle.SCOPE_IP, self.ip, "from this address"),
                                     (throttle.SCOPE_USER, self.user, "for this username")):
            if not subject:
                continue
            wait = with_store(lambda store: throttle.check(store, scope, subject))
            if wait:
                activity_log.event("AUTH", "login.locked", user=self.username, scope=scope, retry_after=wait)
                record_failure_row("login.locked", self.username, self.admin_user_id)
                resp = jsonify({"error": f"too many failed logins {what}; try again in {wait_text(wait)}",
                                "retry_after": wait, "scope": scope})
                resp.status_code = 429
                resp.headers["Retry-After"] = str(wait)
                return resp
        return None

    def failed(self, action="login.failed"):
        """Counts a wrong password against the address and the username,
        and logs it (plus a `lockout.start` line for each lock it starts)."""
        locks = {}
        for scope, subject in ((throttle.SCOPE_IP, self.ip), (throttle.SCOPE_USER, self.user)):
            if subject:
                locks[scope] = with_store(lambda store: throttle.record_failure(store, scope, subject))
        activity_log.event("AUTH", action, user=self.username)
        record_failure_row(action, self.username, self.admin_user_id)
        for scope, seconds in locks.items():
            if seconds:
                activity_log.event("AUTH", "lockout.start", user=self.username, scope=scope,
                                  subject=self.ip if scope == throttle.SCOPE_IP else self.user,
                                  seconds=int(seconds))
        if locks.get(throttle.SCOPE_IP) and throttle.is_private_address(self.address) \
                and not (current_app.config.get("PROXY_FIX") or {}).get("x_for"):
            _warn_once("proxy", f"planetgen: locked out the private address {self.address} after failed logins. "
                                f"If the site is behind a reverse proxy, every visitor has that address: set "
                                f"proxy_fix.x_for in config.json (docs/reference/config.md), or add the proxy to "
                                f"login_allowlist.")

    def succeeded(self):
        """Clears the username's count and the address's failure count
        (its doubling level stays and decays)."""
        for scope, subject in ((throttle.SCOPE_IP, self.ip), (throttle.SCOPE_USER, self.user)):
            if subject:
                with_store(lambda store: throttle.record_success(store, scope, subject))
