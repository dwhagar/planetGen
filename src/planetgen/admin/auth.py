# planetgen/admin/auth.py

"""
Admin authentication/authorization: password hashing, web-session and
API-key lifecycle, credential rotation, and the audit log -- all against
the control schema (`control_schema.sql`), never the per-galaxy content
schema. See that file's header comment for why the two are separate.

Session tokens and API keys are `secrets.token_urlsafe` values, shown to
the caller exactly once (at login / at key creation) and never persisted
-- only their SHA-256 hash (`_hash_token`) is stored, so a database read
alone can't be used to impersonate either. Passwords are hashed with
Argon2id (`argon2-cffi`, salted, at the cost the `password_hash` settings
name: `hash_parameters`). A hash an older release stored (PBKDF2 or scrypt,
checked with `werkzeug.security`) still verifies, and the next successful
login re-hashes it (`needs_rehash`).

Every function here takes an already-open `Connection` (to the control
schema -- see `planetgen.db.store.get_control_connection`) rather than
opening its own, the same division of responsibility `store.py`'s own
`insert_*` functions already use -- callers (Flask routes) own connection
lifetime/pooling.
"""

import gzip
import hashlib
import hmac
import os
import re
import secrets
import time

import pymysql
from argon2 import PasswordHasher, Type
from argon2.exceptions import InvalidHashError, VerificationError

from planetgen.db import store
from planetgen.admin import activity_log
from planetgen.util.settings import get_settings

LAST_SEEN_REFRESH_SECONDS = 60
"""int: A session's `last_seen_at` is written at most this often (ADM.53)."""

SESSION_TTL_HOURS = 12
"""int: Fixed lifetime for a web-UI session, computed server-side
(`DATE_ADD(CURRENT_TIMESTAMP, ...)` in `create_session`, not a Python
clock read -- same "don't trust the calling process' clock" principle
`store.get_orbit_update_elapsed_years` already uses `TIMESTAMPDIFF` for).
No sliding renewal (see `control_schema.sql`'s `admin_sessions` comment)
-- short enough that a stolen cookie has bounded value, long enough not
to constantly re-prompt the handful of admins this is built for."""

MIN_PASSWORD_LENGTH = 12
"""int: Minimum length `validate_password_policy` accepts for a new
password -- applies to every credential change, not just the forced one
off the seeded default."""

MAX_PASSWORD_LENGTH = 1024
"""int: Longest password `validate_password_policy` accepts, and the longest
`verify_password` and `hash_password` take. None existed before (SEC.32):
every sign-in attempt reads the whole submitted password, so a bound keeps
the work of one attempt fixed."""

MAX_USERNAME_LENGTH = 64
"""int: `admin_users.username` is VARCHAR(64)."""

DEFAULT_ADMIN_USERNAME = "admin"
"""str: The username `bootstrap_control_schema` seeds when `admin_users`
is empty."""

INITIAL_PASSWORD_BYTES = 16
"""int: Entropy of the random first password `bootstrap_control_schema`
seeds (`secrets.token_urlsafe(16)`: 22 characters, comfortably over
`MIN_PASSWORD_LENGTH`). There is no published default password: the
seeded one is printed once by `planetgen.cli.migrate` (install/update) and never
stored anywhere but as its hash. `admin_users.must_change_credentials`
still starts `TRUE` for this row, and every write/admin endpoint refuses
to work until it's changed (see `planetgen/api/authz.py`'s `require_admin`)."""


class AuthError(Exception):
    """
    Raised for any credential/session/key/policy failure. Callers (Flask
    routes) turn this into a 400/401/403 as appropriate; the message is
    always safe to return to the client as-is -- `authenticate` in
    particular uses the exact same message for "no such username" and
    "wrong password" so a caller can never use this API to enumerate
    valid admin usernames.
    """


class WrongPasswordError(AuthError):
    """The `AuthError` for a wrong current password on a credential
    change, so the caller can count it as a failed sign-in (SEC.20)."""


ARGON2ID_PREFIX = "$argon2id$"
"""str: What every hash `hash_password` makes starts with; `verify_password`
sends a stored hash by its prefix (anything else is an older release's
werkzeug hash: `pbkdf2:` or `scrypt:`)."""

_OLD_HASH_PREFIXES = ("pbkdf2:", "scrypt:")
"""tuple: How a werkzeug hash of an older release starts. `verify_password` still checks such a hash, and
`needs_rehash` has `authenticate` replace it with an Argon2id one at the next successful login."""

_hashers = {}
"""dict: The `PasswordHasher` made for each value of `hash_parameters`, so each cost setting builds its hasher once."""


def hash_parameters():
    """
    The Argon2id cost new hashes are made with, from the `password_hash`
    settings: `(memory_kib, time_cost, parallelism)`. The defaults, 19 MiB,
    2 passes and 1 thread, are OWASP's minimum for Argon2id (SEC.32); a host
    with memory to spare raises the first. Argon2id replaced PBKDF2 (SEC.25)
    because PBKDF2 costs an attacker's GPUs next to nothing in memory.
    """
    section = get_settings().password_hash
    return section.memory_kib, section.time_cost, section.parallelism


def _hasher():
    """The `PasswordHasher` for the cost `hash_parameters` names at this moment (kept in `_hashers`)."""
    parameters = hash_parameters()
    hasher = _hashers.get(parameters)
    if hasher is None:
        memory_kib, time_cost, parallelism = parameters
        hasher = _hashers[parameters] = PasswordHasher(
            time_cost=time_cost, memory_cost=memory_kib, parallelism=parallelism, type=Type.ID)
    return hasher


def hash_password(password):
    """Returns a salted Argon2id hash of `password` at `hash_parameters` --
    never the plaintext, never a reversible encoding.

    Raises:
        ValueError: `password` is longer than `MAX_PASSWORD_LENGTH`.
    """
    if len(password) > MAX_PASSWORD_LENGTH:
        raise ValueError(f"password must be at most {MAX_PASSWORD_LENGTH} characters")
    return _hasher().hash(password)


def needs_rehash(password_hash):
    """Whether a stored hash should be replaced at the next login: it is not
    Argon2id (an older release's PBKDF2 or scrypt) or it was made with other
    numbers than `hash_parameters` now names (a weaker setting, SEC.32)."""
    if not (password_hash or "").startswith(ARGON2ID_PREFIX):
        return True
    try:
        return _hasher().check_needs_rehash(password_hash)
    except InvalidHashError:
        return True


def verify_password(password, password_hash):
    """Returns whether `password` matches a stored hash: Argon2id (what
    `hash_password` makes) or an older release's werkzeug PBKDF2 or scrypt
    hash, sent by the hash's prefix. A password over `MAX_PASSWORD_LENGTH`,
    or a hash in no known form, never matches (and costs no hashing)."""
    if not isinstance(password, str) or len(password) > MAX_PASSWORD_LENGTH or not isinstance(password_hash, str):
        return False
    if password_hash.startswith(ARGON2ID_PREFIX):
        try:
            return _hasher().verify(password_hash, password)
        except (VerificationError, InvalidHashError):
            return False
    if password_hash.startswith(_OLD_HASH_PREFIXES):
        from werkzeug.security import check_password_hash
        return check_password_hash(password_hash, password)
    return False


def _hash_token(raw_token):
    """SHA-256 hex digest of a session token or API key -- what's actually
    stored (`admin_sessions.token_hash`/`admin_api_keys.key_hash`), never
    the raw value itself."""
    return hashlib.sha256(raw_token.encode("utf-8")).hexdigest()


def _new_token():
    """A new secret for a session, a trusted device or (after the `pg_` prefix) an API key: 32 random bytes as
    URL-safe text, 43 characters. Only its hash is stored (`_hash_token`)."""
    return secrets.token_urlsafe(32)


COMMON_PASSWORDS_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "common_passwords.txt.gz")
"""str: The bundled blocklist (SEC.24): every password of 12 or more
characters in the "xato-net 10 million passwords" top 1,000,000 and the
UK NCSC's 100,000 most common (Have I Been Pwned) lists, as published in
SecLists (https://github.com/danielmiessler/SecLists, MIT licence),
case-folded, one per line, gzipped. Shorter ones are refused by length
anyway. Checked offline: nothing is sent anywhere."""

SITE_WORDS = ("planetgen", "password", "admin")
"""tuple: Words a password may not be built around (with the username):
what's left once they are taken out must be at least
`MIN_LEFT_AFTER_SITE_WORDS` characters."""

MIN_LEFT_AFTER_SITE_WORDS = 8
"""int: The fewest characters, white space not counted, a password must have left once every site word and the
username (each of three characters or more) is taken out of it (`validate_password_policy`)."""

_common_passwords = None
"""frozenset | None: The blocklist once it is read (`_load_common_passwords`); `None` until the first check."""


def _load_common_passwords():
    """The blocklist, read from `COMMON_PASSWORDS_PATH` on first use and kept for the life of the process. A file
    that cannot be read gives an empty set: no password is then refused as common."""
    global _common_passwords
    if _common_passwords is None:
        try:
            with gzip.open(COMMON_PASSWORDS_PATH, "rt", encoding="utf-8") as f:
                _common_passwords = frozenset(line.rstrip("\n") for line in f if line.strip())
        except OSError:
            _common_passwords = frozenset()
    return _common_passwords


def is_common_password(password):
    """Whether `password` (case-insensitively) is on the bundled blocklist."""
    return password.casefold() in _load_common_passwords()


def validate_password_policy(password, username=None):
    """
    Raises `AuthError` if `password` fails the policy: at least
    `MIN_PASSWORD_LENGTH` and at most `MAX_PASSWORD_LENGTH` characters, not (case-insensitively) the
    username, not on the bundled list of common and breached passwords
    (SEC.24, NIST SP 800-63B-4), and not just the username or a site word
    (`SITE_WORDS`) with a few characters added. No composition rules
    (NIST advises against them).
    """
    if not isinstance(password, str) or len(password) < MIN_PASSWORD_LENGTH:
        raise AuthError(f"password must be at least {MIN_PASSWORD_LENGTH} characters")
    if len(password) > MAX_PASSWORD_LENGTH:
        raise AuthError(f"password must be at most {MAX_PASSWORD_LENGTH} characters")
    if username and password.lower() == username.lower():
        raise AuthError("password must not match the username")
    if is_common_password(password):
        raise AuthError("that password is on a list of common or breached passwords; choose another")
    words = [w for w in (*SITE_WORDS, (username or "").strip().casefold()) if len(w) >= 3]
    left = password.casefold()
    for word in sorted(words, key=len, reverse=True):
        left = left.replace(word, "")
    if len(re.sub(r"\s", "", left)) < MIN_LEFT_AFTER_SITE_WORDS:
        raise AuthError("password is too close to the username or the site's name; choose another")


def _new_initial_password():
    """A random first password (`INITIAL_PASSWORD_BYTES`), shown to the operator once."""
    return secrets.token_urlsafe(INITIAL_PASSWORD_BYTES)


def bootstrap_control_schema(config=None):
    """
    Ensures the control schema's *database* (MySQL schema) itself exists,
    then ensures its tables (DDL -- needs a `CREATE`-capable account; see
    `store.get_control_connection`'s `ensure_schema` note) and, if
    `admin_users` is empty, seeds an `admin` row with a random first
    password (`INITIAL_PASSWORD_BYTES`) and `must_change_credentials`
    set. Idempotent
    -- safe to call on every deploy (`planetgen.cli.migrate` calls this right
    after its own content-schema migration, using the same full-access
    account pointed at the control schema instead).

    Unlike a content schema (this project's own convention assumes that
    database already exists, created once by a human/DBA, before any
    tool connects to it -- pymysql can't even open a connection
    *selecting* a database that doesn't exist yet), the control schema's
    name is a fixed, predictable, deployment-wide constant rather than an
    arbitrary per-galaxy choice, so creating it automatically here (via a
    connection that selects no specific database first, the same pattern
    `store.list_databases` uses) is a reasonable convenience rather than
    something that needs its own manual step.

    Args:
        config (MySQLConfig, optional): Connection parameters for the
            control schema (typically `store.control_mysql_config(...)`).
            Defaults to `store.control_mysql_config()`.

    Returns:
        tuple[str, str] or None: `(username, password)` of the admin
            this call just seeded -- the only time the plaintext exists
            anywhere, so the caller must show it to the operator (see
            `planetgen.cli.migrate`) -- or `None` when `admin_users` already had a
            row and nothing was seeded. An older install's admin still on
            the published `admin`/`password` login gets a random password
            the same way (`_rotate_published_default_password`).
    """
    config = config or store.control_mysql_config()
    unselected = store.get_connection(
        store.MySQLConfig(host=config.host, port=config.port, user=config.user, password=config.password, database=""),
        ensure_schema=False,
    )
    try:
        unselected.execute(f"CREATE DATABASE IF NOT EXISTS `{config.database}`")
        unselected.commit()
    finally:
        unselected.close()

    conn = store.get_control_connection(config, ensure_schema=True)
    try:
        row = conn.execute("SELECT COUNT(*) AS n FROM admin_users").fetchone()
        if row["n"] != 0:
            return _rotate_published_default_password(conn)
        password = _new_initial_password()
        conn.execute(
            "INSERT INTO admin_users (username, password_hash, must_change_credentials, role) VALUES (?, ?, 1, 'owner')",
            (DEFAULT_ADMIN_USERNAME, hash_password(password)),
        )
        conn.commit()
        return DEFAULT_ADMIN_USERNAME, password
    finally:
        conn.close()


_PUBLISHED_DEFAULT_PASSWORD = "password"
"""str: The first password older installs seeded, published in the
repository. Only ever checked against, never set."""


def _rotate_published_default_password(conn):
    """
    An install from before random first passwords may still have its
    seeded admin on the published `admin`/`password` login, waiting for
    its forced change -- claimable by whoever logs in first. Gives any such
    row (still `must_change_credentials`, still verifying against the
    published password) a random password instead, ending its sessions.

    Returns:
        tuple[str, str] or None: `(username, new password)` for the
            operator, as `bootstrap_control_schema` returns a new seed, or
            `None` when no row needed it.
    """
    rows = conn.execute(
        "SELECT id, username, password_hash FROM admin_users WHERE must_change_credentials = 1"
    ).fetchall()
    for row in rows:
        if not verify_password(_PUBLISHED_DEFAULT_PASSWORD, row["password_hash"]):
            continue
        password = _new_initial_password()
        conn.execute("UPDATE admin_users SET password_hash = ? WHERE id = ?", (hash_password(password), row["id"]))
        conn.execute("DELETE FROM admin_sessions WHERE admin_user_id = ?", (row["id"],))
        conn.commit()
        return row["username"], password
    return None


_dummy_password_hash = None
"""str: A real `hash_password` hash of a random value, checked against
when the submitted username doesn't exist so that path costs the same
hash work as a wrong password (see `authenticate`). Computed at import
when the settings allow, else on first use."""


def _get_dummy_password_hash():
    """`_dummy_password_hash`, made on the first call."""
    global _dummy_password_hash
    if _dummy_password_hash is None:
        _dummy_password_hash = hash_password(secrets.token_urlsafe(16))
    return _dummy_password_hash


try:
    _get_dummy_password_hash()
except ValueError:  # settings that don't fit the model: the error shows where they are read
    pass


def _write_if_not_locked(conn, sql, params):
    """
    Runs one informational write (a last-login or last-seen time) and commits it, unless a row it needs is
    locked by somebody else's transaction for longer than the connection's lock wait (`WEB_LOCK_WAIT_SECONDS`
    on the web's): then it is skipped, with a line in the activity log, and the caller carries on. A login, or
    any request that only wanted to note that it happened, must not fail or hang because a long job holds a
    lock (ADM.53).

    Returns:
        bool: Whether the write was made.
    """
    try:
        cur = conn.execute(sql, params)
        conn.commit()
        return bool(cur.rowcount)
    except pymysql.err.OperationalError as exc:
        if not (exc.args and exc.args[0] in store.LOCK_WAIT_ERRORS):
            raise
        conn.rollback()
        activity_log.event("DB", "lock_wait_skipped", sql=sql.split(" WHERE ")[0][:80])
        return False


def authenticate(conn, username, password):
    """
    Verifies a username/password pair against `admin_users`, updating
    `last_login_at` on success.

    Args:
        conn (Connection): Open control-schema connection.
        username (str): The submitted username.
        password (str): The submitted password.

    Returns:
        dict: The `admin_users` row on success.

    Raises:
        AuthError: On an unknown username or a wrong password -- same
            message either way (see the class docstring), and the same
            time: an unknown username is still checked against a dummy
            hash, so the response time doesn't reveal which usernames
            exist.
    """
    row = conn.execute("SELECT * FROM admin_users WHERE username = ?", (username,)).fetchone()
    if row is None:
        verify_password(password, _get_dummy_password_hash())
        raise AuthError("invalid username or password")
    if not verify_password(password, row["password_hash"]):
        raise AuthError("invalid username or password")
    if needs_rehash(row["password_hash"]):
        # Stored with older settings (SEC.25): re-hash now, while the
        # plaintext is at hand (next login, if the row is locked just now).
        _write_if_not_locked(conn, "UPDATE admin_users SET password_hash = ? WHERE id = ?",
                             (hash_password(password), row["id"]))
    _write_if_not_locked(conn, "UPDATE admin_users SET last_login_at = CURRENT_TIMESTAMP WHERE id = ?", (row["id"],))
    # Re-fetched rather than patched onto the pre-update `row` in memory --
    # `last_login_at` is a server-evaluated CURRENT_TIMESTAMP, so only a
    # fresh read reflects the real value the UPDATE just wrote.
    return conn.execute("SELECT * FROM admin_users WHERE id = ?", (row["id"],)).fetchone()


def account_username(conn, username):
    """
    The stored `username` of the account that `username` names as the accounts table compares names, or `None` when it names
    none: `admin_users.username` is `utf8mb4_unicode_ci`, blind to case, accents, width and trailing spaces, so `ädmîñ` and
    `ＡＤＭＩＮ` name `admin` (and `authenticate` signs them in to it). The per-username sign-in lock counts a typed name under
    this (SEC.58).
    """
    if not isinstance(username, str) or not username:
        return None
    row = conn.execute("SELECT username FROM admin_users WHERE username = ?", (username,)).fetchone()
    return row["username"] if row is not None else None


RECENT_PASSWORD_MINUTES = 10
"""int: How long after the password was typed (at sign-in, or `confirm_password`) the Owner-tier settings stay open
(ADM.86)."""


def is_owner(admin):
    """Whether the account `admin` (an `admin_users` row, or what `validate_session` gives) is the Owner (USR.31)."""
    return admin is not None and admin["role"] == "owner"


def create_session(conn, admin_user_id):
    """
    Creates a new session row for `admin_user_id`.

    Returns:
        str: The raw session token -- persist only as the cookie value;
            the database only ever sees/stores its hash.
    """
    raw_token = _new_token()
    conn.execute(
        "INSERT INTO admin_sessions (admin_user_id, token_hash, expires_at, password_confirmed_at) "
        "VALUES (?, ?, DATE_ADD(CURRENT_TIMESTAMP, INTERVAL ? HOUR), CURRENT_TIMESTAMP)",
        (admin_user_id, _hash_token(raw_token), SESSION_TTL_HOURS),
    )
    conn.commit()
    return raw_token


def validate_session(conn, raw_token):
    """
    Looks up the admin owning a still-valid (unexpired) session token.

    Returns:
        dict or None: The `admin_users` row, or `None` for a missing/
            expired/unknown token -- never raises, since "not logged in"
            is an ordinary outcome here, not an error. Refreshes
            `last_seen_at` on success (informational only; does not
            extend `expires_at` -- see `SESSION_TTL_HOURS`). Adds `password_recent`: whether the password was typed
            for this session within `RECENT_PASSWORD_MINUTES` (USR.31).
    """
    if not raw_token:
        return None
    token_hash = _hash_token(raw_token)
    row = conn.execute(
        f"""
        SELECT au.*, COALESCE(s.password_confirmed_at > CURRENT_TIMESTAMP - INTERVAL {int(RECENT_PASSWORD_MINUTES)} MINUTE,
                              0) AS password_recent
        FROM admin_sessions s
        JOIN admin_users au ON au.id = s.admin_user_id
        WHERE s.token_hash = ? AND s.expires_at > CURRENT_TIMESTAMP
        """,
        (token_hash,),
    ).fetchone()
    if row is None:
        return None
    # Not on every request, and not at the cost of one: the time is informational (ADM.53).
    _write_if_not_locked(
        conn, "UPDATE admin_sessions SET last_seen_at = CURRENT_TIMESTAMP WHERE token_hash = ?"
              " AND (last_seen_at IS NULL OR last_seen_at < CURRENT_TIMESTAMP - INTERVAL ? SECOND)",
        (token_hash, LAST_SEEN_REFRESH_SECONDS))
    return row


def confirm_password(conn, raw_token, admin_user_id, password):
    """
    Marks the session `raw_token` as having had the password typed just now (USR.31), when `password` is the account's:
    the Owner-tier settings (ADM.86) stay open for `RECENT_PASSWORD_MINUTES` after it.

    Raises:
        WrongPasswordError: When `password` is not the account's password.
    """
    row = conn.execute("SELECT password_hash FROM admin_users WHERE id = ?", (admin_user_id,)).fetchone()
    if row is None or not isinstance(password, str) or not verify_password(password, row["password_hash"]):
        raise WrongPasswordError("current password is incorrect")
    conn.execute("UPDATE admin_sessions SET password_confirmed_at = CURRENT_TIMESTAMP "
                 "WHERE token_hash = ? AND admin_user_id = ?", (_hash_token(raw_token), admin_user_id))
    conn.commit()


def set_owner(conn, username):
    """
    Makes the account `username` the one Owner (USR.31; the recovery path `planetgen.cli.accounts --set-owner`): the
    old Owner becomes an admin, in the one transaction the unique `owner_flag` key needs. A role is read from the
    account at each request, so open sessions follow at once.

    Returns:
        str or None: The old Owner's username, or `None` when there was none (or it was `username` already).

    Raises:
        AuthError: When there is no account `username`.
    """
    new = conn.execute("SELECT id, role FROM admin_users WHERE username = ?", (username,)).fetchone()
    if new is None:
        raise AuthError(f"no account named {username!r}")
    old = conn.execute("SELECT id, username FROM admin_users WHERE role = 'owner'").fetchone()
    if old is not None and old["id"] == new["id"]:
        return None
    if old is not None:
        conn.execute("UPDATE admin_users SET role = 'admin' WHERE id = ?", (old["id"],))
    conn.execute("UPDATE admin_users SET role = 'owner' WHERE id = ?", (new["id"],))
    conn.commit()
    return old["username"] if old is not None else None


def end_session(conn, raw_token):
    """Deletes a session row (logout) -- a no-op if it's already gone/expired."""
    if not raw_token:
        return
    conn.execute("DELETE FROM admin_sessions WHERE token_hash = ?", (_hash_token(raw_token),))
    conn.commit()


SCOPES = ("read", "generate", "upload", "admin")
"""tuple[str]: What an API key may hold (API.9, docs/design/operations/api-design-standards.md
section 5). `admin` implies all the others; `generate` and `upload` imply `read`."""

SCOPE_IMPLIES = {
    "read": frozenset({"read"}),
    "generate": frozenset({"generate", "read"}),
    "upload": frozenset({"upload", "read"}),
    "admin": frozenset(SCOPES),
}
"""dict: Every scope a held scope gives."""

KEY_PREFIX_LENGTH = 8
"""int: How many leading characters of a key are kept to tell keys apart."""

LAST_USED_REFRESH_SECONDS = 60
"""int: A key's `last_used_at` is written at most this often."""


def granted_scopes(held):
    """The scopes `held` give, with what each implies."""
    out = set()
    for scope in held:
        out |= SCOPE_IMPLIES.get(scope, frozenset())
    return frozenset(out)


def scope_allows(held, required):
    """True when the scopes `held` give `required`."""
    return required in granted_scopes(held)


def check_scopes(scopes):
    """
    The scopes for a new key as a sorted tuple.

    Raises:
        ValueError: None given, or one that isn't in `SCOPES`.
    """
    scopes = tuple(dict.fromkeys(scopes or ()))
    if not scopes:
        raise ValueError("an API key needs at least one scope")
    unknown = [scope for scope in scopes if scope not in SCOPES]
    if unknown:
        raise ValueError(f"unknown scope {unknown[0]!r}; the scopes are {', '.join(SCOPES)}")
    return tuple(sorted(scopes, key=SCOPES.index))


def create_api_key(conn, admin_user_id, label, scopes=("admin",), expires_days=None):
    """
    Creates a new API key for `admin_user_id`.

    Args:
        scopes (iterable[str]): What the key may do (`SCOPES`); a key made
            without saying is an admin key, as every key was before scopes.
        expires_days (float, optional): The key stops working this long
            from now; `None` for never.

    Returns:
        tuple[int, str]: `(key_id, raw_key)` -- `raw_key` (`pg_<random>`)
            is shown to the caller exactly once; only its hash is
            persisted. Returning `key_id` from the same insert (rather
            than a caller re-querying "this admin's newest key"
            afterward) avoids a race against a concurrent key creation by
            the same admin picking up the wrong id.

    Raises:
        ValueError: A bad scope list or expiry.
    """
    scopes = check_scopes(scopes)
    if expires_days is not None and not expires_days > 0:
        raise ValueError("a key's lifetime must be more than 0 days")
    raw_key = f"pg_{_new_token()}"
    seconds = None if expires_days is None else int(expires_days * 86400)
    cur = conn.execute(
        "INSERT INTO admin_api_keys (admin_user_id, label, key_hash, key_prefix, expires_at)"
        " VALUES (?, ?, ?, ?, " + ("NULL" if seconds is None else "CURRENT_TIMESTAMP + INTERVAL ? SECOND") + ")",
        (admin_user_id, label, _hash_token(raw_key), raw_key[:KEY_PREFIX_LENGTH])
        + (() if seconds is None else (seconds,)),
    )
    key_id = cur.lastrowid
    conn.executemany("INSERT INTO admin_api_key_scopes (key_id, scope) VALUES (?, ?)",
                     [(key_id, scope) for scope in scopes])
    conn.commit()
    return key_id, raw_key


def validate_api_key(conn, raw_key):
    """
    Looks up the admin owning a still-active API key: not revoked and not
    past its `expires_at`.

    Returns:
        dict or None: The `admin_users` row plus `api_key_id`,
            `api_key_prefix` and `api_scopes` (the scopes the key was made
            with), or `None` for a missing/unknown/revoked/expired key.
            Refreshes `last_used_at` on success, but no more than once a
            `LAST_USED_REFRESH_SECONDS` per key.
    """
    if not raw_key:
        return None
    key_hash = _hash_token(raw_key)
    row = conn.execute(
        """
        SELECT au.*, k.id AS api_key_id, k.key_prefix AS api_key_prefix FROM admin_api_keys k
        JOIN admin_users au ON au.id = k.admin_user_id
        WHERE k.key_hash = ? AND k.revoked_at IS NULL
          AND (k.expires_at IS NULL OR k.expires_at > CURRENT_TIMESTAMP)
        """,
        (key_hash,),
    ).fetchone()
    if row is None:
        return None
    row["api_scopes"] = tuple(scope["scope"] for scope in conn.execute(
        "SELECT scope FROM admin_api_key_scopes WHERE key_id = ? ORDER BY scope", (row["api_key_id"],)).fetchall())
    _write_if_not_locked(
        conn, "UPDATE admin_api_keys SET last_used_at = CURRENT_TIMESTAMP WHERE key_hash = ?"
              " AND (last_used_at IS NULL OR last_used_at < CURRENT_TIMESTAMP - INTERVAL ? SECOND)",
        (key_hash, LAST_USED_REFRESH_SECONDS))
    return row


def list_api_keys(conn, admin_user_id):
    """
    Returns every API key belonging to `admin_user_id`, newest first --
    never the key itself or its hash, only display metadata (`GET
    /api/auth/api-keys`'s response shape).
    """
    rows = conn.execute(
        "SELECT id, label, created_at, last_used_at, revoked_at, key_prefix, expires_at FROM admin_api_keys "
        "WHERE admin_user_id = ? ORDER BY created_at DESC, id DESC",
        (admin_user_id,),
    ).fetchall()
    scopes = {}
    for scope in conn.execute(
            "SELECT s.key_id, s.scope FROM admin_api_key_scopes s JOIN admin_api_keys k ON k.id = s.key_id"
            " WHERE k.admin_user_id = ?", (admin_user_id,)).fetchall():
        scopes.setdefault(scope["key_id"], []).append(scope["scope"])
    for row in rows:
        row["scopes"] = sorted(scopes.get(row["id"], []), key=SCOPES.index)
    return rows


def revoke_api_key(conn, admin_user_id, key_id):
    """
    Revokes one of `admin_user_id`'s own API keys -- never another
    admin's; there's no cross-admin management surface at all (per the
    brief: a few admins, no general user-accounts system, each manages
    only their own keys).

    Returns:
        bool: `True` if a key was revoked, `False` if `key_id` doesn't
            exist, doesn't belong to `admin_user_id`, or was already
            revoked.
    """
    cur = conn.execute(
        "UPDATE admin_api_keys SET revoked_at = CURRENT_TIMESTAMP "
        "WHERE id = ? AND admin_user_id = ? AND revoked_at IS NULL",
        (key_id, admin_user_id),
    )
    conn.commit()
    return cur.rowcount > 0


def change_credentials(conn, admin_user_id, current_password, new_username, new_password):
    """
    Changes an admin's username and password together, clearing
    `must_change_credentials`. Always requires re-proving the current
    password (regardless of whether `must_change_credentials` is set) --
    a session cookie/API key alone is never enough to rotate credentials,
    so a hijacked-but-not-fully-compromised session can't lock the real
    admin out.

    Ends every one of this admin's sessions (`admin_sessions`) in the same
    transaction, so a stolen or forgotten browser session stops working
    the moment the password changes; the caller issues a fresh session
    for the browser that made the change (`POST
    /api/auth/change-credentials` does). API keys are kept: they're
    separate, individually revocable credentials.

    Args:
        conn (Connection): Open control-schema connection.
        admin_user_id (int): The admin making the change (from the
            already-authenticated session/API key -- never caller-supplied).
        current_password (str): Must match the admin's existing password.
        new_username (str): The new username (must be non-empty and not
            already used by another admin).
        new_password (str): Must pass `validate_password_policy`.

    Raises:
        AuthError: On a wrong current password, an empty/duplicate
            `new_username`, or a `new_password` failing policy.
    """
    row = conn.execute("SELECT * FROM admin_users WHERE id = ?", (admin_user_id,)).fetchone()
    if row is None or not isinstance(current_password, str) \
            or not verify_password(current_password, row["password_hash"]):
        raise WrongPasswordError("current password is incorrect")

    if new_username is not None and not isinstance(new_username, str):
        raise AuthError("username must be a string")
    new_username = (new_username or "").strip()
    if not new_username:
        raise AuthError("username must not be empty")
    if len(new_username) > MAX_USERNAME_LENGTH:
        raise AuthError(f"username must be at most {MAX_USERNAME_LENGTH} characters")
    validate_password_policy(new_password, username=new_username)

    existing = conn.execute(
        "SELECT id FROM admin_users WHERE username = ? AND id != ?", (new_username, admin_user_id),
    ).fetchone()
    if existing is not None:
        raise AuthError("username is already in use")

    conn.execute(
        "UPDATE admin_users SET username = ?, password_hash = ?, must_change_credentials = 0 WHERE id = ?",
        (new_username, hash_password(new_password), admin_user_id),
    )
    conn.execute("DELETE FROM admin_sessions WHERE admin_user_id = ?", (admin_user_id,))
    revoke_devices(conn, admin_user_id, commit=False)
    conn.commit()


def set_avatar(conn, admin_user_id, name):
    """
    Sets (`name`) or clears (`None`) the picture of an account (SEC.36) and returns the name it had before. The file
    itself is `planetgen.web.assets`'s; `forget_avatar_file` removes the old one when nothing names it any more.
    """
    row = conn.execute("SELECT avatar FROM admin_users WHERE id = ?", (admin_user_id,)).fetchone()
    previous = row["avatar"] if row else None
    conn.execute("UPDATE admin_users SET avatar = ? WHERE id = ?", (name, admin_user_id))
    conn.commit()
    return previous


def forget_avatar_file(conn, name):
    """Removes the stored picture `name` unless an account or a site setting still names it. Call it after an account
    changes or loses its picture, and after an account is deleted (the content name is shared by identical uploads)."""
    from planetgen.web import assets
    if not name or conn.execute("SELECT 1 AS used FROM admin_users WHERE avatar = ? LIMIT 1", (name,)).fetchone():
        return
    if assets.users_of(name):
        return
    try:
        assets.remove(name)
    except assets.AssetError:
        pass   # a file left behind costs a few KB; the change itself was saved


DEVICE_TTL_DAYS = 90
"""int: How long a trusted-device cookie (SEC.22) lasts. Fixed at
creation, like a session; each successful login from that browser issues
a fresh one."""


def create_device(conn, admin_user_id):
    """
    Records a trusted device for `admin_user_id` (SEC.22), deleting that
    admin's expired ones.

    Returns:
        str: The raw device token, for the cookie only; the database keeps
            its hash.
    """
    raw_token = _new_token()
    conn.execute("DELETE FROM admin_devices WHERE admin_user_id = ? AND expires_at <= CURRENT_TIMESTAMP",
                 (admin_user_id,))
    conn.execute(
        "INSERT INTO admin_devices (admin_user_id, token_hash, expires_at) "
        "VALUES (?, ?, DATE_ADD(CURRENT_TIMESTAMP, INTERVAL ? DAY))",
        (admin_user_id, _hash_token(raw_token), DEVICE_TTL_DAYS),
    )
    conn.commit()
    return raw_token


def device_username(conn, raw_token):
    """
    The username of the admin a still-valid device token belongs to, or
    `None` (missing, unknown or expired token -- never raises).
    """
    if not raw_token or not isinstance(raw_token, str):
        return None
    row = conn.execute(
        "SELECT u.username FROM admin_devices d JOIN admin_users u ON u.id = d.admin_user_id "
        "WHERE d.token_hash = ? AND d.expires_at > CURRENT_TIMESTAMP",
        (_hash_token(raw_token),),
    ).fetchone()
    return row["username"] if row else None


def revoke_device(conn, raw_token):
    """Deletes one device token's row (a replaced cookie)."""
    if raw_token and isinstance(raw_token, str):
        conn.execute("DELETE FROM admin_devices WHERE token_hash = ?", (_hash_token(raw_token),))
        conn.commit()


def revoke_devices(conn, admin_user_id, commit=True):
    """Deletes every trusted device of `admin_user_id` (on a credentials
    change, or from the command line). Returns how many."""
    cur = conn.execute("DELETE FROM admin_devices WHERE admin_user_id = ?", (admin_user_id,))
    if commit:
        conn.commit()
    return cur.rowcount


RECOVERY_CODE_COUNT = 10
"""int: Recovery codes made when two-factor sign-in is turned on."""

_RECOVERY_ALPHABET = "abcdefghjkmnpqrstuvwxyz23456789"
"""str: The 31 characters a recovery code is drawn from: the lower-case letters and the digits without the
look-alikes i, l, o, 0 and 1."""


def _new_recovery_code():
    """`xxxxx-xxxxx` from an alphabet without look-alikes (about 49 bits)."""
    chars = "".join(secrets.choice(_RECOVERY_ALPHABET) for _ in range(10))
    return f"{chars[:5]}-{chars[5:]}"


def _normalize_recovery_code(code):
    """A recovery code as its hash is made from it: lower case, with no spaces or hyphens, so a code typed with
    capitals or without the hyphen still matches. Anything but a string gives `""`."""
    return code.strip().lower().replace(" ", "").replace("-", "") if isinstance(code, str) else ""


def totp_status(conn, admin_user_id):
    """`{"enabled": bool, "recovery_codes_left": int}` for one admin's
    two-factor sign-in (SEC.26)."""
    left = conn.execute(
        "SELECT COUNT(*) AS n FROM admin_recovery_codes WHERE admin_user_id = ? AND used_at IS NULL",
        (admin_user_id,)).fetchone()["n"]
    return {"enabled": totp_enabled(conn, admin_user_id), "recovery_codes_left": int(left)}


def totp_enabled(conn, admin_user_id):
    """Whether two-factor sign-in is on for this admin: a secret that was confirmed (`admin_totp.enabled_at` is
    set). A setup that was started and not confirmed does not count."""
    row = conn.execute("SELECT enabled_at FROM admin_totp WHERE admin_user_id = ?", (admin_user_id,)).fetchone()
    return bool(row and row["enabled_at"])


TOTP_STEP_SECONDS = 30
"""int: The length of one time step. `verify_totp` and `totp_enrolment` build `pyotp.TOTP` with its default
interval, which is also 30 seconds: the two must stay equal, or the step numbers here stop meaning what pyotp's do."""

TOTP_DRIFT_STEPS = 1
"""int: A code is accepted this many steps either side of the current one, for a clock that runs fast or slow."""

TOTP_ISSUER = "planetGen"
"""str: The issuer in the enrolment URI: the name an authenticator app shows beside the account."""


def new_totp_secret():
    """A random 160-bit secret, base32 (32 characters)."""
    import pyotp
    return pyotp.random_base32()


def verify_totp(secret, code, last_step=0, now=None):
    """
    The 30-second time step `code` matches, or `None` (SEC.26, SEC.29). A code is
    accepted for the current step and one step either side (clock drift),
    and never twice: any step at or before `last_step` is refused, so a
    code seen over someone's shoulder can't be replayed.
    """
    import pyotp
    if not isinstance(code, str):
        return None
    code = code.replace(" ", "").replace("-", "")
    if len(code) != 6 or not code.isdigit() or not secret:
        return None
    totp = pyotp.TOTP(secret)
    now_step = int((time.time() if now is None else now) // TOTP_STEP_SECONDS)
    for step in range(now_step - TOTP_DRIFT_STEPS, now_step + TOTP_DRIFT_STEPS + 1):
        if step > (last_step or 0) and hmac.compare_digest(totp.at(step * TOTP_STEP_SECONDS), code):
            return step
    return None


def totp_enrolment(secret, username):
    """The `otpauth://` URI an authenticator app reads, and that URI as a QR code in SVG
    (inline markup, safe to put in a page)."""
    import pyotp
    import segno
    uri = pyotp.TOTP(secret).provisioning_uri(name=username, issuer_name=TOTP_ISSUER)
    svg = segno.make(uri, error="m").svg_inline(scale=5, border=4, dark="#000", light="#fff",
                                                 title="QR code for an authenticator app")
    return uri, svg


def begin_totp_setup(conn, admin_user_id):
    """
    Starts (or restarts) setting up an authenticator app: stores a new
    secret, not yet enabled, and returns it. Refused while two-factor
    sign-in is already on (turn it off first).
    """
    if totp_enabled(conn, admin_user_id):
        raise AuthError("two-factor sign-in is already on")
    secret = new_totp_secret()
    conn.execute("DELETE FROM admin_totp WHERE admin_user_id = ?", (admin_user_id,))
    conn.execute("INSERT INTO admin_totp (admin_user_id, secret) VALUES (?, ?)", (admin_user_id, secret))
    conn.commit()
    return secret


def pending_totp_secret(conn, admin_user_id):
    """The secret of a setup not yet confirmed, or `None`."""
    row = conn.execute("SELECT secret, enabled_at FROM admin_totp WHERE admin_user_id = ?",
                       (admin_user_id,)).fetchone()
    return row["secret"] if row and not row["enabled_at"] else None


def confirm_totp_setup(conn, admin_user_id, code):
    """
    Turns two-factor sign-in on once `code` matches the pending secret.

    Returns:
        list[str]: The new recovery codes, to show once.

    Raises:
        AuthError: No setup started, or the code doesn't match.
    """
    secret = pending_totp_secret(conn, admin_user_id)
    if secret is None:
        raise AuthError("start setting up two-factor sign-in first")
    step = verify_totp(secret, code)
    if step is None:
        raise AuthError("that code doesn't match; check the app's clock and try the newest code")
    conn.execute("UPDATE admin_totp SET enabled_at = CURRENT_TIMESTAMP, last_step = ? WHERE admin_user_id = ?",
                 (step, admin_user_id))
    codes = _replace_recovery_codes(conn, admin_user_id)
    conn.commit()
    return codes


def _replace_recovery_codes(conn, admin_user_id):
    """Deletes the admin's recovery codes and stores `RECOVERY_CODE_COUNT` new ones, as hashes of their normalized
    form. Does not commit (the caller does, with whatever else it changed).

    Returns:
        list[str]: The new codes as they are shown, once.
    """
    conn.execute("DELETE FROM admin_recovery_codes WHERE admin_user_id = ?", (admin_user_id,))
    codes = [_new_recovery_code() for _ in range(RECOVERY_CODE_COUNT)]
    for code in codes:
        conn.execute("INSERT INTO admin_recovery_codes (admin_user_id, code_hash) VALUES (?, ?)",
                     (admin_user_id, _hash_token(_normalize_recovery_code(code))))
    return codes


def check_second_factor(conn, admin_user_id, code):
    """
    Whether `code` is a current authenticator code (not used before) or
    an unused recovery code for this admin; using either uses it up.

    Returns:
        str or None: `"totp"` or `"recovery"`, or `None` for a wrong code.
    """
    # FOR UPDATE holds the row until this request commits or rolls back: a second request with the same code waits
    # here, then reads the step the first one stored and is refused by `verify_totp` (a code is never taken twice).
    row = conn.execute("SELECT secret, last_step FROM admin_totp WHERE admin_user_id = ? AND enabled_at IS NOT NULL "
                       "FOR UPDATE", (admin_user_id,)).fetchone()
    if row is None:
        conn.rollback()
        return None
    step = verify_totp(row["secret"], code, last_step=row["last_step"])
    if step is not None:
        conn.execute("UPDATE admin_totp SET last_step = ? WHERE admin_user_id = ?", (step, admin_user_id))
        conn.commit()
        return "totp"
    normalized = _normalize_recovery_code(code)
    if normalized:
        cur = conn.execute(
            "UPDATE admin_recovery_codes SET used_at = CURRENT_TIMESTAMP "
            "WHERE admin_user_id = ? AND code_hash = ? AND used_at IS NULL",
            (admin_user_id, _hash_token(normalized)))
        if cur.rowcount:
            conn.commit()
            return "recovery"
    conn.rollback()
    return None


def disable_totp(conn, admin_user_id):
    """Turns two-factor sign-in off for one admin (and drops its recovery
    codes). Returns whether it was on or being set up."""
    cur = conn.execute("DELETE FROM admin_totp WHERE admin_user_id = ?", (admin_user_id,))
    conn.execute("DELETE FROM admin_recovery_codes WHERE admin_user_id = ?", (admin_user_id,))
    conn.commit()
    return bool(cur.rowcount)


def record_audit(conn, admin_user_id, admin_username, action, target=None, detail=None):
    """
    Writes one `admin_audit_log` row. Called by every write/admin
    endpoint after it succeeds (see `planetgen/api/routes.py`) -- `admin_username`
    is captured here (denormalized alongside `admin_user_id`) rather than
    joined at read time, so the trail stays readable even if that admin is
    later renamed (see `control_schema.sql`'s comment on this table).

    Args:
        conn (Connection): Open control-schema connection.
        admin_user_id (int): The acting admin's id.
        admin_username (str): The acting admin's username, as of this
            action (not re-read from `admin_users` later).
        action (str): A short machine-readable label, e.g. `"sector.create"`.
        target (str, optional): What was acted on, e.g. `"sector:42"`.
        detail (str, optional): Free-form extra context (e.g. the fields
            changed).
    """
    _insert_audit_row(conn, admin_user_id, admin_username, action, target, detail)
    conn.commit()


def _insert_audit_row(conn, admin_user_id, admin_username, action, target, detail):
    """Adds one `admin_audit_log` row without committing."""
    conn.execute(
        "INSERT INTO admin_audit_log (admin_user_id, admin_username, action, target, detail) VALUES (?, ?, ?, ?, ?)",
        (admin_user_id, admin_username, action, target, detail),
    )


LOGIN_FAILURE_ACTIONS = ("login.failed", "login.locked", "password.failed", "totp.failed")
"""tuple: The `admin_audit_log` actions a refused sign-in writes (SEC.20):
a wrong username or password, a locked login, a wrong current
password on a credential change, and a wrong two-factor code."""

_LOGIN_FAILURE_PLACEHOLDERS = ", ".join("?" for _ in LOGIN_FAILURE_ACTIONS)
"""str: The `IN (...)` placeholders for `LOGIN_FAILURE_ACTIONS`."""

LOGIN_FAILURE_RETENTION_DAYS = 90
"""int: Failure rows older than this are deleted as new ones are written,
so a flood of failed logins can't grow `admin_audit_log` without bound.
Every other audit row is kept."""


def record_login_failure(conn, action, username, ip=None, detail=None, admin_user_id=None):
    """
    Writes one `admin_audit_log` row for a refused sign-in (one of
    `LOGIN_FAILURE_ACTIONS`) and prunes such rows past
    `LOGIN_FAILURE_RETENTION_DAYS`. Never the password.

    Args:
        conn (Connection): Open control-schema connection.
        action (str): One of `LOGIN_FAILURE_ACTIONS`.
        username (str): The username as typed (cut to
            `MAX_USERNAME_LENGTH`); it may not exist.
        ip (str, optional): The client address, kept as the row's target
            (`ip:<address>`).
        detail (str, optional): Free-form extra context.
        admin_user_id (int, optional): The admin, when known (a wrong
            current password comes from a logged-in admin).
    """
    if action not in LOGIN_FAILURE_ACTIONS:
        raise ValueError(f"not a login failure action: {action!r}")
    name = (username or "")[:MAX_USERNAME_LENGTH] or "-"
    _insert_audit_row(conn, admin_user_id, name, action, f"ip:{ip}" if ip else None, detail)
    conn.execute(
        f"DELETE FROM admin_audit_log WHERE action IN ({_LOGIN_FAILURE_PLACEHOLDERS}) "
        f"AND created_at < DATE_SUB(CURRENT_TIMESTAMP, INTERVAL ? DAY)",
        (*LOGIN_FAILURE_ACTIONS, LOGIN_FAILURE_RETENTION_DAYS),
    )
    conn.commit()


def recent_login_failures(conn, limit=20):
    """
    The newest refused sign-ins (`LOGIN_FAILURE_ACTIONS` rows), newest
    first, for the admin stats page.

    Returns:
        list[dict]: `{"action", "username", "ip", "created_at"}` rows.
    """
    rows = conn.execute(
        f"SELECT action, admin_username, target, created_at FROM admin_audit_log "
        f"WHERE action IN ({_LOGIN_FAILURE_PLACEHOLDERS}) ORDER BY created_at DESC, id DESC LIMIT ?",
        (*LOGIN_FAILURE_ACTIONS, int(limit)),
    ).fetchall()
    return [{
        "action": row["action"],
        "username": row["admin_username"],
        "ip": row["target"][3:] if row["target"] and row["target"].startswith("ip:") else None,
        "created_at": row["created_at"],
    } for row in rows]
