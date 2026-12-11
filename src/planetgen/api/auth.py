# planetgen/api/auth.py

"""
Admin authentication endpoints: login/logout, forced credential rotation
off the seeded default, "who am I", and API key management. See
`planetgen/admin/auth.py` for the underlying credential/session/key
logic and `authz.py` for the `require_admin` decorator every other
write/admin route in this API uses.

Also here, all under `/api/auth`: two-factor sign-in (SEC.26: the second
step of a login, `/login/totp`, and an admin's own setup, `/totp`,
`/totp/setup`, `/totp/confirm` and `/totp/disable`), the password prompt
that opens the Owner-tier settings for a while (`/confirm-password`,
ADM.86) and the account's picture (`/avatar`, SEC.36). Every password
check here is guarded against guessing by `loginguard.py`.

The session cookie (`authz.session_cookie_name`) is `HttpOnly` (never
readable from JS -- irrelevant to XSS exfiltration), `Secure` (never sent
over plain HTTP -- see `config.SESSION_COOKIE_SECURE`, on by default
since this deployment already terminates TLS via Let's Encrypt/Apache),
and `SameSite=Strict` (never sent on a cross-site request at all, which
-- combined with nearly every state-changing route here requiring a JSON
body or the `DELETE` method, neither of which a cross-site HTML form can
send without triggering a CORS preflight this API doesn't allow -- is
this API's CSRF defense; no separate CSRF token scheme is layered on top
of that. The exception is `logout`, a bare `POST`: the cookie rule alone
covers it, and all a forged one could do is end a session). The HTML
pages, which relay this cookie to the API, carry tokens of their own
(`planetgen/web/csrf.py`).
"""

import base64
import binascii
import hashlib

from flask import Blueprint, current_app, g, jsonify, request
from itsdangerous import BadSignature, SignatureExpired, URLSafeTimedSerializer

from planetgen.admin import activity_log, auth as adminAuth
from planetgen.util import log
from planetgen.web import assets

from .authz import audit, require_admin, session_cookie_name
from .common import ApiError, get_control_db, iso_utc, require_json_body
from .limiter import limiter
from .schemas import (
    ApiKeyCreate, ChangeCredentials, ImageUpload, Login, LoginCode, PasswordCheck, TotpConfirm, TotpDisable, parse_body,
)
from .loginguard import LoginGuard

bp = Blueprint("auth", __name__, url_prefix="/api/auth")
"""flask.Blueprint: This module's routes, under `/api/auth` (registered by `planetgen/web/app.py`'s `create_app`)."""

LOGIN_RATE_LIMIT = "10 per minute"
"""str: Applied to `POST /api/auth/login` on top of the app-wide default
(`config.Config.RATELIMIT_DEFAULT`) -- the one endpoint in this API an
attacker has any reason to hammer (password guessing against the one
login form), so it gets its own tight per-IP limit
regardless of how the global default is configured. The other routes
here that check a password or a two-factor code carry it too
(`/login/totp`, `/change-credentials`, `/confirm-password` and the three
`/totp/...` `POST`s). Failed logins are also counted per address and per
username (`loginguard.py`, `planetgen/admin/throttle.py`; the counts are
kept in Redis, or in this process's memory when Redis is not the limiter's
storage or can't be reached, SEC.30): the third from one address
locks it for 5 minutes doubling to a day, and after 10 free ones for one
username each further one locks it, for 1 s doubling to 15 minutes."""


def _admin_public_dict(admin):
    """
    The subset of an `admin_users` row safe to return to the client --
    never `password_hash`, `id` only where a caller needs to reference it
    (e.g. audit context), which none of the response shapes below do.
    """
    return {
        "username": admin["username"],
        "must_change_credentials": bool(admin["must_change_credentials"]),
        "avatar": f"/site-assets/{admin['avatar']}" if admin.get("avatar") else None,
    }


def _set_session_cookie(resp, raw_token):
    """Puts the session cookie on `resp`: `raw_token` under `session_cookie_name()`, kept by the browser for
    `adminAuth.SESSION_TTL_HOURS` (the session's own lifetime), set as `_cookie_args` says."""
    resp.set_cookie(session_cookie_name(), raw_token, max_age=adminAuth.SESSION_TTL_HOURS * 3600, **_cookie_args())


def _cookie_args():
    """How the session and device cookies are set: `HttpOnly`, `Secure` (`config.SESSION_COOKIE_SECURE`), `SameSite=Strict`
    and path `/`. Not "/api": the admin pages (/admin, /account, ..., web/admin_pages.py) live at the site root and relay
    the cookie to the API themselves; a cookie scoped to /api is never attached by the browser to a request for /admin, so
    a path scoped that narrowly locks every admin page out immediately after a successful login."""
    return {"httponly": True, "secure": current_app.config.get("SESSION_COOKIE_SECURE", True), "samesite": "Strict", "path": "/"}


DEVICE_COOKIE_NAME = "pg_admin_device"
"""str: The trusted-device cookie (SEC.22): set by every successful
login, it lets that browser past its username's lock (`loginguard.py`)."""


def trusted_device_for(username):
    """
    Whether this request carries a valid device cookie for `username`
    (case-insensitively). A database error counts as no.
    """
    raw = request.cookies.get(DEVICE_COOKIE_NAME)
    if not raw:
        return False
    try:
        owner = adminAuth.device_username(get_control_db(), raw)
    except Exception as exc:  # noqa: BLE001 -- e.g. admin_devices not created yet
        log.swallowed("api/auth", "trusted_device_for", exc)
        return False
    return owner is not None and owner.casefold() == username.strip().casefold()


def _issue_device_cookie(resp, conn, admin_user_id):
    """Replaces the browser's device cookie with a fresh one for this
    admin. Skipped (logged) if `admin_devices` can't be written yet."""
    try:
        adminAuth.revoke_device(conn, request.cookies.get(DEVICE_COOKIE_NAME))
        raw = adminAuth.create_device(conn, admin_user_id)
    except Exception as exc:  # noqa: BLE001
        try:
            conn.rollback()
        except Exception as swallowed_exc:  # noqa: BLE001
            log.swallowed("api/auth", "_issue_device_cookie", swallowed_exc)
        log.error(f"Could not record a trusted device (run update.sh?): {exc}")
        return
    resp.set_cookie(DEVICE_COOKIE_NAME, raw, max_age=adminAuth.DEVICE_TTL_DAYS * 86400, **_cookie_args())


def _clear_session_cookie(resp):
    """Tells the browser to drop the session cookie (`logout`)."""
    # Must match _set_session_cookie's own path exactly -- a browser scopes
    # a cookie by (name, domain, path) together, so deleting with a
    # different path wouldn't clear the one actually set on login; it would
    # just set a second, separate empty cookie under the old path.
    # A `__Host-` cookie is only replaced by a response that is Secure too.
    resp.delete_cookie(session_cookie_name(), path="/",
                       secure=current_app.config.get("SESSION_COOKIE_SECURE", True))


@bp.route("/login", methods=["POST"])
@limiter.limit(LOGIN_RATE_LIMIT)
def login():
    """
    `POST /api/auth/login` `{"username": str, "password": str}` -> sets
    the session cookie and returns `{"username", "must_change_credentials", "avatar"}`.
    For an admin with two-factor sign-in on (SEC.26) it sets no cookie and
    returns `{"totp_required": true, "pending": str}` instead: the sign-in
    ends at `login_totp`, which takes that `pending` token with the code.
    A wrong username or password both get the same generic 401 (see
    `adminAuth.authenticate`) -- this endpoint never reveals whether a
    given username exists. An address or username locked by too many
    failures (`loginguard.py`) gets a 429 with `retry_after`, `scope`
    (`ip` or `user`) and `Retry-After`, known username or not.
    """
    credentials = parse_body(Login, require_json_body(), message="username and password are required")
    username, password = credentials.username, credentials.password

    # Checked before the password, so a guess made during a lock never
    # learns anything, right or wrong.
    guard = LoginGuard(username, trusted_device=trusted_device_for(username))
    refused = guard.refusal()
    if refused is not None:
        return refused

    conn = get_control_db()
    try:
        admin = adminAuth.authenticate(conn, username, password)
    except adminAuth.AuthError as exc:
        guard.failed("login.failed")
        raise ApiError(str(exc), status_code=401)

    if _totp_on(conn, admin["id"]):
        # Right password, second step still to come (SEC.26): no session
        # yet, and the failure counts stay until the code is right too.
        activity_log.event("AUTH", "login.password_ok", user=admin["username"])
        return jsonify({"totp_required": True, "pending": _pending_serializer().dumps(
            {"id": admin["id"], "h": _hash_fingerprint(admin["password_hash"])})})
    guard.succeeded()
    return _finish_login(conn, admin)


def _finish_login(conn, admin):
    """The end of a sign-in once every check has passed (`login` without two-factor, else `login_totp`): logs `login.ok`,
    opens a session for `admin` and answers `_admin_public_dict(admin)` with the session cookie and a fresh
    trusted-device cookie."""
    activity_log.event("AUTH", "login.ok", user=admin["username"])
    raw_token = adminAuth.create_session(conn, admin["id"])
    resp = jsonify(_admin_public_dict(admin))
    _set_session_cookie(resp, raw_token)
    _issue_device_cookie(resp, conn, admin["id"])
    return resp


PENDING_LOGIN_SECONDS = 300
"""int: How long the second step of a two-factor login may wait after
the password (SEC.26)."""


def _pending_serializer():
    """The signer of the `pending` token that carries a two-factor login from the password step to the code step: the
    app's `SECRET_KEY` under a salt of its own, with the time of signing, so `login_totp` can refuse one older than
    `PENDING_LOGIN_SECONDS`."""
    return URLSafeTimedSerializer(current_app.config["SECRET_KEY"], salt="planetgen-totp-login")


def _hash_fingerprint(password_hash):
    """Ties a pending login to the password it was made with, so a
    password change voids it."""
    return hashlib.sha256(password_hash.encode("utf-8")).hexdigest()[:16]


def _totp_on(conn, admin_user_id):
    """Whether this admin has two-factor sign-in on. While `admin_totp`
    doesn't exist yet (before `update.sh`), nobody has."""
    try:
        return adminAuth.totp_enabled(conn, admin_user_id)
    except Exception as exc:  # noqa: BLE001
        try:
            conn.rollback()
        except Exception as swallowed_exc:  # noqa: BLE001
            log.swallowed("api/auth", "_totp_on", swallowed_exc)
        log.error(f"Could not read admin_totp (run update.sh?): {exc}")
        return False


@bp.route("/login/totp", methods=["POST"])
@limiter.limit(LOGIN_RATE_LIMIT)
def login_totp():
    """
    `POST /api/auth/login/totp` `{"pending": str, "code": str}` -- the
    second step of a two-factor login (SEC.26): `pending` from the first
    step's response (good for `PENDING_LOGIN_SECONDS`), `code` a current
    authenticator code or an unused recovery code. Sets the session cookie
    like `login`. A wrong code is a 401 and counts as a failed login
    (`totp.failed`) for the address and username; a stale or forged
    `pending` is a 401 asking to sign in again.
    """
    submitted = parse_body(LoginCode, require_json_body(), message="pending and code are required")
    pending, code = submitted.pending, submitted.code
    try:
        data = _pending_serializer().loads(pending, max_age=PENDING_LOGIN_SECONDS)
    except SignatureExpired:
        raise ApiError("the sign-in took too long; enter your password again", status_code=401)
    except BadSignature:
        raise ApiError("sign in with your password first", status_code=401)
    conn = get_control_db()
    admin = conn.execute("SELECT * FROM admin_users WHERE id = ?", (data.get("id"),)).fetchone()
    if admin is None or _hash_fingerprint(admin["password_hash"]) != data.get("h"):
        raise ApiError("sign in with your password first", status_code=401)

    guard = LoginGuard(admin["username"], trusted_device=trusted_device_for(admin["username"]))
    refused = guard.refusal()
    if refused is not None:
        return refused
    used = adminAuth.check_second_factor(conn, admin["id"], code)
    if used is None:
        guard.failed("totp.failed")
        raise ApiError("that code isn't right", status_code=401)
    guard.succeeded()
    if used == "recovery":
        activity_log.event("AUTH", "totp.recovery_used", user=admin["username"],
                          left=adminAuth.totp_status(conn, admin["id"])["recovery_codes_left"])
    return _finish_login(conn, admin)


@bp.route("/logout", methods=["POST"])
@require_admin(session_only=True)
def logout():
    """`POST /api/auth/logout` -- ends the current session, clears the cookie."""
    adminAuth.end_session(get_control_db(), request.cookies.get(session_cookie_name()))
    activity_log.event("AUTH", "logout", user=g.admin_user["username"])
    resp = jsonify({"status": "ok"})
    _clear_session_cookie(resp)
    return resp


@bp.route("/me")
@require_admin(scope="read")
def me():
    """`GET /api/auth/me` -- the calling admin's identity, for the web UI
    (and any API-key caller) to check who's logged in and whether
    credentials still need changing."""
    return jsonify(_admin_public_dict(g.admin_user))


@bp.route("/change-credentials", methods=["POST"])
@limiter.limit(LOGIN_RATE_LIMIT)
@require_admin(session_only=True)
def change_credentials():
    """
    `POST /api/auth/change-credentials`
    `{"current_password": str, "new_username": str, "new_password": str}`
    -- requires re-entering the current password regardless of whether
    `must_change_credentials` is set (see `adminAuth.change_credentials`).
    On success, clears `must_change_credentials`, ends every session this
    admin had (`adminAuth.change_credentials` deletes them, so any other
    browser is logged out; API keys stay) and issues this caller a fresh
    session cookie, so the browser that made the change stays logged in.

    The current password is guarded like a login (SEC.23): the same
    per-address limit (`LOGIN_RATE_LIMIT`), refused with 429 while the
    address or the admin's username is locked, and a wrong one counts as
    a failed login (`password.failed`) for both.
    """
    body = parse_body(ChangeCredentials, require_json_body())
    guard = _own_guard()
    refused = guard.refusal()
    if refused is not None:
        return refused
    current_password = body.current_password or ""
    new_username = body.new_username
    new_password = body.new_password or ""

    conn = get_control_db()
    try:
        adminAuth.change_credentials(conn, g.admin_user["id"], current_password, new_username, new_password)
    except adminAuth.WrongPasswordError as exc:
        guard.failed("password.failed")
        raise ApiError(str(exc), status_code=400)
    except adminAuth.AuthError as exc:
        raise ApiError(str(exc), status_code=400)

    guard.succeeded()
    updated = conn.execute("SELECT * FROM admin_users WHERE id = ?", (g.admin_user["id"],)).fetchone()
    activity_log.event("AUTH", "credentials.changed", user=updated["username"],
                      old_user=g.admin_user["username"] if g.admin_user["username"] != updated["username"] else None)
    raw_token = adminAuth.create_session(conn, updated["id"])
    resp = jsonify(_admin_public_dict(updated))
    _set_session_cookie(resp, raw_token)
    # The change deleted every device of this admin; this browser gets a
    # new one.
    _issue_device_cookie(resp, conn, updated["id"])
    return resp


def _own_guard():
    """The `LoginGuard` of the signed-in admin's own password checks (SEC.23): the same per-address and per-username
    counts as a login."""
    return LoginGuard(g.admin_user["username"], admin_user_id=g.admin_user["id"],
                      trusted_device=trusted_device_for(g.admin_user["username"]))


def _check_current_password(body, clear=True):
    """Re-checks `current_password` for a two-factor change, guarded like
    change-credentials (SEC.23). A right password clears the failure counts
    unless `clear` is false: a caller that checks a code next (`totp_disable`)
    clears them itself once the code is right too (SEC.61)."""
    guard = _own_guard()
    refused = guard.refusal()
    if refused is not None:
        return refused
    password = body.current_password
    row = get_control_db().execute("SELECT password_hash FROM admin_users WHERE id = ?",
                                   (g.admin_user["id"],)).fetchone()
    if not isinstance(password, str) or row is None or not adminAuth.verify_password(password, row["password_hash"]):
        guard.failed("password.failed")
        raise ApiError("current password is incorrect", status_code=400)
    if clear:
        guard.succeeded()
    return None


@bp.route("/confirm-password", methods=["POST"])
@limiter.limit(LOGIN_RATE_LIMIT)
@require_admin(fresh=True, session_only=True)
def confirm_password():
    """
    `POST /api/auth/confirm-password` `{"current_password"}` -- the prompt of the Owner-tier settings (ADM.86): types
    the password again, guarded like a login (SEC.23), and keeps this session's Owner rights open for
    `adminAuth.RECENT_PASSWORD_MINUTES`. Answers `{"minutes": N}`.
    """
    body = parse_body(PasswordCheck, require_json_body())
    refused = _check_current_password(body)
    if refused is not None:
        return refused
    adminAuth.confirm_password(get_control_db(), request.cookies.get(session_cookie_name()), g.admin_user["id"],
                               body.current_password)
    activity_log.event("AUTH", "password.confirmed", user=g.admin_user["username"])
    return jsonify({"minutes": adminAuth.RECENT_PASSWORD_MINUTES})


@bp.route("/totp", methods=["GET"])
@require_admin(fresh=True)
def totp_status():
    """`GET /api/auth/totp` -- `{"enabled", "recovery_codes_left"}` for the
    calling admin (SEC.26)."""
    return jsonify(adminAuth.totp_status(get_control_db(), g.admin_user["id"]))


@bp.route("/totp/setup", methods=["POST"])
@limiter.limit(LOGIN_RATE_LIMIT)
@require_admin(fresh=True, session_only=True)
def totp_setup():
    """
    `POST /api/auth/totp/setup` `{"current_password"}` -- starts setting up
    an authenticator app: returns `{"secret", "uri", "qr_svg"}` (the QR
    code encodes `uri`). Nothing changes at sign-in until `confirm`.
    """
    body = parse_body(PasswordCheck, require_json_body())
    refused = _check_current_password(body)
    if refused is not None:
        return refused
    try:
        secret = adminAuth.begin_totp_setup(get_control_db(), g.admin_user["id"])
    except adminAuth.AuthError as exc:
        raise ApiError(str(exc), status_code=400)
    uri, qr_svg = adminAuth.totp_enrolment(secret, g.admin_user["username"])
    return jsonify({"secret": secret, "uri": uri, "qr_svg": qr_svg})


@bp.route("/totp/confirm", methods=["POST"])
@limiter.limit(LOGIN_RATE_LIMIT)
@require_admin(fresh=True, session_only=True)
def totp_confirm():
    """
    `POST /api/auth/totp/confirm` `{"code"}` -- turns two-factor sign-in on
    once a code from the app matches; returns `{"recovery_codes": [...]}`,
    shown this once.
    """
    body = parse_body(TotpConfirm, require_json_body())
    try:
        codes = adminAuth.confirm_totp_setup(get_control_db(), g.admin_user["id"], body.code)
    except adminAuth.AuthError as exc:
        raise ApiError(str(exc), status_code=400)
    activity_log.event("AUTH", "totp.enabled", user=g.admin_user["username"])
    audit("totp.enable", target=f"admin:{g.admin_user['id']}")
    return jsonify({"recovery_codes": codes})


@bp.route("/totp/disable", methods=["POST"])
@limiter.limit(LOGIN_RATE_LIMIT)
@require_admin(fresh=True, session_only=True)
def totp_disable():
    """
    `POST /api/auth/totp/disable` `{"current_password", "code"}` -- turns
    two-factor sign-in off; needs the password and a current code (or a
    recovery code). Lost both? `python3 -m planetgen.cli.reset_two_factor USER`.
    Forgets every trusted device of this admin and gives the caller a
    new one.
    """
    body = parse_body(TotpDisable, require_json_body())
    # SEC.61: the right password leaves the failure counts as they are, so wrong codes add up to a lock as at the login's
    # second step; they clear only once the code is right too.
    refused = _check_current_password(body, clear=False)
    if refused is not None:
        return refused
    conn = get_control_db()
    if adminAuth.totp_enabled(conn, g.admin_user["id"]):
        if adminAuth.check_second_factor(conn, g.admin_user["id"], body.code) is None:
            _own_guard().failed("totp.failed")
            raise ApiError("that code isn't right", status_code=400)
    _own_guard().succeeded()
    adminAuth.disable_totp(conn, g.admin_user["id"])
    # Devices trusted while the second factor was on aren't trusted any
    # more (TEST.46); this browser gets a fresh one, like after a
    # credentials change.
    adminAuth.revoke_devices(conn, g.admin_user["id"])
    activity_log.event("AUTH", "totp.disabled", user=g.admin_user["username"])
    audit("totp.disable", target=f"admin:{g.admin_user['id']}")
    resp = jsonify({"enabled": False})
    _issue_device_cookie(resp, conn, g.admin_user["id"])
    return resp


@bp.route("/avatar", methods=["POST"])
@require_admin(fresh=True, session_only=True)
def set_avatar():
    """
    `POST /api/auth/avatar` `{"data": "<base64>"}` -- sets the calling account's picture (SEC.36). A PNG, JPEG, ICO
    or GIF (animated or not); `planetgen.web.assets.prepare_avatar` has the caps. What is stored is a new encoding of
    the pixels, with every comment, XMP block, profile and EXIF tag left out. Answers `{"avatar": "/site-assets/<name>",
    "width", "height", "frames"}`; a picture that cannot be used is a 422 saying why.
    """
    body = parse_body(ImageUpload, require_json_body())
    try:
        data = base64.b64decode(body.data, validate=True)
    except (binascii.Error, ValueError) as exc:
        raise ApiError("'data' must be the picture as base64 text", status_code=422) from exc
    try:
        stored = assets.store_avatar(data)
    except assets.AssetError as exc:
        raise ApiError(str(exc), status_code=422) from exc
    conn = get_control_db()
    previous = adminAuth.set_avatar(conn, g.admin_user["id"], stored["name"])
    if previous != stored["name"]:
        adminAuth.forget_avatar_file(conn, previous)
    audit("avatar.set", target=f"admin:{g.admin_user['id']}", detail=stored["name"])
    return jsonify({"avatar": f"/site-assets/{stored['name']}", "width": stored["width"], "height": stored["height"],
                    "frames": stored["frames"]})


@bp.route("/avatar", methods=["DELETE"])
@require_admin(fresh=True, session_only=True)
def remove_avatar():
    """`DELETE /api/auth/avatar` -- the calling account has no picture, and its file is removed unless another account
    holds the same one."""
    conn = get_control_db()
    previous = adminAuth.set_avatar(conn, g.admin_user["id"], None)
    adminAuth.forget_avatar_file(conn, previous)
    audit("avatar.remove", target=f"admin:{g.admin_user['id']}", detail=previous)
    return jsonify({"avatar": None})


@bp.route("/api-keys", methods=["GET"])
@require_admin(fresh=True)
def list_api_keys():
    """`GET /api/auth/api-keys` -- the calling admin's own API keys
    (label, scopes, times and `key_prefix`, the key's first characters;
    never the key/its hash -- see `adminAuth.list_api_keys`)."""
    rows = adminAuth.list_api_keys(get_control_db(), g.admin_user["id"])
    return jsonify({"items": [
        {
            "id": row["id"],
            "label": row["label"],
            # UTC (the connection's zone), with an explicit offset.
            "created_at": iso_utc(row["created_at"]),
            "last_used_at": iso_utc(row["last_used_at"]),
            "revoked_at": iso_utc(row["revoked_at"]),
            "key_prefix": row["key_prefix"],
            "scopes": row["scopes"],
            "expires_at": iso_utc(row["expires_at"]),
        }
        for row in rows
    ]})


@bp.route("/api-keys", methods=["POST"])
@require_admin(fresh=True, session_only=True)
def create_api_key():
    """
    `POST /api/auth/api-keys` `{"label": str, "scopes": [...]?, "expires_days": n?}`
    -> `{"id", "label", "scopes", "expires_days", "key"}`. `scopes` are from
    `adminAuth.SCOPES` and default to `["admin"]`; `expires_days` defaults to
    never. `key` is the raw API key, returned exactly this once -- only its hash
    is ever persisted (see `adminAuth.create_api_key`), so a caller that
    loses it has no way to recover it and must revoke and create another.
    """
    body = parse_body(ApiKeyCreate, require_json_body())
    label = body.label
    scopes = tuple(body.scopes or ("admin",))

    key_id, raw_key = adminAuth.create_api_key(get_control_db(), g.admin_user["id"], label, scopes=scopes,
                                               expires_days=body.expires_days)
    activity_log.event("AUTH", "apikey.create", user=g.admin_user["username"], key_id=key_id, label=label,
                       scopes=",".join(scopes), expires_days=body.expires_days)
    return jsonify({"id": key_id, "label": label, "scopes": list(scopes), "expires_days": body.expires_days,
                    "key": raw_key}), 201


@bp.route("/api-keys/<int:key_id>", methods=["DELETE"])
@require_admin(fresh=True)
def revoke_api_key(key_id):
    """`DELETE /api/auth/api-keys/<id>` -- revokes one of the calling
    admin's own keys (never another admin's, see `adminAuth.revoke_api_key`)."""
    revoked = adminAuth.revoke_api_key(get_control_db(), g.admin_user["id"], key_id)
    if not revoked:
        raise ApiError(f"no active API key {key_id} for this admin", status_code=404)
    activity_log.event("AUTH", "apikey.revoke", user=g.admin_user["username"], key_id=key_id)
    return jsonify({"status": "ok"})
