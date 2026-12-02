# planetgen/web/admin_pages.py

"""
The admin pages: `/login`, `/logout`, `/account` (change username/
password), `/admin` (the admin hub and API keys) and
`/admin/stats` (server health and database statistics). They replace
`login.py`, `logout.py`, `changecreds.py`, `admin.py` and
`adminstats.py`. Beside them: `/login/code` (the second step of a
two-factor login), `/account/two-factor` and `/account/avatar` (the two
other forms of the account page), the Stats page's three buttons
(`/admin/stats/generation-reset`, `/admin/stats/naming-key`,
`/admin/stats/lockouts`) and `/admin/generated` (what a run has made so
far, ADM.151).

Sessions work exactly as they did on CGI: the views call the same
`apiclient.auth_*` functions (in-process, see `transport.py`), and the
API's own `/api/auth/*` routes decide the session cookie. Whatever
`Set-Cookie` headers they send back are relayed onto the page's response
verbatim (`_relay`), so the cookie keeps the API's HttpOnly/Secure/
SameSite=Strict attributes and the login route keeps its own per-address
rate limit (`api.auth.LOGIN_RATE_LIMIT`; the transport passes the
visitor's address through).

Rules every view here follows:

- Every form that changes something is a POST carrying `csrf_field()`
  (checked app-wide by `csrf.protect`), answered with a 303 redirect to a
  GET page (POST-redirect-GET). What the POST did (a new API key, a
  message, an error) reaches that GET page through a one-shot signed
  cookie (`_flash`, scoped to `/admin`; that page and `/admin/stats`
  under it read it), never the URL. The one exception is a form that
  must be shown again with an inline error and the visitor's input
  (a wrong password on `/login` or `/account`): that answers the POST
  directly, and nothing changed.
- `GET /logout` changes nothing: it shows a button that POSTs.
- A visitor who isn't logged in goes to `/login?next=<this page>`;
  `next` is only ever followed when it is a local path (`safe_next`).
  An admin still on the seeded default credentials goes to `/account`
  first.
- Responses are `Cache-Control: no-store` (a new API key, admin data).
"""

import base64
import os
import re
import shutil
import time
from urllib.parse import urlsplit

from flask import abort, current_app, make_response, redirect, request, url_for
from itsdangerous import BadSignature, URLSafeTimedSerializer

from planetgen.admin import maintenance
from planetgen.generation import steps
from planetgen.physics import mathcheck
from planetgen.queue import diskgate, pressure
from planetgen.web import assets
from planetgen.web.lib import apiclient
from planetgen.util.format import format_bytes
from planetgen.web.lib.fmt import format_duration_seconds, format_number, utc_time_html
from planetgen.web.lib import tilecache
from planetgen.web.lib.datatable import Column, Facet, Result, Table, in_memory, time_text

from . import bp, csrf, tables
from .helpers import crumb, current_admin, db_name, page_url, render_page, trusted_html

# ---------------------------------------------------------------------
# Redirect targets
# ---------------------------------------------------------------------

_CONTROL_CHARS = re.compile(r"[\x00-\x20\x7f\\]")
"""re.Pattern: What a `next` path may not hold (`safe_next`): a control character, a space, DEL or a backslash."""


def safe_next(value, default=None):
    """
    `value` if it is a local path on this site (`/admin/stats?names_page=2`),
    else `default` (the admin page when not given). Rejects anything a
    browser could resolve to another origin: absolute URLs, scheme-relative
    `//host`, backslashes (`/\\host`), whitespace and control characters.
    """
    if default is None:
        default = page_url("admin")
    if not value or not isinstance(value, str) or len(value) > 2000:
        return default
    if not value.startswith("/") or value.startswith("//") or _CONTROL_CHARS.search(value):
        return default
    parts = urlsplit(value)
    if parts.scheme or parts.netloc:
        return default
    return value


def came_from(own_path):
    """
    The admin page the visitor opened this page from (the referrer, when it is a page of this site under `/admin`
    and not `own_path` itself, e.g. after a Refresh link), else `""`. A button that ends the page's own subject
    (canceling the job it shows) returns here as `next`, through `safe_next`.
    """
    parts = urlsplit(request.referrer or "")
    if parts.netloc != request.host or not parts.path.startswith("/admin") or parts.path == own_path:
        return ""
    return safe_next(parts.path + (f"?{parts.query}" if parts.query else ""), default="")


def _here():
    """This request's path and query, for a `?next=` back to it."""
    query = request.query_string.decode("utf-8", errors="replace")
    return f"{request.path}?{query}" if query else request.path


def _see_other(location):
    """A 303 (the POST-redirect-GET answer) to a local `location`."""
    return _no_store(redirect(location, code=303))


def _login_redirect():
    """A 302 to `/login?next=<this page>`, not to be stored."""
    return _no_store(redirect(url_for("web.login", next=_here()), code=302))


def _no_store(response):
    """`response` (anything a view may return) as a response with `Cache-Control: no-store`."""
    response = make_response(response)
    response.headers["Cache-Control"] = "no-store"
    return response


def _relay(response, set_cookie_headers):
    """Adds the API's `Set-Cookie` headers to `response` unchanged."""
    for header in set_cookie_headers or ():
        response.headers.add("Set-Cookie", header)
    return response


def _cookie_header():
    """The request's `Cookie` header as it came, for the `apiclient` calls made in the visitor's name; `None` without one."""
    return request.headers.get("Cookie")


def _require_admin(fresh=True):
    """
    The logged-in admin, or a redirect response: to `/login?next=...`
    when nobody is logged in, and (with `fresh`) to `/account?next=...`
    while the admin is still on the seeded default credentials.

    Returns:
        tuple: `(admin, None)` or `(None, response)`.
    """
    admin = current_admin()
    if admin is None:
        return None, _login_redirect()
    if fresh and admin.get("must_change_credentials"):
        return None, _no_store(redirect(url_for("web.account", next=_here()), code=302))
    return admin, None


def _api_message(exc):
    """The API's own message from an `ApiError` (`apiclient.message_of`)."""
    return apiclient.message_of(exc)


# ---------------------------------------------------------------------
# One-shot messages across a redirect
# ---------------------------------------------------------------------

FLASH_COOKIE = "pg_flash"
_FLASH_MAX_AGE = 300
"""The name of the one-shot message cookie (`_flash`) and how long it lives, in seconds."""


def _flash_path():
    """The flash cookie's `Path`: `/admin`, the only page that reads it
    (`_take_flash`). Signed is not encrypted, and a flash can carry a new
    API key's raw value, so the browser must not send it with every
    request to the site (logs, other pages, a proxy's headers) -- only
    back to `/admin` (and the pages under it), which consumes it."""
    return url_for("web.admin")


def _flash_serializer():
    """The serializer that signs and reads the flash cookie: the app's `SECRET_KEY` under this cookie's own salt."""
    return URLSafeTimedSerializer(current_app.config["SECRET_KEY"], salt="planetgen-web-flash")


def _flash(response, **data):
    """
    Attaches `data` (a new API key, a message, an error) to a redirect
    for the next GET to show once. Signed with `SECRET_KEY` so it can't
    be forged, HttpOnly, SameSite=Strict, Secure like the session cookie,
    sent back only to `/admin` (`_flash_path`), and gone after five
    minutes or the next `/admin` or `/admin/stats` view, whichever is first.
    """
    response.set_cookie(
        FLASH_COOKIE, _flash_serializer().dumps(data),
        max_age=_FLASH_MAX_AGE, httponly=True, samesite="Strict", path=_flash_path(),
        secure=current_app.config.get("SESSION_COOKIE_SECURE", True),
    )
    return response


def _take_flash():
    """This request's flashed data (`{}` for none or a bad signature)."""
    raw = request.cookies.get(FLASH_COOKIE)
    if not raw:
        return {}
    try:
        data = _flash_serializer().loads(raw, max_age=_FLASH_MAX_AGE)
    except BadSignature:
        return {}
    return data if isinstance(data, dict) else {}


def _render(template, flashed=False, **kwargs):
    """`render_page` plus `no-store`, clearing the flash cookie if this
    page consumed one."""
    response = _no_store(render_page(template, **kwargs))
    if flashed and request.cookies.get(FLASH_COOKIE):
        response.delete_cookie(FLASH_COOKIE, path=_flash_path(), samesite="Strict", httponly=True,
                               secure=current_app.config.get("SESSION_COOKIE_SECURE", True))
    return response


# ---------------------------------------------------------------------
# /login, /logout, /account
# ---------------------------------------------------------------------

def _login_page(next_url, error=None, username="", status=200, pending=None):
    """The login form (`login.html`), answered with `status`: `error` and the typed `username` are shown again, and `pending`
    (the signed value of the first step) makes it the form that asks for the two-factor code."""
    return _render(
        "login.html", title="Admin Login", section="login", breadcrumbs=[crumb("Login")],
        description="Sign in to administer this planetGen site.",
        error=error, username=username, next_url=next_url, status=status, pending=pending,
    )


def _signed_in(result, set_cookie_headers, next_url):
    """The answer to a login that succeeded: a 303 to `next_url`, by way of `/account` while the default credentials have to
    be changed, with the API's session cookie relayed."""
    if result.get("must_change_credentials"):
        destination = url_for("web.account", next=next_url)
    else:
        destination = next_url
    return _relay(_see_other(destination), set_cookie_headers)


@bp.route("/login", methods=["GET", "POST"])
def login():
    """The login form. A successful login goes to `next` (or `/admin`),
    by way of `/account` while the default credentials are in use."""
    next_url = safe_next(request.values.get("next"))
    if request.method in ("GET", "HEAD"):  # HEAD is a GET without the body, never the POST branch
        admin = current_admin()
        if admin is not None and not admin.get("must_change_credentials"):
            return _no_store(redirect(next_url, code=302))
        return _login_page(next_url)

    username = request.form.get("username", "")
    password = request.form.get("password", "")
    if not username.strip() or not password:
        return _login_page(next_url, error="Enter a username and password.", username=username)
    try:
        result, set_cookie_headers = apiclient.auth_login(username, password, _cookie_header())
    except apiclient.ApiError as exc:
        if exc.status_code == 401:
            # 401, not 200, so the web server's access log shows a failed
            # login too (SEC.20).
            return _login_page(next_url, error="Invalid username or password.", username=username, status=401)
        if exc.status_code == 429:
            return _login_page(next_url, error=_too_many_message(exc), username=username, status=429)
        if exc.status_code == 400:
            return _login_page(next_url, error=_api_message(exc), username=username)
        raise
    if result.get("totp_required"):
        # Right password; now the authenticator code (SEC.26).
        return _login_page(next_url, username=username, pending=result["pending"])
    return _signed_in(result, set_cookie_headers, next_url)


@bp.route("/login/code", methods=["POST"])
def login_code():
    """The second step of a two-factor login: the authenticator (or
    recovery) code, with the signed `pending` value the first step gave."""
    next_url = safe_next(request.values.get("next"))
    pending = request.form.get("pending", "")
    code = request.form.get("code", "")
    username = request.form.get("username", "")
    if not pending:
        return _login_page(next_url, error="Enter your username and password first.", username=username)
    if not code.strip():
        return _login_page(next_url, error="Enter the code from your authenticator app.", username=username,
                           pending=pending)
    try:
        result, set_cookie_headers = apiclient.auth_login_totp(pending, code, _cookie_header())
    except apiclient.ApiError as exc:
        if exc.status_code == 401:
            message = _api_message(exc)
            if "password" in message:
                return _login_page(next_url, error=_sentence(message), username=username,
                                   status=401)
            return _login_page(next_url, error="That code isn't right. Try the newest one.", username=username,
                               pending=pending, status=401)
        if exc.status_code == 429:
            return _login_page(next_url, error=_too_many_message(exc), username=username, status=429)
        if exc.status_code == 400:
            return _login_page(next_url, error=_api_message(exc), username=username, pending=pending)
        raise
    return _signed_in(result, set_cookie_headers, next_url)


@bp.route("/logout", methods=["GET", "POST"])
def logout():
    """`GET` asks to confirm (it changes nothing); `POST` ends the
    session, clearing the cookie, and goes home."""
    if request.method in ("GET", "HEAD"):  # HEAD is a GET without the body, never the POST branch
        return _render(
            "logout.html", title="Log out", breadcrumbs=[crumb("Log out")], admin=current_admin(),
        )
    set_cookie_headers = apiclient.auth_logout(_cookie_header())
    return _relay(_see_other(url_for("web.index")), set_cookie_headers)


def _sentence(message):
    """The API's message as a sentence of the page: a capital first letter and a full stop."""
    return message[0].upper() + message[1:] + "."


def _too_many_message(exc):
    """The message for a 429 from a password check: a lockout (per address
    or per username, `api/loginguard.py`) names its wait; the per-address
    rate limit doesn't."""
    message = _api_message(exc)
    if "try again in" in message:
        return _sentence(message.replace("; try", ". Try"))
    return "Too many login attempts. Wait a minute, then try again."


def _account_page(admin, next_url, error=None, new_username=None, status=200, totp=None, avatar=None):
    """`totp`: what the two-factor section shows -- `error`, `message`,
    `setup` (the API's setup response), `recovery_codes`. `avatar`: what the picture section says -- `error`,
    `message`."""
    totp = dict(totp or {})
    if not admin.get("must_change_credentials"):
        try:
            totp.setdefault("status", apiclient.auth_totp_status(_cookie_header()))
        except apiclient.ApiClientError:
            totp["status"] = None  # e.g. before update.sh made admin_totp
    if totp.get("setup", {}).get("qr_svg"):
        totp["qr"] = trusted_html(totp["setup"]["qr_svg"])
    return _render(
        "account.html", title="Change Credentials", section="account",
        breadcrumbs=[crumb("Admin", "admin"), crumb("Account")],
        admin=admin, error=error, next_url=next_url,
        new_username=admin["username"] if new_username is None else new_username,
        forced=bool(admin.get("must_change_credentials")), status=status, totp=totp, avatar=avatar or {},
        max_avatar_text=format_bytes(assets.MAX_BYTES),
    )


@bp.route("/account/two-factor", methods=["POST"])
def account_two_factor():
    """Turn two-factor sign-in on (set up, then confirm with a code) or
    off (SEC.26)."""
    admin, bounce = _require_admin(fresh=True)
    if bounce is not None:
        return bounce
    next_url = safe_next(request.values.get("next"))
    action = request.form.get("action")
    cookies = _cookie_header()
    try:
        if action == "setup":
            setup = apiclient.auth_totp_setup(cookies, request.form.get("current_password", ""))
            return _account_page(admin, next_url, totp={"setup": setup})
        if action == "confirm":
            codes = apiclient.auth_totp_confirm(cookies, request.form.get("code", ""))["recovery_codes"]
            return _account_page(admin, next_url, totp={"recovery_codes": codes,
                                                        "message": "Two-factor sign-in is on."})
        if action == "disable":
            set_cookie_headers = apiclient.auth_totp_disable(cookies, request.form.get("current_password", ""),
                                                             request.form.get("code", ""))
            return _relay(_account_page(admin, next_url, totp={"message": "Two-factor sign-in is off."}),
                          set_cookie_headers)
    except apiclient.ApiError as exc:
        if exc.status_code == 429:
            return _account_page(admin, next_url, totp={"error": _too_many_message(exc)}, status=429)
        if exc.status_code in (400, 401):
            message = _api_message(exc)
            totp = {"error": _sentence(message)}
            if action == "confirm":
                # Show the same QR code again (the pending secret is
                # unchanged); the form carried it back.
                secret = request.form.get("secret", "")
                if secret:
                    from planetgen.admin import auth as admin_auth
                    uri, qr_svg = admin_auth.totp_enrolment(secret, admin["username"])
                    totp["setup"] = {"secret": secret, "uri": uri, "qr_svg": qr_svg}
            return _account_page(admin, next_url, totp=totp, status=400)
        raise
    return _account_page(admin, next_url, totp={"error": "Unknown action."}, status=400)


@bp.route("/account/avatar", methods=["POST"])
def account_avatar():
    """Set (a file in the form) or, with `remove`, clear the signed-in account's picture (SEC.36)."""
    admin, bounce = _require_admin(fresh=True)
    if bounce is not None:
        return bounce
    next_url = safe_next(request.values.get("next"))
    cookies = _cookie_header()
    try:
        if request.form.get("remove"):
            apiclient.auth_avatar_remove(cookies)
            message = "Your picture is removed."
        else:
            upload = request.files.get("file")
            data = upload.read(assets.MAX_BYTES + 1) if upload else b""
            if not data:
                return _account_page(admin, next_url, avatar={"error": "Choose a file to upload."}, status=400)
            if len(data) > assets.MAX_BYTES:
                return _account_page(admin, next_url, status=400, avatar={
                    "error": f"The file is larger than {format_bytes(assets.MAX_BYTES)}."})
            apiclient.auth_avatar_set(cookies, base64.b64encode(data).decode("ascii"))
            message = "Your picture is saved."
        admin = apiclient.auth_me(cookies) or admin
    except apiclient.ApiError as exc:
        if exc.status_code == 422:
            return _account_page(admin, next_url, avatar={"error": _api_message(exc)}, status=422)
        raise
    return _account_page(admin, next_url, avatar={"message": message})


@bp.route("/account", methods=["GET", "POST"])
def account():
    """Change the logged-in admin's username and password (forced while
    the seeded defaults are in use, voluntary otherwise)."""
    admin, bounce = _require_admin(fresh=False)
    if bounce is not None:
        return bounce
    next_url = safe_next(request.values.get("next"))
    if request.method in ("GET", "HEAD"):  # HEAD is a GET without the body, never the POST branch
        return _account_page(admin, next_url)

    new_username = request.form.get("new_username", "")
    try:
        _result, set_cookie_headers = apiclient.auth_change_credentials(
            _cookie_header(),
            current_password=request.form.get("current_password", ""),
            new_username=new_username,
            new_password=request.form.get("new_password", ""),
        )
    except apiclient.ApiError as exc:
        if exc.status_code in (400, 401):
            return _account_page(admin, next_url, error=_api_message(exc), new_username=new_username)
        if exc.status_code == 429:
            # A wrong current password counts as a failed login (SEC.23).
            return _account_page(admin, next_url, error=_too_many_message(exc), new_username=new_username,
                                 status=429)
        raise
    response = _see_other(next_url)
    if next_url.split("?", 1)[0] == url_for("web.admin"):
        _flash(response, message="Your username and password were changed.")
    return _relay(response, set_cookie_headers)


# ---------------------------------------------------------------------
# /admin
# ---------------------------------------------------------------------

def _admin_only():
    """The admin tables' JSON routes answer an admin only (403 otherwise, not a login redirect)."""
    _identity, bounce = _require_admin()
    if bounce is not None:
        abort(403)


def _key_cells(key):
    """One API key as the cells of its row: the label, the start of the key, the scopes, when it was created, last used
    ("never") and when it expires ("never"), its status, and for a key not revoked the Revoke form."""
    revoked = key.get("revoked_at")
    action = {"text": ""}
    if not revoked:
        action = {"text": "", "form": {
            "action": url_for("web.admin"), "button": "Revoke", "label": f"Revoke {key['label']}",
            "fields": [["action", "revoke_key"], ["key_id", key["id"]], [csrf.FIELD_NAME, csrf.csrf_token()]]}}
    expires = key.get("expires_at")
    return [{"text": key["label"]}, {"text": key.get("key_prefix") or ""},
            {"text": ", ".join(key.get("scopes") or [])}, {"text": time_text(key.get("created_at"))},
            {"text": time_text(key.get("last_used_at")) or "never"},
            {"text": time_text(expires) if expires else "never"},
            {"text": f"revoked {time_text(revoked)}" if revoked else "active"}, action]


def _keys_load(state, limit, offset, want_facets):
    """The API keys table's page of rows, for an admin only: the API's list of keys, sorted, filtered by status and cut to
    the page in memory (`datatable.in_memory`)."""
    _admin_only()
    keys = apiclient.auth_list_api_keys(_cookie_header())
    return in_memory(
        keys, state, limit, offset, want_facets,
        {"label": lambda k, desc: k["label"].casefold(), "created": lambda k, desc: k.get("created_at") or None,
         "last_used": lambda k, desc: k.get("last_used_at") or None,
         "expires": lambda k, desc: k.get("expires_at") or None,
         "status": lambda k, desc: bool(k.get("revoked_at"))},
        {"keys_status": lambda k: "revoked" if k.get("revoked_at") else "active"}, _key_cells)


KEYS_TABLE = tables.register(Table(
    "api-keys", "API keys",
    [Column("label", "Label"), Column("prefix", "Starts with", sortable=False),
     Column("scopes", "Scopes", sortable=False), Column("created", "Created"), Column("last_used", "Last used"),
     Column("expires", "Expires"), Column("status", "Status"), Column("action", "Action", sortable=False)],
    _keys_load, facets=[Facet("keys_status", "Status")], prefix="keys_", noun=("key", "keys"), default_sort="created",
))
"""Table: The API keys table of `/admin` (`api-keys`, parameters prefixed `keys_`): sorted by Created unless asked otherwise,
with a Status filter."""


def _admin_action(cookie_header):
    """
    Runs one `POST /admin` form. Returns `(flash data, anchor)`.
    """
    action = request.form.get("action")
    try:
        if action == "create_key":
            label = request.form.get("label", "").strip()
            if not label:
                return {"error": "Label is required."}, "api-keys"
            scopes = [scope for scope in request.form.getlist("scope") if scope]
            expires_text = request.form.get("expires_days", "").strip()
            try:
                expires_days = float(expires_text) if expires_text else None
            except ValueError:
                return {"error": "Days until it expires must be a number."}, "api-keys"
            new_key = apiclient.auth_create_api_key(cookie_header, label, scopes or None, expires_days)
            return {"new_key": {"label": new_key["label"], "key": new_key["key"]}}, "new-key"
        if action in ("maintenance_on", "maintenance_off"):
            admin = current_admin()
            who = admin["username"] if admin else None
            try:
                if action == "maintenance_off":
                    maintenance.turn_off(by=who)
                    return {"message": "Maintenance mode is off. The site is open to everyone."}, "maintenance"
                maintenance.turn_on(request.form.get("eta", ""), by=who)
            except (ValueError, maintenance.MaintenanceWriteError) as exc:
                if isinstance(exc, maintenance.MaintenanceWriteError):
                    current_app.logger.error("%s", exc)
                return {"error": str(exc)}, "maintenance"
            return {"message": "Maintenance mode is on. Only admins can use the site."}, "maintenance"
        if action == "check_math":
            results = mathcheck.run_all()
            summary = mathcheck.format_report(results).splitlines()[-1]
            failed = bool(mathcheck.failures(results))
            if failed:
                current_app.logger.error("%s", mathcheck.format_report(results))
                summary += " Run 'planetgen check-math -v' on the server for the details."
            return {"math_check": {"failed": failed, "text": summary}}, "math-check"
        if action == "revoke_key":
            try:
                key_id = int(request.form.get("key_id", ""))
            except ValueError:
                return {"error": "Invalid key id."}, "api-keys"
            apiclient.auth_revoke_api_key(cookie_header, key_id)
            return {"message": "API key revoked."}, "api-keys"
    except apiclient.NotFoundError as exc:
        return {"error": str(exc) or "Not found."}, "api-keys"
    except apiclient.ApiError as exc:
        if exc.status_code is None or exc.status_code >= 500:
            raise
        return {"error": _api_message(exc)}, "api-keys"
    return {"error": "Unrecognized form action."}, None


@bp.route("/admin", methods=["GET", "POST"])
def admin():
    """The admin hub (links to the admin pages) and the API keys (a data table; create, revoke).
    A POST is one of the page's forms (`_admin_action`): a new key, a key revoked, maintenance mode on or off, or the math
    check. What it did is shown by the GET it redirects to (`_flash`)."""
    identity, bounce = _require_admin()
    if bounce is not None:
        return bounce
    cookie_header = _cookie_header()

    if request.method == "POST":
        flash, anchor = _admin_action(cookie_header)
        return _flash(_see_other(page_url("admin", _anchor=anchor)), **flash)

    keys_table = tables.render(KEYS_TABLE, request.path, anchor="api-keys")
    flashed = _take_flash()
    return _render(
        "admin.html", flashed=True, title="Admin", section="admin", breadcrumbs=[crumb("Admin")],
        admin=identity, keys_table=keys_table, maintenance=maintenance.read(), maintenance_problem=maintenance.write_problem(),
        new_key=flashed.get("new_key"), math_check=flashed.get("math_check"), message=flashed.get("message"), error=flashed.get("error"),
    )


# ---------------------------------------------------------------------
# /admin/stats
# ---------------------------------------------------------------------

def format_duration(seconds):
    """An uptime or wait on the shared period ladder
    (`format_duration_seconds`, UX.14): "45s", "12m", "3d 12h";
    "unknown" for `None`."""
    if seconds is None:
        return "unknown"
    return format_duration_seconds(seconds)


def format_count(value):
    """A count on the site's number formatter (`format_number`: whole and comma-grouped); "unknown" for `None`."""
    return "unknown" if value is None else format_number(value)


def noun_count(value, singular, plural=None):
    """A count with what it counts, for a tile whose whole text would otherwise be a bare number (UX.212): "1 sector",
    "18 jobs"; "unknown" for `None`."""
    if value is None:
        return "unknown"
    return f"{format_number(value)} {singular if value == 1 else (plural or singular + 's')}"


def tile_cache_info():
    """
    Where the galaxy node cache lives, how much it holds against its
    budget, and how much room is left on that disk. Reads the directory
    without creating it (unlike `tilecache.cache_dir`).
    """
    configured = tilecache.configured_cache_dir()
    info = {
        "enabled": configured is not None,
        "dir": configured,
        "exists": False,
        "size_bytes": 0,
        "files": 0,
        "max_bytes": tilecache.max_cache_bytes(),
        "disk_free_bytes": None,
        "disk_total_bytes": None,
    }
    if configured is None or not os.path.isdir(configured):
        return info
    info["exists"] = True
    for dirpath, _dirnames, filenames in os.walk(configured):
        for name in filenames:
            try:
                info["size_bytes"] += os.stat(os.path.join(dirpath, name)).st_size
                info["files"] += 1
            except OSError:
                continue
    try:
        usage = shutil.disk_usage(configured)
        info["disk_free_bytes"], info["disk_total_bytes"] = usage.free, usage.total
    except OSError:
        pass
    return info


def folder_rows():
    """
    The folders that grow on their own, as the Server health table shows them after the tile cache (OPS.327): `[{"label", "path", "text", "words", "level"}]` for the downloaded datasets and numba's compiled kernels
    (`queue.diskgate.cache_places`), each with the free space of its drive and, before the drive is full, what `diskgate.LEVEL_WORDS` says of it. The kernels also say their size, and say so when it is over
    `KERNEL_CACHE_WARN_BYTES`. The tile cache's own row is made from `tile_cache_info()` in `_health`.
    """
    rows = []
    kernels = diskgate.kernel_cache_dir()
    for name, path in diskgate.cache_places():
        if name == "the tile cache":
            continue
        view = diskgate.folder_view(name, path)
        free = "unknown" if view["free_bytes"] is None else f"{format_bytes(view['free_bytes'])} free on disk"
        text, words, level = free, view["words"], view["level"]
        if path == kernels:
            size, files = diskgate.folder_size(path)
            text = f"{format_bytes(size)} ({format_count(files)} files), {free}"
            if size >= diskgate.KERNEL_CACHE_WARN_BYTES:
                words = f"over {format_bytes(diskgate.KERNEL_CACHE_WARN_BYTES)}, clear it and the kernels compile again" + (f"; {words}" if words else "")
                level = max(level, pressure.PRESSED)
        rows.append({"label": {"the datasets folder": "Datasets", "the compiled-kernel folder": "Compiled kernels (numba)"}.get(name, name), "path": path, "text": text, "words": words, "level": level})
    return rows


def _disk_tile(disk):
    """The free space of the drive holding the database's data, with the path measured; "unknown" and why
    when it can't be measured from here (never the boot drive's numbers)."""
    if not disk:
        return "unknown"
    if not disk.get("measured"):
        return f"unknown ({disk.get('note') or 'not measurable from this machine'})"
    return f"{format_bytes(disk['free_bytes'])} of {format_bytes(disk['total_bytes'])} on {disk['where']}"


def redis_text(info):
    """
    The Stats page's Redis row (ADM.54): whether it answers, then the settings that decide whether queued work
    survives a restart (append-only file, memory policy), the memory used, the last save and the live workers.
    "unknown" when the API sent no Redis block.
    """
    if not info:
        return "unknown"
    if not info.get("answering"):
        return f"not answering at {info.get('url') or 'its address'}: {info.get('error') or 'no reason given'}"
    used = info.get("used_memory_bytes")
    limit = info.get("maxmemory_bytes")
    ago = info.get("last_save_seconds_ago")
    save = ("no save yet" if ago is None else
            f"last save {'failed' if not info.get('last_save_ok') else 'ok'} {format_duration(ago)} ago")
    parts = [
        f"answering at {info['url']} (version {info.get('version') or 'unknown'}, up {format_duration(info.get('uptime_seconds'))})",
        "append-only file " + ("on" if info.get("aof_enabled") else "off (a restart loses queued work)"),
        f"memory policy {info.get('maxmemory_policy') or 'unknown'}",
        (f"{format_bytes(used)} used" + (f" of {format_bytes(limit)}" if limit else " (no limit)")) if used is not None
        else "memory used unknown",
        save,
        f"{format_count(info['workers'])} worker(s) alive" if info.get("workers") is not None else "workers unknown",
    ]
    return "; ".join(parts)


def _disk_warning(level, words=None):
    """The badge of a folder's drive on the Server health table (OPS.327): `{"text", "css"}` once the drive is pressed or starved (`words` replaces the level's own words), `None` while it is calm. The words
    say it, not only the colour."""
    if level <= pressure.CALM:
        return None
    return {"text": words or diskgate.LEVEL_WORDS[level], "css": "disk-starved" if level >= pressure.STARVED else "disk-pressed"}


def _health(stats, api_ms, cache):
    """
    The Server health panel of the Stats page.

    Args:
        stats (dict): The API's `admin_stats` answer.
        api_ms (float): How long that call took, in milliseconds.
        cache (dict): `tile_cache_info()`.

    Returns:
        dict: `status` ("healthy", "schema out of date" or "database unreachable"), `rows` (`[(label, text)]`: the API's
            response time, versions and uptime, the Python, the load, the memory, MySQL and Redis), the tile cache's line in
            three parts (`cache_text`, `cache_dir`, `cache_tail`) with `cache_warning` for its drive, `folders` (the other
            folders that grow, `folder_rows`, each with its `warning`) and `database_error` (why the database can't be
            reached, else `None`).
    """
    api = stats["api"]
    mysql = stats.get("mysql") or {}
    database = stats["database"]
    if database["reachable"] and database.get("schema_current"):
        status = "healthy"
    elif database["reachable"]:
        status = "schema out of date"
    else:
        status = "database unreachable"
    memory = api.get("memory")
    load = api.get("load_average")
    cache_level = pressure.CALM
    if not cache["enabled"]:
        cache_text, cache_dir, cache_tail = "disabled (max size is 0)", None, ""
    elif not cache["exists"]:
        cache_text, cache_dir, cache_tail = "", cache["dir"], " doesn't exist yet"
    else:
        if cache["disk_free_bytes"] is not None and cache.get("disk_total_bytes"):
            cache_level = diskgate.level_of(cache["disk_free_bytes"], cache["disk_total_bytes"])
        free = format_bytes(cache["disk_free_bytes"]) if cache["disk_free_bytes"] is not None else "unknown"
        cache_text = (f"{format_bytes(cache['size_bytes'])} of {format_bytes(cache['max_bytes'])} "
                      f"({format_count(cache['files'])} files) in ")
        cache_dir, cache_tail = cache["dir"], f", {free} free on disk"
    return {
        "status": status,
        "rows": [
            ("API response", f"{format_duration_seconds(api_ms / 1000.0)} (queries took {format_duration_seconds(stats.get('query_ms', 0) / 1000.0)})"),
            ("API version", api["api_version"]),
            ("Release", api["version"]),
            ("API uptime", format_duration(api["uptime_seconds"])),
            ("Python", f"{api['python_version']} ({api['python_prefix']})"
             if api.get("python_prefix") else api["python_version"]),
            ("Libraries from", api.get("libraries_dir") or "unknown"),
            ("Load average (1/5/15 min)", " / ".join(f"{value:.2f}" for value in load) if load else "unknown"),
            ("Memory", f"{format_bytes(memory['available_bytes'])} free of {format_bytes(memory['total_bytes'])}"
             if memory else "unknown"),
            ("MySQL version", mysql.get("version") or "unknown"),
            ("MySQL uptime", format_duration(mysql.get("uptime_seconds"))),
            ("MySQL connections", format_count(mysql.get("threads_connected"))),
            ("Redis", redis_text(stats.get("redis"))),
        ],
        "cache_text": cache_text,
        "cache_dir": cache_dir,
        "cache_tail": cache_tail,
        "cache_warning": _disk_warning(cache_level),
        "folders": [dict(row, warning=_disk_warning(row["level"], row["words"])) for row in folder_rows()],
        "database_error": None if database["reachable"] else database.get("detail", ""),
    }


def bright_star_text(database):
    """
    The Stats page's bright-star row: how many stars the plan's scatter
    pre-placed and how many of them a sector fill has built into a system
    (`database["bright_stars"]`, `db.stats.bright_star_counts`). Falls
    back to the `bright_stars` table's estimated row count when the API
    doesn't send the counts.
    """
    counts = database.get("bright_stars")
    if counts:
        if not counts["placed"]:
            return "none pre-placed"
        return (f"{format_count(counts['placed'])} placed: {format_count(counts['filled'])} built into "
                f"systems, {format_count(counts['unfilled'])} waiting for their sectors")
    row = next((table for table in database["tables"] if table["name"] == "bright_stars"), None)
    if row is None:
        return "not tracked by this schema"
    if not row["approx_rows"]:
        return "none pre-placed"
    return f"about {format_count(row['approx_rows'])} placed in all (estimate)"


def density_text(database):
    """
    The Stats page's density row (PERF.11): the decaying average of the
    systems sector fills got against the systems the galaxy model
    expected, and how many sectors are measured or backfilled
    (`database["sector_stats"]`, `db.stats.density_stats`).
    """
    stats = database.get("sector_stats")
    if not stats:
        return "not tracked by this schema"
    backfilled = f"{format_count(stats['backfilled'])} sectors backfilled to their own level"
    if stats["ratio"] is None:
        return f"no sector filled yet; {backfilled}"
    return (f"{stats['ratio']:.2f} of the expected systems (average of {format_count(stats['fills'])} fills); "
            f"{format_count(stats['measured'])} sectors measured, {backfilled}")


def _time_or(value, missing):
    """A stats time as local-time markup, or `missing` when there is none."""
    return trusted_html(utc_time_html(value)) if value else missing


def _schema_text(database):
    """The Schema row: the stored schema version, and when it is not the one the code expects (or none is stored), what the
    code expects and what to run."""
    version = database["schema_version"]
    if database["schema_current"]:
        return f"v{version} (current)"
    if version is None:
        return f"not initialized (code expects v{database['schema_expected']}); run planetgen.cli.migrate"
    return f"v{version}, code expects v{database['schema_expected']}; run planetgen.cli.migrate"


_LEVEL_LABELS = {
    "sector": "sector vs sector",
    "system": "system vs system or sector",
}
"""dict[str, str]: What the Collided as column says for each level a name collided at; a level not listed is shown as it is."""


def _name_entry(row):
    """One "now named" row: its name, what it is, and a link."""
    if row["kind"] == "sector":
        return {"name": row["name"], "url": page_url("sector", sector_id=row["id"]), "kind": "sector"}
    return {"name": row["name"], "url": page_url("system", system_id=row["id"]), "kind": "system"}


def _names_load(state, limit, offset, want_facets):
    """The API's duplicate-names list, `limit` rows from `offset`."""
    _admin_only()
    names = apiclient.admin_duplicate_names(_cookie_header(), db_name(), limit=limit, offset=offset)
    rows = []
    for item in names["items"]:
        parts = []
        for row in item["rows"]:
            entry = _name_entry(row)
            parts += [", "] if parts else []
            parts += [{"text": entry["name"], "href": entry["url"]}, f" ({entry['kind']})"]
        rows.append([
            {"text": item["base_name"]},
            {"text": ", ".join(_LEVEL_LABELS.get(level, level) for level in item["levels"])},
            {"text": "", "parts": parts} if parts else {"text": "no rows left", "muted": True},
        ])
    return Result(rows, names["total"], None)


NAMES_TABLE = tables.register(Table(
    "duplicate-names", "Names made unique",
    [Column("base_name", "Base name", sortable=False), Column("levels", "Collided as", sortable=False),
     Column("rows", "Now named", sortable=False)],
    _names_load, prefix="names_", noun=("name", "names"),
))
"""Table: The Names made unique table of the Stats page (`duplicate-names`, parameters prefixed `names_`); no column sorts."""


def _names_panel():
    """The duplicate-names table, or the API's error when it can't be loaded."""
    try:
        return {"error": None, "table": tables.render(NAMES_TABLE, request.path, anchor="duplicate-names")}
    except apiclient.ApiError as exc:
        return {"error": _api_message(exc), "table": None}


_FAILURE_LABELS = {
    "login.failed": "Wrong username or password",
    "login.locked": "Refused while locked",
    "password.failed": "Wrong current password (account page)",
    "totp.failed": "Wrong two-factor code",
}
"""dict[str, str]: What the refused sign-ins list says for each recorded action; an action not listed is shown as recorded."""


def _failures_panel(cookie_header):
    """The newest refused sign-ins (SEC.20), for the stats page."""
    try:
        items = apiclient.admin_login_failures(cookie_header)
    except apiclient.ApiError as exc:
        return {"error": _api_message(exc), "items": []}
    return {"error": None, "items": [{
        "what": _FAILURE_LABELS.get(item["action"], item["action"]),
        "username": item["username"],
        "ip": item["ip"] or "unknown",
        "created_at": item["created_at"],
    } for item in items]}


def _lockouts_panel(cookie_header):
    """Every address and username locked right now (SEC.1, SEC.21)."""
    try:
        body = apiclient.admin_lockouts(cookie_header)
    except apiclient.ApiError as exc:
        return {"error": _api_message(exc), "items": [], "proxy_warning": False}
    return {"error": None, "proxy_warning": body.get("proxy_warning", False), "items": [{
        "scope": item["scope"],
        "what": "Address" if item["scope"] == "ip" else "Username",
        "subject": item["subject"],
        "wait": format_duration(item["retry_after"]),
        "level": item["level"],
    } for item in body["items"]]}


def _naming_panel(cookie_header, db):
    """GEN.70: the galaxy's naming key, which an admin can change."""
    try:
        body = apiclient.admin_naming_key(cookie_header, db)
    except apiclient.ApiError as exc:
        return {"error": _api_message(exc), "key": None}
    changed = body["changed_at"]
    return {
        "error": None, "key": body["key"],
        "stale_codec": body["key"] is not None and body["codec_version"] != body["current_codec_version"],
        "when": ("Changed " + _time_or(changed, "") + " by " + str(body["changed_by"])) if changed
                else ("Drawn " + _time_or(body["drawn_at"], "") if body["drawn_at"] else ""),
    }


GENERATION_KINDS = steps.STEP_KINDS
"""dict: What the Stats page calls each kind of recorded rate (PERF.32)."""


GENERATION_UNITS = {
    "sector": ("sector", "system"),
    "scatter-mass": ("layer", "star"),
    "scatter-bright": ("layer", "star"),
    "phenomena": ("layer", "object"),
    "phenomena-write": ("layer", "object"),
    "backfill": ("run", "sector"),
    "migrate": ("run", "migration"),
}
"""dict: What a task and a unit are for each recorded kind (the stats count
a sector's systems, a scatter layer's stars, a step's own units); kinds not
listed read "task" and "unit"."""


def _generation_panel(cookie_header, db):
    """PERF.10: this server's measured generation speed per density
    bucket, and this galaxy's size per star system."""
    try:
        body = apiclient.admin_generation_stats(cookie_header)
    except apiclient.ApiError as exc:
        return {"error": _api_message(exc), "rows": [], "size": None, "available": False}
    size = body["sizes"].get(db)
    objects = body.get("object_types", [])
    return {
        "error": None,
        "available": body["available"],
        "size": None if size is None else (
            f"{format_bytes(size['bytes_per_system'])} per star system "
            f"({format_count(size['systems'])} systems, {format_bytes(size['total_bytes'])})"
        ),
        "rows": [{
            "what": GENERATION_KINDS.get(row["kind"], row["kind"]),
            "task": GENERATION_UNITS.get(row["kind"], ("task", "unit"))[0],
            "unit": GENERATION_UNITS.get(row["kind"], ("task", "unit"))[1],
            "workers": format_count(row["workers"]),
            "density": f"{row['density_low']:.3g} to {row['density_high']:.3g}",
            "samples": format_count(row["samples"]),
            "per_task": format_duration_seconds(row['seconds_per_task']),
            "per_system": format_duration_seconds(row['seconds_per_system']),
            "systems": f"{row['systems_per_task']:,.1f}",
        } for row in body["buckets"]],
        "objects": _object_rows(objects),
        "stages": [{
            "stage": f"{row['stage_n']} of {row['stage_total']}: {row['label']}",
            "settings": _settings_text(row["settings"]),
            "metrics": _settings_text(row["metrics"]),
            "time": f"skipped: {row['skip_reason']}" if row["skipped"] else format_duration(row["seconds"]),
            "when": row["finished_at"],
        } for row in body.get("stages", [])],
    }


def _object_rows(summaries):
    """The Seconds per object table: `object_timing.kind_summaries` as cells, with each kind's share of all the object time."""
    total = sum(row["total_seconds"] for row in summaries)
    if total <= 0:
        return []
    return [{
        "kind": row["kind"].replace("-", " "),
        "objects": format_count(row["objects"]),
        "mean": format_duration_seconds(row["mean_seconds"]),
        "fastest": format_duration_seconds(row["fastest_seconds"]),
        "slowest": format_duration_seconds(row["slowest_seconds"]),
        "share": f"{100.0 * row['total_seconds'] / total:.1f}%",
    } for row in summaries]


def _settings_text(values):
    """`{"mass_limit_sol": 14.0, "workers": 2}` as "mass limit sol 14, workers 2"."""
    return ", ".join(f"{name.replace('_', ' ')} {value:g}" if isinstance(value, (int, float)) and not isinstance(value, bool)
                     else f"{name.replace('_', ' ')} {value}" for name, value in sorted(values.items())) or "-"


@bp.route("/admin/stats/generation-reset", methods=["POST"])
def reset_generation_stats():
    """The Stats page's "Reset stats" button (PERF.32): deletes every
    recorded generation rate."""
    _identity, bounce = _require_admin()
    if bounce is not None:
        return bounce
    try:
        deleted = apiclient.admin_reset_generation_stats(_cookie_header())
        flash = {"message": f"Generation stats reset ({deleted} rate{'s' if deleted != 1 else ''} deleted)."}
    except apiclient.ApiError as exc:
        if exc.status_code is None or exc.status_code >= 500:
            raise
        flash = {"error": _api_message(exc)}
    return _flash(_see_other(url_for("web.admin_stats", _anchor="generation-speed")), **flash)


@bp.route("/admin/stats/naming-key", methods=["POST"])
def change_naming_key():
    """The Stats page's naming key form: sets the key typed, or draws a new one."""
    _identity, bounce = _require_admin()
    if bounce is not None:
        return bounce
    try:
        if request.form.get("draw") == "1":
            apiclient.admin_set_naming_key(_cookie_header(), db_name(), draw=True)
            message = "A new naming key was drawn."
        else:
            apiclient.admin_set_naming_key(_cookie_header(), db_name(), key=request.form.get("key", ""))
            message = "The naming key was changed."
        flash = {"message": message}
    except apiclient.ApiError as exc:
        if exc.status_code is None or exc.status_code >= 500:
            raise
        flash = {"error": _api_message(exc)}
    return _flash(_see_other(url_for("web.admin_stats", _anchor="naming-key")), **flash)


@bp.route("/admin/stats/lockouts", methods=["POST"])
def lift_lockout():
    """The Stats page's "Lift" buttons: one lockout, or all of them."""
    _identity, bounce = _require_admin()
    if bounce is not None:
        return bounce
    try:
        apiclient.admin_lift_lockout(
            _cookie_header(), scope=request.form.get("scope"), subject=request.form.get("subject"),
            lift_all=request.form.get("all") == "1",
        )
    except apiclient.ApiError as exc:
        if exc.status_code is None or exc.status_code >= 500:
            raise
    return _see_other(url_for("web.admin_stats", _anchor="lockouts"))


@bp.route("/admin/stats")
def admin_stats():
    """Server health and statistics about the site's database, plus
    every name the uniqueness rules had to decorate (a data table)."""
    _identity, bounce = _require_admin()
    if bounce is not None:
        return bounce
    cookie_header = _cookie_header()
    db = db_name()
    started = time.perf_counter()
    stats = apiclient.admin_stats(cookie_header, db)
    api_ms = (time.perf_counter() - started) * 1000
    database = stats["database"]

    flashed = _take_flash()
    context = {"flash_message": flashed.get("message"), "flash_error": flashed.get("error"),
               "health": _health(stats, api_ms, tile_cache_info()), "database": database,
               "failures": _failures_panel(cookie_header), "lockouts": _lockouts_panel(cookie_header),
               "generation": _generation_panel(cookie_header, db),
               "naming": _naming_panel(cookie_header, db)}
    if database["reachable"]:
        counts = database["counts"]
        collisions = database["name_collisions"]
        stamps = {row["table"]: row for row in database["timestamps"]}
        systems_stamp = stamps.get("star_systems", {})
        context.update(
            db_tiles=[
                ("Sectors", noun_count(counts.get("sectors"), "sector")),
                ("Star systems", noun_count(counts.get("star_systems"), "system")),
                ("Size on disk", format_bytes(database["size_bytes"])),
                ("Free on its drive", _disk_tile(database.get("disk"))),
                ("Names made unique", noun_count(collisions.get("distinct_base_names"), "name")),
            ],
            db_rows=[
                ("Schema", _schema_text(database)),
                ("Generator version", str(database["generator_version"]) if "generator_version" in database else "unknown"),
                ("Last system change", _time_or(systems_stamp.get("last_modified_at"), "never")),
                ("Newest system", _time_or(systems_stamp.get("newest_created_at"), "none")),
                ("Last sector change", _time_or(stamps.get("sectors", {}).get("last_modified_at"), "never")),
                ("Bright stars", bright_star_text(database)),
                ("Sector density", density_text(database)),
            ],
            name_tiles=[
                ("Names made unique", noun_count(collisions.get("distinct_base_names"), "name")),
                ("Sector collisions", noun_count(collisions.get("sector"), "sector name")),
                ("System collisions", noun_count(collisions.get("system"), "system name")),
            ],
            names=_names_panel(),
            tables=[{
                "name": table["name"],
                "rows": format_count(table["approx_rows"]),
                "data": format_bytes(table["data_bytes"]),
                "indexes": format_bytes(table["index_bytes"]),
            } for table in database["tables"]],
        )
    return _render(
        "admin_stats.html", flashed=True, title="Server & Database Stats", section="admin_stats",
        breadcrumbs=[crumb("Admin", "admin"), crumb("Stats")], **context,
    )


# ---------------------------------------------------------------------
# /admin/generated (ADM.151)
# ---------------------------------------------------------------------

GENERATED_PAGE_SIZE = 50
"""int: Rows to a page of the Generated so far list."""

GENERATED_TABS = (("sectors", "Sectors"), ("systems", "Systems"), ("planets", "Planets"), ("moons", "Moons"))
"""tuple: The kinds the page lists, `(kind, label)`, in tab order."""

GENERATED_DEFAULT_LOOKBACK_SECONDS = 24 * 3600
"""int: How far back the list begins when no galaxy run is on record and the address names no time."""


def _generated_since(args):
    """The Unix time the list begins at: `?since=`, else the start of the latest galaxy run, else a day ago."""
    try:
        value = float(args.get("since") or "")
        if value >= 0 and value < float("inf"):
            return int(value)
    except ValueError:
        pass
    from planetgen.web import generate_page, jobs

    try:
        recent = jobs.list_jobs(limit=20)
    except OSError:
        recent = []
    for job in recent:
        if job.get("kind") in generate_page.MAKES_SYSTEMS_KINDS and job.get("started_at"):
            return int(job["started_at"])
    return int(time.time()) - GENERATED_DEFAULT_LOOKBACK_SECONDS


def _generated_row(item):
    """One row of the Generated so far table: the cells (`text`, and `href` for a link) for `item`."""
    from planetgen.web.system_pages import object_url

    row = [{"text": item["name"], "href": object_url(item["kind"], item["id"])}]
    if item["kind"] == "sector":
        return row
    if item["kind"] == "system":
        row.append({"text": item["sector_name"], "href": page_url("sector", sector_id=item["sector_id"])}
                   if item.get("sector_id") else {"text": "Standalone"})
        return row
    row.append({"text": item["system_name"], "href": page_url("system", system_id=item["star_system_id"])})
    if item["kind"] == "moon":
        row.append({"text": item.get("planet_name") or "–"})
    row.append({"text": item.get("planet_class") or "–"})
    row.append({"text": f"{format_number(round(item['radius_km']))} km"})
    return row


GENERATED_HEADS = {
    "sectors": ("Sector",),
    "systems": ("System", "Sector"),
    "planets": ("Planet", "System", "Class", "Radius"),
    "moons": ("Moon", "System", "Planet", "Class", "Radius"),
}
"""dict: The column headings of each kind's table."""


@bp.route("/admin/generated")
def admin_generated():
    """
    Generated so far (ADM.151): the sectors, systems, planets and moons a generation run has made, newest first, from a start time
    (`?since=`, Unix seconds; the start of the latest galaxy run when absent), one kind to a tab (`?kind=`) and 50 to a page (`?page=`).
    The job panel links here while a run goes, because the Galaxy Map is closed then. The list reads only the rows made since, by the key
    (`db.query.generated_since`), so it is quick and always current.
    """
    _identity, bounce = _require_admin()
    if bounce is not None:
        return bounce
    kind = request.args.get("kind") if request.args.get("kind") in dict(GENERATED_TABS) else "systems"
    since = _generated_since(request.args)
    try:
        page = max(1, int(request.args.get("page") or 1))
    except ValueError:
        page = 1
    found = apiclient.get_generated(db_name(), kind, since, limit=GENERATED_PAGE_SIZE, offset=(page - 1) * GENERATED_PAGE_SIZE)
    last = max(1, -(-found["total"] // GENERATED_PAGE_SIZE))

    def address(**changes):
        """This page's address for the kind and the start time shown, with `changes` over them."""
        return page_url("admin_generated", **{"kind": kind, "since": since, **changes})

    return _render(
        "admin_generated.html", title="Generated so far", section="admin_generated",
        breadcrumbs=[crumb("Admin", "admin"), crumb("Generated so far")],
        tabs=[{"kind": name, "label": label, "url": address(kind=name, page=None), "current": name == kind} for name, label in GENERATED_TABS],
        heads=GENERATED_HEADS[kind], rows=[_generated_row(item) for item in found["items"]], total=found["total"], kind=kind,
        since=since, page=page, last=last,
        previous_url=address(page=page - 1) if page > 1 else None, next_url=address(page=page + 1) if page < last else None,
        everything_url=address(since=0, page=None),
    )
