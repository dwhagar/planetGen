# planetgen/api/common.py

"""
Small pieces shared by `routes.py` (content-schema reads/writes) and
`auth.py`/`authz.py` (control-schema auth) -- split out here specifically
so neither of those two needs to import the other (both need `ApiError`
and a control-schema connection; only one direction would create an
import cycle otherwise).
"""

import pymysql
from flask import current_app, g, request

from planetgen import tuning
from planetgen.db.store import get_control_connection

CONTROL_DATABASE_UNAVAILABLE = "database unavailable"
"""str: What a route needing the control database says when it can't be
reached -- the same words as `routes.DATABASE_UNAVAILABLE`."""


def truth(raw, name, absent=None):
    """A `true`/`false` query parameter (`1`, `true`, `yes` / `0`, `false`, `no`): `absent` when it is not given, else an `ApiError`."""
    if raw is None:
        return absent
    value = raw.strip().lower()
    if value in ("1", "true", "yes"):
        return True
    if value in ("0", "false", "no"):
        return False
    raise ApiError(f"{name} must be true or false, got {raw!r}")


def iso_utc(value):
    """A stored UTC time (the connection's zone) as ISO text with an explicit `Z`, or `None` for none."""
    return value.isoformat() + "Z" if value else None


class ApiError(Exception):
    """
    Raised by a route to end the request with a JSON `{"error": ...}` body
    and a specific status code, handled by `planetgen/web/app.py`'s error
    handler (`_register_error_handlers`). Beats
    each route hand-rolling its own `return jsonify(...), status` for
    validation failures, so every 4xx in this API is worded and shaped the
    same way.
    """

    def __init__(self, message, status_code=400, errors=None, extra=None, headers=None):
        """
        Args:
            message (str): The words of the body's `error` key.
            status_code (int): The HTTP status of the answer; 400 when not given.
            errors, extra, headers: See the attributes of the same names below.
        """
        super().__init__(message)
        self.message = message
        self.status_code = status_code
        self.errors = errors
        """list of dict, optional: One `{"field", "message"}` per problem
        when a request body failed several checks at once (ADM.21)."""
        self.extra = extra
        """dict, optional: More keys for the error body (the scope a key
        lacked, API.9)."""
        self.headers = headers
        """dict, optional: Response headers (`Location` of a 301, GEN.1139)."""


def request_json():
    """
    `request.get_json(silent=True)` that also survives a body nested so
    deeply that the JSON parser runs out of stack (API.20): a 100,000-deep
    `[[[[...` is under `MAX_CONTENT_LENGTH` and used to end in a 500.

    Returns:
        object: The parsed body, `None` when there is none or it isn't
            usable JSON.

    Raises:
        ApiError: 400, if the body is nested too deeply to parse.
    """
    try:
        return request.get_json(silent=True)
    except RecursionError:
        raise ApiError("request body is nested too deeply") from None


def require_json_body():
    """
    Parses the request body as JSON, for every route that needs one.

    `request.get_json(silent=True)` returns `None` for a missing/empty
    body, a body that isn't valid JSON, *or* a `Content-Type` other than
    `application/json` -- this API doesn't need to tell those apart for a
    caller, they're all just "you didn't send a JSON object".

    Returns:
        dict: The parsed body.

    Raises:
        ApiError: If the body is missing, isn't valid JSON, or isn't a
            JSON *object* (a bare list/string/number is valid JSON but
            not a usable request body here).
    """
    body = request_json()
    if not isinstance(body, dict):
        raise ApiError("request body must be a JSON object")
    return body


def optional_json_body():
    """The request's JSON object, or `{}` when no body was sent; a body that is not an object is an `ApiError`."""
    body = request_json()
    if body is None:
        return {}
    if not isinstance(body, dict):
        raise ApiError("request body must be a JSON object")
    return body


def get_control_db():
    """
    Returns the request-scoped control-schema connection, opening one on
    first use against `current_app.config["CONTROL_MYSQL_CONFIG"]`.
    Reused for the lifetime of the request, then closed by
    `close_control_db` in the app's teardown handler -- exactly the
    `routes.get_db`/`close_db` pattern, mirrored here for the control
    schema instead of a content database.

    If the server can't be reached, the request ends with a 503 saying
    only "database unavailable" (the server's address goes to the log),
    the same answer the content routes give, not a 500.
    """
    if "control_db" not in g:
        try:
            g.control_db = get_control_connection(current_app.config["CONTROL_MYSQL_CONFIG"], ensure_schema=False,
                                                  lock_wait_s=tuning.WEB_LOCK_WAIT_SECONDS)
        except pymysql.err.OperationalError as exc:
            current_app.logger.error("Control database unavailable on %s %s: %s", request.method, request.path, exc)
            raise ApiError(CONTROL_DATABASE_UNAVAILABLE, status_code=503) from exc
    return g.control_db


def close_control_db(exception=None):
    """Closes the request's control-schema connection, if `get_control_db` opened one. `create_app` registers it as
    an app-context teardown, which hands it the exception that ended the request, if any (not used)."""
    db = g.pop("control_db", None)
    if db is not None:
        db.close()
