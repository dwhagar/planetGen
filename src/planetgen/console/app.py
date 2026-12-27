# planetgen/console/app.py

"""
The engine console's Flask app (OPS.437). It signs an admin in with the site's own session cookie (`api.authz`, the same `admin_sessions` rows), so there is no second password: a visitor with no session goes to the site's login and
comes back. It reads the ledger in MySQL and the engine's event stream in Redis and never starts or stops the engine; the controls it offers are the site's own work API (`api.workqueue`), mounted again under `/engine/api/work`
so the browser reaches them on this app's socket.

Routes: `GET /engine/` the live page; `GET /engine/events` the event stream (`queue/eventstream.py`); and the work API under `/engine/api/work`. Everything else is a 404.
"""

import json
import os

from flask import (
    Blueprint,
    Flask,
    Response,
    jsonify,
    redirect,
    render_template,
    request,
    stream_with_context,
)

from planetgen.api import ids
from planetgen.api.authz import _current_admin as current_admin_or_none
from planetgen.api.common import ApiError, close_control_db
from planetgen.api.config import Config
from planetgen.api.workqueue import _connection
from planetgen.api.workqueue import bp as workqueue_bp
from planetgen.queue import eventstream
from planetgen.util import log, sse

PREFIX = "/engine"
"""str: Where Apache proxies the console (`examples/apache/planetgen.conf.example`), and where every route of the app lives."""

bp = Blueprint("console", __name__, url_prefix=PREFIX)
"""flask.Blueprint: The page and its event stream."""


def _login_redirect():
    """The site's login page, which brings the admin back to the page they asked for."""
    return redirect("/login?next=" + PREFIX + "/", code=302)


@bp.route("/")
def page():
    """`GET /engine/` -- the live page: the engine's health, its live runs with their counts and the controls, kept up to date by the event stream. A visitor with no admin session goes to the site's login."""
    admin = current_admin_or_none()
    if admin is None:
        return _login_redirect()
    response = Response(render_template("console.html", poll_seconds=eventstream.POLL_FALLBACK_SECONDS))
    response.headers["Cache-Control"] = "no-store"
    return response


@bp.route("/events")
def events():
    """
    `GET /engine/events` -- the engine's live event stream (OPS.436, `queue/eventstream.py`), as Server-Sent Events: a `snapshot` first, then each `engine` event as it happens, `resync` when the client's `Last-Event-ID` is older than the
    capped stream holds, `down` when Redis does not answer. The response ends by itself after `eventstream.SECONDS` and the browser reconnects with its last id, so it misses nothing. `?last=` stands for the header where a client cannot set it.
    An admin only: no session is a 401, not a redirect, because an `EventSource` cannot follow one.
    """
    if current_admin_or_none() is None:
        raise ApiError("Sign in to see the engine.", 401)
    connection = _connection()
    last = request.headers.get("Last-Event-ID") or request.args.get("last") or None

    def body():
        if connection is None:
            yield sse.retry(eventstream.RETRY_MILLISECONDS)
            yield sse.frame("down", json.dumps({"reason": "Redis does not answer", "poll_seconds": eventstream.POLL_FALLBACK_SECONDS}))
            return
        yield from eventstream.stream(connection, last)

    response = Response(stream_with_context(body()), mimetype="text/event-stream")
    response.headers["Cache-Control"] = "no-store"
    response.headers["X-Accel-Buffering"] = "no"          # nginx: pass events through
    return response


def create_app(config_object=Config):
    """The console's app, built from `config_object` (the site's own `Config`, so it reads the same `config.json` and the same databases)."""
    app = Flask("planetgen_console", root_path=os.path.dirname(os.path.abspath(__file__)), static_url_path=PREFIX + "/static", static_folder="static")
    app.config.from_object(config_object)
    ids.install(app)
    app.register_blueprint(bp)
    app.register_blueprint(workqueue_bp, url_prefix=PREFIX + "/api/work", name="console_work")
    app.teardown_appcontext(close_control_db)

    @app.errorhandler(ApiError)
    def _api_error(exc):
        """An `ApiError` a route raised, as the JSON `{"error": message}` the page reads."""
        response = jsonify({"error": exc.message, **(exc.extra or {})})
        response.status_code = exc.status_code
        return response

    @app.errorhandler(404)
    def _not_found(_exc):
        """A path the console does not have: a plain 404 with no page and no stack."""
        return jsonify({"error": "Not found."}), 404

    @app.errorhandler(Exception)
    def _unexpected(exc):
        """Anything else: logged, and a plain 500 that says nothing of the code."""
        log.swallowed("console/app", "request", exc)
        return jsonify({"error": "The console could not answer."}), 500

    return app
