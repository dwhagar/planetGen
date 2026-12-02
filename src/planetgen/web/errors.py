# planetgen/web/errors.py

"""
HTML error pages for the Flask-served pages, with these safety rules:

- an `apiclient.NotFoundError` (a bad id, no such database) is a 404; an ID an object gave up is a 301 to the page under its current ID
  (`MovedError`) and the ID of a deleted object a 410 (`GoneError`, GEN.1139),
- an `apiclient.ApiError` the API answered with a conflict (409: the galaxy has no shape yet, an update is running) is a 409 page that says what the API said
  (MAP.405); any other (the API failed) is a 502,
- anything else is a 500 whose page says only "An unexpected error
  occurred." The traceback goes to the log (and the debug log, when
  debug is on), never into the page.

`web/app.py`'s app-wide handlers call `render_error` for any request
outside `/api`, so an unknown URL or a 405 on a page gets this HTML page,
while `/api/...` keeps its JSON errors.
"""

import os
import time

from flask import current_app, request

from planetgen.web.lib import apiclient
from planetgen.util import log
from planetgen.util.logpaths import debug_enabled

from .helpers import render_page

_TITLES = {
    400: "Bad request",
    403: "Forbidden",
    404: "Not found",
    405: "Method not allowed",
    409: "Not possible now",
    410: "Gone",
    413: "Too large",
    429: "Too many requests",
    500: "Something went wrong",
    502: "Data unavailable",
    503: "Busy",
    504: "Took too long",
}
"""dict[int, str]: The title of an error page by its status; `render_error` gives a status the table lacks "Error"."""

NO_GALAXY_TITLE = "No galaxy yet"
"""str: The title of the 404 page of a database that holds no galaxy yet (MAP.407)."""

TIMEOUT_MESSAGE = ("The database is busy (a charting run may be using it) and could not answer this page in "
                   "time, so it was stopped. The page asks again by itself in a few seconds; a narrower search "
                   "or a smaller page is quicker.")
"""str: What a page whose query hit the statement time limit (PERF.17) says."""

RETRY_AFTER_SECONDS = 10
"""int: How long a page that timed out waits before asking again (PERF.64), and what `Retry-After` says."""


def timeout_page():
    """The 504 page of a statement that hit the time limit: it reloads itself after `RETRY_AFTER_SECONDS`, so a
    page opened during a fill fills in once the database has caught up (PERF.64)."""
    html, status = render_page("error.html", title=_TITLES[504], message=TIMEOUT_MESSAGE, status=504,
                               retry_after=RETRY_AFTER_SECONDS)
    return html, status, {"Retry-After": str(RETRY_AFTER_SECONDS)}


BUSY_MESSAGE = ("The database is busy with another job and this request could not get what it needed in time. "
                "Nothing was changed; the page asks again by itself in a few seconds.")
"""str: What a page that gave up waiting for a locked row says (ADM.53)."""


def busy_page():
    """The 503 page of a request that waited too long for a row a long job holds locked; it reloads itself
    after `RETRY_AFTER_SECONDS`."""
    html, status = render_page("error.html", title=_TITLES[503], message=BUSY_MESSAGE, status=503,
                               retry_after=RETRY_AFTER_SECONDS)
    return html, status, {"Retry-After": str(RETRY_AFTER_SECONDS)}


def rebuilding_page():
    """The 503 page of a request that needs a cache being rebuilt (`admin/cachebuild.py`); it reloads itself."""
    from flask import g
    from planetgen.admin import cachebuild
    g.retry_after_fixed = True
    g.expected_unavailable = True
    html, status = render_page("error.html", title="Rebuilding", message=cachebuild.MESSAGE, status=503,
                               retry_after=cachebuild.RETRY_AFTER_SECONDS)
    return html, status, {"Retry-After": str(cachebuild.RETRY_AFTER_SECONDS), "Cache-Control": "no-store"}


def render_error(status, message):
    """
    Renders `error.html` with `status`. `message` is plain text (escaped
    by the template).
    """
    return render_page("error.html", title=_TITLES.get(status, "Error"), message=message, status=status)


def unexpected_error_message():
    """The one message a 500 page shows."""
    if debug_enabled():
        return (f"An unexpected error occurred. The traceback is in the debug log "
                f"(process {os.getpid()}, {time.strftime('%Y-%m-%d %H:%M:%S UTC', time.gmtime())}).")
    return "An unexpected error occurred."


def register(bp):
    """Error handlers for exceptions raised inside `web` views."""

    @bp.app_errorhandler(apiclient.MovedError)
    def _moved(exc):
        """A page asked for under an ID the object gave up (GEN.1139): 301 to the same page under its current ID."""
        from flask import redirect

        from planetgen.api import ids

        location = ids.redirect_location(request.path, request.query_string.decode("utf-8"), exc.retired_id or "", exc.current_id or "")
        if not exc.retired_id or not exc.current_id or location == request.full_path.rstrip("?"):
            return _not_found(exc)
        return redirect(location, 301)

    @bp.app_errorhandler(apiclient.GoneError)
    def _gone(exc):
        """The ID of a deleted object (GEN.1139): the 410 page, with what the API said."""
        log.debug(f"Gone: {exc}")
        return render_error(410, str(exc) or "This object was deleted.")

    @bp.app_errorhandler(apiclient.NoGalaxyError)
    def _no_galaxy(exc):
        """A database that holds no galaxy yet (MAP.407): a 404 page under `NO_GALAXY_TITLE`, with what the API said."""
        log.debug(f"No galaxy yet on {request.path}: {exc}")
        return render_page("error.html", title=NO_GALAXY_TITLE, message=str(exc), status=404)

    @bp.app_errorhandler(apiclient.NotFoundError)
    def _not_found(exc):
        """A bad id or no such database: the 404 page, with what the API said."""
        log.debug(f"Not found: {exc}")
        return render_error(404, str(exc) or "Not found.")

    @bp.app_errorhandler(apiclient.ApiError)
    def _api_error(exc):
        """Any other failure of the API: the timeout page for a 504, a 409 page with the API's own words when it gave some
        (MAP.405), else a 502 page and the error in the log."""
        if exc.status_code == 504:
            log.debug(f"Query time limit on {request.path}: {exc}")
            return timeout_page()
        if exc.status_code == 409 and str(exc):
            log.debug(f"Conflict on {request.path}: {exc}")
            return render_error(409, str(exc))
        current_app.logger.error(f"API error while building {request.path}: {exc}")
        log.exception(f"API error while building the page: {exc}")
        return render_error(502, "The data for this page could not be loaded. Please try again shortly.")
