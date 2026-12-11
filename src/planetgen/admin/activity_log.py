# planetgen/admin/activity_log.py

"""
The activity log: an always-on record of who did what (SEC.28)
================================================================

Separate from the debug log (`planetgen.util.log`), which is written only
while `config.json`'s `"debug"` is on and records every SQL statement and
random roll, this file is written all the time, at one line per event,
and holds only what an administrator (or a tool such as fail2ban) needs
to see:

- sign-ins: successful, failed and locked logins, logouts, credential
  changes and wrong current passwords (`AUTH`);
- refused requests: a missing, expired or unknown session or API key, an
  admin route refused, a failed CSRF check (`AUTHZ`);
- database changes: every write the web interface or API makes, every
  schema migration, and each generation run or job as one start and one
  finish line (`DB`, `GEN`).

Where it goes (`logpaths.activity_log_path`): `/var/log/planetgen/
planetgen.log` on Linux, `/Library/Logs/planetgen/planetgen.log` on
macOS;
`config.json`'s `"log_dir"` or `PLANETGEN_LOG_DIR` moves it.

Every line has the same shape, documented in `docs/reference/config.md`, so tools
can match it::

    2026-10-01T04:00:00-0400 planetgen[1234]: AUTH login.failed ip=203.0.113.5 user="admin"

the time local with the offset of its zone, the process id, the category, the event, then `ip=` (the
client address, or `-` when there is none, such as a command-line run)
and `user=` (always quoted), then any further `key=value` fields. The
address always comes before any text a visitor typed, and that text is
always quoted with `"` and `\\` escaped and control characters written
as `\\xNN`, so a crafted username can't start a new line or fake a
field. Passwords, tokens and keys are never passed in.

Rotation (`logpaths.log_rotation_mode`): where install.sh/update.sh
installed `/etc/logrotate.d/planetgen-log` (Linux) or
`/etc/newsyslog.d/planetgen-log.conf` (macOS), the file is opened with a
`WatchedFileHandler`, which reopens it after the system tool moves it.
Otherwise (a setup without root) the program rotates it
itself: 100 MB per file, 30 old copies.

Writing to it never stops the program: if the file can't be opened, one
warning goes to stderr (only when its folder exists, so a development
checkout without the folder stays quiet) and later events are dropped.
With the debug log on, every line is copied there too.
"""

import getpass
import ipaddress
import os
import re
import threading

from planetgen.util import log, logpaths

ROTATE_MAX_BYTES = 100 * 1024 * 1024
"""int: The size at which the program rotates the file itself (when no
system rotation is installed)."""

ROTATE_BACKUP_COUNT = 30
"""int: Old copies kept by the program's own rotation."""

FILE_MODE = 0o660
"""int: Mode for a file this module creates: the web server's user and
group can write it (a command-line user in that group can append), other
users can't read it."""

MAX_VALUE_LENGTH = 200
"""int: Quoted values (usernames, paths, details) are cut to this many
characters, so one request can't write an arbitrarily long line."""

CATEGORIES = ("AUTH", "AUTHZ", "DB", "GEN", "API")
"""tuple: The categories a line may carry."""

_sink = log.Sink("activity")
"""log.Sink: The logger the lines are written to. They reach only the handler attached to it, the file's
(`_current_handler` attaches it when the file is first opened), not the console."""

_lock = threading.Lock()
"""threading.Lock: Held while the file handler is opened (`event`) or closed (`reset`)."""

_handler = None
"""logging.Handler | None: The open file handler; `None` until the first event opens it, and again after `reset`."""

_handler_path = None
"""str | None: The file `_handler` writes to (`log_path`)."""

_disabled_path = None
"""str | None: A path that could not be opened. While the configuration still names it, `_current_handler` gives no
handler and does not try the file again, so later events are dropped."""

_warned = set()
"""set: The keys `_warn_once` has already warned about (emptied by `reset`)."""

_PLAIN_VALUE = re.compile(r"^[A-Za-z0-9_.:/@+-]{1,200}$")
"""re.Pattern: A field value that `_value` writes bare: 1 to 200 letters, digits and `_.:/@+-`. Any other text is
quoted (`quote`)."""

_ACTION = re.compile(r"^[a-z][a-z0-9_.-]{0,63}$")
"""re.Pattern: An event name (`format_line`'s `action`): lower case, a letter first, 64 characters at most."""

_KEY = re.compile(r"^[a-z][a-z0-9_]{0,31}$")
"""re.Pattern: A field name: lower case, a letter first, 32 characters at most."""


def quote(value):
    """
    `value` as a quoted field: `"..."`, with `"` and `\\` escaped, every
    control character (and the Unicode line and paragraph separators)
    written as `\\xNN`/`\\uNNNN`, and cut to `MAX_VALUE_LENGTH` characters.
    """
    text = "" if value is None else str(value)
    if len(text) > MAX_VALUE_LENGTH:
        text = text[:MAX_VALUE_LENGTH] + "..."
    out = []
    for char in text:
        code = ord(char)
        if char in ('"', "\\"):
            out.append("\\" + char)
        elif code < 0x20 or code == 0x7F:
            out.append(f"\\x{code:02x}")
        elif 0x80 <= code < 0xA0 or char in (" ", " "):
            out.append(f"\\u{code:04x}")
        else:
            out.append(char)
    return '"' + "".join(out) + '"'


def _value(value):
    """A field value: bare when it is a number or a plain token, else quoted."""
    if isinstance(value, bool):
        return "yes" if value else "no"
    if isinstance(value, int):
        return str(value)
    if isinstance(value, float):
        return f"{value:.3f}".rstrip("0").rstrip(".")
    text = "" if value is None else str(value)
    return text if _PLAIN_VALUE.match(text) else quote(text)


def clean_ip(address):
    """
    `address` when it is a real IPv4 or IPv6 address, else `-`. The
    address can come from an `X-Forwarded-For` header (`proxy_fix`), so it
    is checked before it goes into the line unquoted.
    """
    if not address:
        return "-"
    try:
        return str(ipaddress.ip_address(str(address).strip()))
    except ValueError:
        return "-"


def format_line(category, action, ip=None, user=None, fields=None, when=None, pid=None):
    """
    One activity-log line, without the trailing newline.

    Args:
        category (str): One of `CATEGORIES`.
        action (str): The event, lower case with dots (`login.failed`).
        ip (str, optional): The client address; `-` when missing or not
            a valid address.
        user (str, optional): Who: the admin, or the username as typed;
            `-` when nobody.
        fields (dict, optional): Further `key=value` pairs, in order.
        when (float, optional): Seconds since the epoch (default now).
        pid (int, optional): Process id (default this process).
    """
    if category not in CATEGORIES:
        raise ValueError(f"unknown activity log category {category!r}")
    if not _ACTION.match(action):
        raise ValueError(f"bad activity log action {action!r}")
    parts = [f"{category} {action}", f"ip={clean_ip(ip)}", f"user={quote('-' if user is None else user)}"]
    for key, value in (fields or {}).items():
        if not _KEY.match(key) or key in ("ip", "user"):
            raise ValueError(f"bad activity log field name {key!r}")
        if value is None:
            continue
        parts.append(f"{key}={_value(value)}")
    return log.syslog_line(" ".join(parts), when, pid)


def _current_handler():
    """The open file handler, opening it on first use; `None` when the
    file can't be opened (warned about once)."""
    global _handler, _handler_path, _disabled_path
    if _handler is not None:
        return _handler
    try:
        config = logpaths.read_config_file()
        path = logpaths.activity_log_path(config)
        mode = logpaths.log_rotation_mode(config)
    except Exception as exc:  # noqa: BLE001 -- logging must never stop the program
        log.swallowed("admin/activity_log", "_current_handler", exc)
        _warn_once("config", f"planetgen: activity log disabled, could not read config.json: {exc}")
        return None
    if path == _disabled_path:
        return None
    if log.log_path_refused("log_dir", config):      # SEC.64: never a folder another user's config.json picks
        _disabled_path = path
        return None
    folder = os.path.dirname(path)
    try:
        if not os.path.isdir(folder):
            os.makedirs(folder, mode=0o770, exist_ok=True)
        handler = log.file_handler(path, "raw", create_mode=FILE_MODE,
                                   rotate=(ROTATE_MAX_BYTES, ROTATE_BACKUP_COUNT) if mode == "app" else None)
    except OSError as exc:
        _disabled_path = path
        if os.path.isdir(folder):
            _warn_once(path, f"planetgen: the activity log {path} can't be opened ({exc}); run "
                             f"install.sh/update.sh as root to set it up, or set \"log_dir\" in config.json.")
        return None
    _sink.attach(handler)
    _handler, _handler_path = handler, path
    return handler


def _warn_once(key, message):
    """Writes `message` as a warning to stderr the first time `key` is seen (until `reset` forgets the keys), so a
    log that cannot be written is reported once, not once per event."""
    if key not in _warned:
        _warned.add(key)
        log.warning(message, stderr=True)


def _request_ip():
    """The current Flask request's client address, if there is one."""
    try:
        from flask import has_request_context, request
    except ImportError:
        return None
    if not has_request_context():
        return None
    return request.remote_addr


def event(category, action, user=None, ip=None, **fields):
    """
    Writes one line (see `format_line`). Inside a Flask request the
    client address is taken from it unless `ip` is given. Never raises.

    Returns:
        str | None: The line written (also when only the debug log got
            it), or `None` if it couldn't be formatted.
    """
    try:
        line = format_line(category, action, ip=ip if ip is not None else _request_ip(), user=user, fields=fields)
    except Exception as exc:  # noqa: BLE001
        log.swallowed("admin/activity_log", "event", exc)
        _warn_once(f"format:{category}:{action}", f"planetgen: activity log line not written: {exc}")
        return None
    with _lock:
        handler = _current_handler()
    if handler is not None:
        try:
            _sink.write(line)
        except Exception as swallowed_exc:  # noqa: BLE001 -- logging's own handleError already reported it
            log.swallowed("admin/activity_log", "event", swallowed_exc)
    log.trace("activity: %s", line)
    return line


CONSOLE_USER = "god"
"""str: The `user` of an API-shaped action run from the console (API.15)."""


def console_call(route, status=200, **fields):
    """
    The `API call` line (`planetgen.api.calllog`) for an API-shaped action a command-line tool ran with no request:
    `user=god`, `via=console`. Never raises.

    Args:
        route (str): What was done, written like a route (`cli/lift-lockout`).
        status (int): 200 for success, 500 for failure (the HTTP codes the API lines use).
        **fields: Any further `key=value` fields (`target`).
    """
    return event("API", "call", user=CONSOLE_USER, ip="-", method="CLI", route=route, status=status, via="console",
                 **fields)


def login_name():
    """Who is running this process: the login name (`getpass.getuser`), or
    `None` where the environment has none. The `user=` of a command-line
    event."""
    try:
        return getpass.getuser()
    except Exception as exc:  # noqa: BLE001 -- no user name in this environment
        log.swallowed("admin/activity_log", "login_name", exc)
        return None


def log_path():
    """The file this process writes to, or `None` while it isn't open."""
    return _handler_path


def reset():
    """Closes the file and forgets the path, so the next event re-reads
    the configuration (tests, and a process whose `log_dir` changed)."""
    global _handler, _handler_path, _disabled_path
    with _lock:
        if _handler is not None:
            _sink.detach(_handler)
        _handler = _handler_path = _disabled_path = None
        _warned.clear()
