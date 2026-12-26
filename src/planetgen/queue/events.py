# planetgen/queue/events.py

"""
The engine's event stream (OPS.436): one capped Redis stream that says what the engine does as it does it, for the live admin page.

The engine appends small events: what the supervisor did (`engine.started`, `engine.ended`, every act `Supervisor.act` notes), which duties fail and that they work again (`engine.failing`), every line a run logs
(`runrecord.log`: a stage moved, a hold and its reason, a retry, a cancel) and each unit that finished (`unit.done`, with its stage's count). The stream is capped (`STREAM_MAXLEN`, trimmed roughly), so it never
grows with the length of a run; a reader that was away longer than the cap holds starts again from a snapshot (`eventstream.stream`).

Writing an event never raises and never waits: the stream is a view of what the engine does, and the engine does not depend on it. A Redis that is down loses the events of that time, and the page reads the
ledger and the run records for the rest.
"""

import time

from planetgen.queue import runrecord
from planetgen.util import log

STREAM_MAXLEN = 20_000
"""int: The stream's approximate length limit: about an hour of a busy run's events, many hours of a quiet one's."""

TEXT_LIMIT = 600
"""int: The longest message an event carries (more is cut); an event is a pointer to the run's own log, which holds the whole text."""


def stream_key():
    """The Redis stream the engine's events go to."""
    return runrecord._k("engine", "events")


def emit(conn, kind, message="", run_id=None, level="info", now=None, **fields):
    """
    Appends one event: its `kind` (`engine.started`, `run.hold`, `unit.done`...), a `message` in words, the `run_id` it belongs to, and any `fields` (numbers and short text). Returns the stream id, or `None`
    when it could not be written (said once to the debug log; never raised).
    """
    entry = {"t": now if now is not None else time.time(), "kind": kind, "level": level}
    if message:
        entry["message"] = str(message)[:TEXT_LIMIT]
    if run_id is not None:
        entry["run"] = run_id
    entry.update({name: value for name, value in fields.items() if value is not None})
    try:
        return runrecord._s(conn.xadd(stream_key(), entry, maxlen=STREAM_MAXLEN, approximate=True))
    except Exception as exc:  # noqa: BLE001 -- the stream is a view; the engine goes on without it
        log.swallowed("queue/events", "emit", exc)
        return None


def read_after(conn, after, count=200):
    """The events after stream id `after` (`"0"` for all), oldest first: `[(id, {field: text})]`."""
    start = "-" if after in (None, "", "0") else "(" + after
    rows = conn.xrange(stream_key(), min=start, max="+", count=count)
    return [(runrecord._s(entry_id), runrecord.text_hash(fields)) for entry_id, fields in rows]


def newest_id(conn):
    """The id of the newest event, or `"0"` when the stream is empty."""
    rows = conn.xrevrange(stream_key(), max="+", min="-", count=1)
    return runrecord._s(rows[0][0]) if rows else "0"


def oldest_id(conn):
    """The id of the oldest event the stream still holds, or `"0"` when it is empty."""
    rows = conn.xrange(stream_key(), min="-", max="+", count=1)
    return runrecord._s(rows[0][0]) if rows else "0"


def id_key(stream_id):
    """A stream id as a pair of numbers, to compare two."""
    try:
        first, _, second = stream_id.partition("-")
        return int(first), int(second or 0)
    except ValueError:
        return (0, 0)
