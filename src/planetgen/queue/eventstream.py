# planetgen/queue/eventstream.py

"""
The body of the live page's event stream (OPS.436): what a Server-Sent Events response says, as a generator of text, with no web framework in it.

`stream(...)` starts from a snapshot when the client has no `Last-Event-ID` (the engine's sign of life and the live runs with their counts, read from Redis, so a fresh page starts from what is true now), or
replays what the client missed after its `Last-Event-ID` (the engine's events after that id), and then follows the stream. It ends by itself after `SECONDS` (the browser reconnects with the last id, as the
Generate page's stream does); between events it sends a keep-alive comment. Where the client's id is older than the oldest event the capped stream still holds, it says `resync` and sends a snapshot, so no
page goes on from a hole. Where Redis does not answer it says `down` once and ends; the page polls the ledger every `POLL_FALLBACK_SECONDS` meanwhile (the `down` event carries the number) and the browser
reconnects after the `retry` it was given.
"""

import json
import time

from planetgen.queue import events, runrecord, supervisor
from planetgen.util import log, sse

SECONDS = 40
"""int: How long one response stays open. The Generate page's stream ends at the same age, under mod_wsgi's 60 s request limit; the console (`planetgen.console`, behind Apache's proxy, not mod_wsgi) serves the same stream."""

POLL_SECONDS = 0.5
"""float: How long the stream waits between two looks at the Redis stream."""

KEEPALIVE_SECONDS = 15
"""int: After this long with nothing to send, a comment line goes out."""

RETRY_MILLISECONDS = 2000
"""int: What `EventSource` waits before it reconnects."""

POLL_FALLBACK_SECONDS = 5
"""int: How often a page polls the ledger while Redis is down (the `down` event says so)."""

BATCH = 200
"""int: The most events one look sends."""


def snapshot(conn, limit=50):
    """What a page that starts now needs: `engine` (`supervisor.overview`: alive, since, turns, failing duties, recent acts) and `runs`, each live run's id, title, kind, state and its stages' counts."""
    runs = []
    for run_id in runrecord.recent_runs(conn, limit=limit):
        run = runrecord.read_run(conn, run_id)
        if run is None or run["state"] not in runrecord.LIVE_STATES:
            continue
        runs.append({"id": run_id, "title": run["title"], "kind": run["kind"], "state": run["state"], "current": run["current"],
                     "stages": [{"label": stage["label"], "units": stage["units"], "done": stage["done"]} for stage in run["stages"]]})
    return {"engine": supervisor.overview(conn), "runs": runs, "at": time.time()}


def _event_data(stream_id, fields):
    """One stored event as the JSON a page reads: its fields, its id and `run` and `kind` as they are."""
    return json.dumps({"id": stream_id, **fields}, separators=(",", ":"))


def stream(conn, last_id=None, seconds=None, clock=time.monotonic, sleep=time.sleep, poll=POLL_SECONDS):
    """
    The text of one response, as a generator: see the module's note. `last_id` is the client's `Last-Event-ID` (`None` for a first connection); `clock` and `sleep` are replaced by a test.
    """
    yield sse.retry(RETRY_MILLISECONDS)
    deadline = clock() + (SECONDS if seconds is None else seconds)
    last_sent = clock()
    try:
        cursor = last_id if last_id else None
        if cursor is not None and events.id_key(cursor) < events.id_key(events.oldest_id(conn)) and events.oldest_id(conn) != "0":
            yield sse.frame("resync", json.dumps({"reason": "the stream no longer holds what happened after your last event"}))
            cursor = None
        if cursor is None:
            cursor = events.newest_id(conn)            # read before the snapshot, so what happens while it is built is sent after it, not lost
            yield sse.frame("snapshot", json.dumps(snapshot(conn), separators=(",", ":")), cursor)
            last_sent = clock()
        while True:
            sent = False
            for stream_id, fields in events.read_after(conn, cursor, BATCH):
                yield sse.frame("engine", _event_data(stream_id, fields), stream_id)
                cursor = stream_id
                sent = True
            now = clock()
            if sent:
                last_sent = now
            elif now - last_sent >= KEEPALIVE_SECONDS:
                yield sse.KEEPALIVE
                last_sent = now
            if now >= deadline:
                return
            sleep(poll)
    except GeneratorExit:
        raise
    except Exception as exc:  # noqa: BLE001 -- Redis refusing or gone: say so and end; the browser reconnects, and the page polls the ledger meanwhile
        log.swallowed("queue/eventstream", "stream", exc)
        yield sse.frame("down", json.dumps({"reason": "the engine's event stream cannot be read (Redis does not answer)", "poll_seconds": POLL_FALLBACK_SECONDS}))
