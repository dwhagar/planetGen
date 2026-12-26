# planetgen/util/sse.py

"""Server-Sent Events as text (OPS.436): the one framing the Generate page's job stream and the engine's event stream both write, so a client reads them the same way."""

KEEPALIVE = ": keep-alive\n\n"
"""str: A comment line the browser ignores; sent after a stretch with nothing else to say, so a proxy does not close the connection."""


def retry(milliseconds):
    """The line that tells `EventSource` how long to wait before it reconnects."""
    return f"retry: {int(milliseconds)}\n\n"


def frame(event, data, event_id=None):
    """One event as text: its `event` name, its `id` when `event_id` is given (what a reconnect sends back as `Last-Event-ID`), and `data` (one line of text, usually JSON)."""
    lines = [f"event: {event}"]
    if event_id is not None:
        lines.append(f"id: {event_id}")
    lines.append(f"data: {data}")
    return "\n".join(lines) + "\n\n"
