# planetgen/queue/profileclaim.py

"""
The memory claim worked out from the job profile (OPS.156, step 2 of `docs/design/operations/self-tuning-jobs.md`).

A kind with enough history on this machine claims the 95th percentile of its recent peaks (`jobprofiles` rows, newest `WINDOW`) times a margin that falls from `MARGIN_AT_MIN` (1.25, at
`MIN_SAMPLES` samples) to `MARGIN_AT_FULL` (1.10, at `WINDOW`). The typed figure is then no floor, so a constant that was too generous on this machine is corrected downward, and the largest
peak ever seen (`memorygate.learned`) no longer holds a claim up for good.

In order, per kind:

1. **Own history**: at least `MIN_SAMPLES` finished samples from this machine shape (memory within `SHAPE_TOLERANCE`, same cores) and the current generator epoch: the figure above.
2. **Other history**: at least `MIN_SAMPLES` samples from another machine shape or epoch count at half weight: the mean of their figure (at the full `MARGIN_AT_MIN`) and the typed figure (their figure alone where there is no typed figure).
3. **No history**: nothing here, and `memorygate.claim_mb` gives what it always gave. A fresh install, a new kind, a wiped control database or `PLANETGEN_SELF_TUNING=0` therefore behave as before.

**A memory kill wins.** A kill of the kind in the window (`jobprofiles` `killed_memory`, its row holds the size the retry was given less the margin) sets a floor at that size times `LEARN_MARGIN`,
which the slow-move rule below does not hold back. No code stores such a row since RQ went (OPS.235; `jobprofiles` names its writers): a kill now grows the claim of the retry
(`launcher.Launcher._grow`, `memorygate.grow`), and this floor reads only the rows stored before.

**Slow and frozen.** The figure is worked out once per run (the run's id is the token; any other job uses the hour) and kept in Redis: the jobs of the run claim that figure, and a new run moves it by at most
`MAX_MOVE` (25 percent) from the last. The first move away from a typed figure is limited the same way.

**Proven** (OPS.250, which absorbs OPS.160): a kind whose own history (this machine shape, this epoch) holds `PROVEN_SAMPLES` finished units, a full window, has run a stage of a real galaxy here (a galaxy cuts a stage into hundreds
of units; a small test galaxy gives a handful, and a rebuilt machine or a new epoch starts again at none). For a proven kind the learned figure leads outright: it is not held to 25 percent a run, and the typed figure is no longer the
point the first move starts from. The typed figure stays what a kind with no history claims (the default) and bounds the learned one: between the typed figure over `CLAMP` and the typed figure times `CLAMP`, so a profile gone wrong (a
kind that once ran on a toy galaxy, a unit that did nothing) cannot starve a stage or fill the host. A kill floor still stands above the clamp.

**Logged** (Boss, 3:03 PM EST 2026-11-12): every change of a figure logs the kind, old and new, the samples behind it, the source and the reason, and is kept in the Redis list `changes` (newest `KEEP_CHANGES`) for the Queue page.
**Never blocks a job**: any failure gives `None`, the typed path.
"""

import datetime
import json
import math
import os
import time

from planetgen.queue import memorygate
from planetgen.util import log
from planetgen.util.format import format_duration_seconds
from planetgen.util.format import format_megabytes

ENV_VAR = "PLANETGEN_SELF_TUNING"
"""str: Set to `0`, `off`, `no` or `false` and the profile is not read: every claim is what it was before OPS.156."""

WINDOW = 30
"""int: The newest samples of a kind that a figure is worked out from: the count at which the margin has fallen to `MARGIN_AT_FULL` (`margin`) and that makes a kind proven (`PROVEN_SAMPLES`), and
how many rows `profiletime.seconds_rows` reads. `jobprofiles.peaks`, which reads the rows of a claim, has the same number as its own default."""
MIN_SAMPLES = 3
"""int: The finished samples a kind needs before its history gives a figure (its own history, or that of another machine shape or epoch)."""
MARGIN_AT_MIN = 1.25
"""float: The margin over the 95th percentile of the peaks at `MIN_SAMPLES` samples, and the margin of a figure from other history."""
MARGIN_AT_FULL = 1.10
"""float: The margin at `WINDOW` samples or more (`margin` falls in a line between the two)."""
MAX_MOVE = 0.25
"""float: The most a figure moves from the last one in one run, as a share of the last (`settle`; a proven kind is not held to it). `profiletime` holds its expected seconds to the same share."""
SHAPE_TOLERANCE = 0.10
"""float: How far the memory of the machine a sample was taken on may be from this machine's, as a share of this machine's, for the sample to count as this machine shape's (`_shape_of`)."""
KEEP_CHANGES = 100
"""int: How many changes the Redis list of changes keeps, the newest (`log_change`, `changes`)."""
STALE_AFTER_DAYS = 14
"""int: A kind that no table names (a stage or a name nothing emits any more) is not current once its newest sample is older than this many days (OPS.316)."""
PROVEN_SAMPLES = WINDOW
"""int: The finished units from this machine shape and epoch that make a kind proven (OPS.250): a full window."""
CLAMP = 4.0
"""float: How far the learned claim of a proven kind may sit from the typed figure, as a factor either way (OPS.250). Defined by the program, not a physical value: wide enough that a real change of the work is followed, narrow enough that
a bad profile is held."""


def enabled():
    """Whether the profile is read: not when `PLANETGEN_SELF_TUNING` (`ENV_VAR`) is `0`, `off`, `no` or `false`, in any case. A pinned figure is given whatever this says (`claim`); `profiletime` and
    `splitprofile` ask the same switch."""
    return os.environ.get(ENV_VAR, "1").strip().lower() not in ("0", "off", "no", "false")


def margin(samples):
    """1.25 at 3 samples, falling in a line to 1.10 at 30 or more."""
    share = min(max((samples - MIN_SAMPLES) / (WINDOW - MIN_SAMPLES), 0.0), 1.0)
    return MARGIN_AT_MIN + (MARGIN_AT_FULL - MARGIN_AT_MIN) * share


def percentile(values, share=0.95):
    """The `share` quantile of `values` by linear interpolation between the nearest ranks."""
    ordered = sorted(values)
    if len(ordered) == 1:
        return ordered[0]
    at = share * (len(ordered) - 1)
    low = int(math.floor(at))
    return ordered[low] + (ordered[min(low + 1, len(ordered) - 1)] - ordered[low]) * (at - low)


def _shape_of(row, host_memory, host_cores, epoch):
    """Whether the profile row `row` was measured on this machine shape and epoch: its host's memory within `SHAPE_TOLERANCE` of `host_memory`, the same number of cores, and the generator epoch `epoch`."""
    near = abs(row["host_memory_mb"] - host_memory) <= SHAPE_TOLERANCE * host_memory
    return near and row["host_cores"] == host_cores and row["generator_epoch"] == epoch


def target(rows, typed_mb, host_memory, host_cores, epoch):
    """
    `(figure MB or None, kill_floor MB or None, details)` from the profile rows of one kind (`jobprofiles.peaks`), newest first. `figure` is `None` when there is no usable history. `details`
    names the source (`own`, `other`, or `none` with too few samples) and the samples behind the figure, with their 95th percentile and the margin used (and, for `own`, whether the kind is proven:
    `PROVEN_SAMPLES`). `kill_floor` is the largest `killed_memory` peak of this machine shape and epoch times `memorygate.LEARN_MARGIN` (`None` without one; see the module text).
    """
    own = [r for r in rows if r["outcome"] == "done" and _shape_of(r, host_memory, host_cores, epoch)]
    other = [r for r in rows if r["outcome"] == "done" and not _shape_of(r, host_memory, host_cores, epoch)]
    kills = [r["peak_mb"] for r in rows if r["outcome"] == "killed_memory" and _shape_of(r, host_memory, host_cores, epoch)]
    floor = max(kills) * memorygate.LEARN_MARGIN if kills else None
    if len(own) >= MIN_SAMPLES:
        peaks = [r["peak_mb"] for r in own]
        k = margin(len(peaks))
        return percentile(peaks) * k, floor, {"source": "own", "samples": len(peaks), "p95_mb": round(percentile(peaks)), "margin": round(k, 3), "proven": len(peaks) >= PROVEN_SAMPLES}
    if len(other) >= MIN_SAMPLES:
        peaks = [r["peak_mb"] for r in other]
        theirs = percentile(peaks) * MARGIN_AT_MIN
        figure = theirs if typed_mb is None else 0.5 * theirs + 0.5 * typed_mb
        return figure, floor, {"source": "other", "samples": len(peaks), "p95_mb": round(percentile(peaks)), "margin": MARGIN_AT_MIN}
    return None, floor, {"source": "none", "samples": len(own) + len(other)}


def clamp(wanted, typed):
    """`wanted` held between the typed figure over `CLAMP` and the typed figure times `CLAMP` (no typed figure: as it is)."""
    return wanted if not typed else min(max(wanted, typed / CLAMP), typed * CLAMP)


def settle(previous, wanted, floor, proven=False, typed=None):
    """
    The figure for a new run: `wanted` moved from `previous` by at most `MAX_MOVE`, and never under the kill `floor`. A `proven` kind (OPS.250) is not held to the move: its `wanted`, between the `typed` figure over `CLAMP` and times
    `CLAMP`, is the figure.
    """
    if proven:
        figure = clamp(wanted, typed)
    else:
        figure = wanted if previous is None else min(max(wanted, previous * (1.0 - MAX_MOVE)), previous * (1.0 + MAX_MOVE))
    return max(figure, floor) if floor else figure


def _changes_key():
    """The Redis list of the changes made, newest first: JSON `{"at", "what", "kind", "old", "new", "reason"}` and what its writer added (`_log_change`, `log_change`)."""
    return memorygate._key("changes")


def claim(conn, kind, typed_mb, token=None, read_rows=None, now=None):
    """
    The claim of `kind` from the profile, MB, or `None` for 'use the typed path'. `token` is the run's id (any other job passes none and is held to the hour). `read_rows(kind)` gives the
    kind's profile rows (`jobprofiles.peaks` by default; a test gives its own). Never raises.
    """
    pinned = pinned_mb(conn, kind)
    if pinned is not None:
        return pinned           # OPS.158: an admin's figure wins, and stays until it is cleared
    if not enabled():
        return None
    try:
        now = time.time() if now is None else now
        token = str(token) if token is not None else f"hour-{int(now // 3600)}"
        stored = conn.hget(memorygate._key("profile"), kind)
        row = json.loads(memorygate._decode(stored)) if stored is not None else None
        if row is not None and row["token"] == token:
            return row["figure"]
        from planetgen.queue import jobprofiles
        rows = (read_rows or jobprofiles.peaks)(kind)
        host = memorygate.read_host()
        from planetgen.util import generator_epoch
        wanted, floor, details = target(rows, typed_mb, host.total_mb, host.cores, generator_epoch.generator_epoch())
        if wanted is None:
            return None if floor is None else max(floor, row["figure"] if row else 0.0, typed_mb or 0.0)
        previous = row["figure"] if row else typed_mb
        figure = settle(previous, wanted, floor, details.get("proven", False), typed_mb)
        conn.hset(memorygate._key("profile"), kind, json.dumps({"token": token, "figure": figure, "proven": bool(details.get("proven"))}))
        if previous is None or abs(figure - previous) >= 1.0:
            _log_change(conn, kind, previous, figure, wanted, floor, details, typed_mb, now)
        return figure
    except Exception as exc:        # noqa: BLE001 -- the profile is never worth a job: the typed claim stands
        log.debug(f"Self-tuning: the claim of {kind} was not read from the profile ({type(exc).__name__}: {exc}).", area="queue")
        return None


def _log_change(conn, kind, old, new, wanted, floor, details, typed_mb, now):
    """Logs the change of the claim of `kind` from `old` to `new` MB with why the figure is what it is (a kill floor, the clamp of a proven kind, the limit of 25 percent a run, or the profile's own
    figure), the source and the samples behind it, and keeps it in the list of changes (`what` is `claim`; the newest `KEEP_CHANGES` stay). Unlike `log_change` it may raise: `claim`, its one caller,
    catches."""
    proven = details.get("proven", False)
    held = ("a memory kill floor" if floor and new == floor else
            ("held to the typed figure's clamp" if proven and abs(new - wanted) >= 1.0 else
             ("limited to 25 percent a run" if not proven and abs(new - wanted) >= 1.0 else "the profile's figure")))
    if proven:
        held = f"proven here, so the profile leads; {held}"
    reason = f"{held}; source {details['source']}, {details['samples']} samples" + (f", p95 {format_megabytes(details['p95_mb'])} x margin {details['margin']}" if "p95_mb" in details else "")
    log.normal(f"Self-tuning: claim of {kind} {'was ' + format_megabytes(old) if old is not None else 'had no earlier figure'}, now {format_megabytes(new)} (typed {format_megabytes(typed_mb) if typed_mb is not None else 'none'}; {reason}).")
    conn.lpush(_changes_key(), json.dumps({"at": now, "what": "claim", "kind": kind, "old": old, "new": new, "typed": typed_mb, "reason": reason, **details}))
    conn.ltrim(_changes_key(), 0, KEEP_CHANGES - 1)


def _pins_key():
    """The Redis hash of the figures an admin fixed (OPS.158): a field for each kind, the MB as text."""
    return memorygate._key("pins")


def pinned_mb(conn, kind):
    """The figure an admin fixed for `kind`, MB, or `None` (OPS.158)."""
    try:
        raw = conn.hget(_pins_key(), kind)
        return None if raw is None else float(memorygate._decode(raw))
    except Exception as exc:        # noqa: BLE001 -- the pins are not worth a job
        log.swallowed("queue", f"reading the pin of {kind}", exc)
        return None


def pin(conn, kind, mb, who="an admin"):
    """Fixes the claim of `kind` at `mb` until `unpin` or `clear`; logged. Returns the figure."""
    old = pinned_mb(conn, kind)
    conn.hset(_pins_key(), kind, f"{float(mb):.3f}")
    log_change(conn, "pin", kind, old, float(mb), f"fixed by {who}")
    return float(mb)


def unpin(conn, kind, who="an admin"):
    """Lets the profile decide the claim of `kind` again; logged. Returns whether a pin was there."""
    old = pinned_mb(conn, kind)
    if old is None:
        return False
    conn.hdel(_pins_key(), kind)
    log_change(conn, "unpin", kind, old, 0.0, f"released by {who}: the profile decides again")
    return True


def clear(conn, kind, who="an admin"):
    """
    Forgets everything learned about `kind`: the settled claim, the largest peak seen (`memorygate.learned`), the stored starting limit and its profile rows in the control database
    (a pin stays, `unpin` lifts it). The next run claims from the typed table and measures again. Logged. Returns the profile rows deleted.
    """
    old = None
    stored = conn.hget(memorygate._key("profile"), kind)
    if stored is not None:
        old = json.loads(memorygate._decode(stored))["figure"]
    conn.hdel(memorygate._key("profile"), kind)
    conn.hdel(memorygate._key("learned"), kind)
    removed = 0
    try:
        from planetgen.db import store
        db = store.get_control_connection()
        try:
            removed = db.execute("DELETE FROM job_profiles WHERE kind = ?", (kind,)).rowcount
            db.commit()
        finally:
            db.close()
    except Exception as exc:        # noqa: BLE001 -- the Redis side is cleared whatever the database says
        log.debug(f"Self-tuning: the profile rows of {kind} were not deleted ({exc}).", area="queue")
    log_change(conn, "clear", kind, old, 0.0, f"forgotten by {who}: {removed} profile rows deleted, the next run claims from the typed table")
    return removed


def is_current(kind, pinned=False, last_sample=None, now=None):
    """
    OPS.316: whether a job kind is one the code still emits. A pinned kind always is (an admin set it). A `unit:` or `cut:` kind is current while its command is registered
    (`commands.REGISTRY`; a unit also while it is not inline), an `api:` or `fn:` kind while it has a typed claim, and any other kind (`stage:<key>`, whose keys come from the run's
    plan, or a name from an older release) while its newest sample, a UTC text, is no older than `STALE_AFTER_DAYS`.
    """
    from planetgen.queue import claims, commands
    if pinned:
        return True
    prefix, _, name = kind.partition(":")
    if prefix == "unit":
        return name in commands.REGISTRY and not commands.spec(name).inline
    if prefix == "cut":
        return name in commands.REGISTRY
    if prefix in ("api", "fn"):
        return claims.typed_mb(kind) is not None
    if not last_sample:
        return False
    try:
        seen = datetime.datetime.strptime(str(last_sample)[:19], "%Y-%m-%d %H:%M:%S").replace(tzinfo=datetime.timezone.utc).timestamp()
    except ValueError:
        return False
    return (time.time() if now is None else now) - seen <= STALE_AFTER_DAYS * 86400.0


def overview(conn):
    """
    What the page shows (OPS.158): `{"self_tuning", "kinds", "changes"}`. A kind is every one that has a settled figure, a pin or profile rows: `kind`, `typed_mb`, `figure_mb` (what a run
    claims from the profile now), `proven` (OPS.250: the profile leads, the typed figure is the default and the clamp), `pinned_mb`, `samples`, `last_sample` (UTC text), `changed` (the newest change made to it) and `current` (OPS.316: whether code still emits the kind, `is_current`). The kinds come out sorted by name.
    """
    from planetgen.queue import claims
    kinds = {}
    for name, raw in conn.hgetall(memorygate._key("profile")).items():
        stored = json.loads(memorygate._decode(raw))
        entry = kinds.setdefault(memorygate._decode(name), {})
        entry["figure_mb"], entry["proven"] = stored["figure"], bool(stored.get("proven"))
    for name, raw in conn.hgetall(_pins_key()).items():
        kinds.setdefault(memorygate._decode(name), {})["pinned_mb"] = float(memorygate._decode(raw))
    try:
        from planetgen.db import store
        db = store.get_control_connection()
        try:
            for row in db.execute("SELECT kind, COUNT(*) AS n, MAX(recorded_at) AS last FROM job_profiles GROUP BY kind").fetchall():
                entry = kinds.setdefault(row["kind"], {})
                entry["samples"], entry["last_sample"] = int(row["n"]), str(row["last"])[:19] if row["last"] else None
        finally:
            db.close()
    except Exception as exc:        # noqa: BLE001 -- a page without the control database still shows the Redis side
        log.debug(f"Self-tuning: the profile rows were not counted ({exc}).", area="queue")
    recent = changes(conn, KEEP_CHANGES)
    rows = []
    for name in sorted(kinds):
        entry = kinds[name]
        newest = next((c for c in recent if c["kind"] == name), None)
        rows.append({"kind": name, "typed_mb": claims.typed_mb(name), "figure_mb": entry.get("figure_mb"), "pinned_mb": entry.get("pinned_mb"),
                     "proven": entry.get("proven", False), "samples": entry.get("samples", 0), "last_sample": entry.get("last_sample"), "changed": newest,
                     "current": is_current(name, bool(entry.get("pinned_mb")), entry.get("last_sample"))})
    return {"self_tuning": enabled(), "kinds": rows, "changes": recent[:20]}


def log_change(conn, what, kind, old, new, reason, now=None, **extra):
    """
    Logs a change the engine made (`what` says of what: `pin`, `unpin` and `clear` here, `expected unit seconds` and `expected seconds per item` from `profiletime`) with the kind, the old and new value and the reason, and keeps it in the list `changes`
    reads (Boss, 3:03 PM EST 2026-11-12). Never raises.
    The change of a claim is written by `_log_change`, into the same list. Nothing in the product passes `workers` or `start limit`, which the log line writes as whole numbers.
    """
    try:
        now = time.time() if now is None else now
        digits = ",.1f" if max(abs(old or 0.0), abs(new)) < 100 else ",.0f"
        if what in ("workers", "start limit"):
            digits = ",.0f"          # worker counts are whole numbers
        show = format_duration_seconds if what == "expected unit seconds" else (lambda value: format(value, digits))        # a duration is said as hours, minutes and seconds
        log.normal(f"Self-tuning: {what} of {kind} {'was ' + show(old) if old is not None else 'had no earlier figure'}, now {show(new)} ({reason}).")
        conn.lpush(_changes_key(), json.dumps({"at": now, "what": what, "kind": kind, "old": old, "new": new, "reason": reason, **extra}))
        conn.ltrim(_changes_key(), 0, KEEP_CHANGES - 1)
    except Exception as exc:        # noqa: BLE001
        log.debug(f"Self-tuning: a change of {kind} was not logged ({exc}).", area="queue")


def changes(conn, limit=20):
    """The newest changes the engine made, newest first (for the Queue page)."""
    return [json.loads(memorygate._decode(item)) for item in conn.lrange(_changes_key(), 0, limit - 1)]
