# planetgen/queue/commandgaps.py

"""
The longest time a command's counter has stood still between two changes (OPS.135), kept so the judge's quiet rule has a history (`beatjudge.quiet_limit_seconds`: 5 times the
longest gap seen for the command, never under 5 minutes).

* **In the run.** When a unit finishes it notes the longest gap its counter had (`unitbeat.UnitBeat.longest_gap`: the seconds between two changes of `done`, from the start of the unit to its
  end, less the time spent waiting on a lock or the gate, which is not standing still). The run keeps the largest per command (`runrecord.gaps_key`, a hash of command to seconds, expiring
  with the run), so the record of a finished run holds the longest counter gap of each command it ran.
* **Across runs.** A run that ends `done` folds its gaps into the server's (`persisted_key`, beside `stagetimes`): a gap longer than the one stored replaces it, a shorter one pulls it down by
  half (`KEEP_WEIGHT`), so one slow night does not loosen the rule for ever. A run that failed or was stopped adds nothing: its stuck units never finished, and what finished is not the
  longest to learn from.
* **For the judge.** `history_of(conn, run_id)` is the `history_of` of a `unitwatch.UnitWatch`: for a command, the larger of the server's gap and this run's so far.
"""

from planetgen.queue import beatjudge, profiletime, runrecord
from planetgen.util import log

KEEP_WEIGHT = 0.5
"""float: The share of a stored gap that stays when a shorter one is folded in."""

_MAX = """
local old = tonumber(redis.call('HGET', KEYS[1], ARGV[1]) or 0)
if tonumber(ARGV[2]) > old then redis.call('HSET', KEYS[1], ARGV[1], ARGV[2]) end
redis.call('EXPIRE', KEYS[1], tonumber(ARGV[3]))
return 1
"""
"""str: The Redis script of `note`, so the compare and the write are one step: it stores the gap `ARGV[2]` of the command `ARGV[1]` in the hash `KEYS[1]` when it is larger than the one
there, and either way sets the hash to expire in `ARGV[3]` seconds."""


def persisted_key():
    """The Redis key of the hash of gaps the server has learned across runs (`fold` writes it, `persisted` reads it)."""
    return runrecord._k("command-gaps")


def note(conn, run_id, kind, gap):
    """Notes that a unit of command `kind` had a counter gap of `gap` seconds; the run keeps the largest. A gap of nothing is not noted."""
    if gap is None or not gap > 0.0:
        return
    conn.register_script(_MAX)(keys=[runrecord.gaps_key(run_id)], args=[kind, round(float(gap), 3), runrecord.KEEP_SECONDS])


def _gaps(conn, key):
    """`{command: seconds}` of the Redis hash at `key`; `{}` when there is no such hash."""
    return {kind: float(value) for kind, value in runrecord.text_hash(conn.hgetall(key)).items()}


def read(conn, run_id):
    """`{command: seconds}` the run holds."""
    return _gaps(conn, runrecord.gaps_key(run_id))


def persisted(conn):
    """`{command: seconds}` the server has learned."""
    return _gaps(conn, persisted_key())


def fold(conn, run_id):
    """Folds the gaps of a run that ended `done` into the server's (see the module docstring); returns the new `persisted`."""
    stored = persisted(conn)
    for kind, gap in read(conn, run_id).items():
        old = stored.get(kind)
        stored[kind] = gap if old is None else max(gap, KEEP_WEIGHT * old + (1.0 - KEEP_WEIGHT) * gap)
        conn.hset(persisted_key(), kind, round(stored[kind], 3))
    return stored


def history_of(conn, run_id):
    """A `history_of(kind) -> beatjudge.History` for a `unitwatch.UnitWatch`: the larger of the server's gap and this run's so far (read again at each call, so a unit that finished
    a moment ago already counts)."""
    def history(kind):
        """
        The `beatjudge.History` of the command `kind`: its longest gap (0 when Redis cannot answer, which leaves the judge with its floor) and how long one of its items is expected
        to take on this machine (`profiletime.item_seconds`).
        """
        try:
            gap = max(persisted(conn).get(kind, 0.0), read(conn, run_id).get(kind, 0.0))
        except Exception as exc:       # noqa: BLE001 -- a Redis that cannot answer for one poll leaves the judge with the floor
            log.swallowed("queue/commandgaps", "history_of.history", exc)
            gap = 0.0
        return beatjudge.History(longest_gap=gap, expected_item_seconds=profiletime.item_seconds(conn, kind, token=run_id))       # OPS.159: how long an item of the command takes on this machine
    return history
