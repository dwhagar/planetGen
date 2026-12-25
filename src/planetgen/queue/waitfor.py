# planetgen/queue/waitfor.py

"""
Waiting for MySQL and Redis (OPS.434, which holds OPS.431 and the general form of OPS.433 item 2): the one helper every part of the engine uses to wait out a server that is down, still loading
or refusing connections, instead of ending a run or the supervisor for it.

`retrying(call, what, ...)` calls `call()`; when it raises an error of the infrastructure (`is_infrastructure`: Redis loading, no connection, a timeout; MySQL gone away, refusing, shutting
down, out of connections) it waits with a back-off that doubles from `FIRST_SECONDS` to `MAX_SECONDS` (1s, 2s, 4s ... 1m), spread by a random share so callers that failed together do not come
back together, and calls again, for as long as it takes. It never gives up on its own: the caller's `stop` says when to stop waiting (a signal), and `tick` is called at least once a second
while it waits (the supervisor's watchdog ping, so a long outage is not taken for a hung process). Any other error is the caller's own and is raised at once.

It says one line when the wait begins and one at every doubling, each with the wait so far in HMS, and one when the server is back; the waits are drawn from this module's own random stream, never a
generation's (GEN.39, GEN.56).

Reuse: `failures.classify` decides what is a passing failure of Redis or MySQL (the same errors a unit retries); this module adds only what a unit never meets (a server that refuses the connection
at all, or is shutting down) and the wait without an end.
"""

import random
import time

import pymysql
import redis

from planetgen.queue import failures
from planetgen.util import log
from planetgen.util.format import format_duration_seconds

FIRST_SECONDS = 1.0
"""float: The ceiling of the first wait; the waits double from here to `MAX_SECONDS`."""

MAX_SECONDS = 60.0
"""float: The longest single wait. A server down for an hour is asked once a minute."""

SPREAD = (0.5, 1.0)
"""tuple: A wait is a random share of its ceiling between these two."""

TICK_SECONDS = 1.0
"""float: The longest a wait goes without calling `tick` and looking at `stop`."""

CONNECT_ERRORS = (2002, 2003, 2013, 2006, 2055, 1040, 1053, 1077, 1152, 1927, 1129, 1130)
"""tuple: The MySQL error numbers that mean the server is not there to answer for now: cannot connect (2002, 2003), gone away (2006), lost (2013, 2055), too many connections (1040), shutdown in
progress (1053, 1077, 1152, 1927), and a host blocked for connect errors (1129, 1130)."""

SETUP_ERRORS = (1049, 1146, 1045)
"""tuple: The MySQL errors of a database that is not set up yet, which the engine's start waits out as well (`retrying(also=SETUP_ERRORS)`): the database or its tables do not exist (1049, 1146: an install or an update has not migrated yet) or the account is not
there yet (1045). In the loop they are a duty's failure, said and tried again; they are not waited out for a unit, where a missing table is a bug."""

_rng = random.Random()
"""The waits' own stream."""


class Stopped(Exception):
    """Raised by `retrying` when `stop()` became true while it waited: the caller asked to end."""


def is_infrastructure(exc, also=()):
    """Whether `exc` says MySQL or Redis is down, loading or refusing, which is waited out and never held against a unit or a run; `also` lists more MySQL error numbers to count (`SETUP_ERRORS`)."""
    if also and isinstance(exc, pymysql.err.OperationalError) and exc.args and exc.args[0] in also:
        return True
    if failures.classify(exc) == failures.PASSING:
        return True
    if isinstance(exc, pymysql.err.OperationalError) and exc.args and exc.args[0] in CONNECT_ERRORS:
        return True
    if isinstance(exc, (redis.exceptions.RedisError,)) and isinstance(exc, (redis.exceptions.ConnectionError, redis.exceptions.TimeoutError, redis.exceptions.BusyLoadingError)):
        return True
    return isinstance(exc, (ConnectionError, TimeoutError))


def wait_seconds(attempt, rng=None):
    """The wait after failure number `attempt` (1 for the first): a random share (`SPREAD`) of a ceiling that doubles from `FIRST_SECONDS` to `MAX_SECONDS`."""
    ceiling = min(FIRST_SECONDS * 2.0 ** (max(attempt, 1) - 1), MAX_SECONDS)
    low, high = SPREAD
    return ceiling * (rng or _rng).uniform(low, high)


def retrying(call, what="a call", say=None, stop=None, tick=None, sleep=time.sleep, clock=time.monotonic, rng=None, also=()):
    """
    Returns `call()`, waiting out and calling again as long as it raises an error of the infrastructure.

    Args:
        what (str): What was being done, for the lines ("reading the run's record").
        say (callable, optional): Called with each line; default the log at warning level (area `queue`).
        stop (callable, optional): Returns true when the caller must not go on waiting; `Stopped` is raised then.
        tick (callable, optional): Called at least every `TICK_SECONDS` while it waits (the watchdog ping).
        also (tuple): More MySQL error numbers to wait out (`SETUP_ERRORS`).

    Raises:
        Stopped: `stop()` became true while it waited.
        Exception: whatever `call` raised that is not an error of the infrastructure, at once.
    """
    say = say or (lambda line: log.warning(line))
    attempt, began, said_ceiling = 0, None, 0.0
    while True:
        try:
            result = call()
        except Exception as exc:  # noqa: BLE001 -- sorted below: the infrastructure's errors are waited out, the rest are the caller's
            if not is_infrastructure(exc, also):
                raise
            attempt += 1
            now = clock()
            if began is None:
                began = now
            ceiling = min(FIRST_SECONDS * 2.0 ** (attempt - 1), MAX_SECONDS)
            if attempt == 1 or ceiling > said_ceiling:
                said_ceiling = ceiling
                say(f"Waiting for the server while {what}: {type(exc).__name__}: {exc} (waiting for {format_duration_seconds(now - began)} so far; asking again in about {format_duration_seconds(ceiling)}).")
            wait = wait_seconds(attempt, rng)
            until = clock() + wait
            while True:
                if stop is not None and stop():
                    raise Stopped(what) from exc
                if tick is not None:
                    tick()
                left = until - clock()
                if left <= 0:
                    break
                sleep(min(left, TICK_SECONDS))
            continue
        if began is not None:
            say(f"The server is back: {what} went on after {format_duration_seconds(clock() - began)} of waiting.")
        return result
