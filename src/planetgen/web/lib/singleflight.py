# planetgen/web/lib/singleflight.py

"""
One build of each Galaxy Map node or stage at a time (PERF.38).

When a map is opened or a fill makes nodes stale, several browsers and web
processes ask for the same missing node at once, and each of them used to
build it: the API runs the same expensive query once per request, and the
database is already busy with the fill. Here a request first *claims* the
nodes it is about to fetch with a Redis `SET NX EX`; a node somebody else
claimed is waited for instead (`wait`, polling the disk cache the claimant
writes to), and only a node whose claimant never delivered is built after
all.

Everything fails open: with no Redis server (or one that doesn't answer in
half a second) every name counts as claimed by the caller, which is how the
cache behaved before.
"""

import time

import redis

from planetgen.queue import redisqueue
from planetgen.util import log

LOCK_SECONDS = 60
"""int: How long a claim lives if its owner dies without releasing it."""

WAIT_SECONDS = 20.0
"""float: The longest a request waits for the claimant of a node before
building it itself."""

POLL_SECONDS = 0.1
"""float: How long `wait` sleeps between two looks for the builds it waits for."""

SOCKET_SECONDS = 0.5
"""float: Connect and read timeout of the Redis connection: a lock service
that is slow is worth less than building the node."""

_PREFIX = "planetgen:build:"
"""str: A claim's Redis key is this and the name of the build."""


def _client():
    """The shared client (`redisclient`), with the short timeout and no retry: a lock service that is slow or
    gone is not worth waiting for."""
    return redisqueue.connect(redisqueue.redis_url(), timeout=SOCKET_SECONDS, retries=0)


def claim(names, seconds=LOCK_SECONDS):
    """
    Claims the builds `names` (strings naming a node or stage of one
    generation).

    Args:
        names (list[str]): What is about to be built.
        seconds (int): How long a claim lives if its owner dies without releasing it; a build that takes
            longer than the default says so (the Generate page's estimate, PERF.109).

    Returns:
        tuple: `(owned, held)`: the names this caller must build, and the
            ones another caller has claimed. All of them are `owned` when
            Redis can't be asked.
    """
    names = list(names)
    if not names:
        return [], []
    try:
        pipe = _client().pipeline(transaction=False)
        for name in names:
            pipe.set(_PREFIX + name, "1", nx=True, ex=int(seconds))
        results = pipe.execute()
    except (redis.RedisError, OSError) as exc:
        log.degraded("singleflight", "claiming a build in Redis failed, so every caller builds", exc)
        return names, []
    owned = [name for name, got in zip(names, results) if got]
    held = [name for name, got in zip(names, results) if not got]
    return owned, held


def release(names):
    """Gives up claims made by `claim` (once the builds are on disk)."""
    names = list(names)
    if not names:
        return
    try:
        _client().delete(*[_PREFIX + name for name in names])
    except (redis.RedisError, OSError) as exc:
        log.degraded("singleflight", "releasing a build claim in Redis failed", exc)  # the claim expires on its own


def wait(names, read, seconds=WAIT_SECONDS):
    """
    Waits for other callers' builds of `names`.

    Args:
        names (list[str]): Claimed by others (`claim`'s `held`).
        read (callable): `read(name)` -> the finished build, or `None`
            when it isn't there yet.
        seconds (float): The longest to wait.

    Returns:
        dict: `{name: build}` for each name that turned up within
            `seconds`; the rest are the caller's to build.
    """
    found = {}
    pending = list(names)
    deadline = time.monotonic() + seconds
    while pending:
        for name in list(pending):
            value = read(name)
            if value is not None:
                found[name] = value
                pending.remove(name)
        if not pending or time.monotonic() >= deadline:
            break
        time.sleep(POLL_SECONDS)
    return found
