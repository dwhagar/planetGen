# planetgen/web/lib/pagecache.py

"""
A cache of the API's public read responses, so the pages don't query the database on every
request (PERF.2), shared by every web process and the warm-up through Redis (PERF.104;
docs/design/operations/cache-warm-up.md).

Every page reads through `apiclient`'s plain GET wrappers (`get_sector`, `get_system`,
`get_phenomena`, ...), which send no cookie, so their answers are the same for every visitor and
can be shared. `apiclient` asks the cache installed with `apiclient.set_response_cache` before
each such call, and stores the raw JSON body after a miss (each hit is parsed afresh, so a page
that edits the dict it gets never changes the cached copy).

**An answer is served only while the data it read has not changed.** It is stored with the tags
of the data it read (`pagetags.read_tags`) and the counters those tags had
(`planetgen.db.dataversion`, in Redis); a copy whose counters have moved on, or whose Redis
incarnation is not the current one, is never served. So a stale copy is never served as current,
by this process or another, and a change rebuilds only the answers that read it. Whatever changes
data bumps the tags it touches:

- **A write through the API** (`web.init_app` hooks this up): `pagetags.change_for_write` names
  the change and `dataversion.record` bumps its tags before the response goes out, so an edit
  shows on the very next page.
- **The command line** (the population pass, the orbital update, generation): they record their
  change when they finish.
- **The galaxy's content stamp**, the backstop for everything else (another process, a direct
  database edit). At most once per `stamp_seconds` per database, one cheap call (`GET
  /api/galaxy/changes`, the stamp the Galaxy Map's node cache uses, from the v27 `modified_at`
  columns) says whether sectors or systems were added, edited or deleted. A new stamp bumps the
  tags of the sectors named (`sector:<id>`, `sector-data`, and the set tags when something was
  added) or, when the change cannot be placed, `epoch`. One process wins the claim on each state
  (`dataversion.claim_state`) and bumps; the others skip. While a fill changes the galaxy faster
  than any page could be rebuilt (`busy`, PERF.38) nothing is bumped and the entries are kept until
  they age out, the one case where an answer can be older than the data (bounded by
  `max_age_seconds`).
- **Age.** Nothing is served older than `max_age_seconds` from this process's copy, the backstop for
  edits the stamp can't see (a rename of a single system from the command line, say). An answer that was
  costly to fetch (`XFETCH_MIN_SECONDS` and up) is fetched again shortly *before* it expires, so a burst of
  visitors does not all miss in the same second (`xfetch_early`, PERF.110).

Every failure fails open: if Redis or the stamp can't be read the call simply isn't cached.

A process keeps the answers it has served in a `cachetools.TTLCache` sized in characters of body
(least recently used out first), and Redis (key `planetgen:page:<database>:<digest of the target>`,
kept `shared_seconds`) holds the copy every process and the warm-up share. cachetools isn't
thread-safe, so every use is under the cache's lock.

Settings live under `page_cache` in `config.json` (`enabled`, `max_entries`, `max_mb`,
`stamp_seconds`, `max_age_seconds`, `shared_seconds`), and `PLANETGEN_PAGE_CACHE=off` turns it off
(all in `planetgen.util.settings`).
"""

import collections
import contextlib
import hashlib
import json
import random
import threading
import time

import cachetools
import redis

from planetgen.db import dataversion
from planetgen.queue import redisclient
from planetgen.util import log
from planetgen.util.settings import PageCache
from planetgen.web.lib import pagetags
from planetgen.web.lib.xfetch import XFETCH_BETA, XFETCH_MIN_SECONDS, xfetch_early

DEFAULTS = PageCache().model_dump()
"""dict: The model's defaults (`settings.PageCache`), the settings a cache
built without any uses."""

UNCACHED_PREFIXES = ("/galaxy/changes", "/galaxy/nodes", "/galaxy/stage", "/galaxy/window", "/galaxy/near", "/galaxy/stamp", "/auth", "/admin",
                     "/table-estimates", "/page-jobs", "/generated")
"""tuple: Paths never cached here: the stamp itself, the Galaxy Map's node
and stage data (`tilecache.py` keeps those on disk), anything that
depends on who is asking, and the slow-page mechanism's own reads (PERF.105). `/generated` (ADM.151) is the admin page that follows a run: it must show the rows made a moment ago,
which a cached answer would not, and it reads only the new rows by the key, so it is quick uncached."""

MAX_BODY_FRACTION = 0.25
"""float: One body may use at most this share of `max_mb`, so a single
huge answer can't push everything else out."""

SOCKET_SECONDS = 0.5
"""float: How long one Redis call may take before the answer goes uncached."""

Entry = collections.namedtuple("Entry", "incarnation tags body stored_at cost")
"""One cached answer: the Redis incarnation and the tag counters it was made under, its raw body, when this
process stored it (the cache's clock) and how many seconds it took to fetch."""


UNCACHED_SUFFIXES = ("/sky", "/gravity")
"""tuple: Path endings never cached here: a system's sky (`/systems/<id>/sky`, VIEW.31) is megabytes of packed stars that `skycache.py` keeps on disk; a sector's gravity grid (`/sectors/<id>/gravity`, API.24) is a file of its own that is queued while it is built, and a `202` must not be kept."""


def is_cacheable(path):
    """Whether a GET of `path` (under `/api`, no query) may be cached."""
    return not path.startswith(UNCACHED_PREFIXES) and not path.endswith(UNCACHED_SUFFIXES)


def _path_of(target):
    """The path of a request target: the target without its query."""
    return target.partition("?")[0]


def shared_key(db, target):
    """The Redis key of the answer to `target` in `db`."""
    return f"planetgen:page:{db}:{hashlib.sha256(target.encode('utf-8')).hexdigest()[:32]}"


REDIS_ROOM_FRACTION = 0.7
"""float: The page cache stops adding answers to Redis once Redis uses this share of its `maxmemory`, so the cache
    never takes the memory the job queue and the run records need (a full Redis stopped a galaxy run)."""

REDIS_ROOM_SECONDS = 5.0
"""float: How long a look at Redis's memory is trusted."""


class Slice:
    """
    What a run of page reads depended on (PERF.239): the Redis key of each answer, the counter of each tag they read and the
    incarnation. `usable` is `False` when two answers disagree on a counter (data changed during the run) or on the incarnation,
    since then no single state describes them.
    """

    def __init__(self):
        """An empty slice: no answers yet, and consistent so far."""
        self.keys = set()
        self.tags = {}
        self.incarnation = None
        self._consistent = True

    def add(self, db, key, incarnation, tags):
        """Adds one answer: its Redis key, the incarnation it was made under and the counter of each tag it read. An incarnation or a
        counter that differs from one already here makes the slice unusable for good. `db` is not used."""
        if self.incarnation not in (None, incarnation):
            self._consistent = False
        self.incarnation = incarnation
        self.keys.add(key)
        for tag, counter in tags.items():
            if self.tags.setdefault(tag, counter) != counter:
                self._consistent = False

    def usable(self):
        """Whether the slice describes one state: every answer agreed, it holds at least one answer and its incarnation is known."""
        return self._consistent and bool(self.keys) and self.incarnation is not None

    def as_dict(self):
        """The slice as `save_slice` stores it: `{"i": incarnation, "tags": {tag: counter}, "keys": [the keys, sorted]}`."""
        return {"i": self.incarnation, "tags": self.tags, "keys": sorted(self.keys)}


class ResponseCache:
    """
    The cache itself: raw response bodies keyed by request target, least
    recently used first out, grouped by database for the stamp check, each
    valid only while the data it read is unchanged.

    Args:
        changes_for (callable): `changes_for(db, since)` -> what
            `GET /api/galaxy/changes` answers: `stamp` (the database's
            current content stamp, a short string), `state` (to pass as
            `since` next time) and, when a fill is changing too much at
            once, `busy`. Raising anything means "can't tell", and that
            call goes uncached.
        settings (dict): `settings.PageCache`'s fields as a dict.
        clock (callable): Seconds, monotonic; replaceable in tests.
        rand (callable): `rand()` -> a float in [0, 1) for the early refresh (`xfetch_early`); replaceable in
            tests.
    """

    def __init__(self, changes_for, settings=None, clock=time.monotonic, rand=random.random):
        """Reads the settings (those not given come from `DEFAULTS`) and starts with nothing cached; the arguments are the class's."""
        settings = dict(DEFAULTS, **(settings or {}))
        self._changes_for = changes_for
        self._max_entries = int(settings["max_entries"])
        self._max_bytes = int(float(settings["max_mb"]) * 1024 * 1024)
        self._stamp_seconds = float(settings["stamp_seconds"])
        self._max_age = float(settings["max_age_seconds"])
        self._shared_seconds = int(float(settings["shared_seconds"]))
        self._clock = clock
        self._rand = rand
        self._lock = threading.Lock()
        # (db, target) -> Entry; the timer reads self._clock each time, so a test can swap the clock after
        # construction.
        self._entries = cachetools.TTLCache(maxsize=max(self._max_bytes, 1), ttl=self._max_age,
                                            timer=lambda: self._clock(), getsizeof=lambda entry: len(entry.body))
        self._refreshing = {}  # (db, target) -> when its early refresh was claimed (PERF.110)
        self._stamps = {}  # db -> (stamp, checked_at, state, accepted_at, busy)
        self._generation = 0  # bumped by clear()
        self._recording = threading.local()  # the `Slice` being recorded by this thread (PERF.239), if any

    def __len__(self):
        """How many answers this process holds that have not aged out."""
        with self._lock:
            self._entries.expire()
            return len(self._entries)

    def begin(self, db):
        """
        Read before fetching a miss and hand to `put`, so an answer fetched while data changed (or the
        cache was cleared) is never stored.

        Returns:
            tuple or None: `(generation, incarnation, count, began)`: the cache's generation (`clear` bumps it), Redis's
                incarnation and the database's change count (both `None` without a database) and the clock's time, from
                which `put` works out what the fetch cost. `None` when the versions can't be read (the answer then goes
                uncached).
        """
        generation = self._generation
        began = self._clock()
        if db is None:
            return generation, None, None, began
        try:
            incarnation, found = dataversion.versions(db, [dataversion.COUNT_FIELD])
        except dataversion.Unavailable:
            return None
        return generation, incarnation, found[dataversion.COUNT_FIELD], began

    def clear(self):
        """Drops this process's copies (a test, or a write nothing places)."""
        with self._lock:
            self._generation += 1
            self._entries.clear()
            self._stamps.clear()
            self._refreshing.clear()

    def _redis(self):
        """The shared Redis client with the short timeout (`SOCKET_SECONDS`) and one more try after a dropped connection or a timeout."""
        return redisclient.client(timeout=SOCKET_SECONDS, retries=1)

    def _keep(self, db, target, entry):
        """Puts `entry` in this process's copies, the least recently used out past `max_entries`. The caller holds the lock."""
        self._entries[(db, target)] = entry
        while len(self._entries) > self._max_entries:
            self._entries.popitem()

    def _redis_has_room(self):
        """Whether Redis is under `REDIS_ROOM_FRACTION` of its `maxmemory` (always, when it has no limit); looked up at
        most every `REDIS_ROOM_SECONDS`, and a failed look counts as room (the write that follows copes with errors)."""
        now = self._clock()
        checked, room = getattr(self, "_room", (float("-inf"), True))
        if now - checked < REDIS_ROOM_SECONDS:
            return room
        try:
            memory = self._redis().info("memory")
            limit = int(memory.get("maxmemory") or 0)
            room = limit <= 0 or int(memory.get("used_memory") or 0) < limit * REDIS_ROOM_FRACTION
        except (redis.RedisError, OSError, ValueError, TypeError) as exc:
            log.degraded("pagecache", "the Redis memory check failed, so the page cache assumes there is room", exc)
            room = True
        self._room = (now, room)
        return room

    def _bump_from(self, db, changes, previous_state):
        """Turns what `changes` says into tag bumps, once across the web processes."""
        state = changes.get("state") or changes.get("stamp")
        try:
            if not dataversion.claim_state(db, state, previous_state):
                return  # another process has bumped for this state already
        except dataversion.Unavailable:
            return
        if changes.get("full") or "sectors" not in changes:
            dataversion.bump(db, dataversion.TAG_EPOCH)
            return
        tags = [dataversion.sector_tag(printed) for printed in changes["sectors"]]
        if changes["sectors"]:
            tags.append(dataversion.TAG_SECTOR_DATA)
        if changes.get("grew"):
            tags += [*dataversion.SET_TAGS, *dataversion.DATA_TAGS]
        dataversion.bump(db, *tags)

    def _fresh_stamp(self, db):
        """True when `db`'s entries can be checked, re-reading the galaxy's state when the last check is
        older than `stamp_seconds` (a change found bumps the tags it touched). False when it can't be
        read (the call then goes uncached)."""
        now = self._clock()
        with self._lock:
            known = self._stamps.get(db)
        if known is not None and now - known[1] < self._stamp_seconds:
            return True
        if db is None:
            return True  # Nothing database-specific (the list of databases): age alone.
        try:
            recorded = dataversion.recorded_state(db)
            changes = self._changes_for(db, recorded)
            stamp = changes["stamp"]
            state = changes.get("state") or stamp
            busy = bool(changes.get("busy"))
            if recorded is None:
                # No process has looked at this database since Redis started: nothing cached is older than
                # a state anyone saw, so this state is simply the first.
                dataversion.claim_state(db, state, None)
            elif state != recorded:
                if busy and known is not None and known[4] and now - known[3] < self._max_age:
                    # A fill is adding sectors faster than pages could be rebuilt (PERF.38) -- this is the second
                    # check in a row that says so: keep the entries (they age out on their own) and the state
                    # they were accepted under, so the check that follows the fill still sees everything since;
                    # just look again later.
                    with self._lock:
                        self._stamps[db] = (known[0], now, known[2], known[3], True)
                    return True
                self._bump_from(db, changes, recorded)
        except Exception as exc:  # noqa: BLE001 -- fail open: just don't cache
            log.swallowed("web/lib/pagecache", "ResponseCache._fresh_stamp", exc)
            return False
        with self._lock:
            self._stamps[db] = (stamp, now, state, now, busy)
        return True

    def _valid(self, db, entry):
        """Whether `entry`'s tag counters still stand."""
        try:
            current_id, current = dataversion.versions(db, entry.tags)
        except dataversion.Unavailable:
            return False
        return current_id == entry.incarnation and current == entry.tags

    def get(self, db, target):
        """The cached body for `target` in `db`, or `None`."""
        body = self._get(db, target)
        if log.debug_log_active():
            log.trace(f"page cache {'miss' if body is None else 'hit'}: {target} (database {db})", area="cache")
        return body

    def _get(self, db, target):
        """`get` without the trace line. `None` when the stamp cannot be checked, when neither this process nor Redis holds a copy,
        when the copy's counters have moved on (this process then drops it) and for the one reader that is to fetch a costly answer
        again early. Without a database (`db` is `None`) only this process's copy and its age count."""
        if not self._fresh_stamp(db):
            return None
        with self._lock:
            entry = self._entries.get((db, target))
        if db is None:
            return None if entry is None else entry.body
        if entry is None:
            entry = self._recall(db, target)
            if entry is None:
                return None
        if not self._valid(db, entry):
            with self._lock:
                self._entries.pop((db, target), None)
            return None
        if self._refresh_early(db, target, entry):
            return None  # this reader fetches it again; the others are still served the old copy
        self._note(db, target, entry.incarnation, entry.tags)
        return entry.body

    def _refresh_early(self, db, target, entry):
        """PERF.110: whether this reader should fetch the costly `entry` again before it expires (XFetch).
        One reader at a time wins the claim; it lapses when the refresh never arrives (the fetch failed)."""
        if entry.cost < XFETCH_MIN_SECONDS:
            return False
        now = self._clock()
        if not xfetch_early(now, entry.stored_at + self._max_age, entry.cost, XFETCH_BETA, self._rand):
            return False
        with self._lock:
            claimed = self._refreshing.get((db, target))
            if claimed is not None and now - claimed < 2 * entry.cost + 1:
                return False
            self._refreshing[(db, target)] = now
        return True

    def _recall(self, db, target):
        """The copy Redis holds (made by another process or the warm-up), taken into this process."""
        try:
            raw = self._redis().hmget(shared_key(db, target), "i", "v", "b", "c")
        except (redis.RedisError, OSError) as exc:
            log.degraded("pagecache", "reading a shared page from Redis failed, so the page is built here", exc)
            return None
        if raw[0] is None or raw[1] is None or raw[2] is None:
            return None
        try:
            entry = Entry(raw[0].decode("utf-8"), json.loads(raw[1]), raw[2].decode("utf-8"), self._clock(),
                          float(raw[3] or 0.0))
        except (ValueError, UnicodeDecodeError):
            return None
        with self._lock:
            self._keep(db, target, entry)
        return entry

    def _note(self, db, target, incarnation, tags):
        """PERF.239: tells the slice this thread is recording (`recording`) that an answer of it was served or stored."""
        recording = getattr(self._recording, "slice", None)
        if recording is not None and db is not None:
            recording.add(db, shared_key(db, target), incarnation, tags)

    @contextlib.contextmanager
    def recording(self):
        """
        PERF.239: records, for what this thread reads and stores inside the block, the Redis key of each answer, the
        tag counters they stood on and the incarnation, as a `Slice` (what `slice_is_current` checks later without
        visiting the pages again).
        """
        recorded = Slice()
        previous = getattr(self._recording, "slice", None)
        self._recording.slice = recorded
        try:
            yield recorded
        finally:
            self._recording.slice = previous

    def _slice_key(self, db, name):
        """The Redis key of the slice `name` of `db`."""
        return f"planetgen:warmed:{db}:{hashlib.sha256(name.encode('utf-8')).hexdigest()[:32]}"

    def save_slice(self, db, name, recorded):
        """Keeps `recorded` (a `Slice` that is `usable`) for `name` in Redis, for half the time its answers are kept, so a slice
        is looked at again, and its answers' early refresh (PERF.110) given the chance, before they expire."""
        if db is None or not recorded.usable():
            return False
        try:
            self._redis().set(self._slice_key(db, name), json.dumps(recorded.as_dict(), sort_keys=True),
                              ex=max(60, self._shared_seconds // 2))
        except (redis.RedisError, OSError) as exc:
            log.degraded("pagecache", "sharing a page slice through Redis failed", exc)
            return False
        return True

    def slice_is_current(self, db, name):
        """
        PERF.239: whether every answer of the slice `name` recorded (`save_slice`) is still there and stands: the same
        incarnation, every tag at the counter it had, and every answer's key in Redis. One round trip for the counters and
        one for the keys, in place of visiting each page. After the galaxy's content stamp is looked at (`_fresh_stamp`), so
        a change it finds is counted first. `False` for anything it cannot tell.

        Returns:
            int or None: How many answers the slice holds when it is current, else `None`.
        """
        if db is None or not self._fresh_stamp(db):
            return None
        try:
            raw = self._redis().get(self._slice_key(db, name))
            if raw is None:
                return None
            saved = json.loads(raw)
            now_id, found = dataversion.versions(db, list(saved["tags"]))
            if now_id != saved["i"] or found != saved["tags"]:
                return None
            pipe = self._redis().pipeline(transaction=False)
            for key in saved["keys"]:
                pipe.exists(key)
            if not all(pipe.execute()):
                return None
        except (redis.RedisError, OSError, ValueError, KeyError, TypeError, dataversion.Unavailable) as exc:
            log.degraded("pagecache", "reading the shared page set from Redis failed", exc)
            return None
        return len(saved["keys"])

    def put(self, db, target, body, token):
        """Stores `body` for `target` in `db` -- skipped when it's too
        big, when `db`'s stamp couldn't be checked, when data changed (or the cache was cleared) since
        `begin` was called, or when the versions can't be read.

        Returns:
            bool: Whether the answer went to Redis, where every process reads it. `False` for any skip and when only
                this process's copy was kept (Redis out of room or not answering): a page job then hands the answer to
                its visitors itself (`pagejobs.deliver`).
        """
        if len(body) > self._max_bytes * MAX_BODY_FRACTION or token is None:
            return False
        generation, incarnation, count, began = token
        now = self._clock()
        cost = max(now - began, 0.0)
        if db is None:
            with self._lock:
                if generation == self._generation:
                    self._keep(db, target, Entry("", {}, body, now, cost))
            return False
        tags = pagetags.read_tags(_path_of(target), body)
        try:
            now_id, found = dataversion.versions(db, [dataversion.COUNT_FIELD, *tags])
        except dataversion.Unavailable:
            return False
        if now_id != incarnation or found.pop(dataversion.COUNT_FIELD) != count:
            return False  # data changed while the answer was fetched: it may be older than the data
        entry = Entry(now_id, found, body, now, cost)
        with self._lock:
            self._refreshing.pop((db, target), None)
            if generation != self._generation or db not in self._stamps:
                return False
            self._keep(db, target, entry)
        try:
            if not self._redis_has_room():
                return False
            key = shared_key(db, target)
            pipe = self._redis().pipeline(transaction=False)
            pipe.hset(key, mapping={"i": now_id, "v": json.dumps(found, sort_keys=True), "b": body, "c": cost})
            pipe.expire(key, self._shared_seconds)
            pipe.execute()
        except (redis.RedisError, OSError) as exc:
            log.degraded("pagecache", "sharing a page through Redis failed", exc)
            return False
        self._note(db, target, now_id, found)
        return True
