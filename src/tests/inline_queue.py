# tests/inline_queue.py

"""
The work queue run inside the test process (PERF.97, PERF.106): a context that gives the code in it a queue and a key
prefix of its own and has the wrapper's `pump` run the waiting units right here, so no worker process is left running
when the test's database goes and a patch the test made reaches the units. The workers read the MySQL server's
credentials from the settings, so the environment carries the test server's. Nothing is patched, and nothing is
touched on Redis, without a Redis server.

The autouse fixture of `conftest.py` applies it to every test; a fixture of wider scope than a test (a module's galaxy,
built by `run_cli`) runs before that one, so `bughunt_support.run_cli` applies it itself.
"""

import contextlib
import os
import signal
import threading
import uuid

import pymysql

_active = []
"""list: One entry per context entered; a context inside another does nothing."""


def _server():
    from tests.conftest import _test_server_kwargs
    return _test_server_kwargs()


class _Link:
    """What `forkedjob.run` takes of its pipe, for a unit run in this process: nothing asks it to stop, the supervisor is never gone, what it says is kept."""

    gone = False
    stop_requested = False

    def __init__(self):
        self.sent = []

    def requests(self):
        return []

    def send(self, message):
        self.sent.append(message)


class _InlineJob:
    def __init__(self, job_id, link):
        self.id, self.pid, self.link = job_id, os.getpid(), link

    def messages(self):
        said, self.link.sent = list(self.link.sent), []
        return said

    def close(self):
        pass


class InlineForker:
    """The forker of a `launcher.Launcher` for the tests (OPS.228): `fork` runs the unit at once, in this process, through `forkedjob.run` as a job process would, so a ledger run's units are done where an RQ
    unit is: when the follower asks for workers."""

    def __init__(self):
        self.exits, self.made = [], 0

    def fork(self, kind, runner, job=None, template=None):
        from planetgen.queue import forkedjob, jobhost
        self.made += 1
        link = _Link()
        paused = signal.alarm(0)            # a test's own time limit (tests/test_fuzz_cli.py) is for the command, as it was with the RQ worker beside it: the unit's time is not counted
        try:
            code = forkedjob.run(job, link)
        finally:
            if paused:
                signal.alarm(paused)
        self.exits.append(("inline", jobhost.Exit(self.made, os.getpid(), code=code)))
        return "inline", _InlineJob(self.made, link)

    def poll(self, timeout=0.0):
        found, self.exits = self.exits, []
        return found


class InlineLightForker:
    """The forker of a `lightjobs.LightJobs` for the tests (OPS.230): `fork` runs the light job at once, in this process, through `lightjobs.run` as the job process would, so an API job or a slow page's
    answer is done where an RQ job was: when whoever submitted it, or asked after it, asks for the supervisor."""

    def __init__(self):
        self.exits, self.made = [], 0

    def fork(self, kind, runner, job=None, owner=None, template=None):
        from planetgen.queue import jobhost, lightjobs
        self.made += 1
        link = _Link()
        paused = signal.alarm(0)            # a test's own time limit is for the command: the job's time is not counted
        try:
            code = lightjobs.run({**(job or {}), "nice": 0}, link)       # this process is the test's: it is not made nicer
        finally:
            lightjobs._current.update(id=None, url=None)
            if paused:
                signal.alarm(paused)
        self.exits.append(("inline", jobhost.Exit(self.made, os.getpid(), code=code)))
        return "inline", _InlineJob(self.made, link)

    def poll(self, timeout=0.0, owner=None):
        found, self.exits = self.exits, []
        return found

    def stop(self):
        pass


def run_light_jobs(connection=None, url=None):
    """Hands out the pending light jobs and runs each here until none is waiting (the supervisor's `LightJobs` duty with an inline forker); returns how many it ran."""
    from planetgen.queue import lightjobs, memorygate, redisqueue
    connection = connection or redisqueue.connect(url)
    duty = lightjobs.LightJobs(connection, InlineLightForker(), read_host=lambda: memorygate.Host(10 ** 6, 10 ** 6, 64, 0.0), held_mb=lambda pid: 0.0)
    ran = 0
    while True:
        started = duty.turn()
        ran += len(started)
        if not started:
            break
    duty.ended()
    return ran


FORKER = InlineForker
"""callable: What `run_ready_rows` hands the ready rows to; a test of the real fork (tests/test_forked_job.py) puts its own here."""


_PUMP = threading.RLock()
"""RLock: One turn of the pump at a time, as the supervisor's duty is one (TEST.899). Each call makes a launcher of its own, and a launcher that comes while another thread's has marked a row `running` and not yet
begun its attempt reads that row as one a supervisor that ended left (`Launcher.recover`), hands the unit out again and runs it a second time beside the first. Reentrant: a unit run here that waits on a run of its own
pumps again in the same thread."""


def run_ready_rows():
    """Hands out the ready rows of the job ledger and runs each unit here until none is ready (the launcher with an inline forker); returns how many units it ran. Nothing happens for a run with no ledger.
    A second thread that pumps while another does waits for it (`_PUMP`)."""
    with _PUMP:
        return _run_ready_rows()


def _run_ready_rows():
    from planetgen.db import store
    from planetgen.queue import launcher, memorygate, redisqueue
    try:
        # The test server's own account (TEST.801): the process default is built from `PLANETGEN_MYSQL_*`, which a box that sets only `PLANETGEN_TEST_MYSQL_*` leaves at the program's defaults, and a login that
        # fails there once ended this pump quietly with no unit run, so a stage's follower waited for ever.
        control = store.get_control_connection(store.control_mysql_config(store.MySQLConfig(**_server())))
    except pymysql.err.OperationalError as exc:
        if exc.args[0] != 1049:             # unknown database: a test with no control database has no ledger rows to hand out; anything else (a login refused, no server) is the test's to see
            raise
        return 0
    forker = FORKER()
    one = launcher.Launcher(control, forker, read_host=lambda: memorygate.Host(10 ** 6, 10 ** 6, 64, 0.0), spawner=redisqueue.connect())
    ran = 0
    try:
        while True:
            started = one.turn()
            ran += len(started)
            if not started:
                break
        one.ended()
    except pymysql.err.ProgrammingError as exc:
        if exc.args[0] != 1146:             # the control database of this test has no ledger tables: no run of it has rows
            raise
    finally:
        control.close()
    return ran


@contextlib.contextmanager
def inline_queue(monkeypatch=None):
    """
    The units of a run started inside the context run in this process, on a queue of the context's own.

    Args:
        monkeypatch (pytest.MonkeyPatch, optional): The test's own `monkeypatch` fixture, which then undoes the patches
            too, in the order they were made: a test that patches the same names after this has the fixture put back
            what it found, and a patch undone earlier would leave that behind. By default the context has its own.
    """
    url = os.environ.get("PLANETGEN_REDIS_URL")
    if not url or _active:
        yield
        return
    import pytest
    import redis

    from planetgen.queue import lightjobs, memorygate, redisqueue, runrecord, wrapper

    token = uuid.uuid4().hex[:12]
    prefix = f"planetgen-test:{token}"
    queue_name = f"planetgen-bulk-test-{token}"
    maintenance_name = f"planetgen-maintenance-test-{token}"
    used = []

    def pump():
        """What the wrapper's follower calls while it waits for a stage (`wrapper.pump`): hands out the ready rows and runs each unit here."""
        used.append(True)
        run_ready_rows()            # OPS.228, OPS.229: the units a ledger run released for the launcher, whatever its kind
        return 0

    server = _server()
    _active.append(True)
    try:
        with contextlib.ExitStack() as stack:
            patch = monkeypatch or stack.enter_context(pytest.MonkeyPatch.context())
            patch.setattr(runrecord, "PREFIX", prefix)
            patch.setattr(memorygate, "PREFIX", f"{prefix}:gate")
            patch.setattr(redisqueue, "BULK_QUEUE", queue_name)
            patch.setattr(redisqueue, "MAINTENANCE_QUEUE", maintenance_name)
            patch.setattr(wrapper, "pump", pump)
            patch.setattr(lightjobs, "ask_supervisor", lambda connection=None, url=None: run_light_jobs(connection, url))        # OPS.230: the supervisor's duty, in this process, at once
            for name, value in (("HOST", server["host"]), ("PORT", server["port"]), ("USER", server["user"]),
                                ("PASSWORD", server["password"])):
                patch.setenv(f"PLANETGEN_MYSQL_{name}", str(value))
            yield
    finally:
        _active.pop()
        if used:
            client = redis.Redis.from_url(url)
            for key in list(client.scan_iter(match=f"{prefix}:*")) + list(client.scan_iter(match=f"rq:*{token}*")):
                client.delete(key)
            client.delete(f"rq:queue:{queue_name}", f"rq:queue:{maintenance_name}")
