# planetgen/queue/soakworld.py

"""
The private world the engine soak runs in (OPS.444): a Redis server, a MySQL server and a job engine of its own, in one folder, on ports nothing else uses, so the soak never touches the live site, its database or its engine.

`World` starts and stops each of the three as a real process and says which processes the soak may hurt: the engine's pid and the pids of the jobs it started. It plays what systemd does on a real machine (`Restart=always`): the soak calls
`World.keep_engine_up` between its steps and an engine that died is started again after the `RESTART_SECONDS` systemd would wait. Nothing here knows what a fault is (`queue/faults.py` does) or what work to run (`queue/soak.py`).

The two servers are the ones installed on the machine (`redis-server`, `mysqld`); without them `World.require` says what is missing.
"""

import os
import shutil
import signal
import socket
import subprocess
import sys
import time

import psutil

from planetgen.db import login, store
from planetgen.util import log
from planetgen.util.format import format_duration_seconds

RESTART_SECONDS = 5.0
"""float: How long the soak waits before it starts a dead engine again: `RestartSec` of `examples/systemd/planetgen-engine.service`."""

START_SECONDS = 120.0
"""float: How long a server or the engine has to answer after it starts."""

DATABASE = "soak"
"""str: The name of the private database."""

CONTROL_DATABASE = "soak_control"
"""str: The name of its control schema (the ledger: runs, jobs, attempts)."""

SRC = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
"""str: The folder that holds the `planetgen` package; the processes the soak starts run from it."""


def free_port():
    """A TCP port on 127.0.0.1 nothing listens on now."""
    with socket.socket() as probe:
        probe.bind(("127.0.0.1", 0))
        return probe.getsockname()[1]


class World:
    """
    One private Redis, MySQL and engine under `root`.

    Attributes:
        root (str): The folder everything is kept in: `redis/`, `mysql/`, `state/` (the engine's state folder, so its host lock is its own) and `logs/`.
        memory_mb (float or None): The memory limit the engine's gate sees (`memorygate.LIMIT_ENV`), or `None` for the machine's own.
        redis_port, mysql_port (int): The ports of the two servers.
    """

    def __init__(self, root, memory_mb=None):
        self.root = os.path.abspath(root)
        self.memory_mb = memory_mb
        self.redis_port = free_port()
        self.mysql_port = free_port()
        self.redis = self.mysql = self.engine = None
        self.engine_died_at = None
        self.engine_starts = 0
        for name in ("redis", "mysql", "state", "logs"):
            os.makedirs(os.path.join(self.root, name), exist_ok=True)

    @staticmethod
    def require():
        """Raises `RuntimeError` naming each program the soak needs and the machine lacks."""
        missing = [name for name in ("redis-server", "mysqld") if shutil.which(name) is None]
        if missing:
            raise RuntimeError("the engine soak needs " + " and ".join(missing) + " installed on this machine")

    @property
    def redis_url(self):
        """The private Redis as a URL."""
        return f"redis://127.0.0.1:{self.redis_port}/0"

    def env(self):
        """The environment every process of the world runs with: its databases, its state folder, the memory limit; the rest is this process's own."""
        found = {**os.environ, "PLANETGEN_MYSQL_HOST": "127.0.0.1", "PLANETGEN_MYSQL_PORT": str(self.mysql_port), "PLANETGEN_MYSQL_USER": "root",
                 "PLANETGEN_MYSQL_PASSWORD": "", "PLANETGEN_MYSQL_DATABASE": DATABASE, "PLANETGEN_REDIS_URL": self.redis_url,
                 "PLANETGEN_STATE_DIR": os.path.join(self.root, "state"), store.CONTROL_DB_ENV_VAR: CONTROL_DATABASE, "PYTHONPATH": os.pathsep.join([SRC, *sys.path])}
        if self.memory_mb:
            found["PLANETGEN_MEMORY_LIMIT_MB"] = str(self.memory_mb)
        return found

    def _log(self, name):
        """An open append handle on the log `name` of the world (what a process writes goes there, not to the soak's own lines)."""
        return open(os.path.join(self.root, "logs", name + ".log"), "ab")

    # ---- Redis -------------------------------------------------------------------------------------------------------------------------

    def start_redis(self):
        """Starts the private Redis (append-only, so a restart keeps what it held, as the real one is configured) and waits for it to answer."""
        self.redis = subprocess.Popen(["redis-server", "--port", str(self.redis_port), "--bind", "127.0.0.1", "--dir", os.path.join(self.root, "redis"),
                                       "--appendonly", "yes", "--save", ""], stdout=self._log("redis"), stderr=subprocess.STDOUT)
        self._until(self.redis_answers, "Redis")

    def redis_answers(self):
        """Whether the private Redis answers a ping."""
        try:
            import redis
            return bool(redis.Redis.from_url(self.redis_url, socket_connect_timeout=1).ping())
        except Exception as exc:  # noqa: BLE001 -- any failure is "not yet"
            log.swallowed("queue.soakworld", "asking a private server", exc)
            return False

    def stop_redis(self, kill=False):
        """Ends the private Redis: asked to stop (it saves what it holds), or killed (`kill`)."""
        self._end(self.redis, kill)
        self.redis = None

    # ---- MySQL -------------------------------------------------------------------------------------------------------------------------

    def _mysqld(self, *more):
        user = ["--user=root"] if os.geteuid() == 0 else []
        return ["mysqld", "--no-defaults", f"--datadir={os.path.join(self.root, 'mysql', 'data')}", *user, *more]

    def start_mysql(self):
        """Starts the private MySQL (made the first time, with a database of its own and no password, on this machine's loopback only) and waits for it to answer."""
        data = os.path.join(self.root, "mysql", "data")
        fresh = not os.path.isdir(data)
        if fresh:
            subprocess.run(self._mysqld("--initialize-insecure"), check=True, stdout=self._log("mysql-init"), stderr=subprocess.STDOUT)
        self.mysql = subprocess.Popen(self._mysqld(f"--port={self.mysql_port}", f"--socket={os.path.join(self.root, 'mysql', 'mysql.sock')}",
                                                   "--bind-address=127.0.0.1", "--mysqlx=OFF", f"--pid-file={os.path.join(self.root, 'mysql', 'mysql.pid')}",
                                                   "--innodb-buffer-pool-size=128M"), stdout=self._log("mysql"), stderr=subprocess.STDOUT)
        self._until(self.mysql_answers, "MySQL")
        if fresh:
            connection = self._mysql_connection()
            try:
                with connection.cursor() as cursor:
                    cursor.execute(f"CREATE DATABASE IF NOT EXISTS `{DATABASE}` CHARACTER SET utf8mb4")
                connection.commit()
            finally:
                connection.close()

    def _mysql_connection(self):
        return login.connect(host="127.0.0.1", port=self.mysql_port, user="root", password="", connect_timeout=2)

    def mysql_answers(self):
        """Whether the private MySQL answers a connection."""
        try:
            self._mysql_connection().close()
            return True
        except Exception as exc:  # noqa: BLE001 -- any failure is "not yet"
            log.swallowed("queue.soakworld", "asking a private server", exc)
            return False

    def stop_mysql(self, kill=False):
        """Ends the private MySQL: asked to stop (it finishes what it holds), or killed (`kill`, a crash it must recover from)."""
        self._end(self.mysql, kill)
        self.mysql = None

    def migrate(self):
        """Makes the private database's schema (`planetgen.cli.migrate`, as install.sh runs it)."""
        subprocess.run([sys.executable, "-m", "planetgen.cli.migrate"], check=True, cwd=SRC, env=self.env(), stdout=self._log("migrate"), stderr=subprocess.STDOUT)

    # ---- the engine --------------------------------------------------------------------------------------------------------------------

    def start_engine(self):
        """Starts the engine (`planetgen.cli.engine run`, what `planetgen-engine.service` runs) on the private Redis and MySQL; it does not wait for it to be ready."""
        self.engine = subprocess.Popen([sys.executable, "-m", "planetgen.cli.engine", "run", "--url", self.redis_url], cwd=SRC, env=self.env(),
                                       stdout=self._log("engine"), stderr=subprocess.STDOUT)
        self.engine_died_at = None
        self.engine_starts += 1

    def stop_engine(self, kill=False):
        """Ends the engine: asked to stop (SIGTERM, so it drains as `systemctl stop` does), or killed (`kill`, SIGKILL). The soak starts it again by `keep_engine_up` unless it holds it (`hold_engine`)."""
        self._end(self.engine, kill)
        self.engine = None

    def engine_pid(self):
        """The pid of the engine process, or `None` when it is not running."""
        return self.engine.pid if self.engine is not None and self.engine.poll() is None else None

    def job_pids(self):
        """The pids of the processes the engine started for jobs (every process under it that is not itself a template: a job runs in a process forked from a template), oldest first."""
        pid = self.engine_pid()
        if pid is None:
            return []
        try:
            below = psutil.Process(pid).children(recursive=True)
        except psutil.NoSuchProcess:
            return []
        return [process.pid for process in sorted(below, key=lambda one: one.create_time()) if process.parent() is not None and process.parent().pid != pid]

    def unit_pids(self):
        """The pids of the units the engine runs, the processes whose attempt the ledger says is `running` (a light job, which has no ledger row, is not one), among `job_pids`. A unit lost is handed out again
        (the fault matrix's `kill-worker`); a light job lost fails with the words for how it died, as it should."""
        alive = set(self.job_pids())
        if not alive:
            return []
        try:
            connection = login.connect(host="127.0.0.1", port=self.mysql_port, user="root", password="", database=CONTROL_DATABASE, connect_timeout=2)
        except Exception as exc:  # noqa: BLE001 -- a stopped server has no units to name
            log.swallowed("queue/soakworld", "unit_pids", exc)
            return []
        try:
            with connection.cursor() as cursor:
                cursor.execute("SELECT pid FROM engine_attempts WHERE outcome = 'running'")
                named = {int(row[0]) for row in cursor.fetchall() if row[0]}
        except Exception as exc:  # noqa: BLE001 -- the tables may not exist yet
            log.swallowed("queue/soakworld", "unit_pids", exc)
            return []
        finally:
            connection.close()
        return [pid for pid in self.job_pids() if pid in named]

    def keep_engine_up(self, holding=False):
        """What systemd's `Restart=always` does: an engine that has ended is started again once `RESTART_SECONDS` have passed (never while `holding`). Returns `True` when it started one."""
        if holding or (self.engine is not None and self.engine.poll() is None):
            return False
        if self.engine_died_at is None:
            self.engine_died_at = time.monotonic()
            return False
        if time.monotonic() - self.engine_died_at < RESTART_SECONDS:
            return False
        self.start_engine()
        return True

    def start(self):
        """Starts the servers, makes the schema and starts the engine."""
        self.require()
        self.start_redis()
        self.start_mysql()
        self.migrate()
        self.start_engine()

    def stop(self):
        """Ends everything the world started, the engine first."""
        self.stop_engine()
        self.stop_mysql()
        self.stop_redis()

    # ---- helpers -----------------------------------------------------------------------------------------------------------------------

    @staticmethod
    def _end(process, kill):
        if process is None or process.poll() is not None:
            return
        process.send_signal(signal.SIGKILL if kill else signal.SIGTERM)
        try:
            process.wait(timeout=60)
        except subprocess.TimeoutExpired:
            process.kill()
            process.wait()

    @staticmethod
    def _until(check, what, seconds=START_SECONDS, step=0.3):
        deadline = time.monotonic() + seconds
        while time.monotonic() < deadline:
            if check():
                return
            time.sleep(step)
        raise RuntimeError(f"{what} did not answer within {format_duration_seconds(seconds)}")


def say(text):
    """One progress line of the soak: to the log's normal level, so it reaches the terminal the command runs in."""
    log.normal(text)
