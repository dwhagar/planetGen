"""OPS.434: the real engine process outlives a Redis that goes away and comes back (stopped, then loading its dataset): it is still the same process, says it is waiting, and its sign of life returns.

Redis here is a throwaway server of the test's own on a port of its own (the shared test Redis is never stopped). MySQL's own outage is exercised by `test_engine_kill_matrix` of the proof stage (OPS.438)."""

import os
import shutil
import signal
import socket
import subprocess
import sys
import time

import pytest

from planetgen.queue import redisqueue, runrecord, supervisor

SRC = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
REDIS = shutil.which("redis-server")

pytestmark = pytest.mark.skipif(REDIS is None, reason="needs redis-server")


def _free_port():
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        return s.getsockname()[1]


def _redis(port, directory):
    return subprocess.Popen([REDIS, "--port", str(port), "--bind", "127.0.0.1", "--dir", str(directory), "--save", "", "--appendonly", "no"],
                            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def _wait(check, seconds, what):
    deadline = time.monotonic() + seconds
    while time.monotonic() < deadline:
        found = check()
        if found:
            return found
        time.sleep(0.2)
    raise AssertionError(f"{what} did not happen within {seconds} seconds")


def _alive(url):
    try:
        return supervisor.is_alive(redisqueue.connect(url))
    except Exception:  # noqa: BLE001 -- down is the answer
        return False


def test_the_real_engine_waits_out_a_redis_that_is_stopped_and_comes_back_as_the_same_process(tmp_path, monkeypatch):
    monkeypatch.setenv("PLANETGEN_STATE_DIR", str(tmp_path))
    monkeypatch.setattr(runrecord, "PREFIX", "planetgen")
    port = _free_port()
    url = f"redis://127.0.0.1:{port}/0"
    server = _redis(port, tmp_path)
    engine = None
    try:
        _wait(lambda: subprocess.run([REDIS.replace("redis-server", "redis-cli"), "-p", str(port), "ping"], capture_output=True, text=True, check=False).stdout.strip() == "PONG", 10, "the test Redis")
        env = {**os.environ, "PLANETGEN_STATE_DIR": str(tmp_path), "PYTHONPATH": SRC, "PLANETGEN_REDIS_URL": url}
        engine = subprocess.Popen([sys.executable, "-m", "planetgen.cli.engine", "run", "--url", url], env=env, cwd=SRC, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        _wait(lambda: _alive(url), 60, "the engine's sign of life")
        server.send_signal(signal.SIGKILL)                  # Redis dies without a word
        server.wait()
        time.sleep(8)                                       # a few turns with nothing to talk to
        assert engine.poll() is None, "the engine did not end because Redis went away"
        server = _redis(port, tmp_path)                     # and comes back empty
        _wait(lambda: _alive(url), 90, "the sign of life after Redis returned")
        assert engine.poll() is None, "the same process carried on"
        engine.send_signal(signal.SIGTERM)
        assert engine.wait(timeout=60) == 0, "a stop request ends it cleanly"
        out = engine.stdout.read()
        engine = None
    finally:
        if engine is not None and engine.poll() is None:
            engine.kill()
            engine.wait()
        server.kill()
        server.wait()
    assert "starts with release" in out
