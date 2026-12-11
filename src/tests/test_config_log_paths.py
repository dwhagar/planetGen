# tests/test_config_log_paths.py

"""
SEC.64: `config.json` is the web server's user's file (the Settings page rewrites it), so the log paths in it (`log_file`,
`log_dir`) are that user's choice. A command run as root (update.sh runs several) must not write its logs where it says unless
root's own scripts would use that place (`examples/apache/rootpaths.py`, SEC.44): `logpaths.refused` says why not, and the
debug log, `error.log`, the activity log, the job logs and the unit debug files then leave the place alone, said once on stderr.

The tests give config.json to the web server's user (uid 33, as the deploy tests do) and run the writers as root, so most of
them need root.
"""

import json
import os
import pathlib
import shutil
import stat
import subprocess
import sys
import tempfile

import pytest

from planetgen.util import logpaths

SRC = pathlib.Path(__file__).resolve().parents[1]
WEB_UID = WEB_GID = 33

needs_root = pytest.mark.skipif(os.geteuid() != 0, reason="needs root, to give config.json to the web server's user")


@pytest.fixture
def base():
    """A folder under /tmp that stands in for an allowed parent such as /var/log (`PLANETGEN_ROOT_PATH_PARENTS`)."""
    path = pathlib.Path(tempfile.mkdtemp(prefix="planetgen-sec64-", dir="/tmp"))
    os.chmod(path, 0o755)
    yield path
    shutil.rmtree(path, ignore_errors=True)


@pytest.fixture
def root_only(base):
    """A file and a folder only root may read or change, the way /root/.bashrc and /root are."""
    folder = base / "root-only"
    folder.mkdir(mode=0o700)
    secret = folder / "secret"
    secret.write_text("only root's\n")
    os.chmod(secret, 0o600)
    return folder, secret


def _web_config(base, **values):
    """config.json as the web server's user leaves it: its own file, mode 640."""
    path = base / "config.json"
    path.write_text(json.dumps(values))
    os.chown(path, WEB_UID, WEB_GID)
    os.chmod(path, 0o640)
    return path


def _untouched(folder, secret):
    assert secret.read_text() == "only root's\n"
    assert stat.S_IMODE(os.stat(secret).st_mode) == 0o600
    assert sorted(os.listdir(folder)) == ["secret"], "nothing was made in the folder"


def _as_root(args, base, config, **env):
    """`args` run as this (root) process's user with `config` as config.json, as update.sh runs a command."""
    environment = {k: v for k, v in os.environ.items()
                   if k not in ("PLANETGEN_LOG_FILE", "PLANETGEN_LOG_DIR", "PLANETGEN_DEBUG", "PYTHONFAULTHANDLER")}
    environment.update(PLANETGEN_CONFIG_FILE=str(config), PYTHONPATH=str(SRC), **env)
    return subprocess.run([sys.executable, *args], env=environment, capture_output=True, text=True, timeout=120, cwd=str(base))


# --- the probe of the find: a root command, a web-owned config.json, a root-only file -------------------------------------

@needs_root
def test_a_root_command_writes_nothing_into_a_root_only_file_the_web_users_config_names_and_says_so_once(base, root_only):
    folder, secret = root_only
    config = _web_config(base, debug=True, log_file=str(secret), log_dir=str(folder),
                         **{"galaxy_name_probe $(echo INJECTED-BY-WEB-USER)": 1})
    done = _as_root(["-m", "planetgen.cli.config", "check"], base, config)
    _untouched(folder, secret)
    assert "INJECTED-BY-WEB-USER" not in secret.read_text()
    assert done.stderr.count("No log is written where config.json's log_file says") == 1, done.stderr
    assert done.stderr.count("No log is written where config.json's log_dir says") == 1, done.stderr
    assert f"log_file: {secret} is not under a folder the install scripts may use" in done.stderr


WRITERS = {
    "error.log": "from planetgen.util import log; log.configure(log.NORMAL, to_stderr=True); log.error('The sector could not be saved.')",
    "activity log": "from planetgen.util import log; log.configure(log.NORMAL, to_stderr=True); "
                    "from planetgen.admin import activity_log; activity_log.event('AUTH', 'login', user='boss'); "
                    "activity_log.event('AUTH', 'logout', user='boss')",
    "job log": "from planetgen.util import joblog, log, logpaths; log.configure(log.NORMAL, to_stderr=True)\n"
               "with joblog.JobLog(logpaths.TILES_LOG_NAME, 'tiles', 'Whole-map build'):\n    log.normal('Tiles drawn.')",
    "unit stack": "from planetgen.util import log; log.configure(log.NORMAL, to_stderr=True); from planetgen.queue import attemptlog; "
                  "print(attemptlog.keep_stack(7, 2, 'a stack'), attemptlog.keep_stack(7, 3, 'another'))",
}


@needs_root
@pytest.mark.parametrize("writer", sorted(WRITERS))
def test_root_writes_no_log_into_a_root_only_folder_under_an_allowed_parent(base, root_only, writer):
    folder, secret = root_only
    config = _web_config(base, log_dir=str(folder))
    done = _as_root(["-c", WRITERS[writer]], base, config, PLANETGEN_ROOT_PATH_PARENTS=str(base))
    assert done.returncode == 0, done.stderr
    _untouched(folder, secret)
    assert done.stderr.count("No log is written where config.json's log_dir says") == 1, done.stderr
    assert "already exists, is not the web server's, and is not empty" in done.stderr
    if writer == "unit stack":
        assert done.stdout.split() == ["None", "None"]


@needs_root
@pytest.mark.parametrize("writer", sorted(WRITERS))
def test_root_still_writes_its_logs_into_the_web_users_own_log_folder(base, writer):
    folder = base / "logs"
    folder.mkdir()
    os.chown(folder, 0, WEB_GID)          # what the setup leaves: root, the web group, 2770
    os.chmod(folder, 0o2770)
    config = _web_config(base, log_dir=str(folder))
    done = _as_root(["-c", WRITERS[writer]], base, config, PLANETGEN_ROOT_PATH_PARENTS=str(base))
    assert done.returncode == 0, done.stderr
    assert "No log is written" not in done.stderr
    made = {"error.log": "error.log", "activity log": "planetgen.log", "job log": "tiles.log", "unit stack": "unit-debug"}[writer]
    assert (folder / made).exists(), sorted(os.listdir(folder))


@needs_root
def test_the_debug_log_is_left_off_rather_than_opened_in_a_root_only_file(base, root_only):
    folder, secret = root_only
    config = _web_config(base, debug=True, log_file=str(secret))
    done = _as_root(["-c", "from planetgen.util import log; log.configure(log.NORMAL, to_stderr=True); "
                           "print(log._debug_log_handler is None); log.debug('A decision.', area='draw')"],
                    base, config, PLANETGEN_ROOT_PATH_PARENTS=str(base))
    assert done.returncode == 0, done.stderr
    assert done.stdout.split() == ["True"]
    _untouched(folder, secret)
    assert done.stderr.count("No log is written where config.json's log_file says") == 1, done.stderr


# --- logpaths.refused, the rule itself -----------------------------------------------------------------------------------------

@pytest.fixture
def config_file(tmp_path, monkeypatch):
    """config.json at a test path, with no log path from the environment."""
    path = tmp_path / "config.json"
    monkeypatch.setattr(logpaths, "CONFIG_PATH", str(path))
    for name in ("PLANETGEN_LOG_FILE", "PLANETGEN_LOG_DIR", "PLANETGEN_ROOT_PATH_PARENTS"):
        monkeypatch.delenv(name, raising=False)
    return path


def _write(path, owner, mode, **values):
    path.write_text(json.dumps(values))
    os.chown(path, owner, owner)
    os.chmod(path, mode)
    return logpaths.read_config_file()


@needs_root
def test_a_path_the_web_users_config_names_outside_the_allowed_folders_is_refused(config_file):
    config = _write(config_file, WEB_UID, 0o640, log_file="/root/.bashrc", log_dir="/root")
    assert "log_file: /root/.bashrc is not under a folder the install scripts may use" in logpaths.refused("log_file", config)
    assert "log_dir: /root is not under a folder" in logpaths.refused("log_dir", config)
    assert "log_dir: /root is not under a folder" in logpaths.refused("log_dir"), "the file is read when no config is given"


@needs_root
def test_the_web_users_own_processes_write_their_logs_where_their_config_says(config_file, monkeypatch):
    config = _write(config_file, WEB_UID, 0o640, log_file="/tmp/anywhere.log", log_dir="/tmp/anywhere")
    monkeypatch.setattr(os, "geteuid", lambda: WEB_UID)
    assert logpaths.refused("log_file", config) is None
    assert logpaths.refused("log_dir", config) is None


@needs_root
def test_a_config_only_root_may_change_is_roots_choice_and_one_the_web_group_may_change_is_not(config_file):
    config = _write(config_file, 0, 0o644, log_dir="/tmp/anywhere")
    assert logpaths.refused("log_dir", config) is None
    config = _write(config_file, 0, 0o664, log_dir="/tmp/anywhere")
    assert "is not under a folder" in logpaths.refused("log_dir", config)


@needs_root
def test_a_path_from_the_environment_or_the_default_is_never_asked_about(config_file, monkeypatch):
    config = _write(config_file, WEB_UID, 0o640, log_dir="/root")
    monkeypatch.setenv("PLANETGEN_LOG_DIR", "/srv/logs")
    assert logpaths.refused("log_dir", config) is None
    assert logpaths.refused("log_file", config) is None, "no log_file in config.json: the default is root's own"


@needs_root
def test_a_value_that_changed_between_the_two_reads_is_refused(config_file):
    _write(config_file, WEB_UID, 0o640, log_dir="/var/log/planetgen")
    assert "changed while it was read" in logpaths.refused("log_dir", {"log_dir": "/root"})


def test_a_pipe_where_config_json_should_be_is_refused_without_waiting(config_file):
    os.mkfifo(config_file)
    assert "could not be read" in logpaths.refused("log_dir", {"log_dir": "/var/log/planetgen"})
    assert logpaths.refused("log_dir", {}) is None, "no value from config.json: nothing to judge"
