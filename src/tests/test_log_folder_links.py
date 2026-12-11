# tests/test_log_folder_links.py

"""
SEC.63: the log folder is the web server's group's (root, that group, 2770), so a name in it may be a link, or a second name
of another file, that whoever runs as the web server put there. Root (install.sh, update.sh and the commands they run) and
the command-line users of that group must never create, write into, re-own or re-mode what such a name points at:

- `examples/apache/log-locations.py` makes each log and sets its owner and mode through one descriptor, never by name;
- `scripts/logrecord.sh` appends to `update.log` and `error.log` through `scripts/log_append.py`, which opens the file once,
  never through a link, and is closed and waited for at the script's end;
- the log handlers of `planetgen.util.log` open every log file the same way (`open_log_file`).

Each test plants a link (dangling, or to a file only root may read and write) or a second name where a log goes, and checks
that its target is neither made nor changed.
"""

import json
import os
import pathlib
import shutil
import stat
import subprocess
import sys
import tempfile
import threading

import pytest

from planetgen.util import log

SRC = pathlib.Path(__file__).resolve().parents[1]
REPO = SRC.parent
LOGRECORD_SH = REPO / "scripts" / "logrecord.sh"
DEPLOY_COMMON = REPO / "scripts" / "deploy-common.sh"
LOG_APPEND = REPO / "scripts" / "log_append.py"
LOG_LOCATIONS = REPO / "examples" / "apache" / "log-locations.py"


@pytest.fixture
def folder():
    """A log folder under /tmp that everyone can pass through (log-locations.py's group check refuses pytest's 0700 tmp_path)."""
    path = pathlib.Path(tempfile.mkdtemp(prefix="planetgen-sec63-", dir="/tmp"))
    os.chmod(path, 0o755)
    yield path
    shutil.rmtree(path, ignore_errors=True)


@pytest.fixture
def outside(folder):
    """A folder beside the log folder holding `secret`, a file only its owner may read and write."""
    path = folder / "outside"
    path.mkdir()
    secret = path / "secret"
    secret.write_text("only root's\n")
    os.chmod(secret, 0o600)
    return path


def _untouched(secret):
    assert secret.read_text() == "only root's\n"
    assert stat.S_IMODE(os.stat(secret).st_mode) == 0o600


def _plant(name, target):
    os.symlink(str(target), str(name))


# --- examples/apache/log-locations.py ----------------------------------------------------------------------------------------

def _me():
    import grp
    import pwd
    return pwd.getpwuid(os.getuid()).pw_name, grp.getgrgid(os.getgid()).gr_name


def _run_log_locations(tmp_path, config):
    """log-locations.py against a fake checkout holding the real logpaths.py and `config` as config.json (as the deploy tests run it)."""
    repo = tmp_path / "repo"
    package = repo / "src" / "planetgen" / "util"
    package.mkdir(parents=True)
    shutil.copy(SRC / "planetgen" / "util" / "logpaths.py", package / "logpaths.py")
    (repo / "config.json").write_text(json.dumps(config))
    user, group = _me()
    env = {k: v for k, v in os.environ.items() if not k.startswith("PLANETGEN_")}
    env["PLANETGEN_ROOT_PATH_PARENTS"] = "/tmp"
    return subprocess.run([sys.executable, "-I", str(LOG_LOCATIONS), str(repo), user, group], env=env, capture_output=True,
                          text=True, check=False, timeout=60)


@pytest.mark.parametrize("name", ["planetgen.log", "error.log"])
def test_the_log_setup_never_makes_the_target_of_a_link_left_where_a_log_goes(tmp_path, folder, outside, name):
    activity = folder / "activity"
    activity.mkdir()
    _plant(activity / name, outside / "made-by-root.sh")
    result = _run_log_locations(tmp_path, {"log_file": str(folder / "debug.log"), "log_dir": str(activity)})
    assert result.returncode == 0
    assert not (outside / "made-by-root.sh").exists()
    assert f"{activity / name} is a symbolic link, so it was left alone" in result.stderr
    assert os.path.islink(activity / name)


@pytest.mark.parametrize("name", ["planetgen.log", "error.log"])
def test_the_log_setup_never_re_owns_or_re_modes_the_target_of_a_link(tmp_path, folder, outside, name):
    activity = folder / "activity"
    activity.mkdir()
    _plant(activity / name, outside / "secret")
    result = _run_log_locations(tmp_path, {"log_file": str(folder / "debug.log"), "log_dir": str(activity)})
    assert result.returncode == 0
    _untouched(outside / "secret")
    assert "is a symbolic link, so it was left alone" in result.stderr


def test_the_log_setup_never_re_modes_a_file_through_a_second_name(tmp_path, folder, outside):
    activity = folder / "activity"
    activity.mkdir()
    os.link(outside / "secret", activity / "error.log")
    result = _run_log_locations(tmp_path, {"log_file": str(folder / "debug.log"), "log_dir": str(activity)})
    assert result.returncode == 0
    _untouched(outside / "secret")
    assert f"{activity / 'error.log'} is a second name of another file (a hard link), so it was left alone" in result.stderr


def test_the_log_setup_still_makes_each_log_0660_through_its_descriptor(tmp_path, folder):
    activity = folder / "activity"
    result = _run_log_locations(tmp_path, {"log_file": str(folder / "debug.log"), "log_dir": str(activity)})
    assert result.returncode == 0 and result.stderr == ""
    for path in (folder / "debug.log", activity / "planetgen.log", activity / "error.log"):
        assert stat.S_IMODE(os.stat(path).st_mode) == 0o660, path


def test_the_log_setup_never_opens_a_fifo_left_where_a_log_goes(tmp_path, folder):
    """Lane 15's read: what is at a log's name is looked at before anything opens it, so a FIFO there is reported and never
    opened (a writer waiting on the FIFO goes on the moment anything opens it to read)."""
    activity = folder / "activity"
    activity.mkdir()
    fifo = activity / "error.log"
    os.mkfifo(fifo)
    opened = threading.Event()

    def writer():
        fd = os.open(fifo, os.O_WRONLY)         # waits until something opens the FIFO to read
        opened.set()
        os.close(fd)

    waiting = threading.Thread(target=writer, daemon=True)
    waiting.start()
    result = _run_log_locations(tmp_path, {"log_file": str(folder / "debug.log"), "log_dir": str(activity)})
    seen = opened.wait(2)
    reader = os.open(fifo, os.O_RDONLY | os.O_NONBLOCK)     # lets the writer go
    waiting.join(10)
    os.close(reader)
    assert result.returncode == 0
    assert not seen, "the log setup opened the FIFO"
    assert f"{fifo} exists but isn't a file" in result.stderr
    assert stat.S_ISFIFO(os.lstat(fifo).st_mode)


# --- scripts/logrecord.sh and scripts/log_append.py --------------------------------------------------------------------------

def _bash(script):
    return subprocess.run(["bash", "-c", f'set -euo pipefail; source "{LOGRECORD_SH}"; {script}'], capture_output=True, text=True,
                          timeout=60, env={**os.environ, "TZ": "America/New_York"})


@pytest.mark.parametrize("target_name", ["made-by-root.sh", "secret"])
def test_the_scripts_log_never_writes_through_a_link_and_the_script_goes_on(folder, outside, target_name):
    _plant(folder / "update.log", outside / target_name)
    done = _bash(f'log_file_begin; log_info "before the folder"; log_file_to "{folder}/update.log"; log_error "after it"; '
                 f'log_close_files; echo "went on"')
    assert done.returncode == 0 and "went on" in done.stdout
    if target_name == "secret":
        _untouched(outside / "secret")
    else:
        assert not (outside / target_name).exists()
    assert done.stderr.count("is a symbolic link; its lines stay on the screen only.") == 1, done.stderr
    assert "before the folder" in done.stdout and "after it" in done.stderr, "the screen keeps every record"


@pytest.mark.parametrize("target_name", ["made-by-root.sh", "secret"])
def test_the_error_log_of_a_script_never_writes_through_a_link(folder, outside, target_name):
    _plant(folder / "error.log", outside / target_name)
    done = _bash(f'log_error_file_begin update.log; log_error "disk full"; log_error_file_to "{folder}/error.log"; '
                 f'log_error "again"; log_error_only "warm-up did not finish"; log_close_files')
    assert done.returncode == 0
    if target_name == "secret":
        _untouched(outside / "secret")
    else:
        assert not (outside / target_name).exists()
    assert done.stderr.count("is a symbolic link; its lines stay on the screen only.") == 1, done.stderr


def test_the_scripts_log_refuses_a_second_name_of_another_file(folder, outside):
    os.link(outside / "secret", folder / "update.log")
    done = _bash(f'log_file_begin; log_info "one"; log_file_to "{folder}/update.log"; log_info "two"; log_close_files')
    assert done.returncode == 0
    _untouched(outside / "secret")
    assert "has another name too (a hard link); its lines stay on the screen only." in done.stderr


def test_the_logs_of_a_script_have_every_record_once_it_closes_them(folder):
    """Lane 15's check: the appenders are closed and waited for, so the last records are in the files before the script goes on."""
    done = _bash(f'log_file_begin; log_error_file_begin update.log; log_info "kept"; log_file_to "{folder}/update.log"; '
                 f'log_error_file_to "{folder}/error.log"; log_info "direct"; log_error "an error"; log_close_files; '
                 f'cat "{folder}/update.log" "{folder}/error.log" > "{folder}/both"; '
                 'for fd in 7 8; do [[ -e /dev/fd/$fd ]] && echo "fd $fd still open"; done; true')
    assert done.returncode == 0 and "still open" not in done.stdout
    both = (folder / "both").read_text()
    assert both.count("kept") == 1 and both.count("direct") == 1 and both.count("an error") == 2   # update.log and error.log


@pytest.mark.skipif(os.geteuid() != 0 or shutil.which("runuser") is None, reason="starts a command as the web server's user")
def test_a_command_started_as_the_web_user_still_adds_to_the_scripts_error_log(folder):
    """Lane 15's read: a record goes through descriptor 8 itself. Opening /dev/fd/8 by name opens the pipe again, which is
    refused to a command started as another user (the pipe is root's, mode 0600), so that command's errors were lost."""
    import pwd
    try:
        web_user = pwd.getpwnam("www-data").pw_name
    except KeyError:
        pytest.skip("no www-data user")
    done = _bash(f'log_error_file_begin update.log; log_error_file_to "{folder}/error.log"; log_error "from root"; '
                 f'runuser -u {web_user} -- bash -c \'source "{LOGRECORD_SH}"; log_error "from the web user"; '
                 f'log_error_only "only there"\'; log_close_files')
    assert done.returncode == 0, done.stderr
    errors = (folder / "error.log").read_text()
    assert "from root" in errors and "from the web user" in errors and "only there" in errors, errors


def test_the_appender_refuses_a_link_put_there_after_the_check_and_still_reads_to_the_end(folder, outside):
    """The race the shell's check cannot close: the appender's own open never follows a link, and it never stops reading early."""
    _plant(folder / "update.log", outside / "secret")
    done_mark = folder / "done"
    done_mark.write_text("")
    data = b"x" * 300_000          # more than a pipe holds: the appender reads all of it, then says it is done
    result = subprocess.run([sys.executable, "-I", str(LOG_APPEND), str(folder / "update.log"), str(done_mark)], input=data,
                            capture_output=True, timeout=60)
    assert result.returncode == 0
    _untouched(outside / "secret")
    assert b"is a symbolic link; the lines go on the screen only." in result.stderr
    assert not done_mark.exists()


def test_a_run_of_update_sh_started_again_does_not_inherit_the_log_files(tmp_path, folder):
    """Lane 15's check: update.sh closes its log files before it runs its new copy (reexec_when_script_changed)."""
    script = tmp_path / "update.sh"
    script.write_text(f'''#!/bin/bash
SCRIPT_DIR="{tmp_path}"
source "{DEPLOY_COMMON}"
if [[ "${{PLANETGEN_UPDATE_REEXEC:-0}} " == "1 " ]]; then
    for fd in 7 8; do [[ -e /dev/fd/$fd ]] && echo "fd $fd inherited" >> "{tmp_path}/trace"; done
    echo "second run" >> "{tmp_path}/trace"
    exit 0
fi
log_file_begin; log_error_file_begin update.log
log_file_to "{folder}/update.log"; log_error_file_to "{folder}/error.log"
log_info "first run"
before="$(script_sum "$SCRIPT_DIR/update.sh")"
echo "# changed" >> "$SCRIPT_DIR/update.sh"
reexec_when_script_changed "$SCRIPT_DIR/update.sh" "$before"
''')
    done = subprocess.run(["bash", str(script)], capture_output=True, text=True, timeout=60)
    assert done.returncode == 0, done.stderr
    assert (tmp_path / "trace").read_text().splitlines() == ["second run"]
    assert "first run" in (folder / "update.log").read_text()


# --- planetgen.util.log ------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("target_name", ["made-by-root.sh", "secret"])
def test_a_log_handler_never_opens_a_log_through_a_link(folder, outside, target_name):
    _plant(folder / "warmup.log", outside / target_name)
    with pytest.raises(OSError):
        log.file_handler(str(folder / "warmup.log"), "display", create_mode=0o660)
    if target_name == "secret":
        _untouched(outside / "secret")
    else:
        assert not (outside / target_name).exists()


def test_a_log_handler_never_opens_a_second_name_of_another_file(folder, outside):
    os.link(outside / "secret", folder / "planetgen.log")
    with pytest.raises(OSError):
        log.file_handler(str(folder / "planetgen.log"), "raw")
    _untouched(outside / "secret")


def test_a_log_handler_opens_a_plain_file_as_before(folder):
    handler = log.file_handler(str(folder / "warmup.log"), "display", create_mode=0o640)
    try:
        assert stat.S_IMODE(os.stat(folder / "warmup.log").st_mode) == 0o640
    finally:
        handler.close()


def _python(code, folder, **env):
    environment = {k: v for k, v in os.environ.items() if k not in ("PLANETGEN_LOG_FILE", "PLANETGEN_DEBUG", "PYTHONFAULTHANDLER")}
    environment.update(PLANETGEN_LOG_DIR=str(folder), PYTHONPATH=str(SRC), **env)
    return subprocess.run([sys.executable, "-c", code], env=environment, capture_output=True, text=True, timeout=60, cwd=str(folder))


@pytest.mark.parametrize("target_name", ["made-by-root.sh", "secret"])
def test_the_error_log_of_a_program_never_writes_through_a_link(folder, outside, target_name):
    _plant(folder / "error.log", outside / target_name)
    done = _python("from planetgen.util import log; log.configure(log.NORMAL, console=False); log.error('the sector could not be saved')",
                   folder)
    assert done.returncode == 0, done.stderr
    if target_name == "secret":
        _untouched(outside / "secret")
    else:
        assert not (outside / target_name).exists()


def test_a_new_error_log_gets_its_mode_through_its_descriptor(folder):
    done = _python("import os; os.umask(0o022); from planetgen.util import log; log.configure(log.NORMAL, console=False); "
                   "log.error('the sector could not be saved')", folder)
    assert done.returncode == 0, done.stderr
    assert stat.S_IMODE(os.stat(folder / "error.log").st_mode) == log.ERROR_FILE_MODE


def test_the_debug_log_never_opens_through_a_link(folder, outside):
    _plant(folder / "debug.log", outside / "made-by-root.sh")
    done = _python("from planetgen.util import log; log.configure(log.NORMAL, console=False); log.debug('a decision', area='draw')",
                   folder, PLANETGEN_DEBUG="1", PLANETGEN_LOG_FILE=str(folder / "debug.log"))
    assert done.returncode == 0, done.stderr
    assert not (outside / "made-by-root.sh").exists()


def test_a_crash_traceback_never_goes_through_a_link(folder, outside):
    _plant(folder / "error.log", outside / "secret")
    os.chmod(outside / "secret", 0o666)     # writable, so only the link itself stops it
    done = _python("import faulthandler; from planetgen.util import log; log._enable_faulthandler(%r); print(faulthandler.is_enabled())"
                   % str(folder / "error.log"), folder)
    assert done.returncode == 0, done.stderr
    assert done.stdout.strip() == "False"
    assert (outside / "secret").read_text() == "only root's\n"
