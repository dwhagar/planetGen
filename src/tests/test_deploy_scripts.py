# tests/test_deploy_scripts.py

"""
The root-run deployment scripts in `examples/apache/` (called by
`install.sh`/`update.sh`):

- `set-permissions.sh` gives the whole checkout, `config.json` (640) and
  the `state/` directory to Apache's user (www-data:www-data), the same
  way after an install and after an update.
- `create-cache-dir.sh` imports nothing from the repo: it reads its paths
  with `deploy-paths.py` under `python3 -I`.
- `setup-debug-log.sh` makes the debug log 0660, never world-writable.
- `log-locations.py` (OPS.5) sets both logs up wherever they're
  configured, checks the web server's user and group can write them, and
  for anything it can't fix only warns, with the commands that would.

The scripts that only touch a directory they're given run for real
against a throwaway tree when the tests run as root and a `www-data`
user exists (the scripts' fallback Apache identity); otherwise those
tests are skipped.
"""

import grp
import json
import os
import pathlib
import pwd
import re
import shutil
import stat
import subprocess
import sys
import time

import pytest

REPO_DIR = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
APACHE_DIR = os.path.join(REPO_DIR, "examples", "apache")
DEPLOY_PATHS = os.path.join(APACHE_DIR, "deploy-paths.py")
SCRIPTS = ["set-permissions.sh", "create-cache-dir.sh", "setup-debug-log.sh", "apache-identity.sh"]


def _read(name):
    with open(os.path.join(APACHE_DIR, name), encoding="utf-8") as f:
        return f.read()


def _code_lines(name):
    """The script without its comment lines."""
    return "\n".join(line for line in _read(name).splitlines() if not line.lstrip().startswith("#"))


def _www_data():
    try:
        return pwd.getpwnam("www-data").pw_uid, grp.getgrnam("www-data").gr_gid
    except KeyError:
        return None


needs_root = pytest.mark.skipif(
    os.geteuid() != 0 or _www_data() is None or os.path.exists("/etc/apache2/envvars"),
    reason="needs root, a www-data user, and no real Apache config to detect",
)


@pytest.mark.parametrize("name", SCRIPTS + ["../../install.sh", "../../update.sh"])
def test_scripts_parse(name):
    subprocess.run(["bash", "-n", os.path.join(APACHE_DIR, name)], check=True)


# --- deploy-paths.py ---------------------------------------------------------

def _deploy_paths(repo_dir, env=None, script=DEPLOY_PATHS, cwd=None):
    clean = {k: v for k, v in os.environ.items() if not k.startswith("PLANETGEN_")}
    clean.update(env or {})
    proc = subprocess.run([sys.executable, "-I", script, str(repo_dir)], env=clean, cwd=cwd or "/",
                          capture_output=True, text=True, check=True)
    return proc.stdout.splitlines()


def test_deploy_paths_defaults_without_a_config(tmp_path):
    assert _deploy_paths(tmp_path) == ["/var/cache/planetgen/tiles", "/var/lib/planetGen/jobs", "/var/lib/planetGen/state"]


def test_deploy_paths_reads_config_json(tmp_path):
    (tmp_path / "config.json").write_text(json.dumps({
        "tile_cache": {"dir": "/srv/tiles"}, "jobs": {"dir": "/srv/jobs"},
    }))
    assert _deploy_paths(tmp_path) == ["/srv/tiles", "/srv/jobs", "/var/lib/planetGen/state"]


def test_deploy_paths_env_wins_and_max_mb_0_turns_the_cache_off(tmp_path):
    (tmp_path / "config.json").write_text(json.dumps({"tile_cache": {"dir": "/srv/tiles"}, "cache": {"max_mb": 0}}))
    assert _deploy_paths(tmp_path, {"PLANETGEN_JOBS_DIR": "/env/jobs"}) == ["", "/env/jobs", "/var/lib/planetGen/state"]
    assert _deploy_paths(tmp_path, {"PLANETGEN_CACHE_MAX_MB": "5", "PLANETGEN_TILE_CACHE_DIR": "/env/t",
                                    "PLANETGEN_STATE_DIR": "/env/state"}) == [
        "/env/t", "/var/lib/planetGen/jobs", "/env/state"]


def test_deploy_paths_matches_the_web_apps_own_answer(tmp_path, monkeypatch):
    """Mirrors `tilecache.configured_cache_dir` / `jobs.configured_jobs_dir`."""
    from planetgen.web.lib import tilecache
    from planetgen.web import jobs

    from planetgen.util import logpaths
    config = {"tile_cache": {"dir": "/srv/tiles"}, "cache": {"max_mb": 50}, "jobs": {"dir": "/srv/jobs"}}
    (tmp_path / "config.json").write_text(json.dumps(config))
    monkeypatch.setattr(logpaths, "CONFIG_PATH", str(tmp_path / "config.json"))
    for var in ("PLANETGEN_TILE_CACHE_DIR", "PLANETGEN_CACHE_MAX_MB", "PLANETGEN_JOBS_DIR"):
        monkeypatch.delenv(var, raising=False)
    from planetgen.admin import maintenance
    monkeypatch.delenv("PLANETGEN_STATE_DIR", raising=False)
    assert _deploy_paths(tmp_path) == [tilecache.configured_cache_dir(), jobs.configured_jobs_dir(), maintenance.state_dir()]


def test_deploy_paths_imports_nothing_planted_beside_it(tmp_path):
    """Under -I a `json.py` next to the script (or in the current
    directory) is never imported -- the root-run helper can't be made to
    run code from a directory the web user could write."""
    planted = tmp_path / "planted"
    planted.mkdir()
    script = planted / "deploy-paths.py"
    shutil.copy(DEPLOY_PATHS, script)
    marker = tmp_path / "imported"
    (planted / "json.py").write_text(f"open({str(marker)!r}, 'w').close()\nraise SystemExit(9)\n")
    assert _deploy_paths(tmp_path, script=str(script), cwd=str(planted)) == [
        "/var/cache/planetgen/tiles", "/var/lib/planetGen/jobs", "/var/lib/planetGen/state"]
    assert not marker.exists()


def _deploy_paths_module():
    import importlib.util
    spec = importlib.util.spec_from_file_location("deploy_paths", DEPLOY_PATHS)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _job(root, job_id, status=None):
    path = root / job_id
    path.mkdir(parents=True)
    (path / "output.log").write_text("log of " + job_id)
    if status:
        (path / "state.json").write_text(json.dumps({"status": status}))
    return path


def test_the_jobs_default_is_inside_the_checkouts_folder():
    """OPS.19: the old default, /var/lib/planetgen/jobs, differed from the
    checkout's /var/lib/planetGen only by case: two folders."""
    from planetgen.web import jobs
    assert jobs.DEFAULT_JOBS_DIR == _deploy_paths_module().DEFAULT_JOBS_DIR == "/var/lib/planetGen/jobs"


def test_old_jobs_move_to_the_new_default_and_the_old_folders_go(tmp_path, monkeypatch):
    module = _deploy_paths_module()
    old = tmp_path / "planetgen" / "jobs"
    new = tmp_path / "planetGen" / "jobs"
    monkeypatch.setattr(module, "DEFAULT_JOBS_DIR", str(new))
    _job(old, "20261001-010101-aaaa", "succeeded")
    _job(old, "20261002-010101-bbbb", "failed")
    (old / "active").write_text("20261002-010101-bbbb")  # stale: that job finished
    lines = module.move_old_jobs(str(new), str(old))
    assert sorted(os.listdir(new)) == ["20261001-010101-aaaa", "20261002-010101-bbbb"]
    assert (new / "20261001-010101-aaaa" / "output.log").read_text() == "log of 20261001-010101-aaaa"
    assert not old.exists() and not old.parent.exists()
    assert lines[0] == f"Moved 2 Generate job(s) from {old} to {new}."


def test_a_running_old_job_stays_put(tmp_path, monkeypatch):
    module = _deploy_paths_module()
    old = tmp_path / "planetgen" / "jobs"
    new = tmp_path / "planetGen" / "jobs"
    monkeypatch.setattr(module, "DEFAULT_JOBS_DIR", str(new))
    _job(old, "20261001-010101-aaaa", "succeeded")
    _job(old, "20261002-010101-bbbb")  # still running
    (old / "active").write_text("20261002-010101-bbbb")
    lines = module.move_old_jobs(str(new), str(old))
    assert os.listdir(new) == ["20261001-010101-aaaa"]
    assert sorted(os.listdir(old)) == ["20261002-010101-bbbb", "active"]
    assert "20261002-010101-bbbb" in lines[-1]


def test_a_configured_jobs_dir_is_left_alone(tmp_path):
    module = _deploy_paths_module()
    old = tmp_path / "planetgen" / "jobs"
    _job(old, "20261001-010101-aaaa", "succeeded")
    assert module.move_old_jobs(str(tmp_path / "elsewhere"), str(old)) == []
    assert os.listdir(old) == ["20261001-010101-aaaa"]


def test_the_old_galaxy_settings_folder_is_removed_once(tmp_path):
    module = _deploy_paths_module()
    jobs = tmp_path / "jobs"
    (jobs / "galaxy-settings").mkdir(parents=True)
    (jobs / "galaxy-settings" / "a.json").write_text("{}")
    _job(jobs, "20261001-010101-aaaa", "succeeded")
    lines = module.remove_galaxy_settings(str(jobs))
    assert len(lines) == 1 and "galaxy-settings" in lines[0]
    assert os.listdir(jobs) == ["20261001-010101-aaaa"]
    assert module.remove_galaxy_settings(str(jobs)) == []  # nothing left to do


def test_a_galaxy_settings_link_is_removed_not_followed(tmp_path):
    module = _deploy_paths_module()
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    (elsewhere / "keep.txt").write_text("keep")
    jobs = tmp_path / "jobs"
    jobs.mkdir()
    os.symlink(elsewhere, jobs / "galaxy-settings")
    module.remove_galaxy_settings(str(jobs))
    assert not (jobs / "galaxy-settings").exists() and (elsewhere / "keep.txt").exists()


def test_create_cache_dir_moves_old_jobs_before_making_the_folder():
    code = _code_lines("create-cache-dir.sh")
    move = code.index('"$PYTHON" -I "$APACHE_DIR/deploy-paths.py" --move-old-jobs "$JOBS_DIR"')
    assert move < code.index('mkdir -p "$JOBS_DIR"')


def test_root_helpers_run_python_isolated():
    code = _code_lines("create-cache-dir.sh")
    assert '"$PYTHON" -I "$APACHE_DIR/deploy-paths.py"' in code
    assert "sys.path" not in code and "import tilecache" not in code and "logpaths" not in code
    assert '"$PYTHON" -I -' in _code_lines("setup-debug-log.sh")
    assert '"$PYTHON" -I "$APACHE_DIR/log-locations.py"' in _code_lines("setup-debug-log.sh")


# --- setup-debug-log.sh ------------------------------------------------------

def test_debug_log_is_0660_never_world_writable():
    code = _code_lines("setup-debug-log.sh")
    assert "0666" not in code
    assert "create 0660 $APACHE_USER $APACHE_GROUP" in code
    helper = _read("log-locations.py")
    assert "0o666" not in helper and "0o777" not in helper
    assert "os.fchmod(fd, 0o660)" in helper          # SEC.63: through the descriptor, never the name


def test_the_log_setup_never_stops_an_install_or_update():
    for script in ("install.sh", "update.sh"):
        with open(os.path.join(REPO_DIR, script), encoding="utf-8") as f:
            text = f.read()
        assert 'setup-debug-log.sh" \\\n    || log_warning "' in text, script
    # Only running it without root, or with no Python at all, is an error.
    assert _code_lines("setup-debug-log.sh").count("exit 1") == 2


def test_the_update_never_offers_the_population_pass():
    # OPS.7: an update that just wiped the database mustn't offer to fill
    # it; the installers keep their prompt.
    with open(os.path.join(REPO_DIR, "update.sh"), encoding="utf-8") as f:
        shell = f.read()
    assert "offer_population_pass" not in shell and "POPULATION=" not in shell
    assert "planetgen population" in shell


def _execute_bit_lines(script):
    """The lines of `script` (install.sh or update.sh) that give the checkout's scripts their execute bits: the owner they
    read, if any, and each `find ... chmod +x`."""
    with open(os.path.join(REPO_DIR, script), encoding="utf-8") as f:
        lines = [line for line in f.read().splitlines() if not line.lstrip().startswith("#")]
    return [line for line in lines if line.startswith("code_owner=") or (line.startswith("find ") and "chmod +x" in line)]


@pytest.mark.parametrize("script", ["install.sh", "update.sh"])
def test_the_scripts_get_their_execute_bits_through_no_link(script, tmp_path):
    """SEC.72: root runs these lines over the checkout, which holds the web user's own folders (state/, jobs/). A link
    planted there under a .sh or .py name is not followed (chmod follows a link it is handed), and, as root, a folder
    of another owner is not walked at all; the checkout's own scripts still get their bits."""
    checkout, outside = tmp_path / "checkout", tmp_path / "outside"
    for folder in ("scripts", "src/html", "state"):
        (checkout / folder).mkdir(parents=True)
    outside.mkdir()
    outside.chmod(0o700)
    secret = outside / "secret.txt"
    secret.write_text("private\n")
    secret.chmod(0o600)
    own_script, page = checkout / "scripts" / "real.sh", checkout / "src" / "html" / "wsgi.py"
    for path in (own_script, page):
        path.write_text("#!/bin/sh\n")
        path.chmod(0o644)
    (checkout / "state" / "a.sh").symlink_to(outside)
    (checkout / "state" / "b.sh").symlink_to(secret)
    (checkout / "src" / "html" / "c.py").symlink_to(secret)
    theirs = None
    if os.geteuid() == 0:          # as root: the web user's folder, another owner's, is not walked
        theirs = checkout / "state" / "d.sh"
        theirs.write_text("#!/bin/sh\n")
        theirs.chmod(0o644)
        os.chown(theirs, 65534, 65534)
        os.chown(checkout / "state", 65534, 65534)
    lines = _execute_bit_lines(script)
    assert sum(line.startswith("find ") for line in lines) == 2, lines
    subprocess.run(["bash", "-c", "set -euo pipefail; umask 022\n" + "\n".join(lines)], check=True,
                   env={**os.environ, "SCRIPT_DIR": str(checkout), "HTML_DIR": str(checkout / "src" / "html")})
    assert stat.S_IMODE(outside.stat().st_mode) == 0o700
    assert stat.S_IMODE(secret.stat().st_mode) == 0o600
    assert stat.S_IMODE(own_script.stat().st_mode) == 0o755 and stat.S_IMODE(page.stat().st_mode) == 0o755
    if theirs is not None:
        assert stat.S_IMODE(theirs.stat().st_mode) == 0o644


# --- log-locations.py (OPS.5), run as the current user -----------------------

LOG_LOCATIONS = os.path.join(APACHE_DIR, "log-locations.py")


def _me():
    return pwd.getpwuid(os.getuid()).pw_name, grp.getgrgid(os.getgid()).gr_name


def _run_log_locations(tmp_path, user=None, group=None, config=None, **env_overrides):
    """Runs log-locations.py against a fake checkout holding the real
    logpaths.py and, when given, a config.json."""
    repo = tmp_path / "repo"
    package = repo / "src" / "planetgen" / "util"
    package.mkdir(parents=True, exist_ok=True)
    shutil.copy(os.path.join(REPO_DIR, "src", "planetgen", "util", "logpaths.py"), package / "logpaths.py")
    if config is not None:
        (repo / "config.json").write_text(json.dumps(config))
    me_user, me_group = _me()
    env = {k: v for k, v in os.environ.items() if not k.startswith("PLANETGEN_")}
    env["PLANETGEN_ROOT_PATH_PARENTS"] = "/tmp"      # SEC.44: the folders the tests use are allowed parents
    env.update(env_overrides)
    return subprocess.run([sys.executable, "-I", LOG_LOCATIONS, str(repo), user or me_user, group or me_group],
                          env=env, capture_output=True, text=True, check=False)


@pytest.fixture
def open_dir():
    """A folder every user can pass through (pytest's own tmp_path sits
    in a 0700 folder, which the group check rightly reports)."""
    import tempfile
    path = tempfile.mkdtemp(prefix="planetgen-logs-", dir="/tmp")
    os.chmod(path, 0o755)
    yield pathlib.Path(path)
    shutil.rmtree(path, ignore_errors=True)


def test_log_locations_sets_up_both_logs_from_config(tmp_path, open_dir):
    logs = open_dir / "logs"
    result = _run_log_locations(tmp_path, config={"log_file": str(logs / "debug" / "planetgen.log"),
                                                  "log_dir": str(logs / "activity")})
    assert result.returncode == 0
    assert result.stderr == ""
    assert f'Debug log: {logs / "debug" / "planetgen.log"} (from "log_file" in config.json; debug is off' \
        in result.stdout
    assert f'Activity log: {logs / "activity" / "planetgen.log"} (from "log_dir" in config.json' in result.stdout
    for path in (logs / "debug" / "planetgen.log", logs / "activity" / "planetgen.log"):
        info = os.stat(path)
        assert stat.S_IMODE(info.st_mode) == 0o660, path
        assert (info.st_uid, info.st_gid) == (os.getuid(), os.getgid())
    assert stat.S_IMODE(os.stat(logs / "activity").st_mode) == 0o2770
    # Run again: nothing to change, still quiet.
    again = _run_log_locations(tmp_path, config={"log_file": str(logs / "debug" / "planetgen.log"),
                                                 "log_dir": str(logs / "activity")})
    assert again.returncode == 0 and again.stderr == ""


def test_log_locations_says_where_each_setting_came_from(tmp_path, open_dir):
    result = _run_log_locations(tmp_path, PLANETGEN_LOG_FILE=str(open_dir / "env.log"),
                                PLANETGEN_LOG_DIR=str(open_dir / "envdir"))
    assert "(from PLANETGEN_LOG_FILE;" in result.stdout
    assert "(from PLANETGEN_LOG_DIR;" in result.stdout


def test_an_unusable_log_path_only_warns_with_the_commands(tmp_path):
    blocker = tmp_path / "not-a-folder"
    blocker.write_text("")
    result = _run_log_locations(tmp_path, PLANETGEN_LOG_FILE=str(blocker / "debug.log"),
                                PLANETGEN_LOG_DIR=str(blocker / "activity"))
    assert result.returncode == 0
    user, group = _me()
    err = result.stderr
    assert f"warning: the debug log {blocker / 'debug.log'}" in err
    assert f"{blocker} is a file, not a folder" in err
    assert f"sudo mkdir -p {blocker}" in err
    assert f"sudo chown {user}:{group} {blocker / 'debug.log'}" in err
    assert f"sudo chmod 0660 {blocker / 'debug.log'}" in err
    assert '"log_file" in config.json (or PLANETGEN_LOG_FILE)' in err
    assert f"warning: the activity log {blocker / 'activity' / 'planetgen.log'}" in err
    assert f"sudo chown root:{group} {blocker / 'activity'}" in err
    assert f"sudo chmod 2770 {blocker / 'activity'}" in err
    assert '"log_dir" in config.json (or PLANETGEN_LOG_DIR)' in err
    assert "Traceback" not in err


def test_a_web_server_user_that_does_not_exist_only_warns(tmp_path):
    result = _run_log_locations(tmp_path, user="planetgen-no-such-user", group="planetgen-no-such-group",
                                PLANETGEN_LOG_FILE=str(tmp_path / "d" / "debug.log"),
                                PLANETGEN_LOG_DIR=str(tmp_path / "a"))
    assert result.returncode == 0
    assert "the web server's user 'planetgen-no-such-user' doesn't exist" in result.stderr
    assert "the web server's group 'planetgen-no-such-group' doesn't exist" in result.stderr
    assert f"sudo chown planetgen-no-such-user:planetgen-no-such-group {tmp_path / 'd' / 'debug.log'}" \
        in result.stderr


def test_a_broken_config_only_warns(tmp_path):
    result = _run_log_locations(tmp_path, config={"log_dir": 42})
    assert result.returncode == 0
    assert "couldn't work out where the logs go" in result.stderr
    assert '"log_dir" must be a string' in result.stderr


def _load_log_locations():
    import importlib.util
    spec = importlib.util.spec_from_file_location("log_locations", LOG_LOCATIONS)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_can_write_follows_every_folder_on_the_way(open_dir):
    module = _load_log_locations()
    folder = open_dir / "private"
    folder.mkdir()
    log = folder / "planetgen.log"
    log.write_text("")
    os.chmod(log, 0o660)
    owner, group = os.stat(log).st_uid, os.stat(log).st_gid
    other_uid, other_gid = owner + 4242, group + 4242
    os.chmod(folder, 0o700)
    # Neither a stranger nor the file's group gets through a 0700 folder...
    assert module.can_write(str(log), other_uid, {group}) == (False, str(folder))
    assert module.can_write(str(log), None, {group})[0] is False
    # ...the owner does, and root always does.
    assert module.can_write(str(log), owner, {group}) == (True, None)
    assert module.can_write(str(log), 0, set()) == (True, None)
    os.chmod(folder, 0o2770)
    assert module.can_write(str(log), other_uid, {group}) == (True, None)
    assert module.can_write(str(log), other_uid, {other_gid}) == (False, str(folder))
    os.chmod(folder, 0o755)
    os.chmod(log, 0o640)
    assert module.can_write(str(log), other_uid, {group}) == (False, str(log))
    assert module.can_write(str(folder / "missing.log"), owner, {group}) == (False, str(folder / "missing.log"))


# --- set-permissions.sh / create-cache-dir.sh, run for real ------------------

needs_www_data = pytest.mark.skipif(
    os.geteuid() != 0 or _www_data() is None,
    reason="needs root and a www-data user (the Apache identity is given to the script through APACHE_ENVVARS)",
)


def _make_checkout(root):
    """A fresh `sudo git clone`: everything root's, with the layout the
    scripts expect. Returns the checkout's path."""
    repo = root / "planetGen"
    html = repo / "src" / "html"
    (html / "lib").mkdir(parents=True)
    (html / "wsgi.py").write_text("application = None\n")
    (html / "lib" / "fmt.py").write_text("")
    (html / "static").mkdir()
    (html / "static" / "style.css").write_text("")
    (repo / "scripts").mkdir()
    (repo / "scripts" / "tool.sh").write_text("#!/bin/sh\n")
    (repo / "scripts" / "helper").write_text("#!/bin/sh\n")
    os.chmod(repo / "scripts" / "helper", 0o755)
    (repo / "install.sh").write_text("#!/bin/sh\n")
    (repo / ".git" / "objects").mkdir(parents=True)
    (repo / ".git" / "HEAD").write_text("ref: refs/heads/main\n")
    os.chmod(repo / ".git" / "HEAD", 0o444)
    (repo / "db").mkdir()
    (repo / "db" / "old.db").write_text("")
    (repo / "config.json").write_text("{}")
    os.chmod(repo / "config.json", 0o644)
    return repo


def _run_permissions(repo, tmp_path, *args, state_env=None):
    envvars = tmp_path / "envvars"
    envvars.write_text("export APACHE_RUN_USER=www-data\nexport APACHE_RUN_GROUP=www-data\n")
    env = {k: v for k, v in os.environ.items() if not k.startswith("PLANETGEN_")}
    env["APACHE_ENVVARS"] = str(envvars)
    env["PLANETGEN_STATE_DIR"] = str(state_env or pathlib.Path(repo) / "state")      # OPS.406: the default is the one the app reads; these tests look in the checkout
    # The jobs folder is the operator's choice (rootpaths.py trusts it), so a machine that already has the default /var/lib/planetGen/jobs, root's and not
    # empty as on a lane that ran an update, does not put a warning into a run that has nothing to do with it (TEST.683).
    config = pathlib.Path(repo) / "config.json"
    if '"jobs"' not in (config.read_text() if config.is_file() and not config.is_symlink() else ""):      # a test that names its own jobs folder keeps it
        env["PLANETGEN_JOBS_DIR"] = str(tmp_path / "jobs-folder")
    return subprocess.run([os.path.join(APACHE_DIR, "set-permissions.sh"), str(repo), *args],
                          env=env, capture_output=True, text=True, check=False)


def _snapshot(repo):
    """(relative path, owner, group, mode) of everything under the checkout."""
    found = []
    for root, dirs, files in os.walk(repo):
        for name in [""] + dirs + files:
            path = os.path.join(root, name)
            info = os.lstat(path)
            found.append((os.path.relpath(path, repo), info.st_uid, info.st_gid, stat.S_IMODE(info.st_mode)))
    return sorted(found)


@needs_www_data
def test_set_permissions_makes_the_code_root_owned_and_leaves_the_web_user_only_its_folders(tmp_path):
    """SEC.37: install.sh and update.sh run git, Python and the scripts in this tree as root, so nothing in it that the web
    user could change may stay its."""
    uid, gid = _www_data()
    repo = _make_checkout(tmp_path)
    (repo / "config.json").write_text(json.dumps({"jobs": {"dir": str(repo / "jobs")}}))
    (repo / "jobs").mkdir()
    (repo / "jobs" / "run1").mkdir()
    (repo / "jobs" / "run1" / "state.json").write_text("{}")
    for path in (repo / "jobs", repo / "jobs" / "run1", repo / "jobs" / "run1" / "state.json"):
        os.chown(path, uid, gid)     # SEC.44: a jobs folder is only re-owned when it is already the web user's (or empty)
    outside = tmp_path / "outside.txt"
    outside.write_text("not planetGen's")
    (repo / "link").symlink_to(outside)
    proc = _run_permissions(repo, tmp_path)
    assert proc.returncode == 0, proc.stderr
    web = ("state", "jobs")
    snapshot = _snapshot(repo)
    for rel, owner, group, mode in snapshot:
        if rel in ("link", "config.json"):  # symbolic links: their own mode means nothing
            continue
        assert not mode & stat.S_IRWXO, rel
        if rel.split("/")[0] in web:
            assert (owner, group) == (uid, gid), rel
            if rel != "state":  # the group may write the state folder, nothing else
                assert not mode & stat.S_IWGRP, rel
        else:
            assert (owner, group) == (0, gid), rel  # root's, the web user reads it through the group
            assert not mode & stat.S_IWGRP, rel
    modes = {rel: mode for rel, _, _, mode in snapshot}
    assert modes["."] == 0o750 and modes["src/html/lib"] == 0o750
    assert modes["src/html/wsgi.py"] == 0o750 and modes["scripts/tool.sh"] == 0o750
    assert modes["scripts/helper"] == 0o750  # keeps its owner execute bit, so git sees no change
    assert modes["src/html/static/style.css"] == 0o640
    assert modes[".git/HEAD"] == 0o640
    # The state directory is made, and is the web user's from the start; so is the jobs folder with what is in it.
    assert (modes["state"], (repo / "state").is_dir()) == (0o770, True)
    assert modes["jobs"] == 0o750 and modes["jobs/run1/state.json"] == 0o640
    # A link is never followed: what it points at is not planetGen's to chown.
    assert os.stat(outside).st_uid == 0


@needs_www_data
def test_set_permissions_moves_config_json_into_the_state_folder_and_links_it(tmp_path):
    uid, gid = _www_data()
    repo = _make_checkout(tmp_path)
    (repo / "config.json").write_text('{"debug": true}')
    assert _run_permissions(repo, tmp_path).returncode == 0
    link = repo / "config.json"
    real = repo / "state" / "config.json"
    assert link.is_symlink() and os.readlink(link) == str(real)
    assert real.read_text() == '{"debug": true}'
    info = os.stat(real)
    assert (info.st_uid, info.st_gid, stat.S_IMODE(info.st_mode)) == (uid, gid, 0o640)
    info = os.lstat(link)
    assert (info.st_uid, info.st_gid) == (0, gid), "the link in the root-owned folder is root's: the web user cannot repoint it"
    # A second run leaves it as it is.
    assert _run_permissions(repo, tmp_path).returncode == 0
    assert os.readlink(link) == str(real) and real.read_text() == '{"debug": true}'


@needs_www_data
def test_set_permissions_keeps_both_config_files_when_both_exist(tmp_path):
    repo = _make_checkout(tmp_path)
    (repo / "state").mkdir()
    (repo / "state" / "config.json").write_text('{"from": "state"}')
    (repo / "config.json").write_text('{"from": "checkout"}')
    proc = _run_permissions(repo, tmp_path)
    assert proc.returncode == 0, proc.stderr
    assert not (repo / "config.json").is_symlink()
    assert (repo / "config.json").read_text() == '{"from": "checkout"}'
    assert (repo / "state" / "config.json").read_text() == '{"from": "state"}'
    # An existing file is normal on every update after the first, so it is a plain note, never a warning.
    out = proc.stdout + proc.stderr
    assert "both" in out and "WARNING" not in out.upper()


@needs_www_data
def test_set_permissions_takes_a_state_directory_outside_the_checkout(tmp_path):
    uid, gid = _www_data()
    repo = _make_checkout(tmp_path)
    state = tmp_path / "elsewhere" / "state"
    proc = _run_permissions(repo, tmp_path, str(state))
    assert proc.returncode == 0, proc.stderr
    info = os.stat(state)
    assert (info.st_uid, info.st_gid, stat.S_IMODE(info.st_mode)) == (uid, gid, 0o770)
    assert not (repo / "state").exists()
    assert os.readlink(repo / "config.json") == str(state.resolve() / "config.json")


@needs_www_data
def test_set_permissions_reads_the_state_folder_the_app_reads_when_none_is_named(tmp_path):
    """OPS.406: without a second argument the state folder is `PLANETGEN_STATE_DIR` (else /var/lib/planetGen/state, as the app, the
    maintenance switch, the backups and create-cache-dir.sh read it), not a `state/` inside the checkout."""
    uid, gid = _www_data()
    repo = _make_checkout(tmp_path)
    state = tmp_path / "from-the-environment" / "state"
    proc = _run_permissions(repo, tmp_path, state_env=state)
    assert proc.returncode == 0, proc.stderr
    info = os.stat(state)
    assert (info.st_uid, info.st_gid, stat.S_IMODE(info.st_mode)) == (uid, gid, 0o770)
    assert not (repo / "state").exists()


@needs_www_data
def test_a_fresh_install_and_an_update_leave_identical_ownership(tmp_path):
    """install.sh and update.sh both end in set-permissions.sh on the whole
    checkout, so it does not matter which one touched the tree last."""
    for name in ("install.sh", "update.sh"):
        with open(os.path.join(REPO_DIR, name), encoding="utf-8") as f:
            assert '"$SCRIPT_DIR/examples/apache/set-permissions.sh" "$SCRIPT_DIR"' in f.read(), name

    (tmp_path / "a").mkdir()
    (tmp_path / "b").mkdir()
    fresh = _make_checkout(tmp_path / "a")
    updated = _make_checkout(tmp_path / "b")
    # `updated` was installed earlier, then an update pulled new and changed
    # files as root and left a root-owned bytecode cache behind.
    assert _run_permissions(updated, tmp_path / "b").returncode == 0
    for repo in (fresh, updated):
        (repo / "src" / "html" / "new.py").write_text("")
        (repo / "src" / "html" / "lib" / "fmt.py").write_text("changed")
        os.chmod(repo / "src" / "html" / "lib" / "fmt.py", 0o644)
    (updated / "src" / "html" / "__pycache__").mkdir()
    (updated / "src" / "html" / "__pycache__" / "wsgi.pyc").write_text("")
    (fresh / "src" / "html" / "__pycache__").mkdir()
    (fresh / "src" / "html" / "__pycache__" / "wsgi.pyc").write_text("")
    shutil.rmtree(updated / "state")  # the install tree can lose it; the next run makes it again
    (updated / "config.json").unlink()  # the link would dangle now
    (updated / "config.json").write_text("{}")  # as before: back as a plain file, moved in again
    assert _run_permissions(fresh, tmp_path / "a").returncode == 0
    assert _run_permissions(updated, tmp_path / "b").returncode == 0
    assert _snapshot(fresh) == _snapshot(updated)


@needs_www_data
def test_set_permissions_refuses_a_folder_that_is_not_a_checkout(tmp_path):
    (tmp_path / "keep").write_text("")
    proc = _run_permissions(tmp_path, tmp_path)
    assert proc.returncode != 0
    assert "doesn't look like a planetGen checkout" in proc.stderr
    assert os.stat(tmp_path / "keep").st_uid == 0


def test_the_update_no_longer_trusts_a_checkout_for_git():
    """The code belongs to root (SEC.37), so git needs no safe.directory exception: one would only be needed, and only be
    dangerous, for a repository the web user could write."""
    with open(os.path.join(REPO_DIR, "update.sh"), encoding="utf-8") as f:
        text = f.read()
    assert "safe.directory" not in "\n".join(line for line in text.splitlines() if not line.lstrip().startswith("#"))


@needs_root
def test_create_cache_dir_gives_apache_only_the_runtime_dirs(tmp_path):
    uid, gid = _www_data()
    env = {k: v for k, v in os.environ.items() if not k.startswith("PLANETGEN_")}
    env.update(PLANETGEN_TILE_CACHE_DIR=str(tmp_path / "cache" / "tiles"),
               PLANETGEN_JOBS_DIR=str(tmp_path / "lib" / "jobs"),
               PLANETGEN_STATE_DIR=str(tmp_path / "lib" / "state"),
               PLANETGEN_BAND_TABLE_CACHE=str(tmp_path / "cache" / "band-tables"))
    subprocess.run([os.path.join(APACHE_DIR, "create-cache-dir.sh")], env=env, check=True, capture_output=True)
    kept = os.stat(tmp_path / "cache" / "band-tables")     # PERF.188: the workers write the kept star tables
    assert (kept.st_uid, kept.st_gid) == (uid, gid) and stat.S_IMODE(kept.st_mode) == 0o750
    for path in (tmp_path / "cache" / "tiles", tmp_path / "lib" / "jobs"):
        info = os.stat(path)
        assert (info.st_uid, info.st_gid, stat.S_IMODE(info.st_mode)) == (uid, gid, 0o750)
    # The state folder (the maintenance switch) is the web user's to write, the group's too, never the world's.
    info = os.stat(tmp_path / "lib" / "state")
    assert (info.st_uid, info.st_gid, stat.S_IMODE(info.st_mode)) == (uid, gid, 0o770)
    assert os.stat(tmp_path / "cache").st_uid == 0


# --- apache-identity.sh ------------------------------------------------------

DEBIAN_ENVVARS = """\
unset HOME
if [ "${APACHE_CONFDIR##/etc/apache2-}" != "${APACHE_CONFDIR}" ] ; then
\tSUFFIX="-${APACHE_CONFDIR##/etc/apache2-}"
else
\tSUFFIX=
fi
export APACHE_RUN_USER=www-data
export APACHE_RUN_GROUP=www-data
"""


def test_apache_identity_reads_debians_envvars_under_set_u(tmp_path):
    """Debian's envvars reads $APACHE_CONFDIR unset; under the callers'
    `set -u` that used to kill detect_apache_group silently, and with it
    set-permissions.sh, create-cache-dir.sh and setup-debug-log.sh (TEST.62)."""
    envvars = tmp_path / "envvars"
    envvars.write_text(DEBIAN_ENVVARS)
    script = ('set -euo pipefail; source "$1"; '
              'read -r user group < <(detect_apache_group); echo "$user:$group"')
    env = dict(os.environ, APACHE_ENVVARS=str(envvars))
    env.pop("APACHE_CONFDIR", None)
    result = subprocess.run(["bash", "-c", script, "t", os.path.join(APACHE_DIR, "apache-identity.sh")],
                            env=env, capture_output=True, text=True, check=False)
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == "www-data:www-data"


@pytest.mark.parametrize("name", ["set-permissions.sh", "create-cache-dir.sh", "setup-debug-log.sh"])
def test_an_unknown_apache_identity_is_an_error_not_a_silent_exit(name):
    code = _code_lines(name)
    assert "couldn't work out Apache's user and group" in code
    assert 'read -r APACHE_USER APACHE_GROUP < <(detect_apache_group) || [[ -z "${APACHE_GROUP:-}" ]]' in code


# --- reload_web_if_running (OPS.8, OPS.29) -----------------------------------

API = "https://starmap.example/api"


def _run_reload(tmp_path, active=("apache2",), restart=0, fail=(), configtest=True, health=True, reply="", curl=None,
                api=API, health_url=None, wait="1"):
    """Runs the helper with fake `systemctl`, `apache2ctl` and `curl` that log their calls; returns
    `(process, calls)`. `fail` names the systemctl verbs that fail. `curl` is the body of the fake `curl` (it sees the
    address as its last argument) when the test needs different answers for different addresses. `api` is what the
    fake python prints for `get_settings().api_base_url` ("" is an unset api_base_url); `health_url` sets
    PLANETGEN_HEALTH_URL. `wait` is HEALTH_WAIT_SECONDS (None leaves the script's default)."""
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    log = tmp_path / "calls"

    def fake(name, body):
        path = bin_dir / name
        path.write_text("#!/bin/bash\n" + f'echo "{name} $@" >> {log}\n' + body)
        path.chmod(0o755)

    fake("systemctl", 'if [[ "$1" == is-active ]]; then case " %s " in *" $3 "*) exit 0;; esac; exit 3; fi\n'
         'case " %s " in *" $1 "*) echo "Job for apache2.service failed: the control process exited with error code" >&2; exit 1;; esac\nexit 0\n'
         % (" ".join(active), " ".join(fail)))
    fake("apache2ctl", "" if configtest else 'echo "AH00526: Syntax error on line 12 of /etc/apache2/sites-enabled/starmap.conf" >&2\nexit 1\n')
    fake("curl", curl or "printf '%%s\\n%%s' '%s' %d\n" % (reply, 200 if health else 503))
    fake_python = bin_dir / "fakepython"
    fake_python.write_text(f"#!/bin/bash\necho '{api}'\n")
    fake_python.chmod(0o755)
    script = (f'source "{REPO_DIR}/scripts/deploy-common.sh"; APACHE_NEEDS_RESTART={restart}; '
              'reload_web_if_running')
    env = dict(os.environ, PATH=f"{bin_dir}:{os.environ['PATH']}", HEALTH_WAIT_SECONDS=wait or "", HEALTH_SETTLE_SECONDS="0",
               PYTHON=str(fake_python))
    if wait is None:
        env.pop("HEALTH_WAIT_SECONDS")
    env.pop("PLANETGEN_HEALTH_URL", None)
    if health_url:
        env["PLANETGEN_HEALTH_URL"] = health_url
    proc = subprocess.run(["bash", "-c", script], env=env, capture_output=True, text=True)
    calls = log.read_text().splitlines() if log.exists() else []
    return proc, calls


def test_the_update_reloads_a_running_apache_after_its_config_test_and_checks_the_site_answers(tmp_path):
    proc, calls = _run_reload(tmp_path)
    assert proc.returncode == 0 and "reloaded Apache" in proc.stdout
    assert [c for c in calls if not c.startswith("curl")] == [
        "systemctl is-active --quiet apache2", "apache2ctl configtest", "systemctl reload apache2",
        "systemctl is-active --quiet planetgen-gunicorn"]
    assert [c.rsplit(" ", 1)[1] for c in calls if c.startswith("curl")] == [f"{API}/health"]


def test_the_update_restarts_apache_only_when_mod_wsgi_was_just_installed(tmp_path):
    proc, calls = _run_reload(tmp_path, restart=1)
    assert proc.returncode == 0 and "restarted Apache" in proc.stdout
    assert "systemctl restart apache2" in calls and "systemctl reload apache2" not in calls


def test_the_update_leaves_a_stopped_apache_alone_and_says_nothing_ran(tmp_path):
    proc, calls = _run_reload(tmp_path, active=())
    assert proc.returncode == 2
    assert not any(c.startswith(("apache2ctl", "systemctl reload", "systemctl restart", "curl")) for c in calls)


def test_a_failed_config_test_leaves_the_running_apache_alone(tmp_path):
    proc, calls = _run_reload(tmp_path, configtest=False)
    assert proc.returncode == 1 and "configuration test failed" in proc.stderr
    assert "systemctl reload apache2" not in calls


def test_a_failed_reload_is_a_failure_for_the_caller(tmp_path):
    proc, _calls = _run_reload(tmp_path, fail=("reload",))
    assert proc.returncode == 1 and "failed" in proc.stderr


def test_a_failed_config_test_or_reload_keeps_the_reason_under_the_warning(tmp_path):
    """OPS.166: the output of the config test and of systemctl is shown, indented, under the warning that names the failure."""
    (tmp_path / "a").mkdir()
    (tmp_path / "b").mkdir()
    proc, _calls = _run_reload(tmp_path / "a", configtest=False)
    assert "  AH00526: Syntax error on line 12 of /etc/apache2/sites-enabled/starmap.conf" in proc.stderr
    proc, _calls = _run_reload(tmp_path / "b", fail=("reload",))
    assert "  Job for apache2.service failed: the control process exited with error code" in proc.stderr


def test_a_gunicorn_host_with_no_apache_reloads_the_unit(tmp_path):
    proc, calls = _run_reload(tmp_path, active=("planetgen-gunicorn",))
    assert proc.returncode == 0 and "reloaded gunicorn" in proc.stdout
    assert "systemctl reload planetgen-gunicorn" in calls and "apache2ctl configtest" not in calls
    assert [c.rsplit(" ", 1)[1] for c in calls if c.startswith("curl")] == [f"{API}/health"]


def test_a_reload_that_the_site_does_not_answer_after_is_a_warning_not_a_failed_reload(tmp_path):
    """Every reload step worked and only the probe got no good answer: status 3, which update.sh turns into a warning
    and an open site (the migration is done by then), not status 1 (a step failed, the site stays closed)."""
    proc, _calls = _run_reload(tmp_path, health=False)
    assert proc.returncode == 3 and "health check of Apache failed" in proc.stderr


MAINTENANCE_REPLY = '{"status":"ok","maintenance":{"cause":"update","enabled":true,"reason":"Updating planetGen"}}'


def test_a_reload_check_that_finds_the_site_closed_for_the_update_still_passes_and_says_why(tmp_path):
    proc, _calls = _run_reload(tmp_path, reply=MAINTENANCE_REPLY)
    assert proc.returncode == 0
    assert "in maintenance mode (cause: update, Updating planetGen)" in proc.stdout


def test_a_failed_health_check_names_the_check_the_answer_and_the_maintenance_state(tmp_path):
    proc, _calls = _run_reload(tmp_path, health=False, reply='{"maintenance":true,"error":"closed"}')
    assert proc.returncode == 3
    assert "health check of Apache failed" in proc.stderr and "HTTP 503" in proc.stderr
    assert f"{API}/health" in proc.stderr and "The site is in maintenance mode" in proc.stderr


def test_the_health_check_asks_only_the_configured_api_address_and_names_the_setting(tmp_path):
    """OPS.86: a non-loopback api_base_url is the only address curl is given; the warning names it and its setting
    and no second address is tried (no 127.0.0.1, no --resolve pin)."""
    proc, calls = _run_reload(tmp_path, health=False)
    curls = [c for c in calls if c.startswith("curl")]
    assert proc.returncode == 3 and curls
    assert all(c.endswith(f" {API}/health") for c in curls)
    assert not any("127.0.0.1" in c or "localhost" in c or "--resolve" in c for c in calls)
    assert f"{API}/health (api_base_url in config.json) answered HTTP 503" in proc.stderr
    assert "127.0.0.1" not in proc.stdout + proc.stderr


def test_a_gunicorn_only_host_asks_the_configured_api_address_too(tmp_path):
    _proc, calls = _run_reload(tmp_path, active=("planetgen-gunicorn",), api="http://127.0.0.1:8000/api")
    assert [c.rsplit(" ", 1)[1] for c in calls if c.startswith("curl")] == ["http://127.0.0.1:8000/api/health"]


def test_a_trailing_slash_on_the_api_address_does_not_double_up(tmp_path):
    _proc, calls = _run_reload(tmp_path, api=API + "/")
    assert [c.rsplit(" ", 1)[1] for c in calls if c.startswith("curl")] == [f"{API}/health"]


def test_health_url_names_another_address_for_the_check_alone(tmp_path):
    proc, calls = _run_reload(tmp_path, api="", health_url="https://other.example/api/health")
    assert proc.returncode == 0
    assert [c.rsplit(" ", 1)[1] for c in calls if c.startswith("curl")] == ["https://other.example/api/health"]


def test_no_api_address_configured_stops_with_a_plain_message_and_asks_nothing(tmp_path):
    """OPS.86: no silent fallback to a loopback address: the reload is not even started, nothing is asked."""
    proc, calls = _run_reload(tmp_path, api="")
    assert proc.returncode == 1
    assert "no API address is configured" in proc.stderr and "api_base_url in config.json" in proc.stderr
    assert not calls


# --- the warm stage's time limit (OPS.95) -----------------------------------------


def _run_warm_stage(tmp_path, body, seconds=None):
    """Runs `run_warm_stage` with a fake interpreter whose body is `body`; returns `(process, seconds it took)`."""
    fake = tmp_path / "fakepython"
    fake.write_text("#!/bin/bash\n" + body)
    fake.chmod(0o755)
    script = (f'SCRIPT_DIR="{tmp_path}"; source "{REPO_DIR}/scripts/deploy-common.sh"; PYTHON="{fake}"; '
              f'run_warm_stage 2 2 "the full warm-up"; echo "returned $?"')
    env = {key: value for key, value in os.environ.items() if key != "WARM_STAGE_SECONDS"}
    if seconds is not None:
        env["WARM_STAGE_SECONDS"] = str(seconds)
    started = time.monotonic()
    proc = subprocess.run(["bash", "-c", script], env=env, capture_output=True, text=True, timeout=120)
    return proc, time.monotonic() - started


@pytest.mark.parametrize("seconds, words", [(14400, "4 hours"), (3600, "1 hour"), (5400, "90 minutes"), (60, "1 minute"),
                                            (120, "2 minutes"), (45, "45 seconds"), (1, "1 second")])
def test_a_limit_is_told_in_words(seconds, words):
    proc = subprocess.run(["bash", "-c", f'source "{REPO_DIR}/scripts/deploy-common.sh"; duration_words {seconds}'],
                          capture_output=True, text=True)
    assert proc.stdout.strip() == words


def test_the_warm_stage_has_four_hours_by_default_and_the_first_line_says_so(tmp_path):
    proc, _took = _run_warm_stage(tmp_path, 'echo "limit seen: $PLANETGEN_WARM_TIME_LIMIT_SECONDS"\n')
    first = proc.stdout.splitlines()[0]
    assert "time limit 4 hours, WARM_STAGE_SECONDS sets it" in first and "log:" in first
    assert "limit seen: 14400" in proc.stdout and "returned 0" in proc.stdout and proc.stderr == ""


def test_the_warm_stage_tells_the_run_what_started_it_and_pipes_nothing_through_tee(tmp_path):
    """OPS.96: `planetgen warm` writes warmup.log itself, so the stage names itself to the run and the output is not piped (the bars draw)."""
    proc, _took = _run_warm_stage(tmp_path, 'echo "started by: $PLANETGEN_WARM_STARTED_BY"\n')
    assert "started by: update.sh, part 2 of 2, the full warm-up" in proc.stdout
    assert "log: warmup.log in the log folder" in proc.stdout.splitlines()[0]
    common = (pathlib.Path(REPO_DIR) / "scripts" / "deploy-common.sh").read_text()
    assert "tee" not in common.split("run_warm_stage() {")[1].split("\n}\n")[0] and "WARM_MAP_LOG" not in common


def test_a_stage_that_runs_past_a_short_limit_is_ended_and_says_so_and_that_stored_work_is_kept(tmp_path):
    """A fake long run (30 s) under a 1 s limit: the stage ends at once, still returns 0 so the update goes on, and the
    warning names the limit, says the stored work is kept and how to continue."""
    proc, took = _run_warm_stage(tmp_path, "sleep 30\n", seconds=1)
    assert took < 20 and "returned 0" in proc.stdout
    assert "time limit 1 second, WARM_STAGE_SECONDS sets it" in proc.stdout.splitlines()[0]
    assert "ran out of its time limit of 1 second (WARM_STAGE_SECONDS; 0 means none)" in proc.stderr
    assert "What it stored is kept" in proc.stderr and "planetgen warm --progress" in proc.stderr
    assert "Traceback" not in proc.stdout + proc.stderr


def test_zero_means_no_limit_and_the_run_is_told_none(tmp_path):
    proc, _took = _run_warm_stage(tmp_path, 'echo "limit seen: [${PLANETGEN_WARM_TIME_LIMIT_SECONDS:-}]"\n', seconds=0)
    assert "no time limit" in proc.stdout.splitlines()[0] and "limit seen: []" in proc.stdout and proc.stderr == ""


def test_a_failed_stage_says_its_status_and_that_stored_work_is_kept(tmp_path):
    proc, _took = _run_warm_stage(tmp_path, "exit 3\n")
    assert "returned 0" in proc.stdout and "failed with status 3" in proc.stderr
    assert "ran out of its time limit" not in proc.stderr and "What it stored is kept" in proc.stderr


def test_a_limit_that_is_not_a_number_is_said_and_the_default_used(tmp_path):
    proc, _took = _run_warm_stage(tmp_path, "true\n", seconds="soon")
    assert "WARM_STAGE_SECONDS=soon is not a number of seconds; using 14400" in proc.stderr
    assert "time limit 4 hours" in proc.stdout.splitlines()[0]


def test_no_deploy_script_still_holds_the_old_fixed_thirty_minute_limit():
    common = (pathlib.Path(REPO_DIR) / "scripts" / "deploy-common.sh").read_text()
    assert "timeout 1800" not in common and "At most 30 minutes" not in common


# --- the health wait (OPS.94) -------------------------------------------------

REFUSED = "exit 7\n"
TIMED_OUT = "exit 28\n"


def test_the_health_wait_defaults_to_90_seconds_and_says_so():
    common = (pathlib.Path(REPO_DIR) / "scripts" / "deploy-common.sh").read_text()
    assert "${HEALTH_WAIT_SECONDS:-20}" not in common and common.count("${HEALTH_WAIT_SECONDS:-90}") >= 3


def test_a_good_answer_ends_the_wait_at_once_whatever_its_length(tmp_path):
    proc, calls = _run_reload(tmp_path, wait=None)
    assert proc.returncode == 0 and "(up to 90 seconds)" in proc.stdout
    assert len([c for c in calls if c.startswith("curl")]) == 1


def test_a_slow_start_is_waited_out_and_the_wait_ends_at_the_first_good_answer(tmp_path):
    """The first two asks time out (the workers are still starting), the third is answered: no warning, and no more asks."""
    counter = tmp_path / "count"
    curl = (f'n=$(cat {counter} 2>/dev/null || echo 0); echo $((n + 1)) > {counter}\n'
            'if [ "$n" -lt 2 ]; then exit 28; fi\nprintf "\\n200"\n')
    started = time.monotonic()
    proc, calls = _run_reload(tmp_path, curl=curl, wait="30")
    assert proc.returncode == 0 and "warning" not in proc.stderr
    assert len([c for c in calls if c.startswith("curl")]) == 3 and time.monotonic() - started < 20
    assert "no good answer yet (HTTP 000: no answer in time)" in proc.stdout


@pytest.mark.parametrize("curl, words", [
    (TIMED_OUT, "no answer in time"),
    (REFUSED, "the connection was refused: nothing listens on that address and port"),
    ("exit 6\n", "the name could not be looked up"),
    ("exit 60\n", "the TLS (https) handshake or certificate failed, curl exit 60"),
])
def test_every_retry_line_says_what_curl_saw(tmp_path, curl, words):
    proc, _calls = _run_reload(tmp_path, curl=curl)
    assert proc.returncode == 3
    assert f"no good answer yet (HTTP 000: {words})" in proc.stdout
    assert f"(no HTTP answer at all: {words})" in proc.stderr


def test_a_wait_that_runs_out_on_its_first_probe_still_says_what_that_probe_saw(tmp_path):
    """TEST.942: with no time left at the first probe (a wait of 0 seconds, or a clock second that ticks over just then) the deadline was
    looked at before the retry line was printed, so a refused connection (curl exit 7) ended with the final warning and no line of its own."""
    proc, _calls = _run_reload(tmp_path, curl=REFUSED, wait="0")
    assert proc.returncode == 3
    assert "no good answer yet (HTTP 000: the connection was refused: nothing listens on that address and port); asking again, 0 s left" in proc.stdout
    assert "(no HTTP answer at all: the connection was refused: nothing listens on that address and port)" in proc.stderr


def test_an_http_error_is_a_retry_line_with_its_code(tmp_path):
    proc, _calls = _run_reload(tmp_path, health=False)
    assert "no good answer yet (HTTP 503)" in proc.stdout


def test_no_deploy_script_reaches_the_api_on_a_literal_loopback_address():
    """OPS.86: no executable line of update.sh, install.sh or the shared functions that asks the site or the API
    (curl, a health check, a URL) names a loopback address; the address comes from api_base_url. Comments, Redis and
    gunicorn's own bind are not the API address."""
    loopback = re.compile(r"127\.0\.0\.1|localhost|::1")
    for name in ("update.sh", "install.sh", "scripts/deploy-common.sh"):
        for number, line in enumerate((pathlib.Path(REPO_DIR) / name).read_text().splitlines(), 1):
            if line.lstrip().startswith("#") or not loopback.search(line):
                continue
            asks = re.search(r"curl|health|http://|https://|--resolve", line)
            is_other = re.search(r"redis|Redis|host ==|gunicorn serves|\(check: curl", line)
            assert not asks or is_other, f"{name}:{number}: {line.strip()}"
    common = (pathlib.Path(REPO_DIR) / "scripts" / "deploy-common.sh").read_text()
    assert "site_health_target" not in common and "--resolve" not in common and "PLANETGEN_HEALTH_URL:-http" not in common


def test_update_sh_pull_step_does_not_warn_about_untracked_files():
    """Untracked files always exist and `git reset --hard` never overwrites them, so the pull step's warning lists tracked edits only."""
    update = (pathlib.Path(REPO_DIR) / "update.sh").read_text()
    status = [l for l in update.splitlines() if "status --porcelain" in l and "dirty=" in l]
    assert len(status) == 1 and "--untracked-files=no" in status[0]


def test_update_sh_opens_the_site_when_only_the_health_probe_failed():
    update = (pathlib.Path(REPO_DIR) / "update.sh").read_text()
    branch = update.split("elif (( reload_status == 3 ))", 1)[1].split("else", 1)[0]
    assert "log_warning" in branch and "exit" not in branch


def test_the_dirty_tree_warning_leaves_out_the_state_folder_the_update_owns():
    update = (pathlib.Path(REPO_DIR) / "update.sh").read_text()
    assert "status --porcelain --untracked-files=no -- . ':(exclude)state'" in update
    assert 'UPDATE_STEP="reloading what serves the site' in update


def test_the_update_ends_non_zero_and_prints_the_commands_when_the_reload_failed():
    update = (pathlib.Path(REPO_DIR) / "update.sh").read_text()
    assert "reload_web_if_running || reload_status=$?" in update and "print_reload_commands >&2\n        exit 1" in update


# --- scripts only reach for files that exist --------------------------------

def test_the_log_location_check_runs_against_this_checkout(tmp_path):
    """The inline Python in setup-debug-log.sh, run exactly as the script runs it
    (isolated, from `/`, loading the settings code by its path): it loaded the
    deleted util/appconfig.py and every update printed "couldn't work out where
    the logs go" while nothing in the suite noticed."""
    text = _read("setup-debug-log.sh")
    code = text.split("<<'PY'\n", 1)[1].split("\nPY\n", 1)[0]
    env = {k: v for k, v in os.environ.items() if not k.startswith("PLANETGEN_")}
    result = subprocess.run([sys.executable, "-I", "-", REPO_DIR], input=code, cwd="/", env=env,
                            capture_output=True, text=True, check=False)
    assert result.returncode == 0, result.stderr
    first, second = result.stdout.splitlines()
    assert first.split(" ", 1)[0] in ("0", "1")
    assert first.split(" ", 1)[1].endswith(".log") and second.endswith(".log")


def _tracked_scripts():
    tracked = subprocess.run(["git", "ls-files", "*.sh", "*.py"], cwd=REPO_DIR, capture_output=True,
                             text=True, check=False).stdout.split()
    return [p for p in tracked if p in ("install.sh", "update.sh") or p.startswith(("scripts/", "examples/"))]


def test_tracked_shell_scripts_are_executable_in_git():
    """A fresh `git clone` gives the mode git tracks, and INSTALL.md says `sudo ./install.sh`: with
    install.sh tracked as 100644 that fails with "Permission denied" on a new server (the executable
    bit only survives a clone if git has it)."""
    listing = subprocess.run(["git", "ls-files", "-s", "*.sh"], cwd=REPO_DIR, capture_output=True,
                             text=True, check=False).stdout.splitlines()
    if not listing:
        pytest.skip("not a git checkout")
    not_executable = []
    for line in listing:
        mode, _sha, _stage, path = line.replace("\t", " ").split(None, 3)
        with open(os.path.join(REPO_DIR, path), encoding="utf-8") as f:
            runnable = f.readline().startswith("#!")
        if runnable and mode != "100755":
            not_executable.append(f"{path} is tracked as {mode}")
    assert not not_executable, "\n".join(not_executable)


def test_scripts_only_name_repo_paths_that_exist():
    """Any `src/...`, `scripts/...`, `examples/...`, `db/...` file a deploy script names, and any
    os.path.join(..., "src", "planetgen", ...) it builds, must exist in the checkout (a moved or
    deleted module left setup-debug-log.sh pointing at nothing)."""
    import re

    scripts = _tracked_scripts()
    if not scripts:
        pytest.skip("not a git checkout")
    literal = re.compile(r"""(?<![\w./-])((?:src|scripts|examples|db)/[\w./-]*\.(?:py|sh|sql|json|conf|plist|service|timer)(?:\.example)?)(?![\w-])""")
    # `join(..., "src", "planetgen", ...)`: only a path built by a join, not a record key such as `e.setdefault("src", "crossref")`
    joined = re.compile(r'\bjoin\(.*?"src"((?:,\s*"[\w.-]+")+)')
    missing = []
    for rel in scripts:
        with open(os.path.join(REPO_DIR, rel), encoding="utf-8") as f:
            text = f.read()
        for m in literal.finditer(text):
            if "*" not in m.group(1) and not os.path.exists(os.path.join(REPO_DIR, m.group(1))):
                missing.append(f"{rel}: {m.group(1)}")
        for m in joined.finditer(text):
            parts = re.findall(r'"([\w.-]+)"', m.group(1))
            path = os.path.join("src", *parts)
            if not os.path.exists(os.path.join(REPO_DIR, path)):
                missing.append(f"{rel}: {path}")
    assert not missing, "\n".join(missing)


# --- example configs the admin owns -------------------------------------------

def _example_repo(tmp_path):
    repo = tmp_path / "repo"
    (repo / "examples" / "apache").mkdir(parents=True)
    (repo / "examples" / "redis").mkdir(parents=True)
    (repo / "examples" / "apache" / "planetgen.conf.example").write_text("one\n")
    (repo / "examples" / "redis" / "planetgen.conf").write_text("one\n")
    git = lambda *a: subprocess.run(["git", "-c", "user.name=t", "-c", "user.email=t@t", *a], cwd=repo,
                                    check=True, capture_output=True, text=True).stdout.strip()
    git("init", "-q")
    git("add", "-A")
    git("commit", "-q", "-m", "one")
    return repo, git


def _run_note(repo, before, after):
    script = (f'SCRIPT_DIR="{repo}"; source "{REPO_DIR}/scripts/deploy-common.sh"; '
              f'cd "{repo}"; note_changed_example_configs "$1" "$2"')
    return subprocess.run(["bash", "-c", script, "t", before, after], capture_output=True, text=True)


def test_the_update_says_when_an_example_config_changed(tmp_path):
    repo, git = _example_repo(tmp_path)
    before = git("rev-parse", "HEAD")
    (repo / "examples" / "apache" / "planetgen.conf.example").write_text("two\n")
    git("commit", "-qam", "two")
    after = git("rev-parse", "HEAD")
    proc = _run_note(repo, before, after)
    assert proc.returncode == 0, proc.stderr
    assert "planetgen.conf.example changed in this update" in proc.stdout
    assert "was not touched" in proc.stdout
    assert "Redis" not in proc.stdout


def test_the_update_stays_quiet_when_no_example_config_changed(tmp_path):
    repo, git = _example_repo(tmp_path)
    before = git("rev-parse", "HEAD")
    (repo / "other.txt").write_text("x")
    git("add", "-A")
    git("commit", "-qm", "other")
    assert _run_note(repo, before, git("rev-parse", "HEAD")).stdout == ""
    assert _run_note(repo, before, before).stdout == ""


def test_the_scripts_never_write_the_admins_apache_or_redis_config():
    """The vhost and the Redis config are the admin's: only the examples in
    the repo change, and update.sh says so (note_changed_example_configs)."""
    for rel in ("install.sh", "update.sh", "scripts/deploy-common.sh", "examples/apache/set-permissions.sh"):
        with open(os.path.join(REPO_DIR, rel), encoding="utf-8") as f:
            code = "\n".join(line for line in f.read().splitlines() if not line.lstrip().startswith("#"))
        for target in ("sites-available/planetgen.conf", "sites-enabled", "/etc/redis"):
            for line in code.splitlines():
                # `sudo ...` and echo lines are instructions printed for the admin to run.
                if target in line and not line.lstrip().startswith(("sudo ", "echo ", "diff ")):
                    assert not re.search(r"(>|\bsed -i\b|\bcp\b|\bmv\b|\btee\b|\binstall\b|\bln\b)[^|]*" + re.escape(target), line), (rel, line)


@needs_www_data
def test_an_update_that_started_before_the_ownership_change_is_told_to_run_again(tmp_path):
    """The update.sh that was running when it pulled the change still hands
    src/html to set-permissions.sh, which now takes the checkout."""
    repo = _make_checkout(tmp_path)
    proc = _run_permissions(repo / "src" / "html", tmp_path)
    assert proc.returncode != 0
    assert "run ./update.sh again" in proc.stderr
    assert os.stat(repo / "src" / "html" / "wsgi.py").st_uid == 0


def test_the_updates_dirty_check_ignores_mode_changes():
    """set-permissions.sh makes every script executable; that is not a local edit to warn about."""
    with open(os.path.join(REPO_DIR, "update.sh"), encoding="utf-8") as f:
        assert 'git -c core.fileMode=false status --porcelain' in f.read()


def test_the_update_works_out_the_cluster_system_masses_after_the_migration():
    """The web daemon is stopped at 60 seconds and building the galaxy shape needs a mean system mass for every stored
    cluster age, which takes longer on a big galaxy: the update does it once and the web app reads the result."""
    update = (pathlib.Path(REPO_DIR) / "update.sh").read_text()
    assert update.index("migrate_or_reset_db\nrecord_version_key\nretire_config_options\nwarm_shape_means") < update.index("log_stage 5 8")
    assert "run_cli warm_shape" in (pathlib.Path(REPO_DIR) / "scripts" / "deploy-common.sh").read_text()


def test_the_update_says_so_before_the_silent_version_key_step():
    """Recording the version key runs the generator battery and prints nothing until it ends: the update says what it is
    doing first, so the gap after the migration never looks like a hang."""
    common = (pathlib.Path(REPO_DIR) / "scripts" / "deploy-common.sh").read_text()
    body = common[common.index("record_version_key() {"):]
    assert body.index("Recording the version key") < body.index("run_cli version_history")


def test_the_warm_up_runs_in_two_stages_around_the_reload():
    """Stage 1 (the opening phase, with a progress bar) comes before the reload, stage 2 (the full warm-up) after the
    reload and the health check, with the update guard released so the site is open while the update waits for it."""
    update = (pathlib.Path(REPO_DIR) / "update.sh").read_text()
    common = (pathlib.Path(REPO_DIR) / "scripts" / "deploy-common.sh").read_text()
    stage1 = update.index('run_warm_stage 1 2 ')
    reload = update.index("reload_web_if_running ||")
    stage2 = update.index('run_warm_stage 2 2 ')
    assert update.index("check_app_imports") < stage1 < reload < stage2
    assert update.index('update_guard end --pid "$$" && UPDATE_GUARD_HELD=0') < stage2
    assert 'run_warm_stage 1 2 "what the reload and the health check need" opening' in update
    assert "--progress" in common and "--opening-done" not in common
    assert 'sleep "${HEALTH_SETTLE_SECONDS:-10}"' in common


def test_run_warm_stage_shows_the_bar_and_never_fails_the_update(tmp_path):
    common = pathlib.Path(REPO_DIR) / "scripts" / "deploy-common.sh"
    script = f"""
source {common}
SCRIPT_DIR={tmp_path}
fake={tmp_path}/fake.sh
printf '#!/bin/bash\necho "args: $*"\necho "[###---] 1/2 lists"\nexit 3\n' > $fake
chmod +x $fake
PYTHON=$fake
run_warm_stage 1 2 "what the reload needs" opening
echo "returned $?"
"""
    result = subprocess.run(["bash", "-c", script], capture_output=True, text=True, timeout=60)
    assert "-m planetgen.cli.generate warm opening --progress" in result.stdout
    assert "1/2 lists" in result.stdout and "returned 0" in result.stdout
    assert "did not finish" in result.stderr


def test_every_wait_in_the_update_says_what_it_waits_for_and_for_how_long():
    """Boss, 10-30 EDT: a long step or a wait that prints nothing looks like a hang."""
    common = (pathlib.Path(REPO_DIR) / "scripts" / "deploy-common.sh").read_text()
    for words in ("Working out the cluster system masses", "Importing the web app as",
                  "Building the site's caches, $name", "Giving the workers",
                  "asking again,", "Testing Apache's configuration, then"):
        assert words in common, words


# --- SEC.44: root does not trust the folders config.json names ----------------------------------------------------------

ROOTPATHS = os.path.join(APACHE_DIR, "rootpaths.py")


def _rootpaths(monkeypatch):
    import importlib.util
    spec = importlib.util.spec_from_file_location("rootpaths_under_test", ROOTPATHS)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    monkeypatch.setattr(module, "TRUSTED_UID", os.getuid())     # the tests' own user stands in for root
    for name in module.ENV_OF.values():
        monkeypatch.delenv(name, raising=False)
    return module


@pytest.fixture
def parent(tmp_path, monkeypatch):
    """A folder that counts as an allowed parent, as the operator's PLANETGEN_ROOT_PATH_PARENTS would make it."""
    base = tmp_path / "srv"
    base.mkdir(mode=0o755)
    monkeypatch.setenv("PLANETGEN_ROOT_PATH_PARENTS", str(base))
    return base


@pytest.mark.parametrize("bad", ["", "relative/dir", "/srv/a b", "/srv/a\nb", "/srv/a;b", "/srv/a{b}", "/srv/a*", "/srv/../etc",
                                 "/srv//x", "/srv/./x", "/srv/x/", "/etc/cron.d/x", "/etc", "/", "/tmp/x", "/root/.ssh"])
def test_a_path_with_odd_characters_or_outside_the_allowed_folders_is_refused(bad, monkeypatch):
    rootpaths = _rootpaths(monkeypatch)
    with pytest.raises(rootpaths.UnsafePath):
        rootpaths.check(bad, "jobs")


def test_system_service_folders_are_refused_even_under_an_allowed_parent(monkeypatch):
    rootpaths = _rootpaths(monkeypatch)
    for bad in ("/var/lib/mysql", "/var/lib/mysql/jobs", "/var/log/auth.log", "/var/lib/dpkg", "/var/log/apache2"):
        with pytest.raises(rootpaths.UnsafePath, match="system service"):
            rootpaths.check(bad, "log_dir")


def test_a_plain_new_folder_under_an_allowed_parent_passes(parent, monkeypatch):
    rootpaths = _rootpaths(monkeypatch)
    assert rootpaths.check(str(parent / "jobs"), "jobs") == str(parent / "jobs")
    assert rootpaths.check("/var/lib/planetGen/jobs", "jobs") == "/var/lib/planetGen/jobs"
    assert rootpaths.check("/var/cache/planetgen/tiles", "cache")
    assert rootpaths.check("/var/log/planetgen.log", "log_file")


def test_a_symbolic_link_anywhere_on_the_way_is_refused(parent, tmp_path, monkeypatch):
    rootpaths = _rootpaths(monkeypatch)
    target = tmp_path / "elsewhere"
    target.mkdir()
    (parent / "link").symlink_to(target)
    (parent / "real").mkdir()
    (parent / "real" / "inner").symlink_to(target)
    for bad in (parent / "link", parent / "link" / "jobs", parent / "real" / "inner", parent / "real" / "inner" / "x"):
        with pytest.raises(rootpaths.UnsafePath, match="symbolic link"):
            rootpaths.check(str(bad), "jobs")


def test_a_folder_on_the_way_that_the_web_user_can_change_is_refused(parent, monkeypatch):
    rootpaths = _rootpaths(monkeypatch)
    (parent / "open").mkdir()
    os.chmod(parent / "open", 0o777)
    with pytest.raises(rootpaths.UnsafePath, match="only root can change"):
        rootpaths.check(str(parent / "open" / "jobs"), "jobs")
    (parent / "mine").mkdir()
    os.chmod(parent / "mine", 0o755)
    assert rootpaths.check(str(parent / "mine" / "jobs"), "jobs")
    if os.geteuid() == 0:
        os.chown(parent / "mine", 33, 33)       # owned by someone who is not root
        with pytest.raises(rootpaths.UnsafePath, match="only root can change"):
            rootpaths.check(str(parent / "mine" / "jobs"), "jobs")


def test_an_existing_folder_that_is_not_the_web_users_is_not_taken_over_unless_empty(parent, monkeypatch):
    rootpaths = _rootpaths(monkeypatch)
    uid, gid = os.getuid(), os.getgid()
    other = uid + 1
    folder = parent / "data"
    folder.mkdir()
    (folder / "precious").write_text("x")
    # Not the web user's (the web user is a different id), not left by an earlier run (a different group), not empty.
    with pytest.raises(rootpaths.UnsafePath, match="not empty"):
        rootpaths.check(str(folder), "jobs", other, gid + 1)
    # The web user's own folder, or one an earlier run left (root's with the web group), or an empty one, is fine.
    assert rootpaths.check(str(folder), "jobs", uid, gid + 1)
    assert rootpaths.check(str(folder), "jobs", other, gid)
    (folder / "precious").unlink()
    assert rootpaths.check(str(folder), "jobs", other, gid + 1)


def test_an_existing_log_file_that_is_not_the_web_users_and_not_empty_is_not_taken_over(parent, monkeypatch):
    rootpaths = _rootpaths(monkeypatch)
    log = parent / "auth.txt"
    log.write_text("sshd: accepted password for root\n")
    with pytest.raises(rootpaths.UnsafePath, match="not empty"):
        rootpaths.check(str(log), "log_file", os.getuid() + 1, os.getgid() + 1)
    (parent / "folder").mkdir()
    with pytest.raises(rootpaths.UnsafePath, match="not a file"):
        rootpaths.check(str(parent / "folder"), "log_file")
    with pytest.raises(rootpaths.UnsafePath, match="not a folder"):
        rootpaths.check(str(log), "jobs")


def test_a_path_from_roots_own_environment_is_not_asked_about(tmp_path, monkeypatch):
    rootpaths = _rootpaths(monkeypatch)
    odd = str(tmp_path / "anywhere")
    with pytest.raises(rootpaths.UnsafePath):
        rootpaths.check(odd, "jobs")
    monkeypatch.setenv("PLANETGEN_JOBS_DIR", odd)
    assert rootpaths.check(odd, "jobs") == odd
    with pytest.raises(rootpaths.UnsafePath):          # the variable does not vouch for a different path
        rootpaths.check(odd + "2", "jobs")


def test_the_checkout_is_an_allowed_parent_for_the_check_command(tmp_path):
    repo = tmp_path / "planetGen"
    repo.mkdir()
    ok = subprocess.run([sys.executable, "-I", DEPLOY_PATHS, "--check", "jobs", str(repo / "jobs"), str(repo)],
                        capture_output=True, text=True, check=False)
    assert ok.returncode == 0 and ok.stderr == ""
    refused = subprocess.run([sys.executable, "-I", DEPLOY_PATHS, "--check", "jobs", "/etc/cron.d/x", str(repo)],
                             capture_output=True, text=True, check=False)
    assert refused.returncode == 1 and refused.stderr.startswith("refused: jobs: /etc/cron.d/x")


def _fake_checkout_with_scripts(tmp_path, config):
    """A checkout holding the real scripts, so one that reads config.json reads the test's."""
    repo = tmp_path / "planetGen"
    shutil.copytree(APACHE_DIR, repo / "examples" / "apache", ignore=shutil.ignore_patterns("__pycache__"))
    (repo / "scripts").mkdir()
    shutil.copy(os.path.join(REPO_DIR, "scripts", "logrecord.sh"), repo / "scripts" / "logrecord.sh")
    (repo / "src" / "html").mkdir(parents=True)
    (repo / "config.json").write_text(json.dumps(config))
    envvars = tmp_path / "envvars"
    envvars.write_text("export APACHE_RUN_USER=www-data\nexport APACHE_RUN_GROUP=www-data\n")
    env = {k: v for k, v in os.environ.items() if not k.startswith("PLANETGEN_")}
    env.update(APACHE_ENVVARS=str(envvars), PLANETGEN_STATE_DIR=str(repo / "state"),
               PLANETGEN_BAND_TABLE_CACHE="")
    return repo, env


@needs_www_data
def test_create_cache_dir_leaves_a_config_json_folder_outside_the_allowed_parents_alone(tmp_path):
    victim = tmp_path / "victim"
    victim.mkdir()
    (victim / "keep").write_text("root's")
    repo, env = _fake_checkout_with_scripts(tmp_path, {"jobs": {"dir": str(victim)},
                                                       "tile_cache": {"dir": str(tmp_path / "tiles")}})
    proc = subprocess.run([str(repo / "examples" / "apache" / "create-cache-dir.sh")], env=env, capture_output=True,
                          text=True, check=False)
    assert proc.returncode == 0, proc.stderr
    assert "jobs" in proc.stderr + proc.stdout and "is not under a folder the install scripts may use" in proc.stderr + proc.stdout
    assert os.stat(victim).st_uid == 0 and os.stat(victim / "keep").st_uid == 0     # not re-owned
    assert not (tmp_path / "tiles").exists()                                           # not made
    assert os.stat(repo / "state").st_uid == _www_data()[0]                            # what is allowed still ran


@needs_www_data
def test_create_cache_dir_does_not_follow_a_link_that_config_json_names(tmp_path):
    target = tmp_path / "system"
    target.mkdir()
    base = tmp_path / "cache"
    base.mkdir()
    (base / "tiles").symlink_to(target)
    repo, env = _fake_checkout_with_scripts(tmp_path, {"tile_cache": {"dir": str(base / "tiles")}})
    env["PLANETGEN_ROOT_PATH_PARENTS"] = str(tmp_path)
    proc = subprocess.run([str(repo / "examples" / "apache" / "create-cache-dir.sh")], env=env, capture_output=True,
                          text=True, check=False)
    assert proc.returncode == 0, proc.stderr
    assert "symbolic link" in proc.stderr + proc.stdout
    assert os.stat(target).st_uid == 0


@needs_www_data
def test_create_cache_dir_still_makes_a_config_json_folder_under_an_allowed_parent(tmp_path):
    uid, gid = _www_data()
    srv = tmp_path / "srv"
    srv.mkdir(mode=0o755)
    repo, env = _fake_checkout_with_scripts(tmp_path, {"jobs": {"dir": str(srv / "jobs")},
                                                       "tile_cache": {"dir": str(srv / "tiles")}})
    env["PLANETGEN_ROOT_PATH_PARENTS"] = str(srv)
    proc = subprocess.run([str(repo / "examples" / "apache" / "create-cache-dir.sh")], env=env, capture_output=True,
                          text=True, check=False)
    assert proc.returncode == 0, proc.stderr
    for name in ("jobs", "tiles"):
        assert (os.stat(srv / name).st_uid, os.stat(srv / name).st_gid) == (uid, gid)


@needs_www_data
def test_set_permissions_does_not_chown_a_jobs_folder_config_json_points_at_a_system_folder(tmp_path):
    victim = tmp_path / "etc-like"
    victim.mkdir()
    (victim / "shadow").write_text("root's")
    repo = _make_checkout(tmp_path)
    (repo / "config.json").write_text(json.dumps({"jobs": {"dir": str(victim)}}))
    shutil.copytree(APACHE_DIR, repo / "examples" / "apache", dirs_exist_ok=True)
    (repo / "scripts").mkdir(exist_ok=True)
    shutil.copy(os.path.join(REPO_DIR, "scripts", "logrecord.sh"), repo / "scripts" / "logrecord.sh")
    proc = subprocess.run([str(repo / "examples" / "apache" / "set-permissions.sh"), str(repo)],
                          env={**{k: v for k, v in os.environ.items() if not k.startswith("PLANETGEN_")},
                               "APACHE_ENVVARS": str(_write_envvars(tmp_path))},
                          capture_output=True, text=True, check=False)
    assert proc.returncode == 0, proc.stderr
    assert "is not under a folder the install scripts may use" in proc.stderr + proc.stdout
    assert os.stat(victim).st_uid == 0 and os.stat(victim / "shadow").st_uid == 0 and os.stat(victim / "shadow").st_mode & 0o777 != 0o640


def _write_envvars(tmp_path):
    envvars = tmp_path / "envvars"
    envvars.write_text("export APACHE_RUN_USER=www-data\nexport APACHE_RUN_GROUP=www-data\n")
    return envvars


def test_log_locations_makes_nothing_at_a_log_path_config_json_puts_outside_the_allowed_folders(tmp_path, open_dir):
    elsewhere = open_dir / "etc" / "cron.d"
    result = _run_log_locations(tmp_path, config={"log_file": str(elsewhere / "evil.log"), "log_dir": str(elsewhere / "d")},
                                PLANETGEN_ROOT_PATH_PARENTS="/nonexistent")
    assert result.returncode == 0
    assert "is not under a folder the install scripts may use" in result.stderr
    assert not elsewhere.exists()


def test_every_root_script_asks_before_using_a_folder_from_config_json():
    """SEC.44: create-cache-dir.sh, set-permissions.sh, setup-debug-log.sh and the update log all call the check."""
    for name in ("create-cache-dir.sh", "set-permissions.sh", "setup-debug-log.sh"):
        assert "deploy-paths.py\" --check" in _code_lines(name) or "deploy-paths.py\" --check" in _read(name), name
    with open(os.path.join(REPO_DIR, "scripts", "deploy-common.sh"), encoding="utf-8") as f:
        assert "deploy-paths.py\" --check log_dir" in f.read()
    assert "chown -R -h" in _read("create-cache-dir.sh")


# --- SEC.44 follow-up: a user may install in a home folder on a shared machine ------------------------------------------

def test_a_home_folder_is_an_allowed_parent(monkeypatch):
    rootpaths = _rootpaths(monkeypatch)
    assert "/home" in rootpaths.ALLOWED_PARENTS and "/Users" in rootpaths.ALLOWED_PARENTS
    assert rootpaths.check("/home/nobody-such-user/planetGen/jobs", "jobs")
    assert rootpaths.check("/Users/nobody-such-user/planetGen/state/tiles", "cache")
    with pytest.raises(rootpaths.UnsafePath):
        rootpaths.check("/home/nobody-such-user/.ssh/jobs", "jobs")        # a hidden folder: never
    with pytest.raises(rootpaths.UnsafePath):
        rootpaths.check("/homework/jobs", "jobs")                          # only the folder itself, not a prefix


@pytest.fixture
def home(tmp_path, monkeypatch):
    """A fake /home: allowed parent whose user folders belong to people, not root."""
    base = tmp_path / "home"
    base.mkdir(mode=0o755)
    rootpaths = _rootpaths(monkeypatch)
    monkeypatch.setattr(rootpaths, "HOME_PARENTS", (str(base),))
    monkeypatch.setenv("PLANETGEN_ROOT_PATH_PARENTS", str(base))
    return rootpaths, base


@pytest.mark.skipif(os.geteuid() != 0, reason="needs root to give a folder to another user")
def test_a_users_own_home_folder_on_the_way_is_fine_unless_it_is_the_web_users_or_the_web_group_can_write_it(home):
    rootpaths, base = home
    alice = base / "alice"
    alice.mkdir(mode=0o750)
    os.chown(alice, 4242, 4242)
    web_uid, web_gid = 33, 33
    assert rootpaths.check(str(alice / "planetGen" / "jobs"), "jobs", web_uid, web_gid)
    os.chmod(alice, 0o770)                       # the user's own group may write: not the web group
    assert rootpaths.check(str(alice / "planetGen" / "jobs"), "jobs", web_uid, web_gid)
    os.chown(alice, 4242, web_gid)               # now the web group can: the web user could swap a link in
    with pytest.raises(rootpaths.UnsafePath, match="only its owner and root"):
        rootpaths.check(str(alice / "planetGen" / "jobs"), "jobs", web_uid, web_gid)
    os.chown(alice, web_uid, 4242)               # the web user's own folder
    os.chmod(alice, 0o755)
    with pytest.raises(rootpaths.UnsafePath, match="only its owner and root"):
        rootpaths.check(str(alice / "planetGen" / "jobs"), "jobs", web_uid, web_gid)


def test_the_other_checks_still_hold_in_a_home_folder(home, tmp_path):
    rootpaths, base = home
    (base / "alice").mkdir()
    (base / "alice" / "link").symlink_to(tmp_path)
    for bad in (base / "alice" / "link", base / "alice" / "link" / "x"):
        with pytest.raises(rootpaths.UnsafePath, match="symbolic link"):
            rootpaths.check(str(bad), "jobs")
    (base / "alice" / "data").mkdir()
    (base / "alice" / "data" / "mine").write_text("x")
    with pytest.raises(rootpaths.UnsafePath, match="not empty"):
        rootpaths.check(str(base / "alice" / "data"), "jobs", os.getuid() + 1, os.getgid() + 1)
    with pytest.raises(rootpaths.UnsafePath, match="not empty"):         # a whole home folder is not taken over either
        rootpaths.check(str(base / "alice"), "jobs", os.getuid() + 1, os.getgid() + 1)
    with pytest.raises(rootpaths.UnsafePath, match="hidden"):
        rootpaths.check(str(base / "alice" / ".ssh" / "jobs"), "jobs")


# --- scripts/enable-swap.sh (OPS.405) ----------------------------------------------------------------------------------

def _swap_script(tmp_path, fstab_lines, swap_on=True):
    """enable-swap.sh run as root against a fake fstab and a fake `swapon`: returns (exit status, the log it printed)."""
    scripts = tmp_path / "scripts"
    scripts.mkdir()
    shutil.copy(os.path.join(REPO_DIR, "scripts", "logrecord.sh"), scripts / "logrecord.sh")
    fstab = tmp_path / "fstab"
    fstab.write_text(fstab_lines)
    text = open(os.path.join(REPO_DIR, "scripts", "enable-swap.sh"), encoding="utf-8").read().replace("/etc/fstab", str(fstab))
    (scripts / "enable-swap.sh").write_text(text)
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    swapon = bin_dir / "swapon"
    swapon.write_text("#!/bin/sh\n" + ('echo "/swapfile  file 8G 0B -2"\n' if swap_on else "") + "exit 0\n")
    swapon.chmod(0o755)
    env = dict(os.environ, PATH=f"{bin_dir}:{os.environ['PATH']}")
    proc = subprocess.run(["bash", str(scripts / "enable-swap.sh")], env=env, capture_output=True, text=True, check=False)
    return proc.returncode, proc.stdout + proc.stderr


@pytest.mark.skipif(os.geteuid() != 0, reason="enable-swap.sh refuses to run unless root")
def test_swap_that_is_on_without_an_fstab_line_is_an_error_and_a_failed_exit(tmp_path):
    """OPS.405: swap that will not come back after a reboot is half the job undone: the record says ERROR and the status agrees."""
    status, log = _swap_script(tmp_path, "UUID=abc / ext4 defaults 0 1\n")
    assert status == 1 and "ERROR" in log and "will not come back after a reboot" in log


@pytest.mark.skipif(os.geteuid() != 0, reason="enable-swap.sh refuses to run unless root")
def test_swap_that_is_on_with_its_fstab_line_is_left_alone_and_succeeds(tmp_path):
    status, log = _swap_script(tmp_path, "/swapfile none swap sw 0 0\n")
    assert status == 0 and "ERROR" not in log
