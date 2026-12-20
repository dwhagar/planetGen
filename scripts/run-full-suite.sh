#!/usr/bin/env bash
# Runs planetGen's whole test suite on an Ubuntu (or Debian) machine and writes ONE result file to attach.
#
#     bash scripts/run-full-suite.sh              set the machine up, start the run in the background, and return at once
#     bash scripts/run-full-suite.sh resume       start again after a stop or a reboot: tests that passed are not run again
#     bash scripts/run-full-suite.sh status       what the run is doing now, and where the result file will be
#     bash scripts/run-full-suite.sh stop         stop the run (it can be resumed)
#     bash scripts/run-full-suite.sh report       write the result file from what the run has so far (also done when it ends)
#     bash scripts/run-full-suite.sh --production-db [start|resume]   the same, on this machine's own site database server (below)
#     bash scripts/run-full-suite.sh --console [COMMAND ...]   the run stays on this terminal and shows its progress live (below)
#     bash scripts/run-full-suite.sh --help       this text
#
# Run it from a git checkout of planetGen, as a normal user with sudo. The full suite takes hours: the script detaches itself, so a
# closed terminal or a dropped connection does not stop it. Everything lives in ~/planetgen-suite (PGSUITE_HOME to change): its own
# Python environment, its own Redis on port 6390 and the downloaded datasets. It never touches a running planetGen site's files or
# Redis. The tests need a MySQL server where a user may create and drop databases: the script makes the user `pgsuite` (a random
# password kept in ~/planetgen-suite/mysql-password), and the tests only create and drop databases of their own, named pgtest_,
# planetgen_test_, planetgen_a11y_ and planetgen_twice_. A machine that holds a live planetGen database is refused unless
# PGSUITE_ALLOW_SHARED=1 is set: prefer a machine that has none.
#
# --production-db (or PGSUITE_PRODUCTION_DB=1) is for a TEST machine that runs a planetGen site and where emptying or changing that site is
# acceptable: no refusal for a planetGen database, no `pgsuite` user and no Redis of its own. The suite uses the site's MySQL server and login
# (config.json's `mysql` section, PLANETGEN_CONFIG_FILE for another file, PLANETGEN_MYSQL_* in this shell over it), the site's Redis server
# (config.json's `redis.url`, PLANETGEN_REDIS_URL over it; database 0 is left alone, databases 1 to 15 are emptied) and the site's dataset
# folder (PLANETGEN_DATA_DIR, else /var/cache/planetgen/datasets, when you may write to it). It prints one warning line and the server it
# will use. The tests STILL build their own throwaway databases (pgtest_, planetgen_test_, planetgen_a11y_, planetgen_twice_) on that server and
# never read or write the site's `planetgen` or `planetgen_control` tables: a test builds its own schema and checks exact counts, which the
# real galaxy would fail. If the site's MySQL user cannot create databases and grant, the script gives it ALL ON *.* WITH GRANT OPTION.
#
# "test_install": true in config.json (or PLANETGEN_TEST_INSTALL=1) marks the install as a TEST install and does the same as --production-db
# every time, so the script no longer refuses the machine or warns about its database.
#
# --console [COMMAND ...] does not detach: the setup runs and then scripts/test.py runs in THIS terminal, its progress lines live, until it ends
# (Ctrl-C stops it, and `--console resume` or the same command with --resume continues it). COMMAND ... is whatever scripts/test.py takes
# (full, changed, quick, area web db, browser, failed, and its options such as -n 4); none means full. The log and the result file are written
# as for a detached run.
#
# The result file is ~/planetgen-suite/results/planetgen-suite-<host>-<date>.txt: the machine, the checkout, the end line (PASS or
# FAIL, how long, how many tests), every failing test with its verdict (passes alone, or FAILS ALONE) and the start of its report,
# and the end of the log. Attach that file. The full log stays beside it in ~/planetgen-suite/logs/.

set -u

HOME_DIR="${PGSUITE_HOME:-$HOME/planetgen-suite}"
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
LOG_DIR="$HOME_DIR/logs"
RESULT_DIR="$HOME_DIR/results"
VENV="$HOME_DIR/venv"
REDIS_PORT=6390
PIDFILE="$HOME_DIR/run.pid"

say() { printf 'run-full-suite: %s\n' "$*"; }
die() { printf 'run-full-suite: STOPPED: %s\n' "$*" >&2; exit 1; }

usage() { sed -n '2,/^$/p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'; }

PRODUCTION_DB="${PGSUITE_PRODUCTION_DB:-0}"
CONSOLE=0
TEST_ARGS=()
rest=()
while [ $# -gt 0 ]; do
  case "$1" in
    --production-db) PRODUCTION_DB=1 ;;
    --console) CONSOLE=1; shift; TEST_ARGS=("$@"); break ;;   # everything after --console is scripts/test.py's
    *) rest+=("$1") ;;
  esac
  shift
done
# "test_install" in config.json (PLANETGEN_TEST_INSTALL over it) marks a test install: the same as --production-db
if [ "$PRODUCTION_DB" != 1 ] && PGSUITE_CONFIG="${PLANETGEN_CONFIG_FILE:-$ROOT/config.json}" python3 - <<'PY'
import json, os, sys

value = os.environ.get("PLANETGEN_TEST_INSTALL")
if value is None:
    try:
        value = json.load(open(os.environ["PGSUITE_CONFIG"], encoding="utf-8")).get("test_install", False)
    except (OSError, ValueError, AttributeError):
        value = False
sys.exit(0 if str(value).strip().lower() in ("1", "true", "yes", "on") else 1)
PY
then PRODUCTION_DB=1; fi
export PGSUITE_PRODUCTION_DB="$PRODUCTION_DB"
export PGSUITE_CONSOLE="$CONSOLE"
# `--console resume [COMMAND ...]`: resume (or start) is the script's word, not scripts/test.py's
if [ "${TEST_ARGS[0]:-}" = resume ] || [ "${TEST_ARGS[0]:-}" = start ]; then rest+=("${TEST_ARGS[0]}"); TEST_ARGS=("${TEST_ARGS[@]:1}"); fi
if [ ${#TEST_ARGS[@]} -gt 0 ]; then PGSUITE_TEST_ARGS="${TEST_ARGS[*]}"; fi   # (the detached child inherits it)
export PGSUITE_TEST_ARGS="${PGSUITE_TEST_ARGS:-full}"
set -- ${rest[@]+"${rest[@]}"}

command_word="${1:-start}"
case "$command_word" in
  -h|--help|help) usage; exit 0 ;;
  start|resume|status|stop|report|_run) ;;
  *) printf 'run-full-suite: unknown option %s (try --help)\n' "$command_word" >&2; exit 2 ;;
esac

mkdir -p "$LOG_DIR" "$RESULT_DIR"

running() { [ -f "$PIDFILE" ] && kill -0 "$(cat "$PIDFILE" 2>/dev/null)" 2>/dev/null; }

# ---------------------------------------------------------------------------------------------------------------- the variables
# What the production flag reads: the site's MySQL login, Redis URL and dataset folder, as shell assignments.
production_settings() {
  PGSUITE_CONFIG="${PLANETGEN_CONFIG_FILE:-$ROOT/config.json}" python3 - <<'PY'
import json, os, shlex
from urllib.parse import urlsplit, urlunsplit

path = os.environ["PGSUITE_CONFIG"]
try:
    data = json.load(open(path, encoding="utf-8"))
except (OSError, ValueError):
    data = {}
mysql, redis = data.get("mysql") or {}, data.get("redis") or {}
env = os.environ
url = env.get("PLANETGEN_REDIS_URL") or redis.get("url") or "redis://127.0.0.1:6379/0"
parts = urlsplit(url)
site_db = parts.path.strip("/") or "0"
values = {
    "PROD_CONFIG": path if os.path.exists(path) else "(no config.json found: the defaults and the PLANETGEN_* variables)",
    "PROD_MYSQL_HOST": env.get("PLANETGEN_MYSQL_HOST") or mysql.get("host") or "127.0.0.1",
    "PROD_MYSQL_PORT": env.get("PLANETGEN_MYSQL_PORT") or mysql.get("port") or 3306,
    "PROD_MYSQL_USER": env.get("PLANETGEN_MYSQL_USER") or mysql.get("user") or "planetgen",
    "PROD_MYSQL_PASSWORD": env.get("PLANETGEN_MYSQL_PASSWORD") or mysql.get("password") or "",
    "PROD_REDIS_URL": urlunsplit(parts._replace(path="/0")),
    "PROD_REDIS_SITE_DB": site_db,
}
for key, value in values.items():
    print(f"{key}={shlex.quote(str(value))}")
PY
}

# The services the tests use: the script's own (MySQL user pgsuite, Redis on $REDIS_PORT, datasets under $HOME_DIR), or with
# --production-db the site's own. Sets MYSQL_HOST, MYSQL_PORT, MYSQL_USER, MYSQL_PASSWORD, REDIS_URL and DATA_DIR.
choose_services() {
  if [ "${PGSUITE_PRODUCTION_DB:-0}" != 1 ]; then
    MYSQL_HOST=127.0.0.1 MYSQL_PORT=3306 MYSQL_USER=pgsuite
    MYSQL_PASSWORD="$(cat "$HOME_DIR/mysql-password" 2>/dev/null || true)"
    REDIS_URL="redis://127.0.0.1:$REDIS_PORT/0"
    DATA_DIR="$HOME_DIR/datasets"
    return
  fi
  eval "$(production_settings)"
  MYSQL_HOST="$PROD_MYSQL_HOST" MYSQL_PORT="$PROD_MYSQL_PORT" MYSQL_USER="$PROD_MYSQL_USER" MYSQL_PASSWORD="$PROD_MYSQL_PASSWORD"
  REDIS_URL="$PROD_REDIS_URL"
  DATA_DIR="${PLANETGEN_DATA_DIR:-/var/cache/planetgen/datasets}"
  if ! { mkdir -p "$DATA_DIR" 2>/dev/null && [ -w "$DATA_DIR" ]; }; then DATA_DIR="$HOME_DIR/datasets"; DATA_NOTE=" (the site's folder is not writable by you, so the suite keeps its own copy)"; fi
}

export_test_variables() {
  choose_services
  export PLANETGEN_TEST_MYSQL_HOST="$MYSQL_HOST" PLANETGEN_TEST_MYSQL_PORT="$MYSQL_PORT" PLANETGEN_TEST_MYSQL_USER="$MYSQL_USER"
  export PLANETGEN_TEST_MYSQL_PASSWORD="$MYSQL_PASSWORD"
  export PLANETGEN_MYSQL_HOST="$MYSQL_HOST" PLANETGEN_MYSQL_PORT="$MYSQL_PORT" PLANETGEN_MYSQL_USER="$MYSQL_USER" PLANETGEN_MYSQL_PASSWORD="$MYSQL_PASSWORD"
  export PLANETGEN_TEST_REDIS_URL="$REDIS_URL"
  export PLANETGEN_DATA_DIR="$DATA_DIR"
  if [ "${PGSUITE_PRODUCTION_DB:-0}" = 1 ]; then
    # the servers are the site's: the preflight restarts one only by its own default (nothing, when it already answers)
    unset PLANETGEN_TEST_MYSQL_START PLANETGEN_TEST_REDIS_START
  else
    export PLANETGEN_TEST_MYSQL_START=true PLANETGEN_TEST_REDIS_START="redis-server --port $REDIS_PORT --daemonize yes --save '' --appendonly no --dir $HOME_DIR"
  fi
}

# --production-db: the one warning line and a plain statement of what the run will use (the password is never printed).
production_banner() {
  say "WARNING: --production-db: the suite runs on THIS machine's own site servers (a test machine only): it creates and drops test databases on the site's MySQL and EMPTIES Redis databases 1 to 15 (the site's database 0 is left alone)."
  say "  MySQL:    $MYSQL_USER@$MYSQL_HOST:$MYSQL_PORT (login from: $PROD_CONFIG); the tests create and drop only their own pgtest_*, planetgen_test_*, planetgen_a11y_* and planetgen_twice_* databases."
  say "  Redis:    $(printf '%s' "$REDIS_URL" | sed -E 's#(://)[^@/]*@#\1***@#'), databases 1 to 15 (site configured database: $PROD_REDIS_SITE_DB)"
  say "  Datasets: $DATA_DIR${DATA_NOTE:-}"
  say "  NOT used: the site's real 'planetgen' and 'planetgen_control' tables and its galaxy. A test builds its own schema and galaxy and checks exact counts, so the real data would fail it; this flag cannot change that."
  if [ "$PROD_REDIS_SITE_DB" != 0 ]; then say "  NOTE: the site's Redis URL names database $PROD_REDIS_SITE_DB: the suite uses 1 to 15 and so empties that database too."; fi
}

# --production-db: the site's MySQL login must connect, create and drop databases, and grant (one test makes a restricted user).
production_mysql_rights() {
  local current account name host
  if ! current="$(MYSQL_PWD="$MYSQL_PASSWORD" mysql -h "$MYSQL_HOST" -P "$MYSQL_PORT" -u "$MYSQL_USER" -N -e 'SELECT CURRENT_USER()' 2>&1)"; then
    die "the site's MySQL login ($MYSQL_USER@$MYSQL_HOST:$MYSQL_PORT, from $PROD_CONFIG) does not work: $current (give the right one in config.json, PLANETGEN_CONFIG_FILE or PLANETGEN_MYSQL_*)"
  fi
  # In place when a global grant has WITH GRANT OPTION and either ALL PRIVILEGES or (MySQL 8 and later list a full set one by one) CREATE and DROP among them.
  if MYSQL_PWD="$MYSQL_PASSWORD" mysql -h "$MYSQL_HOST" -P "$MYSQL_PORT" -u "$MYSQL_USER" -N -e 'SHOW GRANTS' 2>/dev/null \
      | grep -E ' ON \*\.\* TO .*WITH GRANT OPTION' | grep -Eq 'ALL PRIVILEGES|CREATE,.*DROP,|DROP,.*CREATE,'; then
    say "the site's MySQL user $current already has the rights the tests need"
    return
  fi
  case "$MYSQL_HOST" in 127.0.0.1|localhost|::1) ;; *) die "the site's MySQL user $current needs ALL PRIVILEGES ON *.* WITH GRANT OPTION on $MYSQL_HOST for the tests, and this script can only grant it on this machine" ;; esac
  name="${current%@*}"; host="${current##*@}"
  say "the site's MySQL user $current lacks the rights the tests need: granting ALL ON *.* WITH GRANT OPTION to it now with 'sudo mysql' (this machine's own MySQL, as root; nothing for you to do unless the next line says STOPPED)"
  $SUDO mysql -e "GRANT ALL ON *.* TO '$name'@'$host' WITH GRANT OPTION;" \
    || die "could not grant the rights to $current: 'sudo mysql' must log in as MySQL's root through the local socket. Run this yourself as a MySQL admin, then start the suite again: sudo mysql -e \"GRANT ALL ON *.* TO '$name'@'$host' WITH GRANT OPTION;\""
}

# -------------------------------------------------------------------------------------------------------------------- the report
write_report() {
  local stamp out
  stamp="$(date -u +%Y%m%d-%H%M%S)"
  out="$RESULT_DIR/planetgen-suite-$(hostname)-$stamp.txt"
  PGSUITE_ROOT="$ROOT" PGSUITE_LOG_DIR="$LOG_DIR" PGSUITE_RESULT_DIR="$RESULT_DIR" PGSUITE_OUT="$out" python3 - <<'PY'
import glob, json, os, platform, subprocess, time

root, log_dir, out = os.environ["PGSUITE_ROOT"], os.environ["PGSUITE_LOG_DIR"], os.environ["PGSUITE_OUT"]


def run(*command):
    try:
        return subprocess.run(command, cwd=root, capture_output=True, text=True, timeout=60).stdout.strip()
    except Exception as problem:
        return f"({problem})"


logs = sorted(glob.glob(os.path.join(log_dir, "run-*.log")), key=os.path.getmtime)
log_lines = open(logs[-1], encoding="utf-8", errors="replace").read().splitlines() if logs else []
ends = [line for line in log_lines if line.startswith(("PASS", "FAIL", "INTERRUPTED"))]
lines = []
add = lines.append
add("planetGen full test suite result")
add("Written: " + time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()) + " UTC (" + run("bash", "-c", "TZ=America/New_York date '+%-I:%M %p EST %m-%d'") + ")")
add("")
add("== Machine")
add("Host: " + platform.node() + "; " + run("bash", "-c", ". /etc/os-release 2>/dev/null; echo $PRETTY_NAME") + "; Python " + platform.python_version())
add("CPU cores: " + str(os.cpu_count()) + "; memory: " + run("bash", "-c", "free -m | awk '/Mem:/ {print $2 \" MB total, \" $7 \" MB available\"}'"))
add("Disk free here: " + run("bash", "-c", "df -h . | awk 'NR==2 {print $4}'"))
add("MySQL: " + run("bash", "-c", "mysqld --version 2>/dev/null || mysql --version"))
add("")
add("== Checkout")
add("Commit: " + run("git", "rev-parse", "HEAD") + " (" + run("git", "log", "-1", "--format=%s") + ")")
add("Branch: " + run("git", "rev-parse", "--abbrev-ref", "HEAD") + "; uncommitted changes: " + str(len(run("git", "status", "--porcelain").splitlines())) + " files")
version = run("python3", "-c", "import re;print(re.search(r'__version__\\s*=\\s*[\"\\']([^\"\\']+)', open('src/planetgen/_version.py').read()).group(1))")
add("Version: " + version)
add("")
add("== Result")
add("Log: " + (logs[-1] if logs else "(no run log)"))
add("End line: " + (ends[-1] if ends else "(the run has not ended: the failures below are the ones so far)"))
for line in log_lines:
    if line.startswith(("RESUM", "--- phase", "phase ", "--- failures", "preflight")) or "RESUMED" in line:
        add("  " + line[:220])
add("")
failed = {}
path = os.path.join(root, ".test-failures.jsonl")
try:
    for raw in open(path, encoding="utf-8"):
        try:
            record = json.loads(raw)
        except ValueError:
            continue
        failed.setdefault(record["nodeid"], record)
except OSError:
    pass
verdicts = {}
for line in log_lines:
    stripped = line.strip()
    for word in ("passes alone", "FAILS ALONE"):
        if stripped.startswith(word):
            verdicts[stripped.split()[2]] = word
add(f"== Failing tests: {len(failed)}")
if not failed:
    add("none recorded")
for nodeid, record in failed.items():
    add("")
    add(f"--- {nodeid}")
    add(f"    verdict: {verdicts.get(nodeid, '(not rerun alone yet)')}; {record.get('when')} {record.get('seconds')}s on {record.get('worker')}, load {record.get('load')}")
    text = (record.get("text") or "").splitlines()
    for line in text[:25] + (["    ..."] + text[-15:] if len(text) > 40 else text[25:]):
        add("    " + line[:200])
add("")
live = os.path.join(os.environ["PGSUITE_RESULT_DIR"], f"planetgen-suite-{platform.node()}-files-so-far.txt")
try:
    finished = [line.rstrip("\n") for line in open(live, encoding="utf-8", errors="replace") if line.startswith("FILE ")]
except OSError:
    finished = []
add(f"== Test files finished so far: {len(finished)} (the live list is {live}; each line was written when its file finished)")
for line in finished:
    if "failed" in line or " error" in line:
        add("  " + line[:260])
add("")
add("== End of the log (last 150 lines)")
lines.extend("  " + line[:220] for line in log_lines[-150:])
text = "\n".join(lines) + "\n"
if len(text) > 900_000:
    text = text[:450_000] + "\n... (cut: the full log is in " + log_dir + ") ...\n" + text[-400_000:]
open(out, "w", encoding="utf-8").write(text)
print(out)
PY
}

# ---------------------------------------------------------------------------------------------------------------------- status
if [ "$command_word" = status ]; then
  if running; then say "running (process $(cat "$PIDFILE"))"; else say "not running"; fi
  latest="$(ls -t "$LOG_DIR"/run-*.log 2>/dev/null | head -1)"
  if [ -n "$latest" ]; then
    say "log: $latest"
    tail -n 12 "$latest" | cut -c1-200
  fi
  latest_result="$(ls -t "$RESULT_DIR"/*.txt 2>/dev/null | head -1)"
  [ -n "$latest_result" ] && say "latest result file: $latest_result" || say "no result file yet (it is written when the run ends)"
  exit 0
fi

if [ "$command_word" = stop ]; then
  if running; then
    kill -TERM "-$(cat "$PIDFILE")" 2>/dev/null || kill -TERM "$(cat "$PIDFILE")" 2>/dev/null
    say "stop sent; 'bash scripts/run-full-suite.sh resume' continues it"
  else
    say "not running"
  fi
  exit 0
fi

if [ "$command_word" = report ]; then
  write_report
  exit 0
fi

# ------------------------------------------------------------------------------------------------------------- the run (detached)
if [ "$command_word" = _run ]; then
  export_test_variables
  [ "${PGSUITE_PRODUCTION_DB:-0}" = 1 ] && { eval "$(production_settings)"; production_banner; }
  cd "$ROOT" || exit 1
  # shellcheck disable=SC1091
  . "$VENV/bin/activate"
  resume_flag=""
  [ "${PGSUITE_RESUME:-0}" = 1 ] && resume_flag="--resume"
  # shellcheck disable=SC2086   # the words of PGSUITE_TEST_ARGS are scripts/test.py's arguments
  # each finished test file's line (and its failures' reports) is appended here at once, so a stopped or crashed run keeps what finished
  export PLANETGEN_FILE_RESULTS_LOG="$RESULT_DIR/planetgen-suite-$(hostname)-files-so-far.txt"
  console_flag=""
  [ "${PGSUITE_CONSOLE:-0}" = 1 ] && console_flag="--console"
  [ -n "${PGSUITE_CONSOLE_LOG:-}" ] && console_flag="--console --log $PGSUITE_CONSOLE_LOG"
  python scripts/test.py $PGSUITE_TEST_ARGS $resume_flag $console_flag
  code=$?
  echo "run-full-suite: test.py exited with $code"
  rm -f "$PIDFILE"
  bash "${BASH_SOURCE[0]}" report >/dev/null 2>&1
  exit "$code"
fi

# -------------------------------------------------------------------------------------------------------------- start or resume
if running; then
  die "a run is already going (process $(cat "$PIDFILE")); use status or stop"
fi
command -v apt-get >/dev/null 2>&1 || die "this script sets up Ubuntu or Debian (apt-get); on another system see INSTALL.md and docs/reference/testing.md"
if [ "$(id -u)" -eq 0 ]; then SUDO=""; else SUDO="sudo"; command -v sudo >/dev/null 2>&1 || die "run it as a user with sudo (or as root)"; fi
[ -d "$ROOT/.git" ] || die "run it from a git checkout of planetGen (git clone https://github.com/dwhagar/planetGen)"

PYTHON=""
for candidate in python3.13 python3.12 python3; do
  if command -v "$candidate" >/dev/null 2>&1 && "$candidate" -c 'import sys; sys.exit(0 if sys.version_info >= (3, 12) else 1)'; then PYTHON="$candidate"; break; fi
done
[ -n "$PYTHON" ] || die "planetGen needs Python 3.12 or newer; Ubuntu 24.04 has it (22.04 does not)"

say "installing the system packages (a few minutes the first time)"
$SUDO apt-get update -qq || die "apt-get update failed"
$SUDO env DEBIAN_FRONTEND=noninteractive apt-get install -y -qq git build-essential python3-venv python3-dev mysql-server redis-server curl >/dev/null \
  || die "apt-get install failed (git, build-essential, python3-venv, python3-dev, mysql-server, redis-server)"

# MySQL: running, with a user that may create and drop databases.
$SUDO systemctl start mysql >/dev/null 2>&1 || $SUDO service mysql start >/dev/null 2>&1
for _ in $(seq 1 60); do $SUDO mysqladmin ping >/dev/null 2>&1 && break; sleep 2; done
$SUDO mysqladmin ping >/dev/null 2>&1 || die "MySQL does not answer (sudo systemctl status mysql)"
if [ "$PRODUCTION_DB" != 1 ] && [ -z "${PGSUITE_ALLOW_SHARED:-}" ] && [ -n "$($SUDO mysql -N -e "SHOW DATABASES LIKE 'planetgen%'" 2>/dev/null | grep -Ev '^planetgen_(test|a11y|twice)_')" ]; then
  die "this machine's MySQL holds a planetGen database; run the suite on a machine without one, or use --production-db to run on the site's own servers (a test machine only), or set PGSUITE_ALLOW_SHARED=1 (the tests only touch their own pgtest_ and planetgen_test_ databases)"
fi
export_test_variables
if [ "$PRODUCTION_DB" = 1 ]; then
  # The site's own servers: its MySQL login (made able to create databases and grant) and its Redis; no pgsuite user, no Redis of our own.
  eval "$(production_settings)"
  production_banner
  production_mysql_rights
  $SUDO mysql -e "SET GLOBAL max_connections = 500;" >/dev/null 2>&1   # the parallel workers each hold some
  redis-cli -u "$REDIS_URL" ping >/dev/null 2>&1 || die "the site's Redis ($REDIS_URL) does not answer"
else
  if [ ! -s "$HOME_DIR/mysql-password" ]; then
    umask 077
    head -c 24 /dev/urandom | base64 | tr -d '/+=' | head -c 24 > "$HOME_DIR/mysql-password"
  fi
  password="$(cat "$HOME_DIR/mysql-password")"
  $SUDO mysql -e "CREATE USER IF NOT EXISTS 'pgsuite'@'127.0.0.1' IDENTIFIED BY '$password'; ALTER USER 'pgsuite'@'127.0.0.1' IDENTIFIED BY '$password'; GRANT ALL ON *.* TO 'pgsuite'@'127.0.0.1' WITH GRANT OPTION;" \
    || die "could not make the MySQL user pgsuite (sudo mysql must work)"
  # More connections than the default: the parallel workers each hold some.
  $SUDO mysql -e "SET GLOBAL max_connections = 500;" >/dev/null 2>&1

  # Redis: the suite's own, on port $REDIS_PORT.
  redis-cli -p "$REDIS_PORT" ping >/dev/null 2>&1 || redis-server --port "$REDIS_PORT" --daemonize yes --save '' --appendonly no --dir "$HOME_DIR" >/dev/null
  redis-cli -p "$REDIS_PORT" ping >/dev/null 2>&1 || die "Redis did not start on port $REDIS_PORT"
fi

# The Python environment and the packages (the same install the GitHub CI does).
if [ ! -x "$VENV/bin/python" ]; then "$PYTHON" -m venv "$VENV" || die "could not make the Python environment"; fi
# shellcheck disable=SC1091
. "$VENV/bin/activate"
say "installing the Python packages (several minutes the first time)"
pip install -q --upgrade pip >/dev/null 2>&1
(cd "$ROOT" && pip install -q -e ".[test,api,browser]") || die "pip install failed (see the lines above)"
python -m nltk.downloader words >/dev/null 2>&1
if ! python -c 'import playwright' 2>/dev/null; then say "PROBLEM: playwright is missing, the browser tests will not run"; else
  python -m playwright install chromium >/dev/null 2>&1
  $SUDO "$VENV/bin/python" -m playwright install-deps chromium >/dev/null 2>&1 || say "the browser's system libraries could not be installed; the browser tests may fail"
fi

# The datasets the tests read (the same list the CI fetches; the 3.3 GB infrared tables are replaced by small fixtures).
say "downloading the datasets (a few minutes the first time; kept for the next run)"
mkdir -p "$PLANETGEN_DATA_DIR"
keys="$(cd "$ROOT" && PYTHONPATH=src:src/tests python -c "from tests import lane_services; print(' '.join(lane_services.TEST_DATASETS), 'baraffe_isochrones')")"
for attempt in 1 2 3 4 5 6; do
  (cd "$ROOT" && PYTHONPATH=src python -m planetgen.cli.datasets fetch $keys) >/dev/null 2>&1 && break
  say "a dataset download failed (try $attempt of 6); waiting"; sleep $((attempt * 45))
done

# What a machine with this much memory and these cores can run without MySQL being killed (a 16-core, 16 GB VM running 12 workers lost MySQL to the
# kernel's out-of-memory killer 20 minutes in, and the slow generation tests then ran past their 900 s limit on shared cores): a safe worker count,
# MySQL protected from the killer and its buffer pool capped, and a note when the machine has no swap.
protect_machine() {
  local cores mem_mb swap_mb workers pid pool cap
  cores="$(nproc 2>/dev/null || echo 2)"
  mem_mb="$(awk '/MemAvailable/ {print int($2/1024)}' /proc/meminfo 2>/dev/null)"; mem_mb="${mem_mb:-0}"
  swap_mb="$(awk '/SwapTotal/ {print int($2/1024)}' /proc/meminfo 2>/dev/null)"; swap_mb="${swap_mb:-0}"
  # 1,500 MB a worker (the generation tests peak well above test.py's own 1,000 MB estimate) after 3,000 MB kept for MySQL, Redis and the system
  workers=$(( (mem_mb - 3000) / 1500 ))
  (( workers > cores )) && workers=$cores
  (( workers > 8 )) && workers=8
  (( workers < 2 )) && workers=2
  case " $PGSUITE_TEST_ARGS " in
    *" -n "*|*" --workers"*) say "workers: as you asked (${PGSUITE_TEST_ARGS})" ;;
    *) PGSUITE_TEST_ARGS="$PGSUITE_TEST_ARGS -n $workers"; export PGSUITE_TEST_ARGS
       say "workers: $workers (of $cores cores, $mem_mb MB free: 1,500 MB a worker after 3,000 MB kept for MySQL; -n N overrides)" ;;
  esac
  pid="$(pidof mysqld mariadbd 2>/dev/null | awk '{print $1}')"
  if [ -n "$pid" ] && [ -w "/proc/$pid/oom_score_adj" -o "$(id -u)" -eq 0 ]; then
    echo -500 | $SUDO tee "/proc/$pid/oom_score_adj" >/dev/null 2>&1 && say "MySQL (process $pid) is protected from the out-of-memory killer: under memory pressure the kernel ends a test worker first"
  fi
  pool="$($SUDO mysql -N -e 'SELECT @@innodb_buffer_pool_size' 2>/dev/null || true)"
  cap=$(( mem_mb / 4 * 1024 * 1024 ))
  if [ -n "$pool" ] && [ "$pool" -gt "$cap" ] 2>/dev/null && [ "$cap" -ge 134217728 ]; then
    $SUDO mysql -e "SET GLOBAL innodb_buffer_pool_size = $cap;" >/dev/null 2>&1 && say "MySQL's buffer pool cut from $(( pool / 1048576 )) MB to $(( cap / 1048576 )) MB for this run (a quarter of the free memory; it returns at MySQL's next restart)"
  fi
  if [ "$swap_mb" -lt 1024 ]; then
    say "NOTE: this machine has no swap. A little swap turns a memory spike into a slow test instead of a killed MySQL: sudo fallocate -l 4G /swapfile && sudo chmod 600 /swapfile && sudo mkswap /swapfile && sudo swapon /swapfile"
  fi
}
protect_machine

# Start the run, detached (or with --console on this terminal), with its own log.
log="$LOG_DIR/run-$(date -u +%Y%m%d-%H%M%S).log"
if [ "$command_word" = resume ]; then export PGSUITE_RESUME=1; else export PGSUITE_RESUME=0; fi
if [ "$CONSOLE" = 1 ]; then
  say "console run: scripts/test.py $PGSUITE_TEST_ARGS here, live; the log is $log (Ctrl-C stops it; 'bash scripts/run-full-suite.sh --console resume' continues it)"
  echo $$ >"$PIDFILE"
  trap 'rm -f "$PIDFILE"' EXIT
  if [ -t 1 ]; then
    # a terminal: test.py draws its live bars here and writes the plain lines to the log itself (--log), so no tee
    (cd "$ROOT" && PGSUITE_CONSOLE_LOG="$log" bash "${BASH_SOURCE[0]}" _run)
    code=$?
  else
    (cd "$ROOT" && bash "${BASH_SOURCE[0]}" _run) 2>&1 | tee "$log"
    code="${PIPESTATUS[0]}"
  fi
  say "finished with exit status $code; the result file is in $RESULT_DIR/"
  exit "$code"
fi
(cd "$ROOT" && setsid nohup bash "${BASH_SOURCE[0]}" _run >"$log" 2>&1 </dev/null & echo $! >"$PIDFILE")
sleep 3
say "started; it takes hours and keeps going when you close this window"
say "check on it:   bash scripts/run-full-suite.sh status"
say "when it ends the result file is written to: $RESULT_DIR/"
say "stopped or rebooted:   bash scripts/run-full-suite.sh resume"
