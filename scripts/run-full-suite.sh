#!/usr/bin/env bash
# Runs planetGen's whole test suite on an Ubuntu (or Debian) machine and writes ONE result file to attach.
#
#     bash scripts/run-full-suite.sh              set the machine up, start the run in the background, and return at once
#     bash scripts/run-full-suite.sh resume       start again after a stop or a reboot: tests that passed are not run again
#     bash scripts/run-full-suite.sh status       what the run is doing now, and where the result file will be
#     bash scripts/run-full-suite.sh stop         stop the run (it can be resumed)
#     bash scripts/run-full-suite.sh report       write the result file from what the run has so far (also done when it ends)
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

command_word="${1:-start}"
case "$command_word" in
  -h|--help|help) usage; exit 0 ;;
  start|resume|status|stop|report|_run) ;;
  *) printf 'run-full-suite: unknown option %s (try --help)\n' "$command_word" >&2; exit 2 ;;
esac

mkdir -p "$LOG_DIR" "$RESULT_DIR"

running() { [ -f "$PIDFILE" ] && kill -0 "$(cat "$PIDFILE" 2>/dev/null)" 2>/dev/null; }

# ---------------------------------------------------------------------------------------------------------------- the variables
export_test_variables() {
  local password
  password="$(cat "$HOME_DIR/mysql-password" 2>/dev/null || true)"
  export PLANETGEN_TEST_MYSQL_HOST=127.0.0.1 PLANETGEN_TEST_MYSQL_PORT=3306 PLANETGEN_TEST_MYSQL_USER=pgsuite
  export PLANETGEN_TEST_MYSQL_PASSWORD="$password"
  export PLANETGEN_MYSQL_HOST=127.0.0.1 PLANETGEN_MYSQL_PORT=3306 PLANETGEN_MYSQL_USER=pgsuite PLANETGEN_MYSQL_PASSWORD="$password"
  export PLANETGEN_TEST_REDIS_URL="redis://127.0.0.1:$REDIS_PORT/0"
  export PLANETGEN_DATA_DIR="$HOME_DIR/datasets"
  export PLANETGEN_TEST_MYSQL_START=true PLANETGEN_TEST_REDIS_START="redis-server --port $REDIS_PORT --daemonize yes --save '' --appendonly no --dir $HOME_DIR"
}

# -------------------------------------------------------------------------------------------------------------------- the report
write_report() {
  local stamp out
  stamp="$(date -u +%Y%m%d-%H%M%S)"
  out="$RESULT_DIR/planetgen-suite-$(hostname)-$stamp.txt"
  PGSUITE_ROOT="$ROOT" PGSUITE_LOG_DIR="$LOG_DIR" PGSUITE_OUT="$out" python3 - <<'PY'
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
  cd "$ROOT" || exit 1
  # shellcheck disable=SC1091
  . "$VENV/bin/activate"
  resume_flag=""
  [ "${PGSUITE_RESUME:-0}" = 1 ] && resume_flag="--resume"
  python scripts/test.py full $resume_flag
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
if [ -z "${PGSUITE_ALLOW_SHARED:-}" ] && [ -n "$($SUDO mysql -N -e "SHOW DATABASES LIKE 'planetgen%'" 2>/dev/null | grep -Ev '^planetgen_(test|a11y|twice)_')" ]; then
  die "this machine's MySQL holds a planetGen database; run the suite on a machine without one, or set PGSUITE_ALLOW_SHARED=1 (the tests only touch their own pgtest_ and planetgen_test_ databases)"
fi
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
export_test_variables
redis-cli -p "$REDIS_PORT" ping >/dev/null 2>&1 || redis-server --port "$REDIS_PORT" --daemonize yes --save '' --appendonly no --dir "$HOME_DIR" >/dev/null
redis-cli -p "$REDIS_PORT" ping >/dev/null 2>&1 || die "Redis did not start on port $REDIS_PORT"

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

# Start the run, detached, with its own log.
log="$LOG_DIR/run-$(date -u +%Y%m%d-%H%M%S).log"
if [ "$command_word" = resume ]; then export PGSUITE_RESUME=1; else export PGSUITE_RESUME=0; fi
(cd "$ROOT" && setsid nohup bash "${BASH_SOURCE[0]}" _run >"$log" 2>&1 </dev/null & echo $! >"$PIDFILE")
sleep 3
say "started; it takes hours and keeps going when you close this window"
say "check on it:   bash scripts/run-full-suite.sh status"
say "when it ends the result file is written to: $RESULT_DIR/"
say "stopped or rebooted:   bash scripts/run-full-suite.sh resume"
