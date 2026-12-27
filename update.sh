#!/usr/bin/env bash
#
# update.sh
#
# Pulls the latest planetGen changes from git, then makes sure everything
# the site needs is present and usable -- without reinstalling anything
# that already is. Each step looks first and changes only what is
# missing, so running this on a server that's already current changes
# nothing (which matters for a scheduled caller, see
# `examples/maintenance/`, that may run it monthly for years):
#
#   1. Pulls (a `git reset --hard` to origin's branch tip, see below) and
#      puts back the executable bit on the repo's shell scripts and
#      `src/html/`'s Python files. A pull rewrites any changed file with
#      whatever mode is tracked in the repo, which has dropped that bit
#      before (CHANGELOG.md, versions 5.2.1 and 5.2.3 of 2026-09-06).
#   2. Checks every Python library the site needs by importing it with
#      the venv's python (/usr/local/planetgen/venv, OPS.45: the one
#      mod_wsgi, gunicorn and the CLI run under) and comparing its version
#      with setup.py's floor: `scripts/install-python-deps.sh --check`. The
#      venv is made, and the locked libraries installed, only when it is
#      missing or a library is missing, too old or broken. planetGen itself
#      is never reinstalled: the web app, the maintenance scripts and the
#      `planetgen` wrapper all run the checkout's code directly. Then the
#      caches made again from the database are wiped (OPS.329,
#      `planetgen.cli.clear_caches`), so the new code never reads what an
#      older one stored; the warm-up at the end fills them again.
#   3. The NLTK 'words' corpus: fetched only if it's missing. Then the static
#      data sets (GEN.548): `planetgen.cli.datasets fetch` downloads each file
#      once, checks its sha256 and keeps it in /var/cache/planetgen/datasets
#      (PLANETGEN_DATA_DIR), outside the checkout. A host that is down only
#      warns; bulk generation refuses to start until the next update has
#      fetched it (GEN.590). Every file's https URL is printed with what
#      happened to it (fetched, kept, failed and why), so the output says
#      where each piece comes from (GEN.600). Then the data of the References
#      pages (`scripts/build_reference_pages.py`, DOC.88), built from the
#      reference list and the stand-in registry; a failure only warns. Then
#      the fudge table check (`scripts/build_fudge_table.py --check-inputs`,
#      GEN.1317): says when the committed table was built from other files
#      than the checkout holds, and how many generator epochs have passed
#      since its matrix was measured; silent when current, warns only, and
#      never runs the matrix.
#   4. `planetgen.cli.migrate`: brings the database up to the current schema
#      (a no-op when it already is), with a progress bar. When a migration
#      is pending, it first asks (y/N, 30 seconds, default N) whether to
#      delete the galaxy data instead of migrating it; see
#      migrate_or_reset_db in scripts/deploy-common.sh. The update never
#      runs the population pass (OPS.7); run `planetgen population` by
#      hand when wanted.
#      Then it records the version key (OPS.13): one row per galaxy in the
#      control database, the last 10 kept; `planetgen versions` lists them.
#      The update does not run the math check (`planetgen check-math`, OPS.286): it is
#      advisory and cost as much as a run; the admin page runs it on request, the web app
#      checks at startup and the test gate runs it.
#      Last in this step: the settings a release retired are taken out of
#      config.json (OPS.235), and the mean system mass of each stored cluster
#      age is worked out for the galaxy's shape (`planetgen.cli.warm_shape`);
#      a failure of either only warns.
#   5. Apache's headers, deflate and wsgi modules: enabled only if not
#      already (mod_wsgi installed first if it's missing). On macOS, the
#      gunicorn launchd daemon instead: installed only if it's missing.
#   6. Ownership/permissions (`examples/apache/set-permissions.sh`, SEC.37):
#      the code (everything but the state and jobs folders) belongs to
#      root and is read-only to the web user, since this script runs git
#      and Python from it as root; only the state directory (which also
#      holds config.json), the jobs directory, the tile cache and the logs
#      belong to Apache's user (www-data:www-data). The bytecode is
#      compiled first, as root, because the web user cannot write it. The
#      virtual environment stays root's.
#   7. The tile cache and Generate jobs directories
#      (`examples/apache/create-cache-dir.sh`), and the debug and activity
#      logs (`examples/apache/setup-debug-log.sh`): each one's folder,
#      file, owner and mode, wherever config.json or the environment puts
#      it, and whether Apache's user can write it. A log it can't set up
#      only warns, with the commands that fix it (OPS.5).
#   8. Imports the web app as Apache's user, so anything still unusable
#      fails here instead of as a 500 (the secret key is set just before,
#      when none is).
#
# Then it checks the Redis server at config.json's redis.url (OPS.21: on
# Linux, at a local address, it is installed when missing and started when
# nothing answers) and its settings (OPS.48), puts the maintenance timers
# and the admin Update button's units in place (OPS.110, SEC.43), and says
# when the Apache or Redis example config changed in the pull (the admin's
# own copies are never edited).
#
# At the end it reloads what serves the site when that is running (OPS.8, OPS.29): Apache
# (after its own configtest; restarted only when step 5 just installed mod_wsgi), the
# planetgen-gunicorn unit on Linux, or the launchd gunicorn daemon on macOS, then checks
# that /api/health answers, at config.json's api_base_url and nowhere else (OPS.86: no address is guessed; with none configured the
# update stops before it changes the database). A failed step ends the update non-zero and prints the command
# to run by hand; a reload that worked but whose /api/health probe never got a good answer only warns and the site opens; nothing running prints the command and ends zero. A reload aborts a
# mod_wsgi request still running after about 4 seconds; touching src/html/wsgi.py does not.
#
# Once the code, the database, the permissions and Redis are in place it starts building
# the site's caches (`planetgen warm`, MAP.134, PERF.104 and PERF.127) in two stages, each in the
# foreground with a progress bar: stage 1 builds only the opening phase (the cluster field, the object index, the
# opening views, the first page of each list), what the reload and the health check need, then it waits 5 seconds
# (UPDATE_SETTLE_SECONDS), reloads, waits 10 seconds (HEALTH_SETTLE_SECONDS) and checks /api/health; stage 2 is the
# full warm-up (the sector, system and phenomenon pages, the search and the rest), which the update waits for, showing
# its bar, so the reload cannot interrupt it.
#
# Steps 2, 3 and 6 share their code with install.sh (scripts/), so the
# two can't disagree about what a working server needs. `sudo
# ./install.sh` is still there for a full reinstall.
#
# Before it changes anything (OPS.41, OPS.53) it takes the update guard
# (`planetgen.cli.update_guard`, DB.29): it lists every running or queued piece
# of work (Generate jobs, runs in the run record, queued jobs, the orbital
# update, the Galaxy Map warm-up) and stops, changing nothing, unless you
# agree to cancel them: --yes, or a y typed at the question on the terminal.
# Nobody to ask is a no: a run started by cron, one with no terminal, and 30
# seconds without an answer all stop it, with exit status 1, unless --yes was
# given. A run started by systemd (the monthly timer, the admin Update button)
# cancels everything it lists except what is generating new content (a
# Generate job, a generation run, a job on the generation queue), with a stop
# reason saying why; while anything is generating it changes nothing, exits 1
# and the next firing or press tries again. Then it closes the site (maintenance mode, cause
# "update") and nothing else can start until the update has finished. A good
# update opens the site again at the end; a failed one leaves it closed, says
# which step failed and how to open it (`python3 -m planetgen.cli.maintenance
# off`), because the database may be half migrated.
#
# A job that is stuck and will not stop (the guard waits for it and refuses)
# is cleared with --reset-jobs: before the guard it stops everything it lists,
# then empties the jobs table, the work lease and the
# Redis queues (`planetgen.cli.reset_jobs`, which can also be run alone). It
# asks nothing and cancels what is running, so it is the word to use when you
# know nothing needs to finish.
#
# --kill-all (PERF.186) is the full stop: before the guard it runs `planetgen queue stop-all --no-hold`, the same
# routine as the Stop everything button on the Queue page. It cancels every run and the Generate page's job, empties
# every queue, and ends every planetgen worker and command process on the host with the processes they started,
# including the ones nothing lists any more, and implies --yes. It is only run when you give it. It does
# not leave the stop-all hold on (the update's own lock keeps new work out, and the site works after it).
#
# Usage:
#   sudo ./update.sh [--yes] [--reset-jobs] [--kill-all]
#   sudo PYTHON=/usr/bin/python3.12 ./update.sh   (make the venv from another Python)
#
# Forces the checkout to match origin's branch tip even if there are
# uncommitted local changes to tracked files (a `git reset --hard` after
# fetching, rather than a `git pull`, which would otherwise refuse or
# conflict) -- a deployment server is meant to always run exactly what's
# on that branch, not whatever got hand-edited on it since. This never
# runs `git clean`, so untracked files -- most importantly `config.json`,
# which is gitignored precisely so it survives this -- are left alone.
#
# Runs on Linux (Apache with mod_wsgi) and macOS (gunicorn under launchd;
# docs/deployment/macos.md), both from the venv install-python-deps.sh
# makes, under macOS's bash 3.2 too.

set -euo pipefail

# The checkout this script is in: every path below is taken from it.
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# The update's own lines are log records (scripts/logrecord.sh) under the component "update"; they are also kept for
# update.log, which is written once the log folder is known (after step 2).
export LOG_COMPONENT=update
# shellcheck source=scripts/logrecord.sh
source "$SCRIPT_DIR/scripts/logrecord.sh"
log_summary_begin
log_file_begin
log_error_file_begin update.log     # every error of the run is also written to error.log (OPS.116), naming update.log
log_track_failures                  # ... and a command that stops the script is named in the error it ends with

# The options (see Usage above). ANSWER_YES is what the guard is given: --yes answers its question for the operator, and
# --kill-all implies it. An array, so that empty it adds no argument at all.
ANSWER_YES=()
RESET_JOBS=0
KILL_ALL=0
for arg in "$@"; do
    case "$arg" in
        --yes) ANSWER_YES=(--yes) ;;
        --reset-jobs) RESET_JOBS=1 ;;
        --kill-all) KILL_ALL=1; ANSWER_YES=(--yes) ;;
        *) log_error "unknown argument '$arg' (the options are --yes, --reset-jobs and --kill-all)."; exit 2 ;;
    esac
done

# The web app's folder, and the shared folder the NLTK 'words' corpus is kept in (step 3).
HTML_DIR="$SCRIPT_DIR/src/html"
NLTK_DATA_DIR="${PLANETGEN_NLTK_DATA_DIR:-/usr/local/share/nltk_data}"

# The update changes what only root may: the checkout, the virtual environment, Apache's modules and the systemd units.
if [[ $EUID -ne 0 ]]; then
    log_error "must be run as root, e.g.:"
    log_error "  sudo $0"
    exit 1
fi

# Every git command below works on this checkout; a copy that is not a git checkout has nothing to pull.
cd "$SCRIPT_DIR"

if ! git rev-parse --is-inside-work-tree >/dev/null 2>&1; then
    log_error "$SCRIPT_DIR is not a git checkout -- can't pull an update here."
    exit 1
fi

# The steps install.sh shares (scripts/deploy-common.sh), as this checkout has them before the pull; they are read
# again after it, so every later step runs the new copy.
# shellcheck source=scripts/deploy-common.sh
source "$SCRIPT_DIR/scripts/deploy-common.sh"

# OPS.301: a run started again by the pull (`reexec_when_script_changed`) already holds the guard, so its exit trap is set before anything else can stop it.
(( UPDATE_GUARD_HELD )) && trap finish_update_guard EXIT

# The Python the virtual environment is made from when step 2 has to make it: PYTHON when given, else Homebrew's python3
# on macOS, else python3 (or python) on the PATH. From step 2 on, every step runs the environment's own python instead.
PYTHON="${PYTHON:-$(default_python)}"
if [[ -z "$PYTHON" ]]; then
    log_error "no python3/python found on PATH."
    exit 1
fi

# OPS.41, OPS.53: the guard comes before the first change. The checkout may
# not have it yet (the first update that brings it), then it is taken right
# after the pull; without a virtual environment yet, after step 2.
UPDATE_STEP="starting"
export PLANETGEN_UPDATE_PID=$$
trap finish_update_guard EXIT
ensure_update_guard

log_stage 1 8 "Pulling the latest changes"

# Mode changes are not local edits: set-permissions.sh makes scripts and
# *.py files executable, which git (with core.fileMode on) would list.
# The state/ folder (the maintenance switch, the update lock) is the update's own, never a local edit (OPS.76).
# Untracked files are skipped: `reset --hard` never touches them, and there are always some (config.json, logs, caches).
dirty="$(git -c core.fileMode=false status --porcelain --untracked-files=no -- . ':(exclude)state')"
if [[ -n "$dirty" ]]; then
    log_warning "uncommitted local changes in $SCRIPT_DIR -- these will be overwritten:"
    log_warning "$dirty"
fi

# The branch to follow is the one checked out; a detached HEAD follows none.
branch="$(git rev-parse --abbrev-ref HEAD)"
if [[ "$branch" == "HEAD" ]]; then
    log_error "repository is in a detached HEAD state -- check out a branch first."
    exit 1
fi

# The commit and this script's checksum before the pull. The first lists the commits the pull brings (the closing notes
# compare with it too); the second tells whether the pull changed this script, which is then run again from its start
# (OPS.301).
before="$(git rev-parse HEAD)"
script_before="$(script_sum "$SCRIPT_DIR/update.sh")"
git fetch --quiet origin "$branch"
# `reset --hard` rather than `pull`: forces every tracked file to match
# origin's branch tip regardless of local commits or uncommitted edits,
# instead of failing on diverged history or a dirty working tree. Only
# touches tracked files -- unlike `git clean`, it never removes untracked
# files, so config.json (gitignored) and anything else local survives.
git reset --hard --quiet "origin/$branch"
after="$(git rev-parse HEAD)"

if [[ "$before" == "$after" ]]; then
    log_info "Already up to date ($before)."
else
    log_info "Updated $before..$after:"
    git log --oneline "$before..$after" | log_lines info
fi
reexec_when_script_changed "$SCRIPT_DIR/update.sh" "$script_before" "$@"      # OPS.301: right after the commits are listed
ensure_update_guard
# The scripts below are run directly, so this comes before any of them. Only regular files, and no folder of another
# owner is walked: the checkout holds the web user's own folders (state/, jobs/), and chmod follows a link it is handed,
# so a link planted there under a .sh name had root add execute bits to whatever it named (SEC.72).
code_owner="$(ls -ld "$SCRIPT_DIR" | awk '{print $3}')"
find "$SCRIPT_DIR" -type d ! -user "$code_owner" -prune -o -type f -name '*.sh' -exec chmod +x {} +
find "$HTML_DIR" -type d ! -user "$code_owner" -prune -o -type f -name '*.py' -exec chmod +x {} +

# Again, now that the pull may have changed it.
# shellcheck source=scripts/deploy-common.sh
source "$SCRIPT_DIR/scripts/deploy-common.sh"

# Warnings only: a host with no swap, or one where a memory guard may end a work unit (scripts/deploy-common.sh).
warn_if_no_swap
warn_if_memory_guard

log_stage 2 8 "Checking the Python libraries"
# The virtual environment and its libraries: --check installs only what is missing, too old or broken. Then every step
# runs the environment's python, and the update's log and the error log are opened in the log folder the new code names.
PYTHON="$PYTHON" bash "$SCRIPT_DIR/scripts/install-python-deps.sh" --check
use_site_python
start_update_log
start_error_log
ensure_update_guard required
# OPS.86: the address the update asks whether the site answers is config.json's api_base_url; missing, it stops here
# (before the database is touched) and says so, instead of falling back to a loopback address.
resolve_api_health || { log_error "set api_base_url in config.json, then run the update again."; exit 1; }
log_info "The API address (api_base_url in config.json) is ${API_HEALTH_URL%/health}; the update asks only that address."

wipe_generated_caches      # OPS.329: before anything is migrated or built; the guard is held, so no job or whole-map build is writing them

log_stage 3 8 "Checking the NLTK 'words' corpus and the downloaded data sets"
ensure_nltk_words "$NLTK_DATA_DIR"
ensure_datasets
build_reference_pages
check_fudge_table

# OPS.271: every run is a row in the control database's ledger, so the database is migrated before anything runs.
log_stage 4 8 "Migrating the configured MySQL database to the current schema"
migrate_or_reset_db
record_version_key
retire_config_options
warm_shape_means

log_stage 5 8 "Checking Apache's modules (macOS: the gunicorn daemon)"
# Set to 1 when this step installs or enables mod_wsgi: Apache only loads it on a restart, so the reload at the end
# restarts Apache instead.
APACHE_NEEDS_RESTART=0
if is_macos; then
    ensure_gunicorn_daemon
else
    ensure_apache_modules
fi

log_stage 6 8 "Setting ownership/permissions: the code belongs to root, read-only to Apache's user"
# The web user cannot write __pycache__ in a tree that is not its own: compile here, as root, so its requests start fast.
"$PYTHON" -m compileall -q "$SCRIPT_DIR/src" >/dev/null 2>&1 \
    || log_warning "compiling the bytecode failed; the web app still runs, a little slower to start."
PYTHON="$PYTHON" "$SCRIPT_DIR/examples/apache/set-permissions.sh" "$SCRIPT_DIR"

log_stage 7 8 "Checking the cache, jobs and debug log locations"
# The folders the web app writes (the tile cache, the Generate jobs, the state, the kept star tables and numba's
# compiled code), each made when missing and given to Apache's user.
PYTHON="$PYTHON" "$SCRIPT_DIR/examples/apache/create-cache-dir.sh"
# The logs never stop an update (OPS.5): setup-debug-log.sh warns, with
# the commands that fix it, for anything it can't set up itself.
PYTHON="$PYTHON" "$SCRIPT_DIR/examples/apache/setup-debug-log.sh" \
    || log_warning "the log setup didn't finish (see above); the update carries on."

# Set the secret key if none is (never printed); as Apache's user so the web app can read it.
set_secret_key

log_stage 8 8 "Checking that the web app imports"
check_app_imports

log_info "Checking the Redis server (config.json's redis.url):"
ensure_redis
check_redis_settings

# OPS.110: the maintenance timers and (SEC.43) the admin Update button's units, rendered for this checkout and venv (Linux, systemd).
install_maintenance_units || log_warning "the maintenance units were not all set up (see above); the deploy carries on."

# OPS.435: the job engine runs on the code it started with. When the pull changed code it serves (anything not listed in scripts/data/engine_unaffected_paths.txt) its unit is stopped here, after the guard
# drained the runs and the migration ran, and started again before the guard ends; a pull that changed only pages, notes or tests leaves it running.
ENGINE_STOPPED=0
ENGINE_RESTARTED=0
ENGINE_NOTE="job engine left running (the pull did not change what it runs)"
if engine_service_active; then
    if engine_needs_restart "$before" "$after"; then
        stop_engine_service
    fi
else
    ENGINE_NOTE="job engine not installed or not running as a service"
fi

# The closing notes: an example config the pull changed, data sets still missing, References pages or a fudge table that
# could not be built, and the population pass, which the update never runs (OPS.7).
note_changed_example_configs "$before" "$after"
if [[ "$DATASETS_MISSING" == 1 ]]; then
    log_warning "some data sets could not be downloaded (step 3): bulk generation refuses to start until they are."
fi
if [[ "${REFERENCE_PAGES_FAILED:-0}" == 1 ]]; then
    log_warning "the References pages could not be built (step 3): /references may show old numbers."
fi
if [[ "${FUDGE_TABLE_FAILED:-0}" != 0 ]]; then
    log_warning "the fudge table was not built from the files in this checkout (step 3): run 'python3 scripts/build_fudge_table.py'."
fi
log_info "The update doesn't run the population pass (species, civilizations, territories); when wanted:"
log_info "  planetgen population && planetgen territories"
# A pull that brought nothing, with no new mod_wsgi to load, needs no reload. Otherwise the opening part of the warm-up
# is built first, then the site is reloaded and asked for /api/health.
if [[ "$before" == "$after" ]] && (( ! APACHE_NEEDS_RESTART )); then
    log_notice "Nothing new was pulled."
    SITE_NOTE="nothing new was pulled"
else
    UPDATE_STEP="building what the reload and the health check need (cache warm-up, part 1)"
    run_warm_stage 1 2 "what the reload and the health check need" opening
    log_info "The update steps are finished: waiting ${UPDATE_SETTLE_SECONDS:-5} seconds before reloading the site."
    sleep "${UPDATE_SETTLE_SECONDS:-5}"
    UPDATE_STEP="reloading what serves the site and checking that it answers /api/health"
    # The reload's status: 0 reloaded and answering, 1 a step failed, 2 nothing that serves the site is running,
    # 3 reloaded but /api/health never answered well.
    reload_status=0
    reload_web_if_running || reload_status=$?
    restart_console_service
    if (( reload_status == 0 )); then
        if (( APACHE_NEEDS_RESTART )); then
            log_notice "Site reloaded: mod_wsgi was just installed, so Apache was restarted to load it."
            SITE_NOTE="site reloaded (Apache restarted for the new mod_wsgi) and answering at $(date '+%H:%M:%S %Z')"
        else
            log_notice "Site reloaded: running the new code."
            SITE_NOTE="site reloaded and answering at $(date '+%H:%M:%S %Z')"
        fi
    elif (( reload_status == 1 )); then
        log_error "The site was not reloaded cleanly (see the warning above); the old code may still be serving."
        print_reload_commands >&2
        exit 1
    elif (( reload_status == 3 )); then
        # The migration finished (step 4) and the reload itself succeeded: only the probe got no good answer, which
        # can be the address's fault (another virtual host, no https listener) as much as the app's. The site opens.
        log_warning "the site was reloaded but /api/health did not answer well (see the warning above); the database is migrated and current, so the site is opened. Check it by hand."
        SITE_NOTE="site reloaded at $(date '+%H:%M:%S %Z'), /api/health did not answer well"
    else
        log_notice "Nothing that serves the site is running, so nothing was reloaded. When it is, run:"
        SITE_NOTE="nothing that serves the site is running"
        print_reload_commands
    fi
fi

# Stage 2 (Boss, 11-01 EDT): the full warm-up, after the reload and the health check, so nothing can interrupt it; the
# update stays up, showing its bar, until it ends. The update is over as far as the site goes (the guard is released and
# the site opens) before it starts, so the site is not closed for the length of the warm-up.
start_engine_service        # OPS.435: before the guard ends, so the engine begins on the new code the moment the lock is gone and carries on the runs the guard resumes
if (( UPDATE_GUARD_HELD )); then
    update_guard end --pid "$$" && UPDATE_GUARD_HELD=0
fi
wait_for_engine_service 60
UPDATE_STEP="building the site's caches (cache warm-up, part 2)"
run_warm_stage 2 2 "the full warm-up"

# The last thing on the screen (OPS.100): how long it took, what it brought, and every warning raised, repeated.
CODE_VERSION="$(sed -n 's/^__version__ = "\(.*\)"$/\1/p' "$SCRIPT_DIR/src/planetgen/_version.py" | head -n 1)"
log_summary "Update" "code ${CODE_VERSION:-unknown} (schema v${DB_SCHEMA_VERSION:-unknown}), ${SITE_NOTE:-the site was not reloaded}, ${ENGINE_NOTE:-job engine not checked}, ${CACHES_WIPED:-the caches were not wiped}, ${WARM_RESULT:-no cache warm-up}"
