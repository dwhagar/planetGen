#!/usr/bin/env bash
#
# examples/apache/create-cache-dir.sh
#
# Creates the folders the web app writes and gives them to Apache's worker user (on macOS, _www), so the web app can
# write to them: the Galaxy Map's on-disk tile cache (src/planetgen/web/lib/tilecache.py), the admin Generate page's
# jobs folder (src/planetgen/web/jobs.py), the state folder (the maintenance switch, planetgen.admin.maintenance, and the
# backups), the kept bright-star sampling tables (planetgen.generation.band_table_cache) and numba's compiled kernels.
# Runs on Linux and macOS. Safe to run again: a folder that exists only has its owner and mode set again, and nothing in
# it is deleted except the jobs folder's old galaxy settings (ADM.50, below). Called by install.sh and update.sh, step 7
# of each.
#
# Usage:
#   sudo examples/apache/create-cache-dir.sh [cache-dir]
#
# Without an argument the directory is the one the web interface will use:
# `PLANETGEN_TILE_CACHE_DIR` if this shell has it, else config.json's
# `tile_cache.dir`, else /var/cache/planetgen/tiles. Nothing is created
# when `cache.max_mb` is 0 (the disk cache is off). A directory set
# only through a `SetEnv PLANETGEN_TILE_CACHE_DIR` in the Apache vhost
# isn't visible here, so pass it as the argument.
#
# Given an argument, it makes only that folder, as the tile cache, and leaves the other folders alone.

set -euo pipefail

# The lines this script prints are log records (OPS.98): a time, a severity and a component on every one.
LOG_COMPONENT="${LOG_COMPONENT:-cache-dir}"
export LOG_COMPONENT
# shellcheck source=scripts/logrecord.sh
source "$(dirname "${BASH_SOURCE[0]}")/../../scripts/logrecord.sh"

# This script's folder (examples/apache) and the checkout it is in.
APACHE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(cd "$APACHE_DIR/../.." && pwd)"

# Root only: giving a folder to another user (chown) needs root.
if [[ $EUID -ne 0 ]]; then
    log_error "must be run as root (needs chown), e.g.:"
    log_error "  sudo $0 $*"
    exit 1
fi

# The tile cache folder given as the argument, if any. The jobs and state folders are read from deploy-paths.py
# below, and only when no argument was given.
CACHE_DIR="${1:-}"
JOBS_DIR=""
STATE_DIR=""
# The python that runs deploy-paths.py: the caller's $PYTHON (install.sh and update.sh pass the environment's), else
# the first python3 or python on PATH.
PYTHON="${PYTHON:-$(command -v python3 || command -v python || true)}"
if [[ -z "$PYTHON" ]]; then
    log_error "no python3/python found on PATH."
    exit 1
fi
if [[ -z "$CACHE_DIR" ]]; then
    # This runs as root, and root never runs code Apache's user could have planted, so nothing of the package is
    # imported: deploy-paths.py reads config.json with the standard library alone. Python runs isolated (-I): neither
    # the script's folder, the current folder nor the user's site-packages is on sys.path, and every PYTHON* variable
    # is ignored. It prints the tile cache directory (empty when the disk cache is off), the jobs directory and the
    # state directory, one per line.
    {
        IFS= read -r CACHE_DIR || true
        IFS= read -r JOBS_DIR || true
        IFS= read -r STATE_DIR || true
    } < <(cd / && "$PYTHON" -I "$APACHE_DIR/deploy-paths.py" "$REPO_DIR")
    # Both always have a value (a default when nothing names them), so an empty one means deploy-paths.py failed.
    if [[ -z "$JOBS_DIR" || -z "$STATE_DIR" ]]; then
        log_error "could not read the jobs and state directories from config.json (see above)."
        exit 1
    fi
fi

# Apache's user and group (detect_apache_group, from apache-identity.sh), who are given every folder below.
# shellcheck source=examples/apache/apache-identity.sh
source "$APACHE_DIR/apache-identity.sh"
if ! read -r APACHE_USER APACHE_GROUP < <(detect_apache_group) || [[ -z "${APACHE_GROUP:-}" ]]; then
    log_error "couldn't work out Apache's user and group (see above); nothing was changed."
    exit 1
fi

# SEC.44: config.json is the web user's file, so a folder it names is not made, moved into or given to the web user unless
# rootpaths.py allows it (under an allowed parent, no symbolic link, nothing of the system's). A folder from root's own
# environment, or given as the argument, is the operator's and is not asked about.
# $1 is what the folder is ("cache" or "jobs"; empty for the folder given as the argument) and $2 the folder. Returns 0
# when the folder may be used; otherwise it logs why not, as warnings, and returns 1.
path_allowed() {
    local why
    # The argument's folder is not asked about.
    [[ -n "${1:-}" ]] || return 0
    # deploy-paths.py asks rootpaths.py; a refusal comes back as "refused: " and the reason.
    if why="$(cd / && "$PYTHON" -I "$APACHE_DIR/deploy-paths.py" --check "$1" "$2" "$REPO_DIR" "$APACHE_USER" "$APACHE_GROUP" 2>&1)"; then
        return 0
    fi
    log_warning "${why#refused: }"
    log_warning "  Nothing was created, moved or re-owned there. Name a folder under /var/lib, /var/cache, /var/log or /srv in config.json,"
    log_warning "  or set the variable for it in root's shell, then run sudo ./update.sh again."
    return 1
}

# The tile cache. Parents (e.g. /var/cache/planetgen) stay root-owned and world-traversable;
# only the cache directory itself belongs to Apache. A folder read from config.json is checked as "cache"; the
# argument's folder is not checked.
if [[ -z "$CACHE_DIR" ]]; then
    log_info "Tile cache is off (cache.max_mb is 0) -- nothing to create."
elif ! path_allowed "$([[ -z "${1:-}" ]] && echo cache)" "$CACHE_DIR"; then
    # Refused: path_allowed said why, and nothing is made or changed.
    :
else
    # Made when missing, then everything in it is given to Apache's user (-R), a symbolic link itself and never what it
    # points to (-h). Mode 750: Apache's user may write it, its group may only list and enter it, and others may not
    # enter it.
    mkdir -p "$CACHE_DIR"
    chown -R -h "$APACHE_USER:$APACHE_GROUP" "$CACHE_DIR"
    chmod 750 "$CACHE_DIR"
    log_info "Tile cache: $CACHE_DIR (owned by $APACHE_USER:$APACHE_GROUP)"
fi

# The admin Generate page's background jobs (src/planetgen/web/jobs.py):
# PLANETGEN_JOBS_DIR, else config.json's jobs.dir, else
# /var/lib/planetGen/jobs. Only when no tile cache directory was given as
# the argument, since that argument names the tile cache alone. Jobs left
# in the old default, /var/lib/planetgen/jobs (OPS.19: it differs from the
# checkout's folder only by case), move into the new one first.
if [[ -z "${1:-}" ]] && path_allowed jobs "$JOBS_DIR"; then
    (cd / && "$PYTHON" -I "$APACHE_DIR/deploy-paths.py" --move-old-jobs "$JOBS_DIR")
    # ADM.50: the galaxy settings files are gone; delete the folder older versions left here.
    (cd / && "$PYTHON" -I "$APACHE_DIR/deploy-paths.py" --remove-galaxy-settings "$JOBS_DIR")
    # Made when missing, given to Apache's user (the folder itself, not what is in it) and set to mode 750, as the tile
    # cache is.
    mkdir -p "$JOBS_DIR"
    chown "$APACHE_USER:$APACHE_GROUP" "$JOBS_DIR"
    chmod 750 "$JOBS_DIR"
    log_info "Generate jobs: $JOBS_DIR (owned by $APACHE_USER:$APACHE_GROUP)"
fi

# The state directory: the maintenance switch (planetgen.admin.maintenance) and the backup archives
# (planetgen.backup), which the web app's admin pages and
# `planetgen warm` (Apache's user) write. The install folder above is root's, so a file beside it can
# be read but never replaced by the web app. The group may write too (mode 770, never world-writable) so an
# operator in the web group can use `python3 -m planetgen.cli.maintenance`. It is not checked as the folders above are:
# it never comes from config.json (PLANETGEN_STATE_DIR in this shell, else /var/lib/planetGen/state).
if [[ -z "${1:-}" ]]; then
    mkdir -p "$STATE_DIR"
    chown "$APACHE_USER:$APACHE_GROUP" "$STATE_DIR"
    chmod 770 "$STATE_DIR"
    log_info "State (maintenance switch, backups): $STATE_DIR (owned by $APACHE_USER:$APACHE_GROUP)"
fi

# The kept bright-star sampling tables (planetgen.generation.band_table_cache, PERF.188): the first sector fill of a galaxy builds hundreds of them
# (267 s and 1.8 GB) and reads them back from here in 36 s and 0.5 GB. The workers (Apache's user) write the folder; the program keeps one code
# version's tables in it and removes the rest. PLANETGEN_BAND_TABLE_CACHE, if this shell has it, names another folder, or none when empty.
if [[ -z "${1:-}" ]]; then
    # A dash and not ":-" in the expansion: a variable that is set but empty stays empty, and then no folder is made.
    BAND_TABLE_DIR="${PLANETGEN_BAND_TABLE_CACHE-/var/cache/planetgen/band-tables}"
    if [[ -n "$BAND_TABLE_DIR" ]]; then
        mkdir -p "$BAND_TABLE_DIR"
        chown "$APACHE_USER:$APACHE_GROUP" "$BAND_TABLE_DIR"
        chmod 750 "$BAND_TABLE_DIR"
        log_info "Kept star tables: $BAND_TABLE_DIR (owned by $APACHE_USER:$APACHE_GROUP)"
    fi
fi

# numba's compiled kernels (planetgen/__init__.py, NUMBA_CACHE_DEFAULT): the code tree is root's and read-only to Apache's user (SEC.37), so numba
# cannot cache beside the source. The workers (Apache's user) write this folder.
if [[ -z "${1:-}" ]]; then
    NUMBA_DIR="/var/cache/planetgen/numba"
    mkdir -p "$NUMBA_DIR"
    # Everything in it too: a run of root's (the update's warm-up) once made numba's subfolders here, and the workers then could not write them ("no locator
    # available"); root's runs now use `$NUMBA_DIR-root`, and this gives back what is left.
    chown -R "$APACHE_USER:$APACHE_GROUP" "$NUMBA_DIR"
    chmod 750 "$NUMBA_DIR"
    log_info "Compiled kernels (numba): $NUMBA_DIR (owned by $APACHE_USER:$APACHE_GROUP)"
fi
