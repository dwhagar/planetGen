#!/usr/bin/env bash
#
# datasets.sh (OPS.330)
#
# Downloads the static data sets the generator reads (GEN.548), the same step `update.sh` and `install.sh` run in
# their stage 3 (`ensure_datasets` in scripts/deploy-common.sh, which runs `python3 -m planetgen.cli.datasets fetch`),
# on its own: no pull, no migration, no guard and no reload. Use it when a data set shows missing (the Generate page's
# data check, or the end of an update said a host did not answer), or after copying the server to a new machine.
#
# Each file is downloaded once into /var/cache/planetgen/datasets (PLANETGEN_DATA_DIR), checked against the
# sha256 in the catalogue and kept; a file already there is kept and not asked for again. A bar shows each download's
# bytes done, speed and time left; every file then gets a line with its https URL and what happened to it (fetched, kept,
# or failed and why). At the end the data check runs and lists every file still missing with its URL, and the exit status is
# 1 while any is. The cache wipe (`planetgen.cli.clear_caches`) never removes these files.
#
# Usage:
#   sudo ./datasets.sh            every data set
#   sudo ./datasets.sh KEY ...    only the sets named (`python3 -m planetgen.cli.datasets status` lists the keys)
#   sudo PLANETGEN_DATA_DIR=/data/planetgen ./datasets.sh

set -euo pipefail

# The checkout this script is in. Its own lines are log records (scripts/logrecord.sh) under the component "datasets".
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export LOG_COMPONENT=datasets
source "$SCRIPT_DIR/scripts/logrecord.sh"

# The data folder belongs to root, as update.sh and install.sh make it.
if [[ $EUID -ne 0 ]]; then
    log_error "must be run as root, e.g.:"
    log_error "  sudo $0"
    exit 1
fi

# The download step update.sh and install.sh run (scripts/deploy-common.sh), with the virtual environment's python.
cd "$SCRIPT_DIR"
source "$SCRIPT_DIR/scripts/deploy-common.sh"

if [[ ! -x "$VENV/bin/python" ]]; then
    log_error "the virtual environment $VENV is not there yet: run 'sudo ./update.sh' (or ./install.sh) first, it makes it."
    exit 1
fi
use_site_python

ensure_datasets "$@"

# The data check: one line per file, and an exit status of 1 while any asked for is missing.
log_info "Where each data set stands:"
status=0
PLANETGEN_DATA_DIR="${PLANETGEN_DATA_DIR:-/var/cache/planetgen/datasets}" run_cli datasets status "$@" || status=$?
if (( status == 0 )); then
    log_notice "All the data sets asked for are present."
else
    log_warning "some data sets are still missing (the lines above give each URL): bulk generation refuses to start until they are."
fi
exit "$status"
