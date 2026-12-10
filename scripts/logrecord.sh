# scripts/logrecord.sh
#
# The shell's side of the logging standard (UX.123, docs/design/operations/logging-standard.md): the display line
# that `planetgen/util/logrecord.py` draws for a record, so update.sh's own output reads like the Generate page's and the
# command line's debug log:
#
#     2026-10-24 14:40:00 EDT INFO     update: Already up to date (abc123).
#     2026-10-24 14:40:00 EDT INFO     update: === Stage 4 of 8: Migrating the configured MySQL database to the current schema ===
#
# local time with its zone, the severity upper case and padded to eight, the component and the message. Severities are
# the RFC 5424 names the standard uses (debug, info, notice, warning, error, critical); warning and above go to
# stderr. A message of several lines is several records, one to a line. The component is $LOG_COMPONENT (default
# `update`). Written for macOS's bash 3.2 as well: no associative arrays.
#
#     log_record SEVERITY MESSAGE     one record
#     log_info, log_notice, log_warning, log_error MESSAGE
#     log_stage NUMBER TOTAL LABEL    the divider of a stage
#     log_count WORD NUMBER TOTAL     a count in one of the counting words, the only place a script words one (OPS.103)
#     log_lines [SEVERITY]            every non-empty line read from stdin, as a record (a heredoc of instructions)
#     log_mask TEXT                   TEXT with every key, token, password and credentialed address masked (SEC.48)
#     log_file_begin                  keep every record for the script's own log file (OPS.101); log_file_to PATH writes it
#     log_error_file_begin ORIGIN     every error is also written to error.log (OPS.116): ORIGIN is the log it also went to
#     log_error_file_to PATH          ... once the log folder is known; log_error_only MSG writes to it alone
#     log_close_files                 the end of the script's log and error log (SEC.63): the EXIT trap calls it last
#     log_track_failures              remember the command that stops a `set -e` script; log_exit_failure TITLE STATUS names it
#     log_summary_begin               start the clock and keep every warning for the closing summary (OPS.100)
#     log_summary TITLE [DETAILS]     the closing block of a script: the time it took, DETAILS and every warning again
#
# The severities, the stage and counting words, the divider and the component names are generated from the module (the
# block below, scripts/build_log_vocabulary.py), and src/tests/test_log_shell.py runs these against
# `logrecord.display_line`, so the two cannot drift apart.

# BEGIN generated vocabulary (scripts/build_log_vocabulary.py from planetgen/util/logrecord.py; do not edit)
LOG_SEVERITIES="debug info notice warning error critical"
LOG_STDERR_SEVERITIES="warning error critical"
LOG_STAGE_WORD="Stage"
LOG_DIVIDER="==="
LOG_COUNTING_WORDS="Stage Part Phase"
LOG_COMPONENTS="update install warm tiles orbits generate queue web job activity command lib logs permissions cache-dir swap python-deps"
# END generated vocabulary

# SEC.48: `log_mask TEXT` writes TEXT with every key, token, password and credentialed address masked (the first 4 characters, the last 2 and
# X's between; the same rules as util/secrets_mask.py, which does the work when Python is there). Text with nothing that looks like a secret
# costs no process. With no Python, the secret itself is replaced by X's (an address's password up to the last `@` before its host, SEC.59).
log_mask() {
    local text="$1"
    if [[ "$text" != *"://"*@* ]] \
            && [[ ! "$text" =~ ([Pp]ass(word|wd|phrase)|[Tt]oken|[Ss]ecret|[Aa]pi[_-]?[Kk]ey|[Cc]redential|[Aa]uthorization)[\"\']?[[:space:]]*[=:] ]] \
            && [[ ! "$text" =~ --[a-z-]*(password|passwd|token|secret) ]]; then
        printf '%s' "$text"
        return 0
    fi
    local py="${PYTHON:-python3}" masked
    if masked="$("$py" -c "import sys; from planetgen.util import secrets_mask; sys.stdout.write(secrets_mask.mask_text(sys.argv[1]))" "$text" 2>/dev/null)" \
            && [[ -n "$masked" ]]; then
        printf '%s' "$masked"
    else
        printf '%s' "$text" | sed -E 's#(://[^/:@[:space:]]*:)[^/[:space:]]+@#\1XXXXXX@#g; s#((pass(word|wd|phrase)|token|secret|api[_-]?key)[a-z_-]*["'"'"']?[[:space:]]*[=:][[:space:]]*["'"'"']?)[^[:space:]"'"'"',;&]+#\1XXXXXX#Ig'
    fi
}

# Adds one line to a log file the records also go to (SEC.63): `log_tee_write TARGET LINE`, TARGET being LOG_TEE or LOG_ERROR_TEE. Until
# the log folder is known that is a temporary file, appended by name; after `log_file_to` or `log_error_file_to` it is /dev/fd/7 or
# /dev/fd/8, written through the descriptor itself. Opening /dev/fd/8 by name would open the pipe again, which needs /proc on Linux and is
# refused to a command started as the web server's user (the pipe is root's, mode 0600). Each line is written in a subshell: a write to a
# pipe nobody reads any more ends the process that writes (SIGPIPE), which must be that subshell, never the script.
log_tee_write() {
    case "$1" in
        /dev/fd/7) ( printf '%s\n' "$2" >&7 ) 2>/dev/null || true ;;
        /dev/fd/8) ( printf '%s\n' "$2" >&8 ) 2>/dev/null || true ;;
        *) ( printf '%s\n' "$2" >> "$1" ) 2>/dev/null || true ;;
    esac
}

# One record for each line of MESSAGE at SEVERITY (an unknown severity is info): its secrets masked, warning and above on
# stderr and the rest on stdout. A warning, an error or a critical is also kept for the closing summary, every record
# goes to the script's log file when it has one, and an error or a critical to the error log too.
log_record() {
    local severity="$1" message="$2" stamp upper line record
    [[ " $LOG_SEVERITIES " == *" $severity "* ]] || severity=info
    upper="$(printf '%s' "$severity" | tr '[:lower:]' '[:upper:]')"
    stamp="$(date '+%Y-%m-%d %H:%M:%S %Z')"
    while IFS= read -r line || [[ -n "$line" ]]; do
        line="$(log_mask "$line")"
        # A warning or an error is kept for the closing summary (OPS.100): its first line only, the lines under it are its fix.
        if [[ -n "${LOG_WARNING_FILE:-}" && -w "${LOG_WARNING_FILE:-}" && " $LOG_STDERR_SEVERITIES " == *" $severity "* && "$line" != [[:space:]]* ]]; then
            printf '%s\n' "$line" >> "$LOG_WARNING_FILE"
        fi
        record="$(printf '%s %-8s %s: %s' "$stamp" "$upper" "${LOG_COMPONENT:-update}" "$line")"
        if [[ " $LOG_STDERR_SEVERITIES " == *" $severity "* ]]; then
            printf '%s\n' "$record" >&2
        else
            printf '%s\n' "$record"
        fi
        # The same record goes to the script's log file when it has one (OPS.101), through `log_tee_write` (SEC.63).
        if [[ -n "${LOG_TEE:-}" ]]; then
            log_tee_write "$LOG_TEE" "$record"
        fi
        # An error or a critical goes to the error log too (OPS.116), with the log it also went to.
        if [[ -n "${LOG_ERROR_TEE:-}" && " error critical " == *" $severity "* ]]; then
            log_tee_write "$LOG_ERROR_TEE" "$record (log=${LOG_ERROR_ORIGIN:-console} pid=$$)"
        fi
    done <<< "$message"
}

# One record for the error log alone (OPS.116), for a failure the script only warns about on the screen (a warm-up stage that did not finish):
# `log_error_only MESSAGE [SEVERITY]`, severity error by default.
log_error_only() {
    local severity="${2:-error}" upper record
    [[ -n "${LOG_ERROR_TEE:-}" ]] || return 0
    upper="$(printf '%s' "$severity" | tr '[:lower:]' '[:upper:]')"
    printf -v record '%s %-8s %s: %s (log=%s pid=%s)' "$(date '+%Y-%m-%d %H:%M:%S %Z')" "$upper" "${LOG_COMPONENT:-update}" "$1" \
        "${LOG_ERROR_ORIGIN:-console}" "$$"
    log_tee_write "$LOG_ERROR_TEE" "$record"      # as in log_record (SEC.63)
}

# One record at each of the severities the scripts use.
log_info() { log_record info "$1"; }
log_notice() { log_record notice "$1"; }
log_warning() { log_record warning "$1"; }
log_error() { log_record error "$1"; }

# The divider of one stage, as `logrecord.stage_start` writes it: "=== Stage 4 of 8: label ===", an info record. It also
# sets UPDATE_STEP, the step a failed script names (log_exit_failure): "stage 4 of 8, label", the label's first letter
# in lower case.
log_stage() {
    log_record info "$LOG_DIVIDER $LOG_STAGE_WORD $1 of $2: $3 $LOG_DIVIDER"
    UPDATE_STEP="$(log_lower "$LOG_STAGE_WORD") $1 of $2, $(log_lower "${3:0:1}")${3:1}"
}

# Where a script is, in one of the three counting words (OPS.103): `log_count Part 1 2` is "Part 1 of 2". The only place a script words a count;
# src/tests/test_no_own_log_formatting.py fails on "stage 1 of 2" typed out by hand anywhere else.
log_count() {
    local word="$1"
    [[ " $LOG_COUNTING_WORDS " == *" $word "* ]] || word="$LOG_STAGE_WORD"
    printf '%s %s of %s' "$word" "$2" "$3"
}

# The text in lower case, for the middle of a sentence ("part 1 of 2, ...").
log_lower() { printf '%s' "$1" | tr '[:upper:]' '[:lower:]'; }

# Every non-empty line read from stdin, as a record of the given severity (default info): the instructions a script prints in a heredoc.
# A line that carries a record's own prefix (a planetgen command's "2026-12-01 19:12:02 UTC INFO     ...") loses it first, so it is printed
# once with this script's prefix, not twice (the cache wipe's lines, OPS.329).
log_lines() {
    local severity="${1:-info}" line
    while IFS= read -r line || [[ -n "$line" ]]; do
        [[ -z "$line" ]] && continue
        [[ "$line" =~ ^[0-9]{4}-[0-9]{2}-[0-9]{2}\ [0-9:]{8}\ UTC\ [A-Z]+\ +(.*)$ ]] && line="${BASH_REMATCH[1]}"
        log_record "$severity" "$line"
    done
}

# The closing summary of a long script (OPS.100). `log_summary_begin` starts the clock and a file that keeps every warning and error the
# script prints (a file, so a warning printed inside `$(...)` or a pipe is kept too); `log_summary TITLE DETAILS` ends with one line,
# "=== Update done after 20:53: DETAILS ===", then every warning repeated, so the last thing on the screen is what went wrong.
log_summary_begin() {
    LOG_STARTED=$SECONDS
    LOG_WARNING_TMP="$(mktemp "${TMPDIR:-/tmp}/planetgen-warnings.XXXXXX")"
    LOG_WARNING_FILE="$LOG_WARNING_TMP"
    export LOG_WARNING_FILE
}

# Forgets the warnings file; the script's EXIT trap calls it so an abort leaves nothing in the temporary folder.
log_summary_forget() {
    [[ -n "${LOG_WARNING_TMP:-}" ]] && rm -f "$LOG_WARNING_TMP"
    [[ -n "${LOG_TEE_BUFFER:-}" ]] && rm -f "$LOG_TEE_BUFFER"
    [[ -n "${LOG_ERROR_BUFFER:-}" ]] && rm -f "$LOG_ERROR_BUFFER"
    LOG_WARNING_FILE=""
    LOG_WARNING_TMP=""
}

# A length of time the way the summary shows it: 4:07, or 1:04:07 from an hour on.
log_duration() {
    local total="$1"
    if (( total >= 3600 )); then
        printf '%d:%02d:%02d' $(( total / 3600 )) $(( total % 3600 / 60 )) $(( total % 60 ))
    else
        printf '%d:%02d' $(( total / 60 )) $(( total % 60 ))
    fi
}

# The closing block itself (see log_summary_begin above): `log_summary TITLE [DETAILS]`.
log_summary() {
    local title="$1" details="${2:-}" warnings="" count=0 line
    if [[ -n "${LOG_WARNING_FILE:-}" && -r "$LOG_WARNING_FILE" ]]; then
        warnings="$(cat "$LOG_WARNING_FILE")"
    fi
    LOG_WARNING_FILE=""      # the repeated warnings are not new warnings
    log_summary_forget
    log_info "$LOG_DIVIDER $title done after $(log_duration $(( SECONDS - ${LOG_STARTED:-0} )))${details:+: $details} $LOG_DIVIDER"
    if [[ -z "$warnings" ]]; then
        log_info "No warnings during this $(printf '%s' "$title" | tr '[:upper:]' '[:lower:]')."
        return 0
    fi
    while IFS= read -r line; do
        [[ -n "$line" ]] && count=$(( count + 1 ))
    done <<< "$warnings"
    log_warning "$count warning$([[ $count == 1 ]] || printf s) during this $(printf '%s' "$title" | tr '[:upper:]' '[:lower:]'), repeated here:"
    while IFS= read -r line; do
        [[ -n "$line" ]] && log_warning "  $line"
    done <<< "$warnings"
}

# The script's own log file (OPS.101): `log_file_begin` starts keeping every record in a temporary file, because the log folder is not known
# until the Python environment is (the script may have just pulled the code that says where it is); `log_file_to PATH [PYTHON]` appends what
# was kept to PATH and from then on records are appended there too. A path that cannot be written leaves the screen as it was.
#
# SEC.63: the log folder is the web server's group's (root, that group, 2770), and update.sh and install.sh run as root, so a name there
# that root opened with `>>` could be a link, or a second name of another file, that the web server's user put there, and root would write
# into, or create, whatever it points at. So the file is opened by scripts/log_append.py (PYTHON, default python3), once and never through a
# link, and the records reach it through a pipe on file descriptor 7: LOG_TEE is /dev/fd/7. A file it refuses (a link, not a regular file,
# a second name) is said in one warning and the records stay on the screen only; the script's exit status does not change.
# `log_close_files` ends the pipe when the script ends.
# The folder of this file, where log_append.py is too, and the mark files of the appenders started, which
# log_close_files waits for.
LOG_LIBRARY_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
LOG_APPENDER_MARKS=()

log_file_begin() {
    LOG_TEE_BUFFER="$(mktemp "${TMPDIR:-/tmp}/planetgen-log.XXXXXX")"
    LOG_TEE="$LOG_TEE_BUFFER"
}

# Whether scripts/log_append.py takes PATH (missing, or a regular file with one name, not a link), asked with PYTHON; a file it does not
# take is said in a warning. Sets LOG_APPENDER_MARK, the file the appender removes once it has written everything (`log_close_files`).
log_appender_ready() {
    local path="$1" python="$2" why
    LOG_APPENDER_MARK=""
    if ! why="$(cd / && "$python" -I "$LOG_LIBRARY_DIR/log_append.py" --check "$path" 2>&1)"; then
        log_warning "${why:-$path cannot be used}; its lines stay on the screen only."
        return 1
    fi
    LOG_APPENDER_MARK="$(mktemp "${TMPDIR:-/tmp}/planetgen-appender.XXXXXX")" || return 1
    LOG_APPENDER_MARKS+=("$LOG_APPENDER_MARK")
}

# The appender itself, in the process substitution that feeds it: PYTHON PATH MARK [BUFFER].
log_appender() {
    local python="$1"
    shift
    cd / && exec "$python" -I "$LOG_LIBRARY_DIR/log_append.py" "$@"
}

log_file_to() {
    local path="$1" python="${2:-python3}"
    [[ -n "${LOG_TEE_BUFFER:-}" && -n "$path" ]] || return 0
    mkdir -p "$(dirname "$path")" 2>/dev/null || return 0
    log_appender_ready "$path" "$python" || return 0
    exec 7> >(log_appender "$python" "$path" "$LOG_APPENDER_MARK" "$LOG_TEE_BUFFER")
    LOG_TEE=/dev/fd/7
    LOG_TEE_BUFFER=""            # the appender writes it first and removes it
}

# The error log (OPS.116), the one file every error of every program is also written to. Like the script's own log it cannot be opened
# until the log folder is known: `log_error_file_begin ORIGIN` keeps the error records of the script in a temporary file (ORIGIN is the
# log the script also writes, `update.log`, or `console`); `log_error_file_to PATH [PYTHON]` appends what was kept to PATH and from then on
# records go there too, through an appender on file descriptor 8 as `log_file_to` does (SEC.63): LOG_ERROR_TEE is /dev/fd/8. The variables
# are exported and the descriptor is inherited, so the scripts this one starts add to the same file, through runuser too; sudo (where there
# is no runuser, as on macOS) passes on neither, since it resets the environment and closes descriptors above 2.
log_error_file_begin() {
    LOG_ERROR_ORIGIN="${1:-console}"
    LOG_ERROR_BUFFER="$(mktemp "${TMPDIR:-/tmp}/planetgen-errors.XXXXXX")"
    LOG_ERROR_TEE="$LOG_ERROR_BUFFER"
    export LOG_ERROR_ORIGIN LOG_ERROR_TEE
}

log_error_file_to() {
    local path="$1" python="${2:-python3}"
    [[ -n "${LOG_ERROR_BUFFER:-}" && -n "$path" ]] || return 0
    mkdir -p "$(dirname "$path")" 2>/dev/null || return 0
    log_appender_ready "$path" "$python" || return 0
    exec 8> >(log_appender "$python" "$path" "$LOG_APPENDER_MARK" "$LOG_ERROR_BUFFER")
    LOG_ERROR_TEE=/dev/fd/8
    export LOG_ERROR_TEE
    LOG_ERROR_BUFFER=""          # the appender writes it first and removes it
}

# Ends the appenders of `log_file_to` and `log_error_file_to` (SEC.63): closes descriptors 7 and 8, so each appender reads the end of its
# input, and waits up to 5 seconds for each to write its last records and say so. A process the script started that is still running
# keeps its copy of a descriptor, and that appender ends when it does. The script's EXIT trap calls this last, and update.sh calls it
# before it runs its new copy after a pull.
log_close_files() {
    local mark tries
    exec 7>&- 8>&-
    if [[ "${LOG_TEE:-}" == /dev/fd/7 ]]; then
        LOG_TEE=""
    fi
    if [[ "${LOG_ERROR_TEE:-}" == /dev/fd/8 ]]; then
        LOG_ERROR_TEE=""
        export LOG_ERROR_TEE
    fi
    for mark in ${LOG_APPENDER_MARKS[@]+"${LOG_APPENDER_MARKS[@]}"}; do
        tries=0
        while [[ -e "$mark" ]] && (( tries < 50 )); do
            sleep 0.1
            tries=$(( tries + 1 ))
        done
        rm -f "$mark"
    done
    LOG_APPENDER_MARKS=()
}

# Remembers the command that made a script with `set -e` stop and its exit status, for `log_exit_failure`: call it right after `set -euo pipefail`.
log_track_failures() {
    set -E
    trap 'LOG_FAILED_STATUS=$?; LOG_FAILED_COMMAND=$BASH_COMMAND' ERR
}

# The script's EXIT trap calls it first, with the exit status: a script that stopped on a failing command says which step it was in, the
# command and its exit status, as an error (the screen, its log and the error log all get it). `log_exit_failure TITLE STATUS`.
log_exit_failure() {
    local title="$1" status="$2" detail=""
    (( status != 0 )) || return 0
    [[ -n "${LOG_FAILED_COMMAND:-}" ]] && detail=" The command was: ${LOG_FAILED_COMMAND}."
    log_error "$title failed with exit status $status during ${UPDATE_STEP:-its start}.$detail"
}
