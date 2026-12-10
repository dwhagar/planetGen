# The logging standard (UX.121)

Informs: UX.102 (the umbrella), UX.121, UX.122, UX.123, TEST.183, DOC.19
Status: the layer is built (`planetgen/util/logrecord.py`, `src/tests/test_logrecord.py`, UX.121). The command line's log channel, the run record's log file, the job runner's stage marks and records file, the finish and failure marks of `generate`'s stages, and the job-step commands (`datasets`, `reset`, `orbits`) are on it (UX.122); the activity log keeps its own line by decision (below); the Generate page's log, the queue run page and `update.sh`'s own output are on it (UX.123, `scripts/logrecord.sh`); the enforcement test is TEST.183 (`src/tests/test_no_own_log_formatting.py`, built). The reader's reference is [`docs/reference/logging.md`](../../reference/logging.md) (DOC.19).

## What it is for

A person reading a log (on the screen, in a downloaded file, in `update.sh`'s output, on an admin page) and a tool reading it (a fail2ban filter, a script, a support request) should see the same lines in the same form. Today each place makes its own: a debug line has a local time with a UTC offset and a source file, a run's log file has a UTC time and a padded level, the activity log has its own shape for the tools that match it, the job runner's output has `===` dividers, and the command line prints bare text. The wording of a stage's start, finish and failure differs between them. This note fixes one record and its writings so that a file and a screen are two views of the same thing.

## Where the program writes a log today

| Place | Code | What it writes now | Moves in |
|---|---|---|---|
| The command line and the debug log | `util/log.py` (`normal`, `debug`, `error`, the debug file `log_file`, the relay from queue workers) | Bare text on the console (now `plain_line` of the record; `--record-file` writes the same lines as records); debug lines `2026-10-23T17:29:42.729-0400 DEBUG worker.py[2142] ...` in local time with the offset | UX.122 (done: the channel and the job-step commands are on the layer; a standalone command's `warning` and `error` lines go to stderr, the rest to stdout, as its messages always did), debug stays a mode of the same layer |
| A run's record and its log file | `queue/runrecord.py` (`log`, the Redis event stream, `write_log_file` to `<run id>.log`) | Events with `t`, `level`, `kind`, `message` and fields; the log file and the admin run log are now the events as file lines (`runrecord.log_text`) | UX.122 (done) |
| A job's output file and its download | `web/job_runner.py` (`output.log`, `stagemark.section` dividers), `web/generate_page.py` (`generate_job_log`) | The subprocess output as it printed, the runner's stage marks now records (`=== Stages 4 to 12 of 12: label ===`, `=== Stages 4 to 12 of 12 finished after 31s ===`, or `failed after 31s: exited with status 2`), and `records.log` beside `output.log`, offered by `/log?form=records` | UX.122 (done), UX.123 (done: the stage marks in `output.log` are display lines, so the page and the download show the same lines) |
| The Generate page, the Queue page and the admin log pages | `web/generate_page.py`, `web/queue_page.py`, the admin templates, `static` scripts | The Generate page shows the job's `output.log`: the runner's stage marks as display lines (`2026-10-24 14:40:00 EDT INFO     job: === Stage 4 of 12: label ===`), the steps' own text as printed. The run page of the queue draws each event of the run with `logrecord.display_line` of the record `runrecord.event_record` makes (the API's events carry the stage, stages, unit and seconds fields for it), the same record the run's download holds as a file line. There is no activity-log page: the activity log is a file for fail2ban and the admin audit rows are a table | UX.123 (done) |
| The activity log | `admin/activity_log.py` (`AUTH`, `AUTHZ`, `DB`, `GEN` events) | `2026-10-01T04:00:00-0400 planetgen[1234]: AUTH login.failed ip=203.0.113.5 user="admin"`, a shape fail2ban matches | UX.122 (decided: stays as it is, see below) |
| `update.sh`, `install.sh` and the scripts | `update.sh`, `scripts/*.sh`, `examples/apache/*.sh` | `update.sh`'s own lines go through `scripts/logrecord.sh` (`log_stage`, `log_info`, `log_notice`, `log_warning`, `log_error`): the display line, with local time and zone, severity, the component `update` and the message, a stage as `=== Stage 4 of 9: label ===`, warnings and errors on stderr. The functions it sources from `scripts/deploy-common.sh`, `install.sh` and the helper scripts still print their own text under the stage, as a job's steps do; they move with the install script | UX.123 (done for `update.sh`) |
| Settings and admin audit | `util/settings_writer.py` (its `audit` callback into the activity log and the audit rows) | Audit rows in the control database and activity lines | UX.122 (the text) |

Logs of other software (Apache, gunicorn, MySQL, Redis) are theirs; the standard does not touch them.

## The record

A record is a time, a severity, a component, a message and fields.

- **Time:** whole milliseconds since the epoch, written as the computer's local time with the offset of its zone everywhere (OPS.97, Boss 11-05; it was UTC in a file before): a file line carries `2026-10-24T14:40:00.123-0400`, the display labels the zone by name (`2026-10-24 14:40:00 EDT`), and the offset keeps a line read in January and one read in July unambiguous. No form writes UTC.
- **Severity:** the RFC 5424 levels, in this order: `debug`, `info`, `notice`, `warning`, `error`, `critical` (syslog numbers 7 to 2). They map to Python's `logging` levels one to one (`NOTICE` is 25, named by the module). The three old console modes keep working on top: silent shows `error` and above, normal `info` and above, debug everything.
- **Component:** a short lower-case name of the part of the program that wrote the record, always one of the names in the table under "Components" below (OPS.103; `a-z`, digits, `_`, `.`, `-`, at most 24 characters). A record with any other name is refused. In `logging` it is the logger's name after `planetgen.` when that is in the table, else the one the source file belongs to.
- **Message:** one line of text for a person. The message is a sentence of the kind the program already prints; it carries no timestamp, severity or component of its own.
- **Fields:** ordered `key=value` pairs for numbers and names a tool may want (a count, an elapsed time, a run id). Names are lower-case `a-z`, digits and `_`; a value is a string, an integer, a finite number or a boolean. `ts`, `level`, `component` and `msg` belong to the record and cannot be field names. A field is never a substitute for the message: the message reads whole without them.

## The three writings

**A file line** is logfmt, one record per line, the fields after the four of the record:

```
ts=2026-10-24T14:40:00.123-0400 level=info component=generate msg="Stage 4 of 12: Scatter the massive stars" event=stage.start stage=4 stages=12
```

A value is bare when it is a number, `true`, `false` or a word with no space, quote, backslash, `=` or control character; otherwise it is in double quotes with `\\`, `\"`, `\n`, `\r`, `\t`, `\xNN` and `\uNNNN` (the three Unicode line separators) escaped, so one record is always one line and a crafted value cannot start a new record or fake a field. A string that would read back as a number or a boolean is quoted, so a file line reads back to exactly the record it was written from (`parse_file_line`), types included.

**A JSON line** is the same record as one JSON object per line (JSON Lines), the same names, the fields beside them. It is for machines and an export; a file is written in one form or the other (`--record-json`), the default being the logfmt line.

**A display line** is for people, on the command line and in the web log:

```
2026-10-24 14:40:00 EDT INFO     generate: Placed the sectors (count=12)
```

The time in local time with its zone, the severity, the component, the message, and the fields in the file line's own form. The command line's ordinary text is `plain_line`: the message alone, or `warning: message` for `warning` and above, and no time (the program's text for a person who is not hunting a bug, as today) when the output is a terminal. When a command's output is not a terminal (a pipe, a file, `tee`, an update run) every line is a display line with its time (OPS.98; `log.times_on_console`; `PLANETGEN_LOG_TIMES=always` or `never` overrides the rule), so a log read hours later says when each line was written. `--debug` and the web log use the full line. The same record drawn by the file, the JSON and the display forms carries the same time, severity, component, message and fields; the tests read each file line back and check the display of the record read back is the display of the record.

## The shell scripts and the closing summary

Every line `update.sh`, `install.sh` and the scripts they run print is a display record from `scripts/logrecord.sh` (OPS.98): `log_info`, `log_notice`, `log_warning` and `log_error`, `log_stage` for the divider, `log_lines` for a heredoc of instructions or the output of a tool. A script that is run alone takes its component from `LOG_COMPONENT` (`logs`, `permissions`, `cache-dir`, `swap`, `python-deps`); the update and the install export theirs, so the pieces they run write under it. A bare `echo "text"` in these scripts fails `test_log_shell.py`, except where it returns a value to a caller. A warning's first line is a headline; the lines under it start with two spaces and are the fix.

`update.sh` and `install.sh` end with `log_summary` (OPS.100): one line, `=== Update done after 20:53: code 8.0.3440 (schema v214), site reloaded and answering at 07:44:08 EST, cache warm-up (stage 2 of 2, the full warm-up) done in 17:44 ===`, then every warning and error the script printed, repeated with its headline only, or "No warnings during this update." The reload's own lines say "Site reloaded", so "done" appears once, last. The warnings are kept in a file (`log_summary_begin`), so one printed inside `$(...)` or a pipe is kept too.

## The named logs of the long jobs

A job that runs unattended appends each run to a log of its own in the log folder (`log_dir`, `/var/log/planetgen`), all of them `*.log` files covered by the folder's one rotation rule: `warmup.log` (`planetgen warm`, OPS.96), `tiles.log` (the nightly whole-map build) and `orbits.log` (the nightly orbit update) (OPS.101). They are written by Python (`util/joblog.py`, `logpaths.job_log_path`), not by a redirect: a start line that says what started the run (`by hand`, `systemd timer`), the lines the run printed in the display form, and an end line that says how it ended (`finished after 17:44`, `ended with exit status 75`, `ended by Ctrl+C`, `failed: ...`). `update.log` holds every record `update.sh` prints, appended, so a hand run can be read again; the shell keeps the records in a temporary file until the Python environment says where the folder is (`log_file_begin`, `log_file_to`). `smoke` keeps its JSON output file. A log that cannot be written is said once and never stops the job.

## The error log

`error.log`, in the same folder, records every error and crash of every planetGen program, whatever caused it, while each error still goes to the log it went to before (OPS.116). It holds the lines of severity `error` and `critical` in the display form, each with the fields `log=` (the log the error also went to: `warmup.log`, `tiles.log`, `orbits.log`, `update.log`, `apache` for the web app, else `console`) and `pid=`, so a line can be traced back; a traceback follows its line. It is made by `util/log.py`'s one module, not by a handler of its own in another place, from these sources:

| Source | How it reaches the file |
|---|---|
| Every logger | A handler on the program's logger and on the root logger takes every record at ERROR and above, so another library's errors (Flask, RQ, urllib3) come too. `log.error`, `log.get(...).error`, `log.exception`. |
| An uncaught exception | `sys.excepthook` and `threading.excepthook` write it as `critical`, with its traceback, whether or not a debug log is on; the usual traceback still reaches stderr. A Ctrl+C is not an error. |
| A fatal signal | A crash in a library (SIGSEGV, SIGFPE, SIGABRT, SIGBUS, SIGILL) leaves the interpreter's own dump of every thread's traceback, through `faulthandler`, in a file that is already there. |
| A job's own log | The closing line of a failed run (`JobLog`) is also written here. |
| A killed or crashed worker | The parent writes it: the thread that waits for a detached worker (`redisqueue.start_detached`), RQ's work-horse handler (`units.horse_killed`) and `workers.reap_dead_jobs` say which process, its exit status or signal. A stop on purpose (SIGTERM, SIGINT, SIGHUP, the refusal during an update) is not an error. |
| A failed step or command | A web job's step that ended with a non-zero status, and a one-off command (`api_jobs.run_command`) that failed, timed out or did not start, are written by the process that started it, with the last error lines the program printed. |
| The web app | An unhandled exception in a route (with its route and traceback), and any 5xx answer without one (`web/app.py`, the route in `route=`). The deliberate 503 of a closed site or a cache being rebuilt is not an error. |
| `update.sh` and `install.sh` | Every `log_error` of the script goes to the file as well (`scripts/logrecord.sh`, `log_error_file_begin`, `log_error_file_to`); a command that makes the script stop is named with its exit status and the step (`log_track_failures`, `log_exit_failure`); a warm-up stage that does not finish is written there though the screen only warns (`log_error_only`). |

The file is made by the setup scripts for the web server's user and group, mode 0660 (`examples/apache/log-locations.py`), is created on the first error otherwise, and is rotated by the folder's one rule (`*.log`; the macOS file names it; where the system does not rotate, the program does, 100 MB and 30 kept). A folder the process cannot write is skipped without a word: the error is still in the log it went to. `src/tests/test_error_log.py` holds one test for each source. Every log file of the folder is opened without following a link, and only when it is a regular file with one name (SEC.63: the folder is the web server's group's, so a name in it may be a link that user put there): the setup script sets a file's owner and mode through the open file, `update.sh` and `install.sh` write `update.log` and `error.log` through `scripts/log_append.py`, and the program's handlers open theirs with `log.open_log_file`.

## Stages

One marker, one divider, one wording for each end of a stage. The marker is the one UX.98 built (`util/stagemark.py`): `Stage 4 of 12` for one stage and `Stages 4 to 12 of 12` for a run of them. A stage has these records, all with the field `event` and the numbers `stage` (the first), `stages` (how many there are in all), `count` (when more than one) and `seconds`:

| Event | Severity | Message |
|---|---|---|
| `stage.start` | info | `Stage 4 of 12: Scatter the massive stars` |
| `stage.finish` | info | `Stage 4 of 12 finished after 31s` |
| `stage.failed` | error | `Stage 4 of 12 failed after 31s: MySQL went away` |
| `stage.skipped` | info | `Stage 4 of 12: Scatter the massive stars -- skipped: no layers` |

The display draws each of them as the same divider, `=== message ===`, with nothing after it, and the command line's ordinary text does the same, so a downloaded log and the screen agree. A failure is always `error`, always carries the reason, and the run's own failure line is the same record with the run's error as the reason.

## Counting

Three words say where a script or a run is, and no other word counts (OPS.103):

| Word | Counts | Example |
|---|---|---|
| `Stage N of M` | the top-level steps of a script or a run: `update.sh`, `install.sh`, a generate job | `Stage 4 of 9: Checking the generator's math` |
| `Part N of M` | the runs inside one stage | the warm-up's two runs after the update's reload: `Part 1 of 2` |
| `Phase N of M` | a named group inside a run | the warm-up's `Phase 2 of 5, built-levels` |

A family of the warm-up is named, not numbered (`family 2 of 2` is a count of families, not a stage). `chunk` is only a count of pieces of work (`28 of 180 chunks`), never a position in the run. A count is made in one place: `logrecord.counting_text(word, number, total)` and `logrecord.stage_record` in Python, `log_stage` and `log_count` in the shell scripts. The enforcement test (TEST.183, `src/tests/test_no_own_log_formatting.py`) reads every Python module and shell script and fails on a string that words a count by hand (`"stage 1 of 2"`, `f"Part {n} of {m}"`).

## Components

The component of a record is one of these names and nothing else. `Record` refuses another, `logrecord.component_of` finds the one a logger or a source file belongs to (a library's logger is `lib`), and the shell scripts take theirs from the same table (`LOG_COMPONENTS` in `scripts/logrecord.sh`, generated). The same test fails on a component literal that is not here (`stage_record`, `JobLog`, `Record.now`/`Record.at`, `LineFormatter(component=...)`, `log.get`, a module's `COMPONENT`, a script's `LOG_COMPONENT`). A new component is added here, with what writes under it, in the change that adds it.

| Component | What writes under it |
|---|---|
| `update` | `update.sh`, the update of an installed site |
| `install` | `install.sh`, the first install |
| `warm` | `planetgen warm`: the cache warm-up, its progress and its log |
| `tiles` | `planetgen tiles`: the nightly whole-map build |
| `orbits` | `planetgen orbits`: the nightly orbit update |
| `generate` | the generator: `planetgen generate` and its stages, the physics and the galaxy code a run calls |
| `queue` | the work queue: runs, units, workers and the machine's lease |
| `web` | the web app and the API: requests, pages, the admin pages |
| `job` | the Generate page's job runner, which runs a job's steps as processes |
| `activity` | the always-on activity log (`AUTH`, `AUTHZ`, `DB`, `GEN` events) |
| `command` | any other command line tool: `migrate`, `accounts`, `backup`, `config`, `query` and the rest |
| `lib` | another library's own log lines (Flask, urllib3, ...) that the debug log picks up |
| `logs` | `examples/apache/setup-debug-log.sh`: the log files and their rotation |
| `permissions` | `examples/apache/set-permissions.sh`: ownership and permissions |
| `cache-dir` | `examples/apache/create-cache-dir.sh`: the cache, jobs and state folders |
| `swap` | `scripts/enable-swap.sh`: the swap file |
| `python-deps` | `scripts/install-python-deps.sh`: the virtual environment and its libraries |

## Message text

The shape of a line (time, zone, severity, component, message, fields) is one standard. These nine rules make the **message** inside it one style too (OPS.173; the review is `reports/logging-review-2026-11-12.md`, "The reformat"). Parts 2 to 4 of the reformat (OPS.174 to OPS.176) bring every existing line to them; until a place is converted it is named in `MESSAGE_TEXT_ALLOWED` of `src/tests/test_no_own_log_formatting.py`, and a new line is held to them at once.

1. **One sentence: capital first, period last.** No severity word in the text (`Error:`, `warning:`, `problem:`, `planetgen: error:`; the severity column says it) and no component or module prefix (`worker exits:`, `gate:`, `jobs:`; the component column says it, and a sub-part such as the gate or a worker is an `area` or a field, not text). A message that starts or ends with a value (`f"{n} sectors saved"`) needs no capital or period of its own where that value stands.
2. **Ids and figures as fields, words in the message.** `log.get("queue").error("Unit failed: the sector could not be saved.", run_id=run_id, stage=4, unit=17, kind="sectors", error="lost connection")`. The display line prints the fields once, so the message does not repeat them.
3. **Every rate, duration, size and memory figure comes from the units code** (UX.318, Boss 2026-11-14): a duration is `format_duration_seconds` on the time ladder (`340 ms` (whole milliseconds in a log line, TEST.814), `12.3 s`, `4.12 minutes`, `1.09 hours`, `3 days`; `logrecord.duration_text` is that with `?` for an unknown), a size or a memory figure is `format_bytes` or `format_megabytes` on the information ladder (`512 B`, `12.3 kB`, `820 MB`, `1.4 GB`), a speed is `format_rate` (`41.3 sectors a second`, and under one a second the time one takes, `2.4 s a sector`, because `0.0 a second` says nothing) or `format_byte_rate` (`12.5 MB/s`). No line spells a unit after a number of its own (`f"{seconds:.1f} s"`, `f"{mb:,.0f} MB"`); `src/tests/test_hand_formatted_units.py` fails on one. A field `seconds=` is always a number of seconds, never that text.
4. **Counts with thousands separators** (`1,240`), and `N of M` from `counting_text`.
5. **At most 160 characters** of fixed text. Longer detail goes in fields or in a following `debug` line.
6. **Progress lines** come from one ticker only: `Label: 1,240 of 4,000 done (31%), 41.3 a second, 30 s elapsed.`, the rate and the elapsed time as rule 3 says (a slow count reads `2.4 s each`).
7. **Error lines** say what failed, then why: `Saving sector 'Arn 4' failed: the connection to MySQL was lost.`, with the traceback in `error.log` only (`exc_info`), never on the console at normal level.
8. **Levels**: `debug` for decisions and per-object detail; `info` for stage and phase lines and results; `notice` for an expected but notable event (a retry, a cancel, a wait at the memory gate); `warning` for a degraded result the run survives (a fallback, a skipped part, a lost connection that recovered); `error` for a failed unit, step or run; `critical` for a crash.
9. **f-strings for `info` and above; `%` arguments for per-object `debug` lines**, so the text is made only when a debug run records it (an f-string is built whether or not anyone reads it).

The scan (TEST.183, third test of `src/tests/test_no_own_log_formatting.py`) reads the first argument of every logger call as a syntax tree and fails on a severity word, a component prefix, a lowercase first letter, a missing final period (when the message ends in fixed text) or more than 160 characters of fixed text, for every place not in `MESSAGE_TEXT_ALLOWED`. The allow list names a function and says which item converts it, and each of OPS.174 to OPS.176 empties its share of it; a place that is converted but still listed fails the second test of the pair.

## Rules for a place that writes a log

1. Make a record through `log.get(component)` (`planetgen/util/log.py`; Python's `logging` underneath, so handlers and levels keep working) or `Record`/`stage_record`; do not format a line by hand. `util/log.py` is the one module that makes and writes a line (OPS.104): `util/logrecord.py` holds the record and its lines (file, JSON, display, plain), and `log.LineFormatter` is the one formatter class, with a form for each (`plain`, `display`, `debug`, `file`, `json`). A shell script prints the display line through `scripts/logrecord.sh` (UX.123; `tests/test_log_shell.py` checks its lines against `logrecord.display_line`).
2. Put the sentence in the message and the numbers a tool may want in fields; do not write a number only in the message when a tool would want it.
3. Never put a secret, a password, a key or a token in a message or a field (the settings writer's `(changed)` form for secrets stays).
4. The time is taken when the record is made, in the process that made it; a record relayed from a worker keeps its time.
5. A new output path that formats its own lines, and a formatter class or handler made outside `util/log.py`, fails a test (TEST.183, `src/tests/test_no_own_log_formatting.py`): the test reads every module under `planetgen/` as a syntax tree and finds each print, write or logger call whose text is built with a time call or a hand-drawn divider; each such place is required to go through the layer or to be named in `ALLOWED` with its reason. A second scan (OPS.105) fails on a `print()` in any file not named in `PRINT_ALLOWED` and on any `print(..., file=sys.stderr)` outside `util/log.py`: a progress, status, warning or error line goes through `log.normal`, `log.warning` or `log.error`, and only the answer a command was asked for (a listing, a report, a count, a prompt) may print.
6. No work after a progress block may run longer than the bar threshold (`tuning.PROGRESS_BAR_SECONDS`) without a `Step` of its own (DOC.80, PERF.189). The cases found were `refresh_block_lights` and `record_phenomenon_scatter*`, which ran after the scatter's last step and printed nothing, so a run looked hung. A checklist for new work that follows a scatter or a fill: (a) give it a `Step` with a kind in `steps.STEP_KINDS`; (b) when it works in units, advance the bar once per unit and write a log line before it starts, at each phase and about every `tuning.PROGRESS_LOG_SECONDS`; (c) read big tables a slice at a time and write what is complete as it completes, so its memory does not grow with the galaxy (PERF.187); (d) a step the smoke run (`python -m planetgen.cli.smoke`) sees has a memory budget in `tuning.SMOKE_STEP_BUDGET_MB`.
7. Say what was made, in real counts (Boss, 7:01 PM EST 2026-11-16, on the sector lines that say "13 systems, 161 planets": "must keep that kind of detail throughout"; with his 2026-11-13 order that every long step or rebuild shows fine-grained progress with a secondary bar of real counts). Every long step, rebuild, fill or repair says, as it goes and when it ends, how many of each thing it built or changed (systems, planets, moons, belts, rows, tiles, records), not only a percentage or a unit count. A new long step without such a line is not done; a reviewer asks for it.

## Open points for the items that follow

- **The activity log's shape (UX.122).** Its lines are matched by fail2ban filters installed by `update.sh`, so they cannot change form silently. Decided (UX.122): its line stays as a fourth writing of the same idea (`log.syslog_line`, written by a `raw` handler of `util/log.py`, OPS.105) (the time local with its offset first, then the category and event, then `ip=` and `user=` in their present order), because the filters match that form; `tests/test_activity_log.py` holds it to the filter patterns (`format_line` against the failregex), so it cannot drift from the tools.
- **Debug lines.** The debug mode keeps its richer columns (source file and line, process id) as a display variant of the same record, with the file, line and area as fields; the debug file is then a file of records like any other. The debug line reads `time severity origin [area] file:line function | message` (OPS.102): the area (`[draw]`, `[sql]`, `[queue]`, `[web]`, `[decision]`) is the column to filter on, and the logger's name, which was almost always `planetgen`, is gone; every handler that writes the line carries the filter that stamps the area, and the formatter derives it for a record that has none.
- **A job's subprocess output.** The job runner appends whatever a step printed. Where a command still prints directly (the interactive prompts, the data listings of `query`, `config`, `backup`, `queue`, `maintenance` and `accounts`, whose output is the answer asked for and not a log), that text is carried as the message of a record of component `job`, one record per line, with the job runner's own dividers as stage records.
