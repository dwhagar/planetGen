# planetgen/queue/attemptlog.py

"""
The files an attempt leaves (OPS.223, L9 of `docs/design/operations/job-engine.md`; absorbs OPS.146).

An attempt's row in the ledger (`engine_attempts`) says how it ended and what it cost; two kinds of file hold what does not fit in a row, both in the log folder's
`unit-debug` folder, named by the unit's ledger job, its unit and its attempt:

* **The stack of an attempt that failed or was stopped** (`job<job>-attempt<n>-stack.txt`, `keep_stack`): the traceback of a failure, or the stack of every thread the follower
  had the horse write (`unitstuck`, OPS.140) before it stopped a stuck unit. The row's `stack_file` names it, so a reader of the Queue page can open it after the horse and its
  temporary stack file are gone.
* **The debug log of a restarted attempt** (`job<job>-unit<unit>-attempt<n>.log`, `capture`): the second and later attempt at a unit (a retry after a kill, a stuck stop or a failure,
  a resume after an update) run in debug mode with every debug area on, whatever the process's own settings, written to a file of their own that opens with how the attempt before
  it ended and its stack. The setting `queue.debug_restarts` (on) turns it off; with it off nothing extra is written. The run log gets one line naming the file.

Every file is bounded: a debug log is rotated at `FILE_BYTES` (one older copy), and the folder keeps the newest `KEEP_FILES` files, oldest removed as new ones are made.

The folder is inside the log folder, which the web server's group may change (2770), so whoever runs as the web server can put a link at a file's name in it, or swap the folder
itself for a link. Every file is made, read, moved and removed by its name through the folder opened once (`_opened`), never through a link (SEC.65), and the earlier attempt's
stack is read from its own file there, never from a path its row names (SEC.66: the web user can write the rows).
"""

import contextlib
import os
import stat
import time

from planetgen.util import log, logpaths

FOLDER = "unit-debug"
"""str: The folder in the log folder that holds the files."""

FILE_BYTES = 20 * 1024 * 1024
"""int: The size at which a restart's debug log is rotated."""

FILE_COPIES = 1
"""int: How many rotated copies of a debug log are kept."""

KEEP_FILES = 400
"""int: The most files kept in the folder."""

STACK_CHARS = 200_000
"""int: The most of a stack that is kept."""

HEADER_STACK_CHARS = 12_000
"""int: How much of the earlier attempt's stack opens the debug log (the whole of it is in its file)."""


def folder():
    """The folder of the files: `unit-debug` in the log folder; `None` when this process may not write in the log folder
    `config.json` names (SEC.64, `log.log_path_refused`)."""
    config = logpaths.read_config_file()
    if log.log_path_refused("log_dir", config):
        return None
    return os.path.join(os.path.abspath(logpaths.log_dir_path(config)), FOLDER)


def debug_path(row, unit, number):
    """The debug log of attempt `number` of the unit whose ledger job is `row` (`None` with no `folder`)."""
    root = folder()
    return root and os.path.join(root, f"job{row}-unit{unit}-attempt{number}.log")


def _stack_name(row, number):
    """The name of the stack file of attempt `number` of the ledger job `row`, in `folder`."""
    return f"job{row}-attempt{number}-stack.txt"


def stack_path(row, number):
    """The stack file of attempt `number` of the ledger job `row` (`None` with no `folder`)."""
    root = folder()
    return root and os.path.join(root, _stack_name(row, number))


def enabled():
    """Whether a restarted attempt writes a debug log (`queue.debug_restarts`)."""
    from planetgen.util import settings
    return bool(settings.get_settings().queue.debug_restarts)


@contextlib.contextmanager
def _opened(root):
    """
    The folder `root`, made when it is missing, opened once while the block runs (SEC.65): yields its descriptor. Never through a link: a folder swapped for one, or
    for anything but a folder, is refused.

    Raises:
        OSError: The folder cannot be made or opened, or is not a folder of its own.
    """
    os.makedirs(root, mode=0o770, exist_ok=True)
    fd = os.open(root, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW | getattr(os, "O_CLOEXEC", 0))
    try:
        yield fd
    finally:
        os.close(fd)


def _prune(where, keep=None):
    """Removes the oldest files of the folder opened as `where` past `keep` (`KEEP_FILES`), by name through that descriptor: a link goes, never what it
    points at (SEC.65). A folder inside is left alone."""
    keep = KEEP_FILES if keep is None else keep
    try:
        found = []
        for name in os.listdir(where):
            info = os.stat(name, dir_fd=where, follow_symlinks=False)
            if not stat.S_ISDIR(info.st_mode):
                found.append((info.st_mtime, name))
        found.sort()
        for _modified, name in found[:max(0, len(found) - keep)]:
            os.unlink(name, dir_fd=where)
    except OSError as exc:
        log.debug(f"The unit debug folder was not pruned ({exc}).", area="queue")


def keep_stack(row, number, text):
    """
    Writes `text` (the stack or traceback of an attempt that did not finish) to the attempt's stack file and returns its path, or `None` when there is nothing to write or the
    file cannot be written (said in the debug log: an attempt's history is never worth a unit).
    """
    if not text:
        return None
    path = stack_path(row, number)
    if path is None:
        return None
    try:
        with _opened(os.path.dirname(path)) as where:
            fd = log.open_log_file(os.path.basename(path), 0o660, dir_fd=where)     # SEC.65: never through a link, only a file of one name
            with os.fdopen(fd, "w", encoding="utf-8") as handle:
                os.ftruncate(fd, 0)
                handle.write(text[:STACK_CHARS])
            _prune(where)
        return path
    except OSError as exc:
        log.debug(f"The stack of attempt {number} of job {row} was not kept ({exc}).", area="queue")
        return None


def _read(name, limit, where):
    """At most `limit` characters of the file `name` in the folder opened as `where`, or `""` when it cannot be read: never through a link, and only a regular file
    with no other name (SEC.66)."""
    try:
        fd = os.open(name, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK | getattr(os, "O_CLOEXEC", 0), dir_fd=where)
        with os.fdopen(fd, "r", encoding="utf-8", errors="replace") as handle:
            info = os.fstat(fd)
            return handle.read(limit) if stat.S_ISREG(info.st_mode) and info.st_nlink == 1 else ""
    except OSError:
        return ""


def _header(attempt, run_id, stage, unit, kind, before, where, root):
    """
    The text that opens a restarted attempt's debug log: which attempt of which unit this is and, when the attempt before it left a row (`before`, from `attempts.Attempt.previous`), how
    that one ended and, when its row says it left a stack, up to `HEADER_STACK_CHARS` of that attempt's own stack file in the folder `root`, opened as `where` (SEC.66: never the path
    the row names, which the web user can write).
    """
    lines = [f"=== debug log of attempt {attempt.number} of unit {unit} of stage {stage} of run {run_id} ({kind}), ledger job {attempt.row}, pid {os.getpid()}, "
             f"started {time.strftime('%Y-%m-%d %H:%M:%S %Z')}"]
    if before:
        ended = before["ended_at"].strftime("%Y-%m-%d %H:%M:%S") if before.get("ended_at") else "never (nothing wrote its end)"
        lines.append(f"=== attempt {attempt.number - 1} ended {before['outcome']} at {ended}: {before.get('error_kind') or ''} {before.get('error_text') or ''}".rstrip())
        name = _stack_name(attempt.row, attempt.number - 1)
        stack = _read(name, HEADER_STACK_CHARS, where) if before.get("stack_file") else ""
        if stack:
            lines.append(f"=== its stack ({os.path.join(root, name)}):\n{stack}")
    lines.append("=== the debug lines of this attempt follow")
    return "\n".join(lines)


@contextlib.contextmanager
def capture(conn, attempt, run_id, stage, unit, kind):
    """
    The debug log of a restarted attempt (`attempt`: `attempts.Attempt`, or `None` for a unit with no ledger row) while the block runs, when the setting is on and the attempt is the
    second or a later one; a first attempt, a unit with no row and a setting turned off write nothing. Says in the run's log (`conn`, the run's Redis) where the file is.
    """
    if attempt is None or attempt.number < 2 or not enabled():
        yield None
        return
    path = debug_path(attempt.row, unit, attempt.number)
    if path is None:
        yield None
        return
    with contextlib.ExitStack() as held:
        try:
            where = held.enter_context(_opened(os.path.dirname(path)))
        except OSError as exc:
            log.debug(f"The debug folder for unit {unit} was not made ({exc}).", area="queue")
            yield None
            return
        _prune(where)
        before = attempt.previous()
        header = _header(attempt, run_id, stage, unit, kind, before, where, os.path.dirname(path))
        with log.captured(path, rotate=(FILE_BYTES, FILE_COPIES), header=header, dir_fd=where) as written:
            if written:
                from planetgen.queue import runrecord
                runrecord.log(conn, run_id, f"unit {unit} is at attempt {attempt.number}: its debug log is {written}", "info", "unit-debug-file", stage=stage, unit=unit)
            yield written
