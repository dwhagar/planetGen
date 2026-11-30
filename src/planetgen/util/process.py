"""
Whether a process is alive on this machine: the one answer the queue (workers, the run line, the stop-all, the memory gate,
the stuck-unit watch) and the admin's update guard share, so a fix to it lands everywhere at once.
"""

import os
import signal


def pid_alive(pid):
    """
    Whether a process with this id is running here. A process of another user counts as running (the signal check
    says permission denied, so it is there); a zombie (ended, not yet reaped) does not; anything that is not a
    positive int names nothing.
    """
    if not isinstance(pid, int) or pid <= 0:
        return False
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    except OSError:
        return False
    try:
        with open(f"/proc/{pid}/stat", "rb") as handle:
            return handle.read().rpartition(b")")[2].split()[0] != b"Z"
    except (OSError, IndexError):
        return True


def start_identity(pid):
    """
    What tells the process `pid` from a later one that is given the same id (OPS.319): the machine's boot id and the process's start time in clock ticks (field 22 of `/proc/<pid>/stat`), joined by
    a dot. Process ids are reused, after a reboot at once and on a busy machine within hours, so an id alone cannot say that the process that wrote a claim is the one running now. Empty
    where `/proc` cannot say (another system, a process that is gone), and then only the id is judged.
    """
    try:
        with open(f"/proc/{int(pid)}/stat", "rb") as handle:
            started = handle.read().rpartition(b")")[2].split()[19].decode()
        with open("/proc/sys/kernel/random/boot_id", "r", encoding="ascii") as handle:
            boot = handle.read().strip()
    except (OSError, IndexError, ValueError):
        return ""
    return f"{boot}.{started}"


def same_process(pid, identity):
    """Whether the process `pid` runs here and is the one that had `identity` (`start_identity`, taken when it wrote its claim): a reused id is another process. An empty `identity` says only that the id runs."""
    if not pid_alive(pid):
        return False
    return not identity or start_identity(pid) in ("", identity)


class Stopped(KeyboardInterrupt):
    """A command was told to stop by SIGTERM; `reason` says by what (the line a canceller left, OPS.95). A `KeyboardInterrupt`, so a
    run ends as canceled as Ctrl+C ends it."""

    def __init__(self, reason):
        super().__init__(reason)
        self.reason = reason


NO_REASON = "a SIGTERM that left no reason (a kill, or a cancel that could not write one)"
"""str: What a command says when its SIGTERM came with no reason left for it."""


def interrupt_on_sigterm():
    """Makes SIGTERM (Cancel on the Generate page, `kill`, the update guard, stop-all) raise `Stopped`, a `KeyboardInterrupt`, so a
    run ends as canceled in Redis the way Ctrl+C ends it, and carries who sent the signal when the canceller left a reason
    (`admin.stop_reason`). Returns the handler it replaced, for `signal.signal(signal.SIGTERM, previous)`."""
    from planetgen.admin import stop_reason
    stop_reason.clear(os.getpid())

    def on_term(_signum, _frame):
        raise Stopped(stop_reason.take(os.getpid()) or NO_REASON)
    return signal.signal(signal.SIGTERM, on_term)
