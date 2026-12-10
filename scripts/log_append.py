"""
scripts/log_append.py

Appends what it reads on standard input to one log file, for `scripts/logrecord.sh` (SEC.63).

update.sh and install.sh run as root, and the files they append to, `update.log` and `error.log`, are in the log folder,
which the web server's group may write (root, that group, 2770: setup-debug-log.sh). A name there opened by root with the
shell's `>>` could be a link that whoever runs as the web server put there, or a second name of another file (a hard
link), and root would write into, or create, whatever it points at. This opens the file once, never through a link
(`O_NOFOLLOW`), and only when it is a regular file with no other name; the shell's records reach it through a pipe.

It reads its input to the end whatever happens to the file: the shell writes into that pipe, and a pipe nobody reads
would stop the script (SIGPIPE). A file it cannot use is said once on standard error and the records are dropped, as when
the folder cannot be written; it ends with status 0 whatever happened to the file, and the script's own status never changes.

Usage:
    python3 -I scripts/log_append.py --check PATH
        exit 0 when PATH may be used (missing, or a regular file with one name), 1 with the reason on stdout
    python3 -I scripts/log_append.py PATH DONE [BUFFER]
        copy BUFFER (the records kept before the folder was known; removed after) and then standard input to PATH, and
        remove the file DONE once the input has ended and everything is written (`log_close_files` waits for that)

Standard library only: root runs it with `python3 -I`, and nothing is imported from the repo.
"""

import os
import signal
import stat
import sys

FILE_MODE = 0o666
"""int: The mode a missing log file is made with, less the umask: what the shell's `>>` made before (0644 under root's
usual umask 022)."""


def open_log(path):
    """
    `path` opened for appending: made when missing, never through a link, and only a regular file with no other name.

    Raises:
        OSError: The file cannot be used; the message says why, for the admin.
    """
    flags = os.O_WRONLY | os.O_APPEND | os.O_CREAT | os.O_NOFOLLOW | os.O_NONBLOCK | getattr(os, "O_CLOEXEC", 0)
    try:
        # O_NONBLOCK: a FIFO put at the name is refused at once (ENXIO) or found below, never waited on.
        fd = os.open(path, flags, FILE_MODE)
    except OSError as exc:
        if os.path.islink(path):
            raise OSError(exc.errno, f"{path} is a symbolic link") from None
        raise OSError(exc.errno, f"{path} cannot be opened ({exc.strerror or exc})") from None
    info = os.fstat(fd)
    why = None
    if not stat.S_ISREG(info.st_mode):
        why = f"{path} is not a regular file"
    elif info.st_nlink != 1:
        why = f"{path} has another name too (a hard link)"
    if why:
        os.close(fd)
        raise OSError(why)
    os.set_blocking(fd, True)
    return fd


def check(path):
    """None when `path` may be used (missing, or a regular file with one name, and not a link), else why not. Opens nothing."""
    try:
        info = os.lstat(path)
    except FileNotFoundError:
        return None
    except OSError as exc:
        return f"{path} cannot be looked at ({exc.strerror or exc})"
    if stat.S_ISLNK(info.st_mode):
        return f"{path} is a symbolic link"
    if not stat.S_ISREG(info.st_mode):
        return f"{path} is not a regular file"
    if info.st_nlink != 1:
        return f"{path} has another name too (a hard link)"
    return None


def _write_all(fd, data):
    while data:
        written = os.write(fd, data)
        data = data[written:]


def _remove(path):
    try:
        os.unlink(path)
    except OSError:
        pass


def append(path, done, buffer=None, source=0):
    """
    Copies `buffer` (then removes it) and everything read from the descriptor `source` to `path`, until `source` ends; then
    removes `done`. A file that cannot be opened or written is said once on stderr, and the rest is read and dropped.
    """
    try:
        fd = open_log(path)
    except OSError as exc:
        fd = None
        print(f"warning: {exc.strerror or exc}; the lines go on the screen only.", file=sys.stderr, flush=True)
    if buffer:
        try:
            with open(buffer, "rb") as kept:
                if fd is not None:
                    _write_all(fd, kept.read())
        except OSError:
            pass
        _remove(buffer)
    while True:
        try:
            chunk = os.read(source, 65536)
        except InterruptedError:
            continue
        except OSError:
            break
        if not chunk:
            break
        if fd is None:
            continue
        try:
            _write_all(fd, chunk)
        except OSError as exc:      # a full disk, say: say it once and keep reading
            print(f"warning: {path} could not be written ({exc.strerror or exc}); the lines go on the screen only.",
                  file=sys.stderr, flush=True)
            os.close(fd)
            fd = None
    if fd is not None:
        os.close(fd)
    _remove(done)


def main(argv):
    if len(argv) == 3 and argv[1] == "--check":
        why = check(argv[2])
        if why:
            print(why)
            return 1
        return 0
    if len(argv) not in (3, 4):
        print("usage: python3 -I log_append.py --check PATH | PATH DONE [BUFFER]", file=sys.stderr)
        return 2
    # Only the end of its input ends it: Ctrl-C, a hang-up or a stop of the script's group must not take the reader away
    # while the script still writes (the script itself decides when to stop, and closes the pipe).
    for name in ("SIGINT", "SIGHUP", "SIGTERM", "SIGQUIT", "SIGPIPE"):
        if hasattr(signal, name):
            signal.signal(getattr(signal, name), signal.SIG_IGN)
    append(argv[1], argv[2], argv[3] if len(argv) == 4 else None)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
