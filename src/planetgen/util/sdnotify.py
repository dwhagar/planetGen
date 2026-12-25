# planetgen/util/sdnotify.py

"""
The systemd notify protocol (OPS.434), standard library only: a service unit with `Type=notify` and `WatchdogSec=` is told that the process is ready and, as long as it is well, pinged.

`notify("READY=1")`, `notify("WATCHDOG=1")` and `notify("STATUS=...")` write one datagram to the socket named in `NOTIFY_SOCKET` (an abstract socket when the name starts with `@`). Outside systemd the variable
is unset and every call does nothing. A failure to write is never an error: a ping that is lost is only a ping.
"""

import os
import socket


def socket_address():
    """The socket systemd listens on, as `socket.sendto` wants it, or `None` when this process was not started by a notifying unit."""
    address = os.environ.get("NOTIFY_SOCKET")
    if not address or address[0] not in "/@":
        return None
    return "\0" + address[1:] if address[0] == "@" else address


def notify(*states):
    """Sends `states` (each `NAME=value`) as one message; returns whether it was sent (`False` outside systemd or when the write failed)."""
    address = socket_address()
    if address is None:
        return False
    try:
        with socket.socket(socket.AF_UNIX, socket.SOCK_DGRAM | socket.SOCK_CLOEXEC) as sock:
            sock.sendto("\n".join(states).encode("utf-8", "replace"), address)
        return True
    except OSError:
        return False


def watchdog_seconds():
    """The watchdog interval systemd gave this process (`WATCHDOG_USEC`) in seconds, or `None` when it has none."""
    try:
        usec = int(os.environ.get("WATCHDOG_USEC", ""))
    except ValueError:
        return None
    pid = os.environ.get("WATCHDOG_PID")
    if usec <= 0 or (pid and pid != str(os.getpid())):
        return None
    return usec / 1_000_000
