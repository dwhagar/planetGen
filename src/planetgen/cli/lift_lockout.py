# planetgen.cli.lift_lockout

"""
Lifts login lockouts (SEC.1, SEC.21) from the command line, for an admin
locked out of the web interface itself:

    python3 -m planetgen.cli.lift_lockout --ip 203.0.113.5    # one address
    python3 -m planetgen.cli.lift_lockout --user admin        # one username
    python3 -m planetgen.cli.lift_lockout --all               # every lockout

One of the three is needed. An IPv6 address is lifted by its /64, as it is
counted, and a username by any spelling that reaches its account (SEC.58).
Lifting also forgets the count (and an address's doubling level).
Each lift is written to the activity log as `DB lockout.lift`. The
lockouts live in Redis, on the rate-limit storage (`config.json`'s
`ratelimit.storage_uri`, else `redis.url`; SEC.30). `planetgen.cli.lockouts`
lists what is locked.
"""

import argparse
import sys

import redis

from planetgen.admin import activity_log, throttle
from planetgen.api.config import ratelimit_storage_uri
from planetgen.cli import lockouts
from planetgen.util import log


def _account_name(typed):
    """
    The name `--user` is lifted under before it is folded, as the sign-in counts it (`api.loginguard.account_name`, SEC.58): the
    stored name of the account the accounts table finds for `typed` (blind to case, accents and width), or `typed` itself when it
    names no account or the control database can't be read (the folded name still lifts every spelling the fold reaches).
    """
    from planetgen.admin import auth
    from planetgen.db import store
    try:
        conn = store.get_control_connection()
    except Exception as exc:  # noqa: BLE001 -- the lift goes on under the typed name, folded
        log.swallowed("cli/lift_lockout", "_account_name", exc)
        return typed
    try:
        return auth.account_username(conn, typed) or typed
    except Exception as exc:  # noqa: BLE001 -- as above
        log.swallowed("cli/lift_lockout", "_account_name", exc)
        return typed
    finally:
        conn.close()


def main(argv=None):
    """
    Lifts the lockouts the arguments name, writes the lift to the activity log (`DB lockout.lift`, with how many) and prints how many were lifted.

    Returns:
        int: 0, or 1 when the lockouts are not kept in Redis (`lockouts.redis_store` says why) or Redis could not be used. An address that cannot be locked is a usage error.
    """
    parser = argparse.ArgumentParser(description="Lift a login lockout (an address, a username, or every one).")
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--ip", help="Lift the lockout of this address (an IPv6 address: its /64).")
    group.add_argument("--user", help="Lift the lockout of this username.")
    group.add_argument("--all", action="store_true", help="Lift every lockout.")
    log.add_debug_arguments(parser)
    args = parser.parse_args(argv)
    log.apply_debug_arguments(args, parser, errors_to_stderr=True)

    # Both stay None for --all: the store's `lift` takes None as "any scope" and "any subject".
    scope = subject = None
    if args.ip is not None:
        scope, subject = throttle.SCOPE_IP, throttle.ip_subject(args.ip)
        if subject is None:
            parser.error(f"{args.ip!r} is not an address that can be locked (invalid or loopback).")
    elif args.user:
        scope, subject = throttle.SCOPE_USER, throttle.normalize_username(_account_name(args.user))
    store = lockouts.redis_store()
    if store is None:
        return 1
    try:
        lifted = store.lift(scope, subject)
    except redis.RedisError as exc:
        log.error(f"Redis at {ratelimit_storage_uri()} could not be used ({exc}).")
        return 1
    target = f"{scope}:{subject}" if scope else "all"
    activity_log.event("DB", "lockout.lift", user=activity_log.login_name(), target=target, lifted=lifted)
    activity_log.console_call("cli/lift-lockout", target=target)
    print(f"Lifted {lifted} lockout{'' if lifted == 1 else 's'} ({target}).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
