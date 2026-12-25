**Headline:** The job engine is now a service that never stops for lack of work or for an error: `python -m planetgen.cli.engine run`, installed as `planetgen-engine.service`, and nothing in the web app or the command line starts it any more.

### Changed
- **The supervisor is `planetgen.cli.engine run` and no longer starts on demand or ends when idle.** A web request, a status poll or a command that finds no engine says "the engine is not running" (at most once a minute) and leaves its request on the ledger or the Redis list, which the engine serves when it is back. The detached start, the start claim and the five-minute idle exit are deleted (OPS.434).
- **MySQL or Redis being down, loading or refusing connections no longer ends the engine.** One helper (`planetgen.queue.waitfor`: waits of 1s doubling to 1m, said in HMS) waits it out before the loop starts and in it; a turn of the loop that fails is said once and tried again (OPS.431, and the general form of OPS.433 item 2).
- **systemd watches it.** The engine tells systemd it is ready, pings the watchdog after every turn that completed and reports its failing duties in `systemctl status`; `install.sh` and `update.sh` install `planetgen-engine.service` with the maintenance units. A second engine waits for the host's lock instead of exiting, and an engine waits while an update runs (the update starts its own for the cache warm-up).

### Added
- `examples/macos/org.planetgen.engine.plist` and a "job engine service" section in the deployment guides (Linux, macOS, Windows).
