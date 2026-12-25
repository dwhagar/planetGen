**Headline:** Example systemd units for the job engine and its console, an Apache proxy for the console, tighter mod_wsgi limits, and the engine fault-tolerance research note.

### Added
- **`examples/systemd/planetgen-engine.service` and `planetgen-console.service`.** The engine unit restarts always, never gives up, has a watchdog, and does not stop when MySQL or Redis restart; the console unit serves the engine's live admin page on a socket for Apache to proxy. Neither is installed yet: OPS.434 and OPS.437 build what they run.
- **`docs/design/operations/engine-fault-tolerance.md`:** the patterns chosen for the engine, what it already has, and the fault list its tests must cover.

### Changed
- **The Apache example** proxies `/engine/` to the console and sets `queue-timeout`, `deadlock-timeout`, `graceful-timeout` and `shutdown-timeout` on the mod_wsgi daemon, so a stuck daemon no longer holds the site for minutes.
