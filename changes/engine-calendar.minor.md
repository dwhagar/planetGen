**Headline:** The job engine now runs the nightly tile rebuild, the monthly orbit update and the smoke run itself, on its own calendar.

### Added
- A calendar duty in the engine (`queue/schedule.py`, table `engine_schedule`): orbits on the 1st at 3:30 AM, tiles every night at 5:00 AM after orbits has ended, the cache warm-up once the tiles build ended well, smoke at 4:30 AM. A night missed while the host or the engine was down is made up, nothing starts twice, and a job lost with Redis starts again.

### Changed
- The upkeep runs as the engine's own jobs (the maintenance lane, the memory gate, niced with idle I/O), under the database account of `/etc/planetgen/maintenance.env`, which the installer now makes readable by the web user's group.

### Removed
- The orbits, tiles and smoke systemd units and their installer options (`--skip-tiles-timer`, `--with-smoke-timer`); a deploy stops, disables and removes them from a host that had them. The update timer stays. On macOS the orbit update stays a launchd daemon.
