**Headline:** A claim to be starting the supervisor is no longer kept alive by a reused process id or by a caller on another host that is long gone.

### Fixed
- **A stale claim looked live (OPS.319).** The claim a caller writes while it starts the supervisor held only its host and process id, so on this host any process that was later given that id (after a reboot, or on a busy day) made a dead caller's claim look live and held every later start off, and a claim left by a caller on another host was believed for ever. The claim is now `host:pid:identity:since`: `util/process.start_identity` takes the machine's boot id and the process's start time from `/proc`, `process.same_process` says a process with that id that started at another time is not the caller, and a claim made on another host is believed for `FOREIGN_CLAIM_SECONDS` (15 minutes, a stand-in) and then taken. A claim of any other form (one written before this change) is taken at once. The tests cover the reused id, the same process, the other host before and after the limit, and the exit notice, and the kill test of the supervisor passes.

generation-affects: none
generation-output: unchanged
