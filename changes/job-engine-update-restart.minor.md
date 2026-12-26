**Headline:** An update now restarts the job engine on the new code when the pull changed what it runs, and carries the drained runs on.

### Changed
- **The update restarts the engine only when it must.** `update.sh` stops the engine's unit after the runs are drained, starts it again before the update ends, and says in its last line whether it did; a pull of pages, notes or tests (`scripts/data/engine_unaffected_paths.txt`) leaves it running. The warm-up uses the running engine instead of starting one (OPS.435).
- **`planetgen.cli.engine status`** says whether the engine is running.
