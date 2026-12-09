**Headline:** A generate command that is killed no longer leaves its run recorded as running, a stage cut into no units no longer asks the database for nothing, and units carried over from an earlier run no longer pass for work done here.

### Fixed
- TEST.930, first part: a command that prints a system to its output (`generate.py system --output`) is the only user of the run it records. When that command is killed (a test's time limit, a closed terminal), the supervisor now ends the run at once instead of carrying it on for the minutes it would take, so the next command is not refused as busy. The run says so in its own log (`run.starter_stopped`). A run other processes may use is carried on as before. A run counts as watched by the supervisor only while the supervisor itself shows signs of life.
- TEST.930, second part: the 120 s test of the output command builds its system with one orbit (0.2 to 8 s) instead of a full system (20 to 554 s, 96% in the air history solve). The limit is not raised.
- OPS.386: a stage cut into no units reads no earlier rows and asks the database for nothing (no `IN ()`).
- OPS.387: units carried over from an earlier run count in a stage's done and cost only. The stage's rate, its recorded times and the estimate of time left come from the work done here, and the history row of a stage that carried units is stored as skipped, with the number carried as its reason.

generation-affects: none
generation-output: unchanged
