**Headline:** The TODO list files every item handed out since docs pass e, all marked high priority, and the lanes board says the lanes are closed and work runs one thread at a time.

### Fixed

- Docs: GEN.2070 to GEN.2080, UX.353 to UX.363, ADM.163 to ADM.166, TEST.965 to TEST.969 and OPS.413 to OPS.421 are filed in TODO.md, the number map and the 8.1 version file, each with "Priority: high (Boss, 12-18)". GEN.2074 (PR 7856) goes into the number map as done and TEST.935 (PR 7736) is retired.
- Docs: OPS.413 and TEST.968 had been handed out twice; the 12-18 meanings stand and the CI findings moved to OPS.421 and TEST.969. The next free ids are GEN.2081, TEST.970, OPS.422, UX.364 and ADM.167.
- Docs: `docs/plan/lanes.md` and `lane-designations.md` say that every lane closed on 2026-12-15, the coordinator holds the TODO job, and the order of the next eight threads follows `reports/plan-2026-12-18.md`.

### Added

- `scripts/run-full-suite.sh`: on any Ubuntu machine one command sets up MySQL, Redis, the Python packages and the datasets, runs the full suite in the background, and writes one result file (failing tests with their verdicts, the machine, the commit) that can be attached. It is described in `docs/reference/testing.md`.

generation-affects: none
generation-output: unchanged
