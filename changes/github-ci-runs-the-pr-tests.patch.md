**Headline:** Every pull request now gets a green or red check from GitHub for the tests its changes reach, and the full suite is one button before a version bump.

### Added
- `.github/workflows/pr-tests.yml` runs on every pull request into main, on the merge with main: the pre-gate (`scripts/pregate.py`), then the test files the changes reach (`scripts/train_gate.py files`, split over as many machines as their last durations need, run file by file against MySQL 8.0 and Redis, the known-red list excepted).
- `scripts/data/hosted_skip.txt` lists the twelve test files that ran past their time limit on a hosted machine; the PR check leaves them out and names them in its summary, the lane machines gate them and the full suite runs them (Boss, 2026-12-16).
- `.github/actions/test-env` is the setup the CI jobs share: the virtualenv, the NLTK words, the datasets the tests read, and Chromium when a browser test is picked.
- The CI workflow has a `full-suite` job, started by hand (Actions > CI > Run workflow): every test file split over 32 machines by its last duration, with inputs to run one shard again, pick MySQL 8.0 or 8.4, Python 3.12 or 3.13 and the generation workers.

### Changed
- The CI math check fetches the datasets it reads first (it had failed on every scheduled run since it needs the stellar data), and CI no longer skips `claude/*` branches.
- The CI browser job now fetches the datasets, and the macOS install job names Python 3.12 (Homebrew's `python3` is 3.15 now, which the locked libraries have no wheels for).
- The four whole-suite legs of the old `test` job, which could not finish inside one 60 minute job, are replaced by the sharded `full-suite` job.
- `docs/reference/testing.md`, `docs/reference/ci-runners.md` and the architecture map of the workflows say when each workflow runs.

generation-affects: none
generation-output: unchanged
