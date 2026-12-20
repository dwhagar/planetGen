**Headline:** `--console` now shows every test as it finishes and every failure's full report the moment it happens.

### Changed

- `scripts/test.py --console` (also passed by `scripts/run-full-suite.sh --console`): one line per test with its outcome and the share done, and each failure's full report printed at once instead of at the end of the phase. The console and the run log show the same lines. Before, a console run showed only dots until a phase ended.

generation-affects: none
generation-output: unchanged
