**Headline:** `--console` follows the system's progress rules: real counts, elapsed time and time left in H:M:S, live bars on a terminal.

### Changed

- `scripts/test.py --console`: on a terminal two live bars (the phases, and the tests of the phase in progress, each with count, elapsed and time left); with no terminal (a pipe, `tee`, the run log) a progress line at most every 30 s and ten percentage points, such as `non-browser 16% (2,310 of 14,400 tests, 3 failed), 1m 56s elapsed, about 10m 12s left`, and one closing line per phase. The time-left figure uses the same HMS wording as the rest of the product.

generation-affects: none
generation-output: unchanged
