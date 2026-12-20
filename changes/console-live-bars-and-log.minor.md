**Headline:** `run-full-suite.sh --console` now draws the live progress bars on your terminal while the log file keeps plain lines.

### Changed

- `scripts/test.py --console --log FILE`: the terminal gets the live bars with the test lines scrolling above them, and FILE gets the same lines as plain text, with no bar control codes. `scripts/run-full-suite.sh --console` uses it whenever its output is a terminal; piped, it still tees the periodic progress lines to the log.

generation-affects: none
generation-output: unchanged
