**Headline:** The full-suite script now picks a safer worker count, protects MySQL from the out-of-memory killer and says when a machine has no swap.

### Changed

- `scripts/run-full-suite.sh`: before the run it takes 1,500 MB a worker after 3,000 MB kept for MySQL (at most one worker per core and eight in all) instead of test.py's 1,000 MB estimate, marks MySQL so the kernel ends a test worker before it ends MySQL, caps MySQL's buffer pool at a quarter of the free memory for the run, and prints a swap note when the machine has none. `-n N` still overrides the count.

generation-affects: none
generation-output: unchanged
