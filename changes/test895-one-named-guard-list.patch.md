**Headline:** Every selection of tests (`scripts/test.py changed`, the train gate and the PR picker) now runs one named list of guard tests, whatever the change.

### Fixed
- TEST.895: a guard test, a static check that reads the source tree, the docs or the data as text (spelling, citations, wiring, registries, units), is selected by no list of changed files, so trains and slices merged with one red that no run had started (TEST.826, TEST.902). The guards are now one list, `scripts/data/guard_tests.txt`, read by `pytest --changed` (so `scripts/test.py changed`; the guards also stay under a time limit), by `scripts/train_gate.py files` (a guard is not left to the census run) and by `scripts/pick_tests.py`; the train gate's separate fixed tuple is gone. `tests/test_guard_list.py` fails when a test file that walks the tree (rglob, os.walk, glob, `git ls-files`) is not on the list or a listed file is gone.

generation-affects: none
generation-output: unchanged
