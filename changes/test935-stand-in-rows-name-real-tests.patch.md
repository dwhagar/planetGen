**Headline:** Sixteen stand-in rows that named a test which does not exist now name the one that does, and a test keeps them so.

### Fixed
- Sixteen test names in the stand-in table (TQ6 and fifteen more) were spelled by an older name (disc for disk, ionising for ionizing) or named a test that was never written; each now names the test that checks it, in the table, the gap-filling plan, the reference data and the site pages.
- `test_stand_in_tests_exist.py` fails when a row names a test that is not in `src/tests`.

generation-affects: none
generation-output: unchanged
