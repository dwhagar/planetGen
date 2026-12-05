**Headline:** Three broad `except` handlers no longer swallow bugs silently, and the run store's wait line writes its time in the standard form.

### Fixed
- TEST.920: `test_every_broad_except_reraises_or_logs` was red on main for three handlers that neither re-raise nor log, brought in by PR 7627 (OPS.325 to OPS.329: `cli/clear_caches.py` `wipe`, `cli/tiles.py` `_existing_databases`) and PR 7628 (OPS.314 and OPS.324: `queue/runstore.py` `wait_line`). `wipe` now catches only what an unreachable Redis raises (`RedisError`, `OSError`) and `_existing_databases` only what a server that cannot answer raises (a MySQL error, `OSError`); any other error is a bug and now shows. `wait_line` is a diagnostic that must never raise, so it stays broad but logs the error through `log.swallowed`. Tests cover each.
- TEST.902: `queue/runstore.py` wrote the ledger answer time by hand (`{LEDGER_ANSWER_SECONDS} s`, PR 7628); it now uses `format_duration_seconds` ("10s"), which `test_hand_formatted_units` asks for. `test_runstore.py` expects the new text.

generation-affects: none
generation-output: unchanged
