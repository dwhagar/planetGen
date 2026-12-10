**Headline:** A long run's admin page ends with the run's newest log lines again, and reads only the lines it shows.

### Fixed
- OPS.394 (bug): the admin run page (`GET /api/admin/work/<id>`) took a run's last 300 events as the tail of its first 100,000 (`read_events(..., count=100_000)`). The event stream is trimmed only roughly to 100,000 (`XADD MAXLEN ~`, whole stream nodes), so a run past that holds a few dozen events more, and the page stopped short of the newest ones, such as the line that says why a long run stopped; every view also read and decoded all 100,000 events (1.55 s of Redis read alone) to show 300. The page now reads its 300 from the end of the stream (`runrecord.last_events`, `XREVRANGE`). New tests: `last_events` on a stream `log` trimmed roughly (`tests/test_run_record.py`) and the page's API on a run of 100,500 events (`tests/test_queue_page.py`), which ended at line 99,996 before the fix.

generation-affects: none
generation-output: unchanged
