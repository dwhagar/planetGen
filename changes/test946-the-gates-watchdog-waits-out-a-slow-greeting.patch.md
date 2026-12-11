**Headline:** A test run no longer starts a phase over the first time MySQL is slow to greet; a slow server has to miss three answers in a row, as the watchdog meant.

### Fixed
- TEST.946 (bug): the watchdog of `scripts/test.py` (`tests/lane_services.py`, TEST.376) asks MySQL every 15 seconds and gives a server that holds its port and answers late three answers in a row before it acts, but it read only a timed-out connection as late. A server that took the connection and was slow with its greeting (one stalled on its disk, as under a full gate) made pymysql report a lost connection (2013, "timed out"), which counted as a server that is gone: the watchdog acted at once, and the runner stopped the phase's pytest and started it again, losing every test in flight (a kill test runs about 48 minutes). `mysql_state` now reads a timed-out greeting as late too. New tests in `tests/test_lane_services.py`: a stand-in server on a local port that takes the connection and says nothing, or hangs up; each error `pymysql.connect` can raise and the state it reads as; `SELECT 1` answered, timed out and lost; and the watchdog on the silent stand-in, which restarts nothing before its third late answer. Three of them fail before the fix.

generation-affects: none
generation-output: unchanged
