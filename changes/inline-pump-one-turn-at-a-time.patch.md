**Headline:** The test queue's pump takes one turn at a time, so a follower can no longer hand a running unit out a second time.

### Fixed
- **`test_follow_draws_the_warm_up...` failed under workers (TEST.899).** The inline queue's pump (`tests/inline_queue.py`) made a launcher on each call; one that came while another thread's had marked a row `running` and not yet begun its attempt read the row as one a supervisor that ended had left (`Launcher.recover`), handed the unit out again and ran it a second time. The pump now takes one turn at a time, as the supervisor's duty is one, with a test that holds a unit in the fork and pumps from a second thread.

generation-affects: none
