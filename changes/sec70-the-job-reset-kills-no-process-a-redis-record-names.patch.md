**Headline:** Resetting the jobs as root no longer kills whatever process a record in Redis names.

### Security
- SEC.70 (bug): `update.sh --reset-jobs` (root) and `python3 -m planetgen.cli.reset_jobs` killed (SIGKILL, with its whole process group when it led one) every live process of this host that a queue worker's record in Redis named. RQ, which wrote those records, is gone, and the web server's user holds the site's Redis login, so whoever took over the web user could have root kill any process of the machine, such as the SSH server or MySQL, at the next reset. The worker kill is removed: the reset still stops what the update guard lists, has the supervisor stop every job process it forked and end the ledger's rows, and removes the RQ keys an older release left (the workers' records among them), the run records and the pause flag; stop-all (`update.sh --kill-all`) is what ends every planetgen process. The test that a worker process was killed now checks that the record is removed and the process it names is left running.

generation-affects: none
generation-output: unchanged
