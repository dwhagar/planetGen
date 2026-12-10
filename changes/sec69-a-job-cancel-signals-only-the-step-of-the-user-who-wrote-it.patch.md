**Headline:** Canceling a Generate job as root no longer stops whatever process the web server's user names.

### Security
- SEC.69 (bug): when the runner of a Generate job is gone, Cancel ends the step's process group from the job folder's `step.pid` (SIGTERM, then SIGKILL). The jobs folder belongs to the web server's user, which writes that file and can keep a job running with its runner gone, and root cancels the job too: the update guard when the operator answers y or passes `--yes`, and stop-all with `update.sh --kill-all`. So whoever took over the web user could have root stop any process group of the machine, such as the SSH server or MySQL, at the next update that canceled the job. Now `step.pid` is believed the way the update guard believes a run's marker: it is read only from a plain file, never through a link, and its group is signaled only when the group's leader runs as the user who owns the file (`updateguard.runs_as`, the rule `marker_is_genuine` already used, now shared); as root, a group whose owner cannot be told is left alone. New tests in `tests/test_stopall.py`: a `step.pid` naming another user's group, read through a link, or naming a group whose owner root cannot tell is not signaled, also through a whole cancel; the group of the user who wrote it still is.

generation-affects: none
generation-output: unchanged
