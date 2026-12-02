# planetgen/queue/__init__.py

"""
The work queue: runs of generation and the API's long jobs, on Redis and the job ledger (OPS.235: RQ is gone).

`redisclient.py` makes the one Redis client; `redisqueue.py` holds the
connection, the JSON serializer and the time limits, `workers.py` sizes
the workers of a stage, and the supervisor's launcher forks each job from
a template process (`supervisor.py`, `launcher.py`, `template.py`). A run's record and counters are in Redis
(`runrecord.py`) and its jobs are rows of the job ledger in the control database (`ledger.py`, written by
`planrows.py`); `runeta.py` works out the time left from the record,
`progress_rate.py` the rate behind every bar's estimate, and
`progress_file.py` the progress a web-started run writes for the page.
`commands.py` is the registry of commands and the step list a request
becomes; `wrapper.py` starts a run from that list and cuts each stage into its units;
`units.py` runs one stage on that spine (PERF.97: a unit is data,
the done-set barrier, the starter following the run); the unit that finishes
a stage queues the opening of the next. `work.py` keeps the worker count and a task's
seed, `api_jobs.py` queues the API's long operations (light jobs, `lightjobs.py`), `load.py` reads
the server's load for the queue page and `redishealth.py` what the admin
Stats page shows about Redis. The MySQL job tree
and its tables are gone (PERF.98, PERF.100); the job ledger (`engine_runs`, `engine_jobs`, `engine_attempts`) is not that tree. The design, and how it was
built, is `docs/design/operations/redis-and-the-work-queue.md` (PERF.86), and for the ledger, the supervisor and the launcher
`docs/design/operations/job-engine.md`.
"""
