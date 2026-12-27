# Job engine fault tolerance: research and recommendations

Written 12-25 EST for the engine service plan (`/mnt/project-files/plans/engine-service-plan-2026-12-24.md`; OPS.433 to OPS.443). Boss's order: the engine must be incredibly fault tolerant. This note says which well-known patterns fit what PlanetGen does, what the engine already has (read from `src/planetgen/queue/` on main 0137661), what is missing, and the stage that builds each missing piece. The patterns come from general knowledge of how Erlang/OTP, systemd, Kubernetes, Sidekiq, Temporal, Postgres and the "crash-only software" literature work; I did not benchmark them here.

## 1. What kind of system this is

A few long-lived coordinating processes (the supervisor) and many forked worker processes that run for minutes to hours, hold gigabytes, and write into MySQL. The facts that matter are: failures are mostly the machine (memory kill, reboot, MySQL or Redis restarting), not bad input; work is expensive to repeat, so partial progress must survive; one host, so no consensus problem; correctness matters more than speed, because a galaxy must match an undisturbed run.

## 2. The patterns, and the verdict for each

| Pattern | Idea | PlanetGen today | Verdict and stage |
|---|---|---|---|
| Crash-only design (Candea and Fox) | There is no clean-shutdown code path that differs from a crash. Stopping is killing; starting is recovering. | Recovery from the ledger exists (`Reconciler`, `Launcher.recover`, `resume_after_update`). A graceful drain also exists. | Keep both, but make recovery THE start path and test it by kill. The engine must be correct when SIGKILLed at any line. OPS.434, OPS.438. |
| Supervision tree, "let it crash" (Erlang/OTP) | A tiny supervisor that does nothing risky restarts workers that die. The supervisor itself is restarted by something above it. | Supervisor forks jobs; nothing above it restarts it except a web request spawning it (to be deleted). | systemd is the root supervisor: `Restart=always`. Inside, the loop catches everything so a bug in one duty does not take the others down. OPS.434. |
| Outer retry loop with back-off and jitter | A dependency that is down is waited out, not crashed on. | Jobs retry "passing" failures (`failures.py`) with a doubling wait. The supervisor's own start and turn are not wrapped (OPS.431, OPS.433). | One helper `waitfor.retrying(call, say)`: wait 1 s doubling to 60 s, with jitter, say the wait once per step in HMS, never give up for infrastructure errors (Redis loading, connection refused, lost connection, MySQL error code 2003/2006/2013/1040/1053/1213/1205). Used by every duty, every unit bookkeeping call, and the start. OPS.434 (absorbs OPS.431). |
| Durable state, state machine in a database | Every fact needed to continue is in the database before the action it describes. | Yes: `engine_runs`, `engine_jobs`, `engine_attempts`, `engine_items`, run-record copy in MySQL; Redis only caches (R4). | Keep. Add a check that nothing the supervisor holds in memory is needed after a restart (a "recompute, do not remember" test that restarts it every turn). OPS.438. |
| Fencing token (Kleppmann) | A late zombie worker must not overwrite a newer one's work. | Yes: `commit_item ... WHERE attempt = mine`, done mark in the same transaction as the data. | Keep. This is the most valuable property and is already the strongest part. Add it to the kill matrix as an explicit "two attempts of one unit" case. OPS.438. |
| Idempotent, resumable units | A unit re-run gives the same result, and a half-done unit resumes from its last commit. | Units are seeded and keyed by item rows; pieces carry checkpoints (`engine_piece_results`). | Keep. Add a property test: run unit, kill at a random point, re-run, compare to uninterrupted. OPS.438. |
| Heartbeats and leases | A claim expires unless renewed; an expired claim is reclaimed. | Units have a sign of life (`unitbeat`, `jobbeat`, `unitstuck`) and the supervisor has `alive_key`. Claims are not time-bound leases: a dead supervisor's claims are read by the next one through `Launcher.recover`. | Add a lease to the host lock (kernel `flock` is already released by the OS on death, which is the best lease there is) and keep the beat for the console. Lease for a unit stays heartbeat-based. No new mechanism needed beyond the console showing staleness. OPS.436, OPS.437. |
| Adopting orphaned workers | A restarted coordinator takes over still-running children. | Not possible by design: workers are forked children on a socket pair and exit at the next safe point when it closes (`EXIT_SUPERVISOR_GONE`). | Do NOT build first. Drain-and-resume loses at most one piece per unit. Revisit only if OPS.438's soak shows the loss matters: stage 5 (OPS.439) moves jobs to their own cgroup scopes (`systemd-run --scope`, `Delegate=yes`, `KillMode=process`) and has `Launcher.recover` re-attach by pid file and a re-opened unix socket instead of the inherited pipe. |
| Graceful drain on deploy | Stop taking new work, finish or checkpoint what runs, then restart. | `held.drain_run`, `resume_after_update`. | Make it one command (`planetgen engine drain`), have update.sh call it, and bound it with `TimeoutStopSec=15min` so the unit file enforces it. Website-only changes skip it. OPS.435. |
| Backpressure and admission control | Do not start work the host cannot hold. | The memory gate, pressure controller, disk and database-latency holds, fair-share scheduler. | Keep. OPS.428 to OPS.430 fix the arithmetic that over-held. |
| Poison-job quarantine | A job that always fails stops being retried and is set aside, so it cannot loop the engine. | Partly: `lasting` failures hold the unit for a person (`held.hold_unit`); `killed` retries are capped by `launcher.RETRIES`; `idle` twice fails the run. | Add one rule: a unit killed or stuck N times in different engine lifetimes (a crash loop that survives restarts) is held with the reason and its attempt history, even if each single attempt is under the cap. Count attempts in `engine_attempts`, not in memory. OPS.434. |
| Supervisor never exits on an error | The loop catches everything. | No outer handler in `Supervisor.run`; `cli/supervisor.main` connects before the loop (OPS.433 item 3). | Wrap each duty's turn separately: one failing duty is said once, counted, and skipped that turn while the others run; the watchdog ping is sent only when a full turn finished, so a loop wedged inside one duty is still caught by systemd. OPS.434. |
| systemd watchdog | A hung (not crashed) process is killed. | None. | `Type=notify`, `WatchdogSec=60`, `sd_notify("WATCHDOG=1")` once per completed turn, `READY=1` after the first one, `STATUS=` with the current duty failures so `systemctl status` explains a stall. Needs a duty turn budget below 60 s: long calls go into a worker, never the loop. OPS.434. |
| Restart storms | Many restarts in a row hide a real fault and hammer dependencies. | n/a | `RestartSec=5` plus the in-process back-off; `StartLimitIntervalSec=0` so systemd never gives up; the console shows the restart count of the last day, and a restart in the first 10 s of life is counted as a crash loop and logged at error. OPS.434, OPS.437. |
| Redis durability | Redis is a cache and bus, but must not lose controls in a restart. | Documented `appendonly yes`, `everysec` (`examples/redis/planetgen.conf`), `update.sh` warns when off. | Keep, make the install turn it on. All Redis state must be rebuildable from MySQL: add a test that flushes Redis mid-run and checks the run carries on (that is `LostRuns`; OPS.433 changes it from "end as failed" to "restore and resume"). |
| Observability | You cannot trust what you cannot see. | The Queue page, acts, job logs, error log, `run None` traps. | Engine events stream (OPS.436), console (OPS.437): per-duty last turn time and failure, restarts, resumes, gate decisions, why a unit waits. Every automatic recovery is logged as a sentence with a count. |
| Chaos and kill testing | Prove it by breaking it. | OPS.236 real-process kill tests exist. | OPS.438: a matrix of faults (SIGKILL engine, SIGKILL a job, restart MySQL, restart Redis, flush Redis, reboot-like kill of all, restart Apache, run update.sh, fill disk to the hold, hang a duty to trip the watchdog), each at several points of a small real galaxy run, and the outcome compared with an undisturbed run of the same seed. A nightly soak that does one random fault per hour. |

## 3. Decisions that follow

1. **One supervisor, systemd above it, nothing in Apache.** Chosen by Boss (plan section 3). Everything below hangs off it.
2. **Crash-only recovery is the single start path.** The engine does not know whether it was stopped or killed; it reads the ledger every start. The drain only reduces lost work.
3. **Every infrastructure error is waited out; only a code error counts toward a unit's failure.** One helper, reused (OPS.431 and OPS.433 are retired into OPS.434, not built twice).
4. **The loop is made of isolated duties.** A duty that raises is skipped for the turn and reported; the loop's liveness (the watchdog) is separate from any one duty's health (the console banner).
5. **A run is never ended only because the infrastructure lost its record.** `settle_lost` restores a run whose ledger rows are intact and resumes it, a bounded number of automatic times (default 3 per run) with each one stated in the run log (OPS.433 item 1).
6. **Resource limits are advisory first.** The memory gate decides what runs; the unit has `OOMPolicy=continue`, `OOMScoreAdjust` and accounting on, but no `MemoryMax` on the engine (a ceiling would kill the engine itself). Per-job `MemoryMax` is stage 5, enforced by the kernel as a second wall behind the gate.
7. **Timers are runs.** Orbits, tiles and smoke become scheduled ledger runs with a stored last-start (catch-up) and run order; the update stays in systemd because it restarts the engine (plan section 12).

## 4. Fault list the tests must cover (OPS.438 checks each)

| Fault | Expected |
|---|---|
| SIGKILL of the engine mid-stage | systemd restarts it in about 5 s; the run carries on from rows; no unit done twice; same galaxy as undisturbed |
| SIGKILL of one job | that unit is handed out again with a larger claim; the run carries on |
| MySQL stopped for 10 minutes | the engine stays up, says the wait in HMS, jobs hold at their next commit, all resume; nothing marked failed |
| Redis stopped, or loading, or flushed | same; a flushed Redis loses no run (restored from the MySQL copy) |
| Machine reboot (all processes killed) | engine starts after MySQL and Redis (`After=`), runs resume, automatic resume count shown |
| `systemctl restart apache2`, reload, gunicorn restart | no effect on the engine or any job |
| `update.sh` on code that changed the queue | drain, restart, resume if the epoch matches; website-only change touches nothing |
| A duty that hangs forever | no ping for 60 s, systemd kills and restarts the engine, the hang is in the log |
| A unit that kills its process every attempt | held as poison with its history; the rest of the run finishes |
| Disk full | the disk hold stops admission, says why, and releases when space returns |
| Two engines started by mistake | the second exits at once on the host lock (kernel lock, no stale file) |

## 5. What this note does not do

It does not change code. The build is OPS.434 to OPS.443 in the stage order of the plan; each stage deletes what it replaces and cites this table for the pieces it implements.
