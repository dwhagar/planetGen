#!/usr/bin/env python3
"""
Runs a slice of the suite in chunks that a restart of the cloud box does not undo.

    scripts/chunked_test.py run [--chunks area:web area:db ...] [--parallel N] [--id NAME]
    scripts/chunked_test.py status [--id NAME]

The box restarts about every 40 minutes and kills what runs on it; a run of `scripts/test.py area web` that was 35 minutes in then starts again from
nothing unless it was asked to resume. This runs one `scripts/test.py <command> --resume --slot N` per chunk, one chunk after the other (or
`--parallel N` at once, each on its own Redis slot, `--slot` of `test.py`, TEST.724), and writes a line for each chunk that finished
(`.test-chunks/<id>.jsonl`: chunk, exit code, seconds, the last line `test.py` printed). The same command again after a restart skips the chunks
that finished (a chunk that failed counts as finished: its failures are the answer, run `scripts/test.py failed` for them) and runs the one that was
in flight with `--resume`, which skips the tests of it that already passed (TEST.148, TEST.208), so a restart costs the tests that were in flight.

A chunk is `area:<name>` (one of the areas of `scripts/test.py`), `browser`, or `changed`. With no `--chunks` it is every area, then `browser`.
`--id` names the run (default `default`: one run at a time per checkout); `--fresh` forgets the chunks of that run and starts over.
Exit status: 0 when every chunk passed, 1 when one failed, 2 on wrong arguments.
"""

import argparse
import concurrent.futures
import json
import os
import subprocess
import sys
import time

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
CHUNK_DIR = os.path.join(ROOT, ".test-chunks")
"""str: The folder of the runs' records (`<id>.jsonl`, a line per finished chunk) and the failure logs of the chunks (not tracked by git)."""
AREAS = ("web", "api", "db", "generation", "physics", "names", "ops", "other")
"""tuple: The areas of `scripts/test.py`, one chunk each by default."""
SLOTS = 5
"""int: The Redis slots of a machine (`test.py --slot`, 0 to 4)."""


def default_chunks():
    """Every area, then the browser tests: what `test.py full` covers, in pieces."""
    return [f"area:{name}" for name in AREAS] + ["browser"]


def command_of(chunk, slot):
    """The `scripts/test.py` command line of a chunk, or None when the chunk is not one of the three kinds."""
    base = [sys.executable, os.path.join(ROOT, "scripts", "test.py")]
    tail = ["--resume", "--slot", str(slot)]
    if chunk.startswith("area:") and chunk[5:] in AREAS:
        return base + ["area", chunk[5:]] + tail
    if chunk in ("browser", "changed"):
        return base + [chunk] + tail
    return None


def record_path(run_id):
    return os.path.join(CHUNK_DIR, f"{run_id}.jsonl")


def finished(run_id):
    """`{chunk: record}` of the chunks this run has finished (the last record of a chunk wins)."""
    done = {}
    try:
        with open(record_path(run_id), encoding="utf-8") as handle:
            for line in handle:
                try:
                    record = json.loads(line)
                except ValueError:
                    continue
                done[record["chunk"]] = record
    except OSError:
        pass
    return done


def keep(run_id, record):
    """Appends the record of a finished chunk, whole lines only (a kill between two writes leaves a complete file)."""
    os.makedirs(CHUNK_DIR, exist_ok=True)
    with open(record_path(run_id), "a", encoding="utf-8") as handle:
        handle.write(json.dumps(record, sort_keys=True) + "\n")
        handle.flush()
        os.fsync(handle.fileno())


def run_chunk(run_id, chunk, slot, runner=subprocess.run, clock=time.time):
    """Runs one chunk to its end on `slot`, keeps its record and returns it. `runner` is `subprocess.run`'s signature (a test hands in a fake)."""
    command = command_of(chunk, slot)
    started = clock()
    environment = dict(os.environ, PLANETGEN_TEST_FAILURES_FILE=os.path.join(CHUNK_DIR, f"{run_id}-{chunk.replace(':', '-')}.failures.jsonl"))
    print(f"CHUNK {chunk}: starting on slot {slot}", flush=True)
    result = runner(command, cwd=ROOT, env=environment, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    lines = [line for line in (result.stdout or "").splitlines() if line.strip()]
    record = {"chunk": chunk, "rc": result.returncode, "seconds": round(clock() - started, 1), "last": lines[-1] if lines else "", "slot": slot}
    if result.returncode in (3, 130, -9, -15):
        # services lost, stopped, or killed from outside: the chunk did not finish, so nothing is kept and the next run does it again
        print(f"CHUNK {chunk}: interrupted (code {result.returncode}); it runs again with --resume", flush=True)
        return dict(record, interrupted=True)
    keep(run_id, record)
    print(f"CHUNK {chunk}: {'PASS' if result.returncode == 0 else 'FAIL'} in {record['seconds']} s: {record['last']}", flush=True)
    return record


def run(run_id, chunks, parallel=1, fresh=False, runner=subprocess.run, clock=time.time):
    """Runs the chunks this run has not finished, `parallel` at a time, each on a Redis slot of its own. Returns the exit status."""
    if fresh:
        with open(record_path(run_id), "w", encoding="utf-8"):
            pass
    done = finished(run_id)
    pending = [chunk for chunk in chunks if chunk not in done]
    for chunk in chunks:
        if chunk in done:
            print(f"CHUNK {chunk}: already finished ({'PASS' if done[chunk]['rc'] == 0 else 'FAIL'}), skipped", flush=True)
    print(f"{len(chunks) - len(pending)} of {len(chunks)} chunks finished, {len(pending)} to run", flush=True)
    parallel = max(1, min(parallel, SLOTS))
    free = list(range(parallel))
    interrupted = False

    def work(chunk):
        slot = free.pop(0)
        try:
            return run_chunk(run_id, chunk, slot, runner, clock)
        finally:
            free.append(slot)

    with concurrent.futures.ThreadPoolExecutor(max_workers=parallel) as pool:
        for record in pool.map(work, pending):
            interrupted = interrupted or bool(record.get("interrupted"))
    if interrupted:
        return 3
    done = finished(run_id)
    return 0 if all(done[chunk]["rc"] == 0 for chunk in chunks if chunk in done) and all(chunk in done for chunk in chunks) else 1


def status(run_id, chunks):
    """The text of `status`: a line per chunk, finished or not."""
    done = finished(run_id)
    lines = []
    for chunk in chunks:
        if chunk in done:
            record = done[chunk]
            lines.append(f"{'PASS' if record['rc'] == 0 else 'FAIL'}  {chunk}  {record['seconds']} s  {record['last']}")
        else:
            lines.append(f"todo  {chunk}")
    return "\n".join(lines)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("command", choices=("run", "status"))
    parser.add_argument("--chunks", nargs="+", default=None, help="area:<name>, browser or changed (default: every area, then browser)")
    parser.add_argument("--parallel", type=int, default=1, help="chunks at once, each on its own Redis slot (default 1, at most 5)")
    parser.add_argument("--id", default="default", help="the name of the run (default: default)")
    parser.add_argument("--fresh", action="store_true", help="forget the chunks this run finished and start over")
    args = parser.parse_args(argv)
    chunks = args.chunks or default_chunks()
    wrong = [chunk for chunk in chunks if command_of(chunk, 0) is None]
    if wrong:
        parser.error(f"not a chunk: {wrong} (area:<{'|'.join(AREAS)}>, browser, changed)")
    if args.command == "status":
        print(status(args.id, chunks))
        return 0
    return run(args.id, chunks, args.parallel, args.fresh)


if __name__ == "__main__":
    sys.exit(main())
