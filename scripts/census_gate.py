#!/usr/bin/env python3
"""
Which seeded census a pull request has to run (Boss, 12-26: the micro census runs with every generator test, a change that alters output runs the mini).

    python scripts/census_gate.py plan --base REV     prints `micro=true|false` and `mini=true|false` (the lines of $GITHUB_OUTPUT)
    python scripts/census_gate.py run SIZE            draws the census of that size (`scripts/class_census.py collect --size`) and prints its tables

`micro` (12 systems, about 3m) runs when the change touches the generator's own code or tests, or any release note that says it alters generation. `mini` (250
systems, about 19m 22s) runs when a release note says the change alters what is generated: a `generation-affects:` line that is not `none`, or a
`**Generation affects:**` list whose first entry does not start with "nothing" or "none". A pull request that changes the generation epochs file also runs it.
"""

import argparse
import fnmatch
import os
import pathlib
import re
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
GENERATOR_PATHS = ("src/planetgen/generation/*", "src/planetgen/physics/*", "src/planetgen/galaxy/*", "src/planetgen/population/*",
                   "src/planetgen/names/*", "src/planetgen/tuning.py", "scripts/class_census.py", "scripts/census_gate.py")
"""tuple: The paths (fnmatch, `*` crosses folders) whose change can change what the generator makes."""
GENERATOR_TESTS = re.compile(r"^src/tests/test_(gen|generation|census|fuzz|golden|star|planet|moon|belt|atmosphere|life|physics|prevalence|sweep)")
"""re.Pattern: The test files named for the generator."""
EPOCHS = "src/tests/golden/epochs.json"
LINE = re.compile(r"^generation-affects:[ \t]*(?P<list>.*?)[ \t]*$", re.M | re.I)
BULLETS = re.compile(r"\*\*Generation affects:\*\*[ \t]*\n(?P<body>(?:[ \t]*[-*].*\n?)+)", re.I)


def changed(base):
    """The paths the pull request changes against `base`, and the text of each release note it adds."""
    out = subprocess.run(["git", "diff", "--name-only", "--diff-filter=ACMR", base, "HEAD"], cwd=ROOT, capture_output=True, text=True, check=True).stdout
    paths = [line for line in out.splitlines() if line]
    notes = {path: (ROOT / path).read_text(encoding="utf-8") for path in paths if path.startswith("changes/") and path.endswith(".md") and (ROOT / path).exists()}
    return paths, notes


def note_alters_generation(text):
    """True when a release note says its change alters what is generated."""
    line = LINE.search(text)
    if line:
        return line.group("list").strip().lower() not in ("none", "")
    bullets = BULLETS.search(text)
    if bullets:
        first = bullets.group("body").strip().splitlines()[0].lstrip("-* \t").lower()
        return not first.startswith(("nothing", "none"))
    return False


def plan(base):
    """`(micro, mini)`: whether each census runs for the changes against `base`."""
    paths, notes = changed(base)
    mini = EPOCHS in paths or any(note_alters_generation(text) for text in notes.values())
    micro = mini or any(any(fnmatch.fnmatch(path, pattern) for pattern in GENERATOR_PATHS) or GENERATOR_TESTS.match(path) for path in paths)
    return micro, mini


def run(size):
    """Draws and reports the census of `size`; the exit code is 1 when a system failed to generate."""
    folder = ROOT / f".census-{size}"
    folder.mkdir(exist_ok=True)
    out = folder / f"{size}.jsonl"
    out.unlink(missing_ok=True)
    workers = str(max(1, min(4, os.cpu_count() or 1)))
    drawn = subprocess.run([sys.executable, str(ROOT / "scripts/class_census.py"), "collect", str(out), "normal", "--size", size, "--workers", workers], cwd=ROOT)
    report = subprocess.run([sys.executable, str(ROOT / "scripts/class_census.py"), "report", str(folder)], cwd=ROOT, capture_output=True, text=True)
    print(report.stdout)
    summary = os.environ.get("GITHUB_STEP_SUMMARY")
    if summary:
        with open(summary, "a", encoding="utf-8") as handle:
            handle.write(f"## {size} census\n\n" + report.stdout + "\n")
    return drawn.returncode


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)
    planner = sub.add_parser("plan")
    planner.add_argument("--base", required=True)
    runner = sub.add_parser("run")
    runner.add_argument("size", choices=("micro", "mini"))
    args = parser.parse_args(argv)
    if args.command == "plan":
        micro, mini = plan(args.base)
        print(f"micro={str(micro).lower()}")
        print(f"mini={str(mini).lower()}")
        return 0
    return run(args.size)


if __name__ == "__main__":
    sys.exit(main())
