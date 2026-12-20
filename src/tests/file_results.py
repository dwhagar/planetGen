# tests/file_results.py

"""
Each test file's result, the moment its last test has finished.

pytest prints its summary once, when the run ends, and a full run is hours long. With `PLANETGEN_FILE_RESULTS=1` (`scripts/test.py` sets it for every
run) this plugin prints one line per test file as soon as every test the run holds of that file is done:

    FILE src/tests/test_x.py: 12 passed, 1 failed, 2 skipped in 1m 5s (file 211 of 640)  FAILED: test_a

The counts are the file's own: `passed`, `failed` (a test body that failed), `error` (a setup or teardown that failed), `skipped` (including expected
failures). The time is the tests' own time added up across the workers (setup, call and teardown), in the clock form of the rest of the product
(`1h 23m 45s`), not the wall clock of the file, which the workers share. The line reaches the console and the run log the same way as every other line.

With `PLANETGEN_FILE_RESULTS_LOG` naming a file, the same line is also appended to it at once (and flushed), together with each failure's full report, so a run that
is stopped or crashes leaves the results of every file that finished (`scripts/run-full-suite.sh` points it into its results folder, and its result file lists it).

Runs on the process that reads every report: the controller under xdist (which learns the test list from `pytest_xdist_node_collection_finished`), or the
single process without it. The workers do not load it.
"""

import os

import pytest

from planetgen.util.format import format_duration_seconds


class FileResults:
    def __init__(self, config):
        self.config = config
        self.expected = {}        # file -> set of node ids the run holds of it
        self.done = {}            # file -> {node id: outcome}
        self.outcome = {}         # node id -> outcome so far
        self.texts = {}           # node id -> the failure's full report
        self.seconds = {}         # file -> summed seconds
        self.printed = 0
        self.collected = False
        self.log_path = os.environ.get("PLANETGEN_FILE_RESULTS_LOG", "")

    @staticmethod
    def _file(nodeid):
        return nodeid.split("::", 1)[0]

    def _add(self, nodeids):
        for nodeid in nodeids:
            self.expected.setdefault(self._file(nodeid), set()).add(nodeid)

    def pytest_collection_finish(self, session):
        if not getattr(self.config.option, "numprocesses", None):
            self._add(item.nodeid for item in session.items)

    @pytest.hookimpl(optionalhook=True)
    def pytest_xdist_node_collection_finished(self, node, ids):
        if not self.collected:                # every worker collects the same list: take it once
            self._add(ids)
            self.collected = True

    def pytest_runtest_logreport(self, report):
        nodeid = report.nodeid
        name = self._file(nodeid)
        self.seconds[name] = self.seconds.get(name, 0.0) + (report.duration or 0.0)
        if report.failed and report.longrepr is not None:
            self.texts.setdefault(nodeid, f"--- {report.when} of {nodeid}\n{report.longrepr}")
        if report.when == "setup" and report.failed:
            self.outcome[nodeid] = "error"
        elif report.when == "setup" and report.skipped:
            self.outcome[nodeid] = "skipped"
        elif report.when == "call":
            self.outcome[nodeid] = "skipped" if (report.skipped or hasattr(report, "wasxfail")) else ("failed" if report.failed else "passed")
        elif report.when == "teardown":
            if report.failed and self.outcome.get(nodeid) != "failed":
                self.outcome[nodeid] = "error"
            self.done.setdefault(name, {})[nodeid] = self.outcome.get(nodeid, "passed")
            if name in self.expected and len(self.done[name]) >= len(self.expected[name]):
                self._print(name)

    def _print(self, name):
        results = self.done.pop(name)
        self.expected.pop(name, None)
        counts = {word: sum(1 for value in results.values() if value == word) for word in ("passed", "failed", "error", "skipped")}
        text = ", ".join(f"{number} {word}" for word, number in counts.items() if number) or "0 tests"
        self.printed += 1
        bad = sorted(nodeid for nodeid, value in results.items() if value in ("failed", "error"))
        line = f"FILE {name}: {text} in {format_duration_seconds(round(self.seconds.pop(name, 0.0)))} (file {self.printed} of {self.printed + len(self.expected)})"
        if bad:
            names = [nodeid.split("::", 1)[1] for nodeid in bad]
            line += "  FAILED: " + ", ".join(names[:8]) + (f" and {len(names) - 8} more" if len(names) > 8 else "")
        reporter = self.config.pluginmanager.getplugin("terminalreporter")
        if reporter:
            if reporter.verbosity <= 0:          # `-q` writes dots with no line end: start the line fresh
                reporter.write("\n")
            else:
                reporter.ensure_newline()
            reporter.write_line(line, flush=True)
        else:
            print(line, flush=True)
        if self.log_path:
            body = line + "\n" + "".join(self.texts.get(nodeid, "") + "\n" for nodeid in bad)
            try:
                fd = os.open(self.log_path, os.O_WRONLY | os.O_APPEND | os.O_CREAT, 0o644)
                try:
                    os.write(fd, body.encode("utf-8", "replace"))
                finally:
                    os.close(fd)
            except OSError:
                pass
        for nodeid in bad:
            self.texts.pop(nodeid, None)


def pytest_configure(config):
    if os.environ.get("PLANETGEN_FILE_RESULTS") and not hasattr(config, "workerinput"):
        config.pluginmanager.register(FileResults(config), "planetgen-file-results")
