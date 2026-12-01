#!/usr/bin/env python3
# planetgen.cli.datasets

"""
Downloads the static data the generator reads (GEN.548), or says where each dataset stands.

    python3 -m planetgen.cli.datasets fetch [KEY ...]
    python3 -m planetgen.cli.datasets status [KEY ...]

`fetch` is the setup step `update.sh` and `install.sh` run as root: each file is downloaded once with the standard
User-Agent, checked against the catalogue's sha256 and kept in the cache folder (`PLANETGEN_DATA_DIR`, else
`/var/cache/planetgen/datasets`). It prints one line per dataset, and under it one line per file with its https URL
and what happened to it (`fetched`, `kept` when it was already there and not requested again, or `failed` with the
reason), and exits 1 when any dataset is still missing, which the scripts report as a warning, never as a failure: a host
that is down cannot stop an update. `status` fetches nothing and exits 1 the same way: it is the data check in front of
every Generate job (GEN.590), and it prints the URL of every file that is missing. Exit 1 means only "missing"; a check that
could not run at all (Redis or the control database does not answer, an unknown key, any error) exits 2 (`EXIT_UNCHECKED`,
OPS.341), so a caller can tell a dataset that is not there from a check that did not happen. Nothing in the generator or the site
downloads at run time.
"""

import argparse
import signal
import sys

import pymysql
from rich.console import Console
from rich.progress import BarColumn, DownloadColumn, Progress, TextColumn, TimeRemainingColumn, TransferSpeedColumn

from planetgen.datasets import catalogue, fetch
from planetgen.queue import commands, redisqueue, runrecord, units, wrapper
from planetgen.util import log, process


EXIT_UNCHECKED = 2
"""int: The exit status of a command that could not run its check or its fetch (the exit 1 is for a dataset that is missing: OPS.341)."""
_CONSEQUENCE = " -- generation will not start until it is fetched (it replaces: {})"
"""str: What follows the line of a missing dataset: generation does not start without it, and what the data replaced (`Dataset.replaces`)."""
_DISREGARDED = " -- the run takes a labeled fallback: {}"
"""str: What follows it instead when the run disregards missing data and the dataset has a fallback (`Dataset.fallback`)."""


def _chosen(keys):
    """The datasets `keys` name, in that order, or every dataset of the catalogue for no key; an unknown key ends the command with the list of the known ones."""
    by_key = {dataset.key: dataset for dataset in catalogue.ALL}
    unknown = [key for key in keys if key not in by_key]
    if unknown:
        raise SystemExit(f"error: unknown dataset {', '.join(unknown)} (known: {', '.join(by_key) or 'none'})")
    return [by_key[key] for key in keys] or list(catalogue.ALL)


def _line(dataset, missing, text):
    """The line of one dataset: its key and `text`, with `missing` and the registry id of the fill the data replaced (`Dataset.fill`) before the text when it is missing."""
    return f"{dataset.key}: {text}" if not missing else f"{dataset.key}: missing ({dataset.fill}), {text}"


def _piece_line(state, piece, reason=""):
    """The line of one file, under its dataset's: what happened to it (`state`), its URL and, in brackets, why."""
    reason = reason.removeprefix(piece.url + ": ")      # the download errors already start with the URL
    return f"    {state:<8} {piece.url}" + (f" ({reason})" if reason else "")


def _result_lines(pieces):
    """The lines for what happened to a dataset's files: one for each file fetched or failed, and the files kept grouped by the
    download URL they came from (the URL, and how many files when it is more than one), not one line for each file."""
    lines, kept = [], {}
    for handled in pieces:
        if handled.state == "kept":
            kept[handled.piece.url] = kept.get(handled.piece.url, 0) + 1
        else:
            lines.append(_piece_line(handled.state, handled.piece, handled.reason))
    lines.extend(f"    {'kept':<8} {url}" + (f" ({count} files)" if count > 1 else "") for url, count in kept.items())
    return lines


class _Bars:
    """
    One bar per file while it downloads (the name, the bytes done of the total, the speed and the time left, in the style of the generation
    bar of `generation.run_common`), taken away when the file is done; the `fetch` line below it says how it went. Lines printed while a
    bar is live go above it (`note`).
    """

    def __init__(self, console):
        """Makes the progress on `console`; nothing is drawn until a file begins."""
        self._progress = Progress(
            TextColumn("[progress.description]{task.description}"), BarColumn(), DownloadColumn(), TransferSpeedColumn(),
            TextColumn("[dim]remaining"), TimeRemainingColumn(), console=console, transient=True)
        self._tasks = {}

    def begin(self, piece):
        """A file's download starts: its bar is added, with the file's name and the file's size as the total."""
        self._progress.start()
        self._tasks[piece.name] = self._progress.add_task(piece.name, total=piece.size)

    def update(self, piece, count):
        """`count` bytes of the file are down."""
        self._progress.update(self._tasks[piece.name], completed=count)

    def note(self, text):
        """Prints `text` above the bars."""
        self._progress.console.print(f"    {text}", markup=False, highlight=False)

    def end(self, piece):
        """The file is done, or failed: its bar goes, and the drawing stops when it was the last one."""
        task = self._tasks.pop(piece.name, None)
        if task is not None:
            self._progress.remove_task(task)
        if not self._tasks:
            self._progress.stop()


def _download_progress():
    """The bars on a terminal, plain periodic lines anywhere else (a log file, a pipe)."""
    console = Console()
    if console.is_terminal:
        return _Bars(console)
    return fetch.PlainProgress(log.normal)


def status_lines(datasets, disregard_missing_data=False):
    """
    Where each of `datasets` stands, as the lines the data check prints and how many it counts as absent (a dataset with
    a fallback counts as present when `disregard_missing_data` takes the fallback). Fetches nothing.

    Returns:
        tuple: `(lines, absent)`.
    """
    lines, absent = [], 0
    for dataset in datasets:
        located = fetch.locate(dataset)
        if located.missing:
            taken = disregard_missing_data and bool(dataset.fallback)
            absent += not taken
            lines.append(_line(dataset, True, located.reason)
                         + (_DISREGARDED.format(dataset.fallback) if taken else _CONSEQUENCE.format(dataset.replaces)))
            lines.extend(_piece_line("missing", piece, reason) for piece, reason in located.lacking)
            lines.extend(fetch.hand_lines(dataset, located.lacking))
        else:
            lines.append(_line(dataset, False, f"present in {located.folder}"))
    return lines, absent


def expand_check_datasets(params):
    """The `check-datasets` command's stage: one unit, the whole check."""
    return commands.Expansion([(params, 1.0)], {})


def check_datasets_pieces(params, cursor):
    """The pieces of the `check-datasets` unit (OPS.204): the key of each dataset chosen (`keys`, none means all), after the first `cursor` of them. An unknown key is refused here."""
    return [dataset.key for dataset in _chosen(params.get("keys") or [])][cursor:]


def check_datasets_piece(params, key, ctx):
    """
    One piece of the `check-datasets` command (PERF.119): says where one dataset stands and fetches nothing, the data check in front of every Generate job (GEN.590).

    Args:
        params (dict): `disregard` (a missing dataset with a fallback is taken as one).

    Returns:
        dict: `lines`, what the check prints for the dataset, and `absent`, 1 when it is missing for good, else 0.
    """
    lines, absent = status_lines(_chosen([key]), bool(params.get("disregard")))
    return {"lines": lines, "absent": absent}


def check_datasets_gather(params, results, ctx):
    """The result of the `check-datasets` command: `lines`, what the check prints, and `absent`, how many datasets are missing for good."""
    return {"lines": [line for result in results for line in result["lines"]], "absent": sum(result["absent"] for result in results)}


def run_status(keys, disregard_missing_data):
    """
    `datasets status`: runs the `check-datasets` command through the wrapper as a check run and prints its lines.

    Returns:
        int: 1 when a dataset is missing for good, `EXIT_UNCHECKED` when the check could not run, else 0.
    """
    _chosen(keys)       # an unknown key is refused here, with the list of the known ones
    step = commands.Step("datasets", "check-datasets", "Check the data sets",
                         {"keys": list(keys), "disregard": bool(disregard_missing_data)})
    found = []
    previous_term = process.interrupt_on_sigterm()      # Cancel ends the run as canceled in Redis
    try:
        wrapper.run("Data check", [step], lambda index, plan: None, lambda index, unit, result: found.append(result),
                    kind=runrecord.CHECK, argv=sys.argv[1:])
    except runrecord.Busy as exc:       # another check holds the check place: this one reads files only, so it just answers
        log.warning(f"Another data or database check is running ({exc}), so the data is checked here without a run record.")
        lines, absent = status_lines(_chosen(keys), bool(disregard_missing_data))
        found.append({"lines": lines, "absent": absent})
    except (redisqueue.Unavailable, units.RunStopped, pymysql.MySQLError) as exc:        # OPS.337: a database that does not answer (the run's rows are the ledger's) printed a traceback
        log.error(f"The data check could not run: {exc}")
        return EXIT_UNCHECKED
    finally:
        signal.signal(signal.SIGTERM, previous_term)
    for result in found:
        for line in result["lines"]:
            log.normal(line)
    return 1 if any(result["absent"] for result in found) else 0


def main(argv=None):
    """
    `fetch` brings in the files of the datasets named (of every dataset without a key; a file already there and sound is kept) and prints a line for each dataset and the lines of its
    files (`_result_lines`); `status` only says where each stands (`run_status`).

    Returns:
        int: 1 when a dataset is still missing (for `status`: missing for good, `run_status`), else 0 (also when no dataset is registered).
    """
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("command", choices=("fetch", "status"))
    parser.add_argument("keys", nargs="*", metavar="KEY", help="Datasets to handle (default: all)")
    parser.add_argument("--disregard-missing-data", action="store_true",
                        help="status: say that a missing dataset with a fallback is taken as one and exit 0 for it (the "
                             "Generate page's data check when the run was told to disregard missing data)")
    log.add_debug_arguments(parser)
    args = parser.parse_args(argv)
    log.apply_debug_arguments(args, parser)
    datasets = _chosen(args.keys)
    if not datasets:
        log.normal("No datasets are registered yet.")
        return 0
    if args.command == "status":
        return run_status(args.keys, args.disregard_missing_data)
    absent = 0
    progress = _download_progress()
    for dataset in datasets:
        result = fetch.fetch(dataset, progress=progress)
        if result.status == "missing":
            absent += 1
            log.normal(_line(dataset, True, "; ".join(result.reasons)) + _CONSEQUENCE.format(dataset.replaces))
        else:
            log.normal(_line(dataset, False, f"{result.status} ({len(dataset.pieces)} files, stored in {fetch.folder(dataset)})"))
        for line in _result_lines(result.pieces):
            log.normal(line)
        if result.status == "missing":
            log.normal(f"  To download it by hand (the page, the file names and the folder): python3 -m planetgen.cli.datasets status {dataset.key}")
    return 1 if absent else 0


def entry(argv=None):
    """`main` for the command line: an unknown key (a `SystemExit` with a message) or an error that stopped the command is `EXIT_UNCHECKED`, never the 1 of a missing dataset."""
    try:
        return main(argv)
    except SystemExit as exc:
        if isinstance(exc.code, str):
            log.error(exc.code)
            return EXIT_UNCHECKED
        raise
    except Exception as exc:  # noqa: BLE001 -- any failure of the command itself is "could not run", not "missing"
        log.error(f"The data command could not run: {type(exc).__name__}: {exc}")
        return EXIT_UNCHECKED


if __name__ == "__main__":
    sys.exit(entry())
