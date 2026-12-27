#!/usr/bin/env python3
# scripts/backup_datasets.py

"""
Makes and checks the backup copy of the downloaded datasets (the files `planetgen.datasets.catalogue.ALL` names).

    python3 scripts/backup_datasets.py make DEST [--skip KEY ...] [--nltk]
    python3 scripts/backup_datasets.py check DEST [--skip KEY ...]

`make` downloads every file of every dataset from its upstream address (the backup folder is NOT asked, so the copy is always made from the source and every byte is held to the
catalogue's size and sha256), keeps each file under its plain name in DEST and writes `MANIFEST.sha256` (`sha256sum -c` format) and `MANIFEST.json` (file, size, sha256, dataset, source URL, date).
A file already in DEST with the right bytes is kept. `check` reads DEST only and exits 1 when a file is missing or its bytes are wrong. `--skip` leaves a dataset out (default: `ir_ktables`, 3.3 GB, which no
test reads); `--nltk` also keeps the NLTK `words` corpus as `nltk_words.zip`. Point `PLANETGEN_DATASET_BACKUP` at DEST (or at an https address serving it) and setup restores from it
(`planetgen.datasets.fetch.backup_mirrors`). The backup is data, never committed to the repository.
"""

import argparse
import datetime
import hashlib
import json
import os
import shutil
import sys
import urllib.request

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))

from planetgen.datasets import catalogue, fetch  # noqa: E402

DEFAULT_SKIP = ("ir_ktables",)
NLTK_FILE = "nltk_words.zip"


def pieces(skip):
    """Every `(dataset, piece)` to keep: the catalogue's own files, without the derived ones and the skipped datasets."""
    return [(d, p) for d in catalogue.ALL if d.key not in skip for p in d.pieces if not p.url.startswith("https://derived.invalid/")]


def sha256_of(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def is_good(path, piece):
    return os.path.isfile(path) and os.path.getsize(path) == piece.size and sha256_of(path) == piece.sha256


def make(dest, skip, nltk):
    os.makedirs(dest, exist_ok=True)
    os.environ.pop(fetch.BACKUP_ENV, None)
    opener = urllib.request.urlopen
    failed = []
    manifest = []
    for dataset, piece in pieces(skip):
        path = os.path.join(dest, piece.name)
        if not is_good(path, piece):
            try:
                fetch._download(piece, path, opener)
            except fetch.DownloadError as exc:
                failed.append(f"{dataset.key}/{piece.name}: {exc}")
                print(f"FAILED {dataset.key}/{piece.name}: {exc}", file=sys.stderr)
                continue
        manifest.append((dataset, piece))
        print(f"kept {dataset.key}/{piece.name} ({piece.size} bytes)")
    if nltk:
        keep_nltk(dest)
    write_manifest(dest, manifest, nltk)
    if failed:
        print(f"{len(failed)} file(s) could not be kept", file=sys.stderr)
        return 1
    return 0


def keep_nltk(dest):
    import nltk
    import tempfile
    with tempfile.TemporaryDirectory() as folder:
        if not nltk.download("words", download_dir=folder, quiet=True):
            raise SystemExit("the NLTK words corpus could not be downloaded")
        shutil.copyfile(os.path.join(folder, "corpora", "words.zip"), os.path.join(dest, NLTK_FILE))


def write_manifest(dest, kept, nltk):
    rows = [{"file": p.name, "size": p.size, "sha256": p.sha256, "dataset": d.key, "source": p.url} for d, p in kept]
    nltk_path = os.path.join(dest, NLTK_FILE)
    if nltk and os.path.isfile(nltk_path):
        rows.append({"file": NLTK_FILE, "size": os.path.getsize(nltk_path), "sha256": sha256_of(nltk_path), "dataset": "nltk", "source": "nltk.download('words')"})
    rows.sort(key=lambda r: r["file"])
    with open(os.path.join(dest, "MANIFEST.sha256"), "w") as handle:
        handle.writelines(f"{r['sha256']}  {r['file']}\n" for r in rows)
    with open(os.path.join(dest, "MANIFEST.json"), "w") as handle:
        json.dump({"made": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"), "files": rows}, handle, indent=1)


def check(dest, skip):
    bad = []
    for dataset, piece in pieces(skip):
        path = os.path.join(dest, piece.name)
        if not is_good(path, piece):
            bad.append(f"{dataset.key}/{piece.name}: {'missing' if not os.path.exists(path) else 'wrong bytes'}")
    for line in bad:
        print(line, file=sys.stderr)
    print(f"{len(pieces(skip)) - len(bad)} of {len(pieces(skip))} files good")
    return 1 if bad else 0


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("action", choices=("make", "check"))
    parser.add_argument("dest")
    parser.add_argument("--skip", nargs="*", default=list(DEFAULT_SKIP), help="dataset keys left out (default: ir_ktables)")
    parser.add_argument("--nltk", action="store_true", help="also keep the NLTK words corpus")
    args = parser.parse_args(argv)
    skip = set(args.skip)
    return make(args.dest, skip, args.nltk) if args.action == "make" else check(args.dest, skip)


if __name__ == "__main__":
    sys.exit(main())
