# Backup copy of the downloaded datasets

Setup downloads static datasets (`python3 -m planetgen.cli.datasets fetch`, run by `install.sh`, `update.sh` and `datasets.sh`) and the NLTK `words` corpus. A host that is down (warwick.ac.uk and mist.science were, for hours, on 12-23 and 12-24) used to leave a dataset missing and fail CI. A backup copy fixes that without publishing anything.

## Use
- `PLANETGEN_DATASET_BACKUP=/path/to/backup` (a folder, or an https address serving the same files by name) makes setup ask the backup first and the data host only when the backup lacks the file or holds the wrong bytes. Every source is held to the catalogue's size and sha256, so a bad backup file is refused, never kept.
- `python3 scripts/backup_datasets.py make DEST --nltk` downloads every file from its upstream address and writes `MANIFEST.sha256` (`sha256sum -c`) and `MANIFEST.json` (file, size, sha256, dataset, source). `check DEST` verifies a folder against the catalogue. The 3.3 GB IR k-tables are left out (`--skip`, no test reads them).

## Where the copy lives (Boss, 12-26: never on GitHub, never in the repository)
- Project shared folder `datasets-backup/` (721 MB, 67 files): read directly by cloud boxes (set `PLANETGEN_DATASET_BACKUP=/mnt/project-files/datasets-backup`).
- CI: the private Actions cache of this repository, made by `.github/workflows/dataset-backup.yml` (weekly and on demand) and restored by `.github/actions/test-env`. A cache entry is readable only by this repository's runs. Run the workflow once after merging to fill it.
