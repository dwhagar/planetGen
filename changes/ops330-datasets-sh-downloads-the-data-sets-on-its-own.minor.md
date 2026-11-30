**Headline:** `sudo ./datasets.sh` downloads the data sets on its own, with a bar for each file, and lists anything still missing at the end.

### Added
- `datasets.sh` beside `update.sh` (OPS.330): runs the same download step as the update's stage 3 (`ensure_datasets`, now taking the dataset keys to fetch, none meaning all), as root, into `/var/cache/planetgen/datasets` (or `PLANETGEN_DATA_DIR`), then runs the data check and lists the URL of every file still missing; it exits 1 while one is.

generation-output: unchanged
