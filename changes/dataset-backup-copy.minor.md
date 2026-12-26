**Headline:** Setup and the tests can restore every downloaded dataset from a backup copy, so a data host that is down stops no update and no CI run.

### Changed

- Setup and the tests can restore every downloaded dataset from a backup copy (`PLANETGEN_DATASET_BACKUP`, a folder or an https address) before asking the data host, so a host that is down stops no update and no CI run. `scripts/backup_datasets.py make|check DEST` makes and verifies the copy (every file held to the catalogue's size and sha256, `MANIFEST.sha256` written); the IR k-tables stay upstream only. The NLTK words corpus is restored from the same copy.
