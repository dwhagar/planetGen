**Headline:** When a data set cannot be downloaded, the list now says which page to visit, which file name to save and which folder to put it in, and the Heidelberg Gaia mirror works again.

### Fixed
- `python3 -m planetgen.cli.datasets status` (and so the end of `./datasets.sh`) lists, for each missing data set, the folder to put the files in, each file's exact name, size and sha256, and the page to download it from (OPS.331). A file saved there by hand is checked by size and sha256 on the next `./datasets.sh` and kept, so only what is still missing is downloaded.
- The Heidelberg mirror of the Gaia archive refused the query with a 400 every time (its ADQL parser rejects `ORDER BY g.source_id`), so the star-spacing sample had no second source when the ESA archive failed. It now asks `ORDER BY source_id` and returns the same file byte for byte.

generation-output: unchanged
