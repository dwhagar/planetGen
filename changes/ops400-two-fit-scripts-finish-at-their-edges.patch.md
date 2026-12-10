**Headline:** The infrared strength measurement finishes cleanly when it weighs no gas, and the JWST selection fit skips a cut-off row instead of stopping.

### Fixed
- OPS.400 (bug): `scripts/measure_infrared_strength.py` closes its run with the number of gases it weighed and the range of their weights, taken with `min()` and `max()`. A run that weighs no gas (every gas warms Earth's air too little to tell, or the model reads it with a stand-in band) wrote its file and then ended with a ValueError traceback and exit status 1. The closing line now gives the range only when there is one ("0 gases weighed, 80 left at 1"). New tests: `tests/test_measure_infrared_strength.py` runs the script from a work file that already holds every model run, with no gas weighed and with two.
- OPS.400 (bug): `scripts/fit_jwst_selection.py` read the archive's spectra table with `"James Webb" in row["facility"]`. A short row (a cut-off download; `csv.DictReader` fills the missing fields with None) raised TypeError and stopped the fit. A spectrum with no facility now counts as not a JWST one, and `number()` takes a missing field as it takes a blank one, so a short planet row is left out as an incomplete one. New test in `tests/test_jwst_selection.py`.

generation-affects: none
generation-output: unchanged
