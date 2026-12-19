**Headline:** The package names its license as the SPDX expression CC0-1.0 and no longer carries the deprecated `License ::` classifier, so building or installing it prints no license deprecation warning.

### Fixed

- OPS.422 (bug): building the package with a current setuptools printed "License classifiers are deprecated" (the `License :: CC0 1.0 Universal` classifier beside the license) three times. `setup.py` now gives `license_expression='CC0-1.0'` (PEP 639, the valid SPDX identifier of the same license; the license itself is unchanged), drops the classifier and keeps `license_files=('LICENSE.md',)`. `pyproject.toml` asks for `setuptools>=77.0.0`, the first release that reads a license expression. The built wheel carries `License-Expression: CC0-1.0` and `licenses/LICENSE.md`.

generation-affects: none
generation-output: unchanged
