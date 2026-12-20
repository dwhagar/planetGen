**Headline:** The full-suite script now says its MySQL grant line is information only and prints the exact command if the grant fails.

### Changed

- `scripts/run-full-suite.sh`: the "lacks the rights the tests need" line says the script grants them itself with `sudo mysql`; if that fails, the stop message prints the one `sudo mysql -e "GRANT ..."` line to run by hand.

generation-affects: none
generation-output: unchanged
