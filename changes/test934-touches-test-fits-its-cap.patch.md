**Headline:** The command-touches test now takes 4 minutes 19 seconds, not 29 minutes, so it fits the 900 s test limit.

### Fixed
- `test_commands_touch_only_what_they_declare` spent about 1000 of its 1100 seconds in its two `galaxy` runs, each of which made the full air history of whatever systems its sectors held. The runs now use a cheaper sector (shell 1, band 1) and a one parsec radius, which still run the same commands and the same SQL under the tap. The file passes under the default cap (5m 13s for all 38 tests, test alone 4m 19s).

generation-affects: none
generation-output: unchanged
