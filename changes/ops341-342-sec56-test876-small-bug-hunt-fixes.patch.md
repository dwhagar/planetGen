**Headline:** A data check that could not run is no longer read as a missing dataset, and three small finds of the bug hunt are closed.

### Fixed
- OPS.341: `planetgen.cli.datasets` exits 1 only for a dataset that is missing and 2 (`EXIT_UNCHECKED`) when its check or fetch could not run (an unknown key, Redis or the control database not answering, any error). The test preflight no longer fetches and says "could not be downloaded" for a check that did not run (on a machine whose control database did not answer it said so for all seven data sets); it says the line the command printed.
- OPS.342: the log mask leaves MySQL's "(using password: NO)" and "(using password: YES)" as they are (they came out as "XX").
- SEC.56: the stored-file name pattern of the Images page (`assets._NAME`) and of the icon settings (`settings._ASSET_NAME`) ends in `\Z`, so a name with a final newline is no longer one.
- TEST.876: `finite_domain` looks into the values of a dict result and refuses a complex one (a root of a negative number), as it does a non-finite number in a tuple or list.

generation-affects: none
generation-output: unchanged
