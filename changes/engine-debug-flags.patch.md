**Headline:** The job engine command takes `--debug` before or after its subcommand, like every other command.

### Fixed
- `planetgen engine --debug run` works as well as `planetgen engine run --debug`; the debug test names the engine command instead of the retired supervisor.
