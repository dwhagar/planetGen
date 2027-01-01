**Headline:** A test that runs a command in its own process now starts the engine it asks for, and a hung test says where it waits.

### Fixed
- `test_interrupted_galaxy_run` started `generate sectors` in a process of its own and relied on a supervisor that the command used to start (it stopped doing so with the engine service), so the command ended after a minute with "no supervisor started the run in time". It now starts an engine with the `ends_its_supervisor` fixture.

### Changed
- The hang guard of the test suite prints the Python stack of every thread of a hung test's process before it kills the test's children, so a job that runs to its time limit shows where it waited.
