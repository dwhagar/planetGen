**Headline:** The test that every standalone command takes the debug flag checks the commands that exist, all of them.

### Fixed
- TEST.945: `test_every_standalone_command_takes_debug` still listed `worker`, whose command went with OPS.235 slice 2 (#7180), so its `worker` case failed on main with ModuleNotFoundError. The list drops it and adds the six commands it never named (`accounts`, `clear_caches`, `pressure`, `smoke`, `supervisor`, `tiles`), so each is now checked for `--debug-areas`. `generate` (covered by the planetgen command test) and `queue` (standard library and Redis only, by design) stay out, and a comment says why.

generation-affects: none
generation-output: unchanged
