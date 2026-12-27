**Headline:** Four tests that went red when the engine became a service now test what the engine does today.

### Fixed
- The command-line math check test starts the engine it needs, as the other tests that run commands do.
- The tests of the old detached-worker reaper (`redisqueue.start_detached`, removed with the detached spawn) are deleted, and the two docs that named it are corrected.
- The warm-up test expects what PR 7941 made the rule: a warm-up is refused while a generation run holds the machine.
