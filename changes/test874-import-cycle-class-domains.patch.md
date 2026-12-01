**Headline:** Every module of the program now loads first in a fresh process, so an import cycle fails a test before it reaches an update.

### Fixed
- `physics/class_domains` could not be imported first (it loaded `habitability`, which loads the class fit, which reads `class_domains.domain_of` while it loads). It now imports `habitability` where it computes the wet-bulb temperature. A new test imports every module of the package first in a fresh process (TEST.874).

generation-output: unchanged
