**Headline:** The recipe memory's docstring carries the same "defined by" tag as the other cache sizes, so the constants guard is green again.

### Fixed
- `mixture_draw.RECIPE_MEMORY` (PERF.301, PR 7691) said "a cache size" without the tag its siblings `SOLVE_MEMORY` and `EXOBASE_MEMORY` carry, so `test_constants_completeness` was red on main. Words only.

generation-affects: none
generation-output: unchanged
