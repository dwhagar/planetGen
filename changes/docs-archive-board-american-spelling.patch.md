**Headline:** The archived lanes board is in American spelling again, which turns the spelling check green on every pull request.

### Fixed
- **`test_no_british_word_is_left_in_the_tree` was red on main.** The archived lanes board (`docs/archive/lanes-board-history-2026-12-19.md`, moved there by PR 7888) kept British words (colour, vapour, centre and others); the sweep script's `apply` rewrote them, and the archive's page on the docs site was rebuilt.

**Generation affects:**
- nothing (documents only).
