**Headline:** The linux-update job keeps the checkout path when it runs its steps as root.

### Fixed
- **linux-update stopped at "update.sh on a database that needs migrating"**: the root step read the old schema file from `$GITHUB_WORKSPACE`, which `sudo` dropped (`/src/tests/...: No such file`). The path is now in the preserved list for every root step.

**Generation affects:**
- nothing (CI workflow only).
