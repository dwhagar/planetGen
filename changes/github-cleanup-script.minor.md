**Headline:** A permanent GitHub cleanup script finds and deletes dead branches with no username or password.

### OPS.333: permanent GitHub branch cleanup script

- Added `scripts/github_cleanup.py`, which finds dead branches itself (merged into main, or squash-merged by a pull request, with no open pull request and no unmerged commits), prints them, and deletes them only with `--delete`. It uses the `gh` login or a `GH_TOKEN`/`GITHUB_TOKEN` token and never asks for a username or password; any token is masked in its output.
- Added `github.example.json` (tracked) and `github.json` (git-ignored) for the owner, repo, protected branches and dry-run default.
- generation-output: unchanged
