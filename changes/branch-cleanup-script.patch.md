**Headline:** `scripts/github_cleanup.py` now scans all branches in parallel, keeps live session branches, and can put deleted branches back.

### Changed
- **OPS.333 branch cleanup, second pass.** The scan runs `workers` (default 8) GitHub calls at once, so about 720 branches take a few minutes, not hours. A branch is also dead when a merged pull request of the same name contained its tip (squash merges that later got more commits on the PR). A branch whose pull request was closed without merging is kept and the line names the pull request.
- **Keeps what is live.** New settings `keep_branches` (default holds `claude/project-thread-ekbfd8`) and `keep_recent_days` (default 3): a branch whose tip is newer than that is kept, because a fresh session branch sits on main's tip and would look merged. Branches with an open pull request (the `pr/*` ones too) were always kept.
- **Restore list written before each delete**, with the reason and date, so a run that stops half way loses nothing. New `--restore [NAME ...]` re-creates deleted branches from the list with no checkout. Every dead branch's commits stay on GitHub (in main or in the merged pull request's ref), so no bundle is needed.
