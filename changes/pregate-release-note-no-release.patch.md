**Headline:** A `no-release` pull request no longer shows a red `release-note` line in the pre-gate check, because the note is checked once, by the check that reads the label.

### Fixed
- **Every `no-release` PR read red in `pregate` (OPS.423)**: the pre-gate ran `bump_version.py --check-pr` without `--allow-no-fragment`, so a docs-only PR labelled `no-release` failed its release-note step, though `release-note.yml` (which reads the label and re-runs when it changes) passed it. `scripts/pregate.py` now has `--allow-no-fragment` for an author's local run of such a PR and `--skip-release-note`, which the `pregate` job of `pr-tests.yml` passes, so the note is checked by the one check that knows the label. Tests in `test_pregate.py`.

**Generation affects:**
- nothing (test and CI tooling only).
