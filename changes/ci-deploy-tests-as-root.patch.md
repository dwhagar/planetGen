**Headline:** The deploy-script tests run as root on GitHub's machines, as they do on a server.

### Changed
- **`scripts/train_gate.py`**: the files of the new `scripts/data/needs_root.txt` (`tests/test_deploy_scripts.py`) run under `sudo env` with the job's whole environment set again when the gate itself is not root (a hosted runner's user). `rootpaths.py` trusts only root for the log folders, so the log-folder test warned on the runner and was red there (TEST.966). On a lane machine the gate is root and nothing changes. The check in `rootpaths.py` is untouched.

**Generation affects:**
- nothing (test tooling only).
