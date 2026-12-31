**Headline:** The log-folder link tests run as root on GitHub's machines too.

### Changed
- **`scripts/data/needs_root.txt`**: `tests/test_log_folder_links.py` joins `tests/test_deploy_scripts.py` in the files the gate runs under sudo when it is not root itself. Its seven tests plant links where the log setup writes and check the setup's messages; the log folder check of `rootpaths.py` trusts only root, so on a runner's own user it warned first and the tests found the wrong message (TEST.966, Boss 12-31). The security check is untouched.

**Generation affects:**
- nothing (test tooling only).
