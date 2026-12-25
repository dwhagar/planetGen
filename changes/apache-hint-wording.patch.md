**Headline:** The update's Apache hint no longer spells out a copy command into the admin's site folder, which two guard tests forbid.

### Fixed
- **test_deploy_scripts and test_update_guard (red on main since PR 7894)**: the health check's hint for a site that Apache does not mount printed `sudo cp ... sites-available/planetgen.conf`, which the tests that keep the scripts from writing the admin's Apache config read as a write. The hint now says in words which file goes to which folder.

**Generation affects:**
- nothing (deploy script message only).
