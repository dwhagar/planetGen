**Headline:** The browser job's warm-up and the linux-update steps after the install now get the settings they were written to use.

### Fixed
- **The browser job builds its test galaxy against the right database.** Its MySQL service sits on a free port, and the program's own commands read the stock one (`PLANETGEN_MYSQL_*`), so the warm-up of PR 7909 found no control database and the build still ran inside the test's 900 s. The two steps now point `PLANETGEN_MYSQL_PORT` at the service.
- **The linux-update steps run as root with the variables they read.** `sudo -E` is ignored on the hosted image ("preserving the entire environment is not supported"), so `CHECKOUT` was empty and the step stopped at `cd`. They now ask for `CHECKOUT`, `LOG`, `DB_PORT` and `HOME` by name.

**Generation affects:**
- nothing (CI workflow only).
