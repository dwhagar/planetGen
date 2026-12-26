**Headline:** The job engine has a live console of its own at /engine/, in a separate service, so it still shows when the site is down.

### Added
- `planetgen-console.service` and `planetgen.console`: a small web app that Apache proxies `/engine/` to. It uses the site's own admin login, shows the engine's health and duties and every live run with its real unit counts moving as units finish, lists what the engine did, polls the ledger when Redis is down, and offers Cancel and Retry held for a run.
- install.sh and update.sh place the console's unit like the engine's, and update.sh restarts it after the site reloads.

### Changed
- The engine's event stream moved from the site (`/api/admin/work/events`) to the console (`/engine/events`), so open streams no longer use the site's five threads.
