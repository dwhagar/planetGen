**Headline:** The swap script's status now agrees with its message when swap will not survive a reboot, and the permissions script takes the same state folder as the app.

### Fixed
- OPS.405: `scripts/enable-swap.sh` logged an ERROR that swap was on but would not come back after a reboot (no swap line in `/etc/fstab`) and then exited 0; a swap file it made but could not add to `/etc/fstab` stopped the script with no message of its own. Both cases are now one ERROR that says what is missing and the line to add, and the exit status is 1: keeping swap across reboots is half of what the script is for.
- OPS.406: `examples/apache/set-permissions.sh` defaulted the state folder to `<checkout>/state`, while the app, the maintenance switch, the backups and `create-cache-dir.sh` use `PLANETGEN_STATE_DIR`, else `/var/lib/planetGen/state`. With no second argument it now asks `deploy-paths.py` (under `-I`, as `create-cache-dir.sh` does), so an update gives the web user the folder the app writes to.

generation-affects: none
