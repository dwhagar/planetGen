**Headline:** The install job's later steps run as root, since the checkout is no longer the runner's to enter.

### Fixed
- **`linux-update` stopped at `cd /var/lib/planetGen: Permission denied` (TEST.966).** Once `install.sh` has set the permissions (stage 6) the checkout belongs to root and the web group, so the steps that `cd` into it ran as the runner and could not. They run through `sudo -E bash`, as a server's administrator would.

**Generation affects:**
- nothing (workflow only).
