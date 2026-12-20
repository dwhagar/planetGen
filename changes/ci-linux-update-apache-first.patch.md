**Headline:** The install job puts Apache on the machine first, as a server has it, so the install's log folder is taken over.

### Fixed
- **`linux-update` failed on the log folder (TEST.966).** The hosted image has no Apache until `install.sh`'s stage 5, but stages 2 and 3 already run planetGen as root and make `/var/log/planetgen` as `root:root`, which stage 8 will not take over (it is not the web server's and not empty), so `/var/log/planetgen.log` was never made. A server has Apache before it installs; the job installs it first.

**Generation affects:**
- nothing (workflow only).
