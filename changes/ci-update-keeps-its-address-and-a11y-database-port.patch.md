**Headline:** The linux-update steps keep the API address they are given, and the browser job's database sits on the stock port.

### Fixed
- **The API address of PR 7921 never reached `update.sh`.** The steps already run as root, and the `sudo` inside them resets the environment, so the address was dropped before the script read it; the steps now run `bash ./update.sh` directly.
- **The browser job's test galaxy hung where the full-suite shards built it.** The shards give their MySQL service the stock port, the browser job a random one, and the build's commands are the only difference left; the browser job now maps 3306 as well.

**Generation affects:**
- nothing (CI workflow only).
