**Headline:** The update prints the cache wipe's lines once, with one timestamp, and its summary names what was removed.

### Fixed
- The cache wipe's lines (and any other command output the update re-prints) carried the command's own timestamp and level inside the update's prefix. `log_lines` now drops the command's prefix. The closing summary's "caches wiped (...)" now lists the removed sizes, which its pattern never matched before.

generation-output: unchanged
