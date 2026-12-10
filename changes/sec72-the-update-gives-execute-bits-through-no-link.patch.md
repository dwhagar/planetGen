**Headline:** The update no longer gives execute bits to whatever a link planted in the web server's folders points at.

### Security
- SEC.72 (bug): before any of its scripts runs, `update.sh` (and `install.sh`) gave every `*.sh` under the checkout, and every `*.py` under `src/html`, its execute bits with `find ... -exec chmod +x`. The checkout holds the web server's user's own folders (`state/`, `jobs/`), and chmod follows a link it is handed, so a link planted there under a `.sh` name made root add execute bits to whatever it named: a private folder such as `/root` or a home folder became 0711, so every world-readable file in it could be opened by name. The lines now hand chmod regular files only, and walk no folder whose owner is not the checkout's, so the web server's folders are not walked at all. New test in `tests/test_deploy_scripts.py`: for both scripts, a link planted under a `.sh` or `.py` name is not followed, a folder of another owner is not walked (as root), and the checkout's own scripts still get their bits.

generation-affects: none
generation-output: unchanged
