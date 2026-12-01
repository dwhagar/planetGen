# tests/test_log_lines_prefix.py

"""A planetgen command's own record prefix is not printed a second time by the update's `log_lines` (the cache wipe's doubled lines, OPS.329)."""

import os
import re
import subprocess

REPO_DIR = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def test_log_lines_drops_a_commands_own_prefix():
    child = "2026-12-01 19:12:02 UTC INFO     command: map cache: removed 0 file(s), 0 B, from /var/cache/planetgen/tiles"
    script = f'source "{REPO_DIR}/scripts/logrecord.sh"; printf \'%s\\n\' "{child}" "a plain line" "" | log_lines info'
    done = subprocess.run(["bash", "-c", script], capture_output=True, text=True, timeout=60)
    lines = done.stdout.splitlines()
    assert len(lines) == 2, done
    assert all(len(re.findall(r"\d{4}-\d\d-\d\d \d\d:\d\d:\d\d UTC", line)) == 1 for line in lines), lines
    assert lines[0].endswith("command: map cache: removed 0 file(s), 0 B, from /var/cache/planetgen/tiles")
