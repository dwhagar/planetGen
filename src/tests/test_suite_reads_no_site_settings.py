# tests/test_suite_reads_no_site_settings.py

"""
TEST.919: the suite reads no machine's settings file. A `config.json` in the install folder that names a dial (`generation.weirdness_dial`, even at its default) ruled over the
tuning a test sets, so test_a_run_with_its_own_dial_uses_it_and_a_run_without_takes_the_tunings failed on a box with such a file and passed on one without. `conftest.py` now points
`logpaths.CONFIG_PATH` at a throwaway folder before anything reads the settings.
"""

import os

from planetgen.physics import oddities
from planetgen.util import logpaths, settings


def test_the_settings_file_the_tests_read_is_not_the_checkouts_and_does_not_exist():
    assert os.path.realpath(logpaths.CONFIG_PATH) != os.path.realpath(os.path.join(logpaths.PROJECT_ROOT, "config.json"))
    assert not os.path.exists(logpaths.CONFIG_PATH)


def test_a_program_the_tests_start_is_told_the_same_empty_file(tmp_path):
    import subprocess
    import sys

    assert os.environ["PLANETGEN_CONFIG_FILE"] == logpaths.CONFIG_PATH
    code = "from planetgen.util import logpaths; print(logpaths.CONFIG_PATH)"
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True, env=dict(os.environ)).stdout.strip()
    assert out == logpaths.CONFIG_PATH


def test_no_site_dial_is_named_whatever_the_checkouts_own_file_holds():
    settings.reset_cache()
    assert oddities.site_dial() is None
    assert settings.get_settings().generation.weirdness_dial == 1.0
