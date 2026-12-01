# tests/test_import_cycles.py

"""
Every module of the galaxy and the nebula imports first in a fresh process (the mass-table PRs closed a cycle that only a
particular first import shows: galactic_orbit, potential, enclosed_mass, superbubble_field, nebula_field, nebula).
"""

import subprocess
import sys

import pytest

FIRST = [
    "planetgen.galaxy.galactic_orbit", "planetgen.galaxy.potential", "planetgen.galaxy.enclosed_mass",
    "planetgen.galaxy.superbubble_field", "planetgen.galaxy.nebula_field", "planetgen.generation.phenomena.nebula",
    "planetgen.generation.mass_object", "planetgen.galaxy.sector", "planetgen.generation.stellar_object", "planetgen.generation.phenomena.compact_remnant", "planetgen.generation.phenomena.asteroid_field", "planetgen.web",
]


@pytest.mark.parametrize("module", FIRST)
def test_a_module_imports_first_in_a_fresh_process(module):
    done = subprocess.run([sys.executable, "-c", f"import {module}"], capture_output=True, text=True, timeout=300)
    assert done.returncode == 0, done.stderr[-1500:]


@pytest.mark.slow
def test_every_module_imports_first_in_a_fresh_process():
    """TEST.874: an import cycle shows only for one first import (the update's web app import failed on one), so each module of the package is tried first."""
    import concurrent.futures
    import os
    import pkgutil

    import planetgen

    modules = [m.name for m in pkgutil.walk_packages(planetgen.__path__, "planetgen.")]

    def first(module):
        done = subprocess.run([sys.executable, "-c", f"import {module}"], capture_output=True, text=True, timeout=600)
        return module, done.returncode, done.stderr.strip().splitlines()[-1:]

    with concurrent.futures.ThreadPoolExecutor(max_workers=max(2, os.cpu_count() or 2)) as pool:
        failed = [(m, e) for m, rc, e in pool.map(first, modules) if rc]
    assert failed == [], failed[:10]
