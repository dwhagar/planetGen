# tests/ring_systems.py

"""
The seeded systems the ring tests read (TEST.913): `test_planet_rings.py` and `test_moon_and_rogue_rings.py` each built the same systems (seeds 0 up, planets and `MAX_PLANETS` on, no
companion), about 45 s each and 100 or more of them in a run, so a system is built once for a seed and the next test that asks for it reads the same one. A test that changes a system takes
`fresh=True` and gets its own.
"""

from planetgen.generation.config import SystemConfig
from planetgen.generation.system import StarSystem
from planetgen.util import draw

CACHED_SEEDS = 64
"""int: The seeds under this are kept for the run; a system holds hundreds of objects, so the cache is bounded. The ring tests ask for 60 and for as many as it takes to find ten giants."""

_built = {}


def _build(seed):
    """The system of `seed`: the same one whatever was built before it (`draw.bound(seed)`)."""
    cfg = SystemConfig()
    cfg.PLANETS = True
    cfg.MAX_PLANETS = True
    cfg.BINARY_SYSTEM = False
    with draw.bound(seed):
        return StarSystem(system_config=cfg)


def systems(count, fresh=False):
    """The systems of seeds 0 to `count - 1`, one at a time: from the run's cache where one was made, built (and kept, under `CACHED_SEEDS`) where not; with `fresh` each is built new and not kept."""
    for seed in range(count):
        if fresh or seed >= CACHED_SEEDS:
            yield _build(seed)
            continue
        if seed not in _built:
            _built[seed] = _build(seed)
        yield _built[seed]
