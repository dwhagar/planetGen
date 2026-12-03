# tests/test_ring_systems.py

"""
TEST.913: the helper the ring tests read their seeded systems from builds a system once per seed for the run, builds it again where asked to (`fresh`), and builds beyond its bound without keeping it.
"""

from tests import ring_systems


def _counting_builder(monkeypatch):
    built = []

    def build(seed):
        built.append(seed)
        return object()

    monkeypatch.setattr(ring_systems, "_build", build)
    monkeypatch.setattr(ring_systems, "_built", {})
    return built


def test_a_seed_is_built_once_and_the_same_system_is_read_again(monkeypatch):
    built = _counting_builder(monkeypatch)
    first = list(ring_systems.systems(5))
    again = list(ring_systems.systems(8))
    assert built == list(range(8))
    assert all(a is b for a, b in zip(first, again))


def test_a_fresh_system_is_built_new_and_not_kept(monkeypatch):
    built = _counting_builder(monkeypatch)
    kept = list(ring_systems.systems(3))
    new = list(ring_systems.systems(3, fresh=True))
    assert built == [0, 1, 2, 0, 1, 2]
    assert not any(a is b for a, b in zip(kept, new))
    assert all(a is b for a, b in zip(kept, ring_systems.systems(3)))


def test_seeds_beyond_the_bound_are_built_and_not_kept(monkeypatch):
    built = _counting_builder(monkeypatch)
    count = ring_systems.CACHED_SEEDS + 2
    list(ring_systems.systems(count))
    list(ring_systems.systems(count))
    assert built == list(range(count)) + [ring_systems.CACHED_SEEDS, ring_systems.CACHED_SEEDS + 1]
