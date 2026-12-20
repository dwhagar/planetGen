# tests/test_clear_caches.py

"""
OPS.329: `planetgen.cli.clear_caches` wipes the generated caches (the map's node cache, the band tables, the cached Redis answers) before an update and nothing else.
"""

import math
import os

import pytest

from planetgen.cli import clear_caches
from planetgen.queue import api_jobs, redisqueue


def _tree(root):
    for sub, count in (("", 2), ("abc/gen", 3), (".build/def", 2), (".old-1-2", 1)):
        folder = os.path.join(root, sub)
        os.makedirs(folder, exist_ok=True)
        for n in range(count):
            with open(os.path.join(folder, f"f{n}.bin"), "wb") as handle:
                handle.write(b"x" * 100)
    return 8


def test_a_wipe_empties_the_folder_but_keeps_it_and_follows_no_link(tmp_path):
    root = tmp_path / "var" / "cache" / "tiles"
    outside = tmp_path / "var" / "cache" / "datasets"
    outside.mkdir(parents=True)
    (outside / "keep.dat").write_bytes(b"data")
    count = _tree(str(root))
    os.symlink(str(outside), str(root / "link-to-datasets"))
    files, size, failures = clear_caches.clear_folder(str(root))
    assert files == count + 1 and failures == 0 and size >= 100 * count      # the link is removed as a link
    assert root.is_dir() and os.listdir(root) == []
    assert (outside / "keep.dat").read_bytes() == b"data", "the folder a link pointed to is untouched"


@pytest.mark.parametrize("label, name", [("map cache", "tiles"), ("band tables", "band-tables")])
def test_a_folder_swapped_for_a_link_while_the_wipe_runs_is_not_followed(tmp_path, monkeypatch, label, name):
    """SEC.68: both folders are the web user's and the wipe runs as root, so the web user can swap a folder inside for a link
    to any folder once the wipe has listed it. Nothing in the folder the link names may be removed: here the swap is made at the
    first removal in that folder, where a real web user widens the moment with many files."""
    root = tmp_path / "var" / "cache" / name
    listed = root / "x"
    listed.mkdir(parents=True)
    outside = tmp_path / "outside"
    outside.mkdir()
    names = [f"tile-{n}.bin" for n in range(5)]
    for each in names:
        (listed / each).write_bytes(b"x" * 10)
        (outside / each).write_text("root's own\n")
    unlink = os.unlink
    swapped = []

    def web_user_swaps(target, *args, **kwargs):
        unlink(target, *args, **kwargs)
        if not swapped:
            os.rename(listed, tmp_path / "moved")
            os.symlink(outside, listed)
            swapped.append(target)

    class NoRedis:
        def scan_iter(self, **_kw):
            raise OSError("down")

    monkeypatch.setattr(clear_caches, "cache_folders", lambda: [(label, str(root))])
    monkeypatch.setattr(os, "unlink", web_user_swaps)
    lines = []
    status = clear_caches.wipe(say=lines.append, connection=NoRedis())
    monkeypatch.undo()
    assert swapped
    assert sorted(os.listdir(outside)) == names and all((outside / each).read_text() == "root's own\n" for each in names)
    assert os.listdir(tmp_path / "moved") == [] and os.listdir(root) == []      # the files went from the folder that was listed, the link as a link
    assert status == 0 and lines[0].startswith(f"{label}: removed 6 file(s)")


def test_a_dry_run_removes_nothing(tmp_path):
    root = tmp_path / "var" / "cache" / "tiles"
    count = _tree(str(root))
    files, _size, _failures = clear_caches.clear_folder(str(root), dry_run=True)
    assert files == count and sum(len(names) for _d, _s, names in os.walk(root)) == count


@pytest.mark.parametrize("path", ["", "tiles", "/", "/var", "/var/cache"])
def test_a_short_or_relative_path_is_not_wiped(path):
    assert clear_caches.refusal(path)


def test_a_link_is_not_wiped_as_a_folder(tmp_path):
    real = tmp_path / "var" / "cache" / "real"
    real.mkdir(parents=True)
    link = tmp_path / "var" / "cache" / "tiles"
    os.symlink(str(real), str(link))
    assert clear_caches.refusal(str(link)) == "it is a link"


def test_the_wipe_names_the_folders_it_cleared_and_the_ones_it_left(tmp_path, monkeypatch):
    root = tmp_path / "var" / "cache" / "tiles"
    _tree(str(root))
    monkeypatch.setattr(clear_caches, "cache_folders", lambda: [("map cache", str(root)), ("band tables", str(tmp_path / "var" / "cache" / "none")), ("odd", "/tmp")])
    lines = []

    class NoRedis:
        def scan_iter(self, **_kw):
            raise OSError("down")

    assert clear_caches.wipe(say=lines.append, connection=NoRedis()) == 0
    assert lines[0].startswith("map cache: removed 8 file(s)") and "is not there" in lines[1] and "is left alone" in lines[2] and lines[3].startswith("redis: left alone")


def test_only_a_redis_that_cannot_be_reached_is_left_alone_not_any_error(monkeypatch):
    """TEST.920: the Redis step catches the errors a down server gives (`RedisError`, `OSError`); a bug in it is not swallowed."""
    import redis
    monkeypatch.setattr(clear_caches, "cache_folders", lambda: [])

    class Down:
        def scan_iter(self, **_kw):
            raise redis.exceptions.ConnectionError("down")

    class Broken:
        def scan_iter(self, **_kw):
            raise KeyError("a bug")

    lines = []
    assert clear_caches.wipe(say=lines.append, connection=Down()) == 0 and lines[-1].startswith("redis: left alone")
    with pytest.raises(KeyError):
        clear_caches.wipe(say=lines.append, connection=Broken())


def test_the_redis_wipe_removes_derived_keys_and_leaves_the_queue_and_the_locks(redis_server):
    connection = redisqueue.connect(redis_server)
    job = api_jobs.submit(math.pow, 2, 10)
    state = {"gate:db": "1", "planetgen:session:x": "s", "planetgen:lock:x": "1"}
    for key, value in state.items():
        connection.set(key, value)
    derived = ["planetgen:page:db:abc", "planetgen:warmed:db:abc", "planetgen:estimate:db:abc"]
    for key in derived:
        connection.set(key, "answer")
    survivors = {key for key in connection.scan_iter(match="*") if key.decode() not in derived}
    try:
        assert clear_caches.clear_redis(connection) == len(derived)
        assert {key for key in connection.scan_iter(match="*")} == survivors, "every key of the queue, the jobs and the locks is still there"
        assert api_jobs.status(job) is not None, "the queued job is still known"
    finally:
        for key in list(state) + derived:
            connection.delete(key)
