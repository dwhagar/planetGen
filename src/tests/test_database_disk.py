# tests/test_database_disk.py

"""
The free-space check measures the drive that holds the database's data
directory (asked of the server: `SELECT @@datadir`), never the boot drive
by default, and says "unknown" and why when that drive can't be measured
from this machine.
"""

import os
import shutil
from collections import namedtuple

import pytest

from planetgen.generation.stats import DiskSpace, Estimate, Unmeasured, check_disk, database_disk
from planetgen.web.admin_pages import _disk_tile

GB = 10 ** 9
"""int: A gigabyte as the product writes it: powers of 1000, as a disk is sold (`ladders.INFORMATION`, UX.318; `stats.MIN_FREE_BYTES` is `5 * 10 ** 9`). A binary count here showed 3.3 TB where the tile is meant to say 3 TB (TEST.870)."""
Usage = namedtuple("Usage", "total used free")


class _Rows:
    def __init__(self, rows):
        self.rows = rows

    def fetchone(self):
        return self.rows[0]

    def fetchall(self):
        return self.rows


class _Conn:
    """A server whose data directory is `datadir`."""

    def __init__(self, datadir):
        self.datadir = datadir

    def execute(self, sql, *_args):
        if "@@datadir" in sql:
            return _Rows([{"d": self.datadir}])
        raise AssertionError(sql)


@pytest.fixture
def two_drives(monkeypatch):
    """The boot drive (`/`) and a second mount at /mnt/big; asking about anything else fails the test."""
    asked = []
    drives = {"/mnt/big": Usage(4000 * GB, 1000 * GB, 3000 * GB), "/": Usage(100 * GB, 90 * GB, 10 * GB)}

    def usage(path):
        asked.append(path)
        return drives["/mnt/big" if str(path).startswith("/mnt/big") else "/"]

    monkeypatch.setattr(shutil, "disk_usage", usage)
    monkeypatch.setattr(os.path, "realpath", lambda path, **_kw: str(path).rstrip("/") or "/")
    monkeypatch.setattr(os.path, "ismount", lambda path: path in ("/", "/mnt/big"))
    return asked


def test_the_data_directory_on_another_drive_is_measured_not_the_boot_drive(two_drives):
    disk = database_disk(_Conn("/mnt/big/mysql/"), "localhost", "planetgen_x")
    assert isinstance(disk, DiskSpace)
    assert (disk.path, disk.mount, disk.free_bytes, disk.total_bytes) == ("/mnt/big/mysql/", "/mnt/big", 3000 * GB, 4000 * GB)
    assert two_drives == ["/mnt/big/mysql/"]
    assert "/mnt/big" in disk.where() and "/mnt/big/mysql/" in disk.where()


def test_a_data_directory_on_the_boot_drive_is_the_boot_drive(two_drives):
    disk = database_disk(_Conn("/var/lib/mysql/"), "127.0.0.1", "planetgen_x")
    assert (disk.mount, disk.free_bytes) == ("/", 10 * GB)


def test_a_symlinked_data_directory_is_resolved_to_the_mount_it_points_at(tmp_path, monkeypatch):
    target = tmp_path / "bigdrive" / "mysql"
    target.mkdir(parents=True)
    link = tmp_path / "var-lib-mysql"
    link.symlink_to(target)
    monkeypatch.setattr(os.path, "ismount", lambda path: str(path) == str(tmp_path / "bigdrive"))
    disk = database_disk(_Conn(str(link)), "localhost", "planetgen_x")
    assert disk.mount == str(tmp_path / "bigdrive")


def test_a_remote_server_is_not_measured_at_a_path_that_only_happens_to_exist_here(two_drives, tmp_path):
    here = tmp_path / "mysql"
    here.mkdir()
    disk = database_disk(_Conn(str(here)), "db.example.com", "planetgen_x")
    assert isinstance(disk, Unmeasured) and "not measurable" in disk.reason
    assert two_drives == []  # the boot drive's numbers were never read


def test_a_remote_server_is_measured_when_its_data_directory_is_really_visible(two_drives, tmp_path, monkeypatch):
    (tmp_path / "planetgen_x").mkdir()
    disk = database_disk(_Conn(str(tmp_path) + "/"), "db.example.com", "planetgen_x")
    assert isinstance(disk, DiskSpace)


def test_an_unmeasurable_drive_is_unknown_with_a_reason_and_refuses_nothing():
    result = Estimate(sectors=1, bytes=10 ** 15)
    refusal = check_disk(result, Unmeasured("the database server's data directory (/x) is not measurable here"))
    assert refusal is None and result.disk is None
    assert "not measurable here" in result.disk_note
    assert "Free space not measured" in result.summary() and "nothing is refused" in result.summary()
    assert result.as_dict()["disk_note"] == result.disk_note


def test_the_summary_and_a_refusal_name_the_drive_measured():
    result = Estimate(sectors=1, bytes=2 * GB)
    check_disk(result, DiskSpace("/mnt/big/mysql/", 100 * GB, 6 * GB, mount="/mnt/big"))
    assert "/mnt/big" in result.refusal and "/mnt/big/mysql/" in result.refusal
    assert "on /mnt/big (data directory /mnt/big/mysql/)" in result.summary()


def test_a_server_that_does_not_report_its_data_directory_is_unknown():
    class _Broken:
        def execute(self, *_args):
            raise RuntimeError("no")

    assert isinstance(database_disk(_Broken(), "localhost", "x"), Unmeasured)


def test_the_admin_tile_says_unknown_instead_of_showing_the_boot_drive():
    assert _disk_tile(None) == "unknown"
    assert _disk_tile({"measured": False, "note": "not visible"}).startswith("unknown (not visible")
    shown = _disk_tile({"measured": True, "free_bytes": 3000 * GB, "total_bytes": 4000 * GB, "where": "/mnt/big"})
    assert shown == "3 TB of 4 TB on /mnt/big"          # powers of 1000 and a whole number without its ".0", as the product writes a size


def test_a_nearly_full_drive_does_not_stop_the_tests_that_generate(monkeypatch):
    """TEST.268: the conftest lifts the free space the code sees through the module; the function itself measures."""
    from planetgen.generation import stats

    monkeypatch.setattr(shutil, "disk_usage", lambda path: Usage(300 * GB, 299 * GB, 1 * GB))
    monkeypatch.setattr(os.path, "realpath", lambda path, **_kw: str(path).rstrip("/") or "/")
    monkeypatch.setattr(os.path, "ismount", lambda path: path == "/")
    assert database_disk(_Conn("/var/lib/mysql/"), "localhost", "planetgen_x").free_bytes == 1 * GB
    assert stats.database_disk(_Conn("/var/lib/mysql/"), "localhost", "planetgen_x").free_bytes >= 100 * GB
