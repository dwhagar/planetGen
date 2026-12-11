# tests/test_parity_reconcile_damaged_record.py

"""
DB.145: `parity.reconcile` (after a parity file was put back from a backup) makes a group record that fails its CRC again from the rows of the
group's members, or reports it. It no longer counts it as "recomputed" and leaves it damaged (`protect_sector` answered `current` from the
index entry, so nothing was written).
"""

import pytest

from planetgen.db import parity, parity_file as pfile
from tests.test_backup_parity_part import K, M, env, galaxy  # noqa: F401 -- fixtures
from tests.test_storage_checksum import _sector_with_system


def _flip_a_parity_byte(made, group_id):
    """Flips one byte inside the parity blocks of the group's latest record, on disk."""
    with made.file.locked():
        entry = made.file.entries[group_id]
        at = entry.offset + pfile.HEADER_SIZE + entry.k * pfile.SLOT_SIZE + 3
        assert entry.length > 3
        with open(made.file.path, "r+b") as handle:
            handle.seek(at)
            byte = handle.read(1)
            handle.seek(at)
            handle.write(bytes([byte[0] ^ 0xFF]))


def _damaged(made, group_id):
    with made.file.locked():
        try:
            made.file.read(group_id)
        except pfile.RecordDamaged:
            return True
        return False


def _protected_galaxy(conn, ids, made):
    ids = list(ids) + [_sector_with_system(conn, f"C{n}")[0] for n in range(2)]      # five sectors: a full group and one that holds one
    for sector_id in ids:
        assert parity.protect_sector(conn, sector_id, made) in (parity.PROTECTED, parity.CURRENT)
    with made.file.locked():
        first = made.member(ids[0])[0]
        last_group = max(made.file.entries, key=lambda group: made.file.entries[group].offset)
    assert first != last_group              # the damaged record is not the file's last, which a torn write could have hit
    return ids, first


def test_a_record_that_fails_its_crc_is_written_again_from_the_members_rows(galaxy, mysql_config):      # noqa: F811
    conn, ids, made = galaxy
    ids, group = _protected_galaxy(conn, ids, made)
    _flip_a_parity_byte(made, group)
    assert _damaged(made, group)
    found = parity.reconcile(conn, made, say=lambda text: None)
    conn.commit()
    assert not _damaged(made, group)
    assert found.damaged == [] and found.recomputed >= 1
    assert {parity.member_state(conn, sector_id, made) for sector_id in ids} == {parity.HEALTHY}
    conn.commit()


def test_a_record_that_cannot_be_written_again_is_reported_not_counted(galaxy, mysql_config):      # noqa: F811
    conn, ids, made = galaxy
    ids, group = _protected_galaxy(conn, ids, made)
    with made.file.locked():
        member = next(m.sector_id for m in made.file.entries[group].members if m.sector_id != pfile.EMPTY)
    _flip_a_parity_byte(made, group)
    with conn:                              # a member's rows change under its sealed checksum: damage parity must not absorb
        conn.execute("UPDATE star_systems SET name = 'Zork' WHERE sector_id = ?", (member,))
    found = parity.reconcile(conn, made, say=lambda text: None)
    conn.commit()
    assert _damaged(made, group)            # still damaged, and said so: no member of its group is counted as made again
    assert found.recomputed == 0
    assert member in {sector_id for sector_id, _state in found.damaged}
