# planetgen/db/block_stats.py

"""
Stored aggregates for the Galaxy Map's block ladder (DB.25, `galaxy_block_stats`).

A drill-down stage shows, for every child block of a block, what its generated
sectors hold: how many, their systems, expected systems, stars, summed star
age and luminosity (`query.galaxy_stage`). A map window across the finer
levels of the ladder would need a stage query for each parent block it touches;
with the sums stored per level and cell, `query.galaxy_block_stats` reads the
whole window in one statement.

A row is one block `(m, shell_index, band_index, wedge_index)` of a level above the sector
(`drill.DRILL_LEVELS[:-1]`) holding at least one generated sector; a block with none has no row. The sums
come from `sectors` and `sector_stats` and only change when a sector is saved or deleted, so:

* `refresh_chain` recomputes the blocks above one sector (a sector visit, a deletion, a `galaxy` run saving
  sectors one at a time), climbing from the level-3 block (read from its sectors) to the top (each read from
  its children's stored rows);
* `refresh_sectors` does the same for the sectors a run saved, once at its end, so the workers never queue on
  the shared top-level rows;
* `rebuild` computes every row in one pass over the generated sectors (`planetgen fill-block-totals`,
  the migration, and a run on an empty table).

The mass of each sector (`sector_stats.total_mass_kg`, DB.108, `db/sector_mass.py`) is put right first by each of the three, from the
bodies stored, so the sums above it read current figures.
"""

from planetgen.db import batched, query, region_stats, sector_mass
from planetgen.galaxy import drill

FULL_REBUILD_ABOVE = 2000
"""int: A refresh that touches more distinct blocks than this is a `rebuild`."""

COLUMNS = ("m", "shell_index", "band_index", "wedge_index", "sector_count", "systems", "expected_systems", "stars",
           "age_sum", "luminosity_sol", "habitable_worlds", "mass_sum_kg")
"""tuple: The table's columns in the order `rows` writes them."""

INSERT = (f"INSERT INTO galaxy_block_stats ({', '.join(COLUMNS)}) VALUES ({', '.join('?' for _ in COLUMNS)})")
"""str: The statement that writes one row of `COLUMNS`."""


def _row(block, sums):
    """The table row of `block` (a `drill.DrillBlock`) from its sums, in the order `accumulate` keeps them, each value as the type its column holds."""
    sectors, systems, expected, stars, age_sum, luminosity, habitable, mass = sums
    return (block.m, block.shell, block.band, block.wedge, int(sectors), int(systems), float(expected), int(stars),
            float(age_sum), float(luminosity), int(habitable), float(mass))


def clear(conn):
    """Empties the table, a batch of rows at a time (`db.batched`, OPS.185), as `block_lights.clear` does."""
    batched.repeat(conn, "DELETE FROM galaxy_block_stats", label="Emptying the block statistics")


def refresh_blocks(conn, blocks):
    """Recomputes the stored row of each block (a row is dropped when its block no longer holds a generated
    sector), smallest blocks first because a block above level 3 adds up its children's rows. Returns how many
    rows were written."""
    written = 0
    for block in sorted(set(blocks), key=lambda b: (b.m, b.shell, b.band, b.wedge)):
        conn.execute("DELETE FROM galaxy_block_stats WHERE m = ? AND shell_index = ? AND band_index = ? AND wedge_index = ?",
                     (block.m, block.shell, block.band, block.wedge))
        sums = query.galaxy_block_sums(conn, block)
        if sums is not None:
            conn.execute(INSERT, _row(block, sums))
            written += 1
    return written


def refresh_chain(conn, address):
    """
    Recomputes the blocks above one sector, `(shell, band, wedge)`, and returns the block rows written (0, with nothing done, off the grid).

    The sector's mass comes first (`sector_mass.refresh_sectors`), then each block of its chain, then its region (`region_stats.refresh_chain`).
    """
    if address is None or any(value is None for value in address):
        return 0
    sector_mass.refresh_sectors(conn, [address])    # DB.108: the sector's mass first, the blocks add it up
    written = refresh_blocks(conn, drill.chain_blocks(tuple(int(value) for value in address)))
    region_stats.refresh_chain(conn, tuple(int(value) for value in address))    # DB.107: the region follows its sectors
    return written


def refresh_sectors(conn, addresses, on_progress=None):
    """Recomputes the blocks above each sector in `addresses`, every block once. A set touching more than
    `FULL_REBUILD_ABOVE` blocks, or a table with no rows, is a `rebuild`. Returns the rows written. The sectors' masses are
    put right before the blocks and their regions after (`region_stats.refresh_sectors`); `on_progress(done, total)` follows
    the blocks (the shells, in a rebuild)."""
    blocks = {block for address in addresses for block in drill.chain_blocks(tuple(address))}
    if len(blocks) <= FULL_REBUILD_ABOVE:
        sector_mass.refresh_sectors(conn, addresses)    # DB.108: a rebuild makes every sector's mass itself
    has_rows = conn.execute("SELECT 1 FROM galaxy_block_stats LIMIT 1").fetchone() is not None
    if len(blocks) > FULL_REBUILD_ABOVE or (blocks and not has_rows):
        return rebuild(conn, on_progress)
    written = 0
    for done, block in enumerate(sorted(blocks, key=lambda b: (b.m, b.shell, b.band, b.wedge)), start=1):
        written += refresh_blocks(conn, [block])
        if on_progress is not None:
            on_progress(done, len(blocks))
    region_stats.refresh_sectors(conn, [tuple(address) for address in addresses])
    return written


def accumulate(cells, address, systems, expected, stars, mean_age, luminosity, habitable=0, mass=0.0):
    """Adds one generated sector's figures to the sums of each block above it in `cells`
    (`{DrillBlock: [sectors, systems, expected, stars, age sum, luminosity, habitable worlds, mass in kg]}`), the way
    `query._add_stage_sums` does."""
    for block in drill.chain_blocks(address):
        sums = cells.setdefault(block, [0, 0.0, 0.0, 0.0, 0.0, 0.0, 0, 0.0])
        sums[0] += 1
        sums[1] += systems or 0
        sums[2] += expected or 0.0
        sums[3] += stars or 0
        sums[4] += (mean_age or 0.0) * (stars or 0)
        sums[5] += luminosity or 0.0
        sums[6] += habitable or 0
        sums[7] += mass or 0.0


def cell_rows(cells):
    """The table rows for `accumulate`'s result."""
    return [_row(block, sums) for block, sums in sorted(cells.items(), key=lambda item: tuple(item[0]))]


def rebuild(conn, on_progress=None, on_skipped=None, charted=True):
    """
    Computes every row from `sectors` and `sector_stats` in one pass, a shell at a time, and replaces the table's
    rows with them in one transaction (readers see the old rows until the commit). The sectors' masses are made again first
    (`sector_mass.fill_all`); `on_skipped(addresses)` is called with the sectors that hold a body with no stored mass, which
    are left out of the sums (DB.108). Uncharted placeholder rows are not generated sectors and add nothing (`charted=False` reads every row:
    migration 0168 runs this on a schema older than the chart ledger). Returns the rows written.
    """
    skipped = sector_mass.fill_all(conn)
    if skipped and on_skipped is not None:
        on_skipped(skipped)
    shells = [row["shell_index"] for row in conn.execute(
        f"SELECT DISTINCT shell_index FROM {query.charted_sectors_sql('shell_index IS NOT NULL', charted)} s ORDER BY shell_index").fetchall()]
    cells = {}
    for done, shell in enumerate(shells, start=1):
        rows = conn.execute(
            "SELECT s.shell_index, s.band_index, s.wedge_index, st.actual_systems, st.expected_systems,"
            " st.actual_stars, st.mean_age_gy, st.total_luminosity_sol, st.habitable_worlds, st.total_mass_kg FROM "
            + query.charted_sectors_sql("shell_index = ?", charted) + " s LEFT JOIN sector_stats st ON st.shell_index = s.shell_index"
            " AND st.band_index = s.band_index AND st.wedge_index = s.wedge_index", (shell,)).fetchall()
        for r in rows:
            accumulate(cells, (r["shell_index"], r["band_index"], r["wedge_index"]), r["actual_systems"],
                       r["expected_systems"], r["actual_stars"], r["mean_age_gy"], r["total_luminosity_sol"],
                       r["habitable_worlds"], r["total_mass_kg"])
        if on_progress is not None:
            on_progress(done, len(shells))
    clear(conn)
    rows = cell_rows(cells)
    for start in range(0, len(rows), 1000):
        conn.executemany(INSERT, rows[start:start + 1000])
    region_stats.rebuild(conn, charted=charted)    # DB.107: the regions are the 9-blocks just stored
    return len(rows)
