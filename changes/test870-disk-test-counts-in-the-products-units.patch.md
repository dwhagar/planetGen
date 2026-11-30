**Headline:** The disk test counts its bytes the way the product writes them, so the Stats page's drive tile test passes again.

### Fixed
- **The admin drive tile test disagreed with the product's units (TEST.870).** `tests/test_database_disk.py` built its sizes from `1024 ** 3`, so a drive of 3072 "GB" showed "3.3 TB of 4.4 TB" where the test expected "3.0 TB of 4.0 TB". Two things were stale: the unit, and the ".0" (the number rule writes a whole size without it, "5 GB", "3 TB"). The product writes sizes in powers of 1000, as a disk is sold (`ladders.INFORMATION`, UX.318, and `stats.MIN_FREE_BYTES` is `5 * 10 ** 9`), so the product was right and the test's gigabyte was stale: it now counts `10 ** 9`, the tile test uses 3000 and 4000 of them and expects "3 TB of 4 TB". Nothing in the product changes.

generation-affects: none
generation-output: unchanged
