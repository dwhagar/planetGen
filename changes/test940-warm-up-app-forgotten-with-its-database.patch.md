**Headline:** The warm-up tests no longer fail with 404 pages after a test that changed its database's schema.

### Fixed
- The test harness drops the warm-up app a process keeps (`warmup._KEPT`) when it forgets the database that app was built for, so the next test's warm-up reads its own database. The two warm-up tests that failed after a schema-changing test on the same worker pass in any order. No product code changed.

generation-affects: none
generation-output: unchanged
