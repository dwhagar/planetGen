**Headline:** The database model now lists the two radius indexes that migration 0284 adds, so the model and the migrations agree again.

### Fixed
- TEST.871: `idx_nebulae_radius_ly` and `idx_supernova_remnants_radius_ly` (migration 0284, PERF.294) were missing from `db/models.py`, so `test_db_models` was red on main. Both are added beside the `radius_name` indexes. No migration, no stored value changes.

generation-output: unchanged
generation-affects: none
