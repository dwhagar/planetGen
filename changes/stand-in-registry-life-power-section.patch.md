**Headline:** The stand-in registry reads the life power budget table (6.351) again.

### Changed
- **`scripts/build_stand_in_values.py`**: the list of registry sections names 6.351 (the life power budget, GEN.2225 to GEN.2227), whose nine rows PW1 to PW9 were in the plan but not in the registry, so `test_stand_in_tags` found them outside it. Its two hand-tuned rows (PW6, PW8 at L4) get their lines in the burn-down register, which `test_burn_down_register` asks of every L3 or L4 row. The stand-in list and the reference pages (`docs/references/overview.json`, `stand-ins.json`) are rebuilt from the plan.

**Generation affects:**
- nothing (documents and the registry reader only).
