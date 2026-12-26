# Old galaxy schemas (TEST.8, TEST.9)

`schema_v<N>.sql.gz` is `src/planetgen/db/schema.sql` as `main` shipped it
while `SCHEMA_VERSION` was N, with its `--` comment lines and blank lines
removed. Only the Alembic baseline (v130, DB.98) and the versions after it
are kept: the older ones went when the migration history was re-baselined. `tests/test_db_old_schemas.py` loads the baseline and the newest three
into an empty database, migrates each, and compares the result with a new one (TEST.729: the run from the baseline passes through every revision, and the fixtures hold no rows, so the
ones between add nothing). A fixture stays only while a test loads it by number (`load_old_schema(config, N)`): when such a test is retired, its fixture goes with it,
unless it is the baseline or one of the newest three. The commit lines below are for the fixtures that are left.

When a schema change adds a revision, add the previous version's file here
(`git show <commit before the change>:src/planetgen/db/schema.sql`, comments
and blank lines removed), so the revision is tested against the schema it
starts from.

Commit each file came from:

- v130: b9bf305 (DB.85 galaxy containers) (before OPS.58)
- v131: d10849e (OPS.58 generator epoch) (before GEN.458)
- v135: 9f96ca8 (GEN.413 ozone column) (before GEN.655)
- v136: 11e5784 (GEN.655 survival equipment, before GEN.656)
- v140: 2ae3043 (DB.73 parent link) (before GEN.459)
- v150: e229208 (GEN.649 life scores, before GEN.461)
- v165: a03f5260 (MAP.305 system interests, before MAP.321 uninhabitable worlds and asteroid fields)
- v173: 849970d3 (MAP.343 and later, before MAP.344 civilization technology)
- v186: 26009638e (PERF.211 phenomenon sort indexes, before GEN.768 hours outside in a day)
- v192: train 6 (GEN.1057 ring age, before GEN.1097 day and night state)
- v213: train 12 after GEN.1254's migration 0213 (scatter Object IDs), before GEN.1276 nebula composition (0214)
- v214: train 12 after GEN.1276's migration 0214 (nebula composition), before GEN.1277 nebula field composition (0215)
- v220: train 12 after TEST.602's migration 0220 (sector content leaf), before GEN.1256 Object ID names (0221)
- v238: after migration 0238 (system_summary), before migration 0239 (block_light_parts) (kept because test_block_light_parts loads it by number)
- v239: after migration 0239 (block_light_parts), before migration 0240 (effect_ledger) (kept because test_effect_ledger loads it by number)
- v242: after GEN.1484's migration 0242 (light_factor column), before GEN.1497 body history table (0243)
- v243: after GEN.1497's migration 0243 (body history table), before GEN.1314 class fudge columns (0244)
- v245: after GEN.1425's migration 0245 (cloud_chemistry column), before GEN.1498 system_summary ledger_stamp column (0246)
- v246: after GEN.1498's migration 0246 (ledger_stamp column), before GEN.1535 obliquity range columns (0247)
- v259: after GEN.1433's migration 0259 (flavor_key columns), before GEN.332 slice D's rogue_planets pair columns (0260) (train 27's schema.sql with its comment and blank lines removed)
- v260: after GEN.332 slice D's migration 0260 (rogue_planets pair columns), before OPS.215 engine_items (0261) (train 28's schema.sql with its comment and blank lines removed)
- v263: after OPS.219's migration 0263 (engine_piece_results), before DB.112's migration 0264 (sector_system_counts loses quadrant) (main's schema.sql with its comment and blank lines removed)
- v264: after DB.112's migration 0264 (sector_system_counts loses quadrant), before GEN.1141's migration 0265 (designations reason `deleted`) (main's schema.sql with its comment and blank lines removed)
- v265: after GEN.1141's migration 0265 (designations reason `deleted`), before GEN.1753's migration 0266 (body_history birth numbers, lost_moons) (main's schema.sql with its comment and blank lines removed)
- v266: after GEN.1753's migration 0266 (body_history birth numbers, lost_moons), before GEN.1231's migration 0267 (belt thrown inward) (main's schema.sql with its comment and blank lines removed)
- v267: after GEN.1231's migration 0267 (belt thrown inward), before DB.132 and DB.133's migration 0268 (stars birth mass and phase end, body_history held and forced eccentricity) (main's schema.sql with its comment and blank lines removed)
- v268: after DB.132 and DB.133's migration 0268 (stars birth mass and phase end, body_history held and forced eccentricity), before GEN.1577's migration 0269 (planets cloud_decks) (main's schema.sql with its comment and blank lines removed)
- v269: after GEN.1577's migration 0269 (planets cloud_decks), before GEN.1745 slice 4b's migration 0270 (air_history on planets, moons and rogue_planets) (main's schema.sql with its comment and blank lines removed)
- v270: after GEN.1745 slice 4b's migration 0270 (air_history on planets, moons and rogue_planets), before GEN.1150's migration 0271 (trojan regions) (main's schema.sql with its comment and blank lines removed)
- v271: after GEN.1150's migration 0271 (trojan regions), before GEN.1151's migration 0272 (trojan planets) (main's schema.sql with its comment and blank lines removed)
- v272: after GEN.1151's migration 0272 (trojan planets), before GEN.1746 slice 3's migration 0273 (life ages) (main's schema.sql with its comment and blank lines removed)
- v273: after GEN.1746 slice 3's migration 0273 (planet_life_ages, moon_life_ages), before GEN.1809's migration 0274 (planet_adaptations, moon_adaptations) (the schema.sql of that step with its comment and blank lines removed)
- v274: after GEN.1809's migration 0274 (planet_adaptations, moon_adaptations), before GEN.455 part A's migration 0275 (comet coma columns, comet_coma, interstellar_comet_coma) (main's schema.sql with its comment and blank lines removed)
- v275: after GEN.455 part A's migration 0275 (comet coma columns, comet_coma, interstellar_comet_coma), before GEN.1204's migration 0276 (dark_members density_g_cm3, binding_energy_j) (the train's schema.sql with its comment and blank lines removed)
- v276: after GEN.1204's migration 0276 (dark_members density_g_cm3, binding_energy_j), before GEN.179's migration 0277 (sector_directives, sector_directive_minimums) (the train's schema.sql with its comment and blank lines removed)
- v277: after GEN.179's migration 0277 (sector_directives, sector_directive_minimums), before GEN.1227's migration 0278 (interstellar_comets.carbon_chain_depleted) (the train's schema.sql with its comment and blank lines removed)
- v278: after GEN.1227's migration 0278 (interstellar_comets carbon_chain_depleted), before GEN.163's migration 0279 (phenomenon_scatter cluster_id) (the train's schema.sql with its comment and blank lines removed)
- v279: after GEN.163's migration 0279 (phenomenon_scatter cluster_id), before GEN.455 part B's migration 0280 (planet_exosphere, moon_exosphere) (main's schema.sql with its comment and blank lines removed)
- v280: after GEN.455 part B's migration 0280 (planet_exosphere, moon_exosphere), before GEN.640 slice d's migration 0281 (star_systems loses the pair's orbit columns) (main's schema.sql with its comment and blank lines removed)
- v281: after GEN.640 slice d's migration 0281 (star_systems loses the pair's orbit columns), before GEN.1159's migration 0282 (belt_members, field_members, irregular_moons and body_history gain columns, fallen_moons) (main's schema.sql with its comment and blank lines removed)
- v282: after GEN.1159's migration 0282 (member strength), before GEN.1893's migration 0283 (scatter_members tree_age_yr, tree_fe_h) (main's schema.sql with its comment and blank lines removed)
- v283: after GEN.1893's migration 0283 (scatter_members tree_age_yr, tree_fe_h), before PERF.294's migration 0284 (radius indexes on nebulae and supernova_remnants) (main's schema.sql with its comment and blank lines removed; kept because test_migration_nebula_radius_indexes loads it by number)
- v284: after PERF.294's migration 0284 (radius indexes on nebulae and supernova_remnants), before GEN.1918's migration 0285 (star_systems planetesimals_ejected_kg) (main's schema.sql with its comment and blank lines removed)
- v285: after GEN.1918's migration 0285 (star_systems planetesimals_ejected_kg), before DB.137's migration 0286 (the rogue planets' descriptor index reads the body type) (main's schema.sql with its comment and blank lines removed)
- v286: after DB.137's migration 0286 (the rogue planets' descriptor index reads the body type), before GEN.688's migration 0287 (system_config_slots takes conditions in place of a class letter) (main's schema.sql with its comment and blank lines removed)
- v287: after GEN.688's migration 0287 (system_config_slots takes conditions in place of a class letter), before GEN.1976's migration 0288 (the age column of the second step of life is life_age_first_producers_gyr) (the train's schema.sql before 0288, with its comment lines and blank lines removed)
- v288: after GEN.1976's migration 0288 (the age column of the second step of life is life_age_first_producers_gyr), before GEN.1932's migration 0289 (planets, moons and rogue_planets gain climate_heat_flux_w_m2) (main's schema.sql with its comment and blank lines removed)
- v289: after GEN.1932's migration 0289 (planets, moons and rogue_planets gain climate_heat_flux_w_m2), before GEN.2004's migration 0290 (belt_members keeps the pair a member is half of) (main's schema.sql with its comment and blank lines removed)
- v290: after GEN.2004's migration 0290 (belt_members keeps the pair a member is half of), before GEN.2046's migration 0291 (interstellar_comets and asteroid_fields gain age_gy) (the train's schema.sql before 0291, with its comment lines and blank lines removed)
- v291: after GEN.2046's migration 0291 (interstellar_comets and asteroid_fields gain age_gy), before GEN.2141's migration 0292 (orbital_events takes the five new kinds, its time on the body-age clock and the forecast of a fuse) (main's schema.sql with its comment lines and blank lines removed)
- v292: after GEN.2141's migration 0292 (orbital_events takes the five new kinds, its time on the body-age clock and the forecast of a fuse), before GEN.2143's migration 0293 (asteroid_belts gains event_age_yr) (main's schema.sql with its comment lines and blank lines removed)
- v293: after GEN.2143's migration 0293 (asteroid_belts gains event_age_yr), before DB.155's migration 0294 (galaxy_cell_gravity) (main's schema.sql with its comment lines and blank lines removed)
