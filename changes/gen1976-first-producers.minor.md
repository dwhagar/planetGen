**Headline:** The second step of a world's life schedule is named for what the class's first producers do, not "photosynthesis" for every class: 246 of the 269 census bodies at that step are ice-covered hydrogen eaters with no light.

### Changed
- **GEN.1976.** `tuning.LIFE_MILESTONES`' second hard step is `first_producers`, not `photosynthesis`. The column `life_age_photosynthesis_gyr` is `life_age_first_producers_gyr` on `planets`, `moons`, `planet_life`, `moon_life` and `rogue_planets` (migration 0288, an in-place rename), the stored `life_stage` value `photosynthesis` is `first_producers`, and the key follows through the generator (`evolution`, `life_scores`, `life_complexity`, `life_air`, `sedimentary_deposits`, `hydrothermal_deposits`), the ledger's `stage` values, the sheet column ("Age of first producers"), the census script and every test. No old name is kept: nothing translates it.
- Each life class says its own step. `life_classes.LifeClass.producer_step` reads the class's metabolism (`life_classes.PRODUCER_STEPS`): "oxygenic photosynthesis" (1a, 1b, 1c), "anoxygenic photosynthesis" (2), "hydrogen chemosynthesis" (3a, 3b, 6, 8), "mineral chemosynthesis" (4a, 4b, 4c), "hydrocarbon chemosynthesis" (7), "acid chemosynthesis" (5a, 5b, 9). The class file check refuses a class that eats light with a chemical metabolism or the other way round. The words the pages already print for the step (`life_class_text`, "Oxygenating mats", "Hydrogen-eating communities") are the class's own; `GET /api/planets/<id>/life-air` gives each entry of `classes` a `producer_step`.
- API version 15: the stored column, `life_stage` and the `stages` keys changed name, the route snapshot, `docs/reference/api-versions.json` and `api.md` carry it.
- Reuse: `LifeClass.metabolism` (`life.metabolism`) already named what each class eats; the step word is read from it and no table of classes is added. The migration reuses the rename pattern of 0211 and its `batched_update`; the per-class page words are `life_class_text` as they were.

api-version: changed
generation-output: changed
generation-affects: derived
