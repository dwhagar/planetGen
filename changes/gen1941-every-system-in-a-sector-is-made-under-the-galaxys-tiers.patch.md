**Headline:** The pre-placed stars of a sector, and every other system its fill builds from the run's arguments, are now made under the galaxy's Class M and comet tiers, as the sector's own systems always were.

### Fixed
- GEN.1941: a sector's fill gave the galaxy's stored Class M abundance tier ("More Habitable Worlds", on by default since GEN.1832) and comet abundance tier only to the systems it draws itself (`FillContext.apply`). The systems made around the pre-placed bright stars, the members of a group, the hypervelocity stars, the central stars of planetary nebulae and the systems anchored by remnants were made from the run's arguments alone, which carry no tier in a galaxy run, so they were made on science whatever the galaxy was planned with: a default galaxy's pre-placed stars never held the extra water worlds and envelope dials. `FillContext.apply_tiers` is now the one place the tiers are put on a config, and the fill hands its arguments on with the galaxy's tiers (`args_with_tiers`), so every `build_system_config` of the fill, the pre-placed stars and the single-star route (GEN.1929) included, takes them. A galaxy planned on science changes nothing. `tests/test_gen1941_tiers_for_every_system.py` builds the same on a tiered galaxy (it fails on the code before).

generation-affects: fill
generation-output: changed
