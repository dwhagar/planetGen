**Headline:** A world's stored air history is a third of the size when its air does not move: each step keeps only the gases that changed since the step before.

### Fixed
- **A world whose air held the same gases at every age stored the same table sixty times (TEST.862).** The test of the record's size (8,000 characters) failed on an abiotic hydrogen and helium world of eleven gases: 56 steps, one air, 9,924 characters. The record's steps are now `[age, temperature, pressure, event, oxygen law, changed gases]`: the first step has the whole table, each later step only the gases whose pressure is not the one before's, a gone gas as `null` and `{}` where the air is the same, and `air_record.unpack` gives back the whole air of every step to the same five digits (the same world is 2,700 characters). No value of the record changes. A record made before this change (full tables at every step) is read as if its steps were changes, so a gas that was gone at a later step stays in it until the body is generated again.
- **The test of what every body stores took a belt for a body with an air (TEST.863).** The loop stops once it has seen a body with a record and one without, and the release that changed which worlds the seeds make (8.0.4785, GEN.1049) put a belt of `orbiters` first, which has no `air_history`. The belt is skipped, as it has no air.

generation-affects: none
generation-output: unchanged
