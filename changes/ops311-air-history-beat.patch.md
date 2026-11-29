**Headline:** A generation unit no longer goes quiet for ten seconds or more while a world's air history is worked out: the unit's second-level count now says how many of the history's full air solves are done.

### Fixed
- **A world's air history was a silent stretch of 10 to 14 seconds under load (OPS.311).** `generate-neighborhood` and `generate-sectors` stood 44 seconds without a change of count against the 5 second budget of `test_longest_silence`. Every planet and moon whose air holds 500 Pa or more has the history of its air worked out at the end of its making (up to a dozen full air solves, GEN.1745), and nothing in the unit moved while it ran. The unit's second-level count now reads "Working out a world's air history: full air solves, 3 of 12" and goes up by one after each solve, so the Queue and Generate pages show real counts through it and no solve is left to run more than a few seconds with the count standing. The budget is unchanged.

generation-affects: none
generation-output: unchanged
