**Headline:** A gas so rare its column is zero in floating point no longer stops an air solve with a division by zero

### Fixed
- GEN.2074 (bug): `thermosphere.kept_shares` divided each gas's remaining column by its starting column, and a trace of 9.4e-323 (S2 in a hydrogen air, left by the air solve of a belt-member planet, found in block 7 of the radius valley sweep on the Train 75 head) has a starting column of 0.0, so the whole system failed with `ZeroDivisionError`. A gas with no column has nothing to lose and keeps 1; every other gas is worked as before.

generation-affects: none
generation-output: unchanged
