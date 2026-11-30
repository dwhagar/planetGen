**Headline:** A test now holds the share of generated M dwarfs still X-ray saturated, by age and mass, to the transition age measured for 0.1 to 0.3 solar mass stars.

### Changed

- GEN.523 (test and notes only): `test_saturated_fraction.py` generates main sequence M dwarfs on a grid of masses and ages through `activity.generate_activity` and holds the mass-weighted age at which half are saturated (2.7 Gyr) to 1.8 to 3.0 Gyr, against the 2.4 +- 0.3 Gyr that [R3017] measures; the share falls with age at every mass and the lightest stars stay saturated longest. Row p6's limit text records the result. The rotation-period active fractions (74, 19 and 8 percent) and the age of the rapid rotators (2.0 +- 1.2 Gyr) are recorded in `docs/design/composition/host-activity-tuning.md` as a research note, with what a comparison with them needs. GEN.523 retires with this change.

generation-affects: none
