**Headline:** Pull requests that change the generator now run a small seeded census with the tests.

### Changed
- **`scripts/census_gate.py`** and `scripts/class_census.py collect ... --size micro|mini|normal`: the micro census (12 systems) runs for any change to the generator's code or tests, the mini census (250 systems) for any change whose release note says it alters what is generated. A system that fails to generate fails the check. The running counts print as before, with the times in hours, minutes and seconds. `pr-tests.yml` has the job `census`; `ci.yml` runs the micro census in every full suite.

**Generation affects:**
- nothing (test tooling only).
