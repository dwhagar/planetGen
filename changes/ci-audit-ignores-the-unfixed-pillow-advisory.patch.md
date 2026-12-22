**Headline:** The dependency audit ignores the one pillow advisory that has no fixed version yet.

### Fixed
- **The dependency-audit job failed on pillow 13.0.0 (CVE-2026-137940)**, which has no fixed release: 13.0.0 is the newest on PyPI. It is ignored by ID, as PYSEC-2026-3740 already is, on Boss's word (12-22, card); every other finding still fails the job. Revisit when pillow ships a fix.

**Generation affects:**
- nothing (CI workflow only).
