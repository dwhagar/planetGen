**Headline:** The CI browser jobs install the Inter font the layout tests were written against.

### Fixed
- **The browser layout tests failed on the hosted runner by a few pixels** (`/admin/stats` 405 px on a 390 px phone, the system map's Menu button over the 3D button, the map info card scrolling in a short window) while they pass on the machines they were written on. The pages use `system-ui`, which is Inter there and a wider font on the runner. The `test-env` action now installs `fonts-inter` with Chromium and prints which font `system-ui` resolves to. No test is loosened.

**Generation affects:**
- nothing (CI workflow only).
