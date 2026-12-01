**Headline:** A New galaxy job checks every step's settings before it resets the galaxy, so a setting that cannot run no longer wipes the galaxy and then fails.

### Fixed
- A job that resets the galaxy (New galaxy, Plan a new galaxy) now has a step "Check the job's settings" before the reset: it parses and validates every generating step of the job (`planetgen check-steps`, through the same parsing each step does when it runs) and runs nothing. On 12-01 a New galaxy wiped Boss's galaxy at its stage 2 and then failed at stage 3 while parsing its settings. A New galaxy job is now 25 stages, not 24.

generation-output: unchanged
