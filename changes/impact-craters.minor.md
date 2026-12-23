**Headline:** Rocky and icy worlds now wear craters from their own impact history, fewer under thick air or on a resurfaced crust.

### Added
- **Craters on rendered bodies.** A solid world's look record carries `craters`, worked out from the Earth's own impact rules (the impact rate and size law of `air_events`, the lunar cratering chronology's flux over the body's age, scaled by its cross section) and turned into crater sizes by the the impact effects scaling [R5426] scaling (gravity, impact speed, ground density; simple and complex craters). The air stops small impactors (more the thicker it is), a plate tectonic crust keeps craters 0.3 Gyr, an ice-sealed ocean world 0.06 Gyr, a molten world none. `solidpaint.js` draws them from the body's own seed, so the same body shows the same scars at every picture size. Display only: nothing is stored and nothing generated changes.

### Changed
- **The old fixed crater speckle on airless worlds is gone**; a world's craters now come only from its impact history.

generation-affects: none
- **A body's craters follow where its impactors come from.** Each planet takes a source scale from its own system's belts and leftover planetesimals (the same late-supply rules the generator's late accretion uses: a giant between a belt and the body shields it, an outer belt with no giant feeds it), and a moon takes its planet's. Design: `docs/design/composition/impact-solving-all-bodies.md`, which also lays out the stored impact history and ice-shell breach for the 8.1 bundles B5 and B6.
