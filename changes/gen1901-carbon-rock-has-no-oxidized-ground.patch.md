**Headline:** A body of carbon rock in free oxygen no longer stops the generation at the surface: it has no silicate crust whose iron the air could oxidize, so it draws no oxidized ground.

### Fixed
- **A carbon-rock body with an oxygen air raised "this body stores no silicate rock" and ended the run (GEN.1901).** The oxidized ground became the crust's own iron oxidized by the air's oxygen column, which needs the stored silicate rock; the modifier draw still gave it to a body that stores none (a world of silicon carbide and graphite, 9.8 bar of air, an ocean and free oxygen). `draw_surface` now leaves the oxidized modifier out where the body stores no rock oxides, as it already leaves out the felsic one on a metal or carbon ground. No body that generated before changes.

generation-affects: none
