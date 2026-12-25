**Headline:** A planet or moon's clock starts when it is whole, not when its star is born.

### Changed
- `star_age.of_body` returns the star's age less the body's formation delay (GEN.2142, age fix A): the star's disk time, plus `ROCKY_ASSEMBLY_YR` (30 Myr) for a rocky body or a moon; a giant is done with its disk. Young systems' planets are 10 to 60 percent younger than the star; an old system's change is under 1 percent. The nine readers of `of_body` (heat, tidal heat, ice standing, ore state, surface age and composition, a giant's own heat) move with it: a paired census and an epoch (cloud). The 64 direct `star.age` reads, the stored moon birth age and the event record (GEN.2141) follow in the clock bundle.
