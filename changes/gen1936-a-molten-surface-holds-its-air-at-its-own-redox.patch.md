**Headline:** A world whose surface rock is molten no longer stores an air that is nine tenths oxygen: the melt holds the air's oxygen at the planet's own redox.

### Fixed
- **The crust's oxygen rule was held over surfaces that have no crust** (GEN.1936, Boss's choice of 5:12 PM EST 2026-12-01, "Use the melt's own chemistry"). A Venus-like or Mars-like air has its oxygen held by the crust's magnetite and hematite, 9.1 to 10.8 orders of magnitude above the iron-wuestite buffer (registry row AM100, read at Venus's 735 K). The rule was applied at any temperature the gas is solved at, up to 5,000 K. From about 2,000 K that level asks for more oxygen than the whole pressure of the air, the solve was held at nine tenths of the pressure, and the body stored an air that was 90 percent oxygen, at up to ten times the pressure its other gases make.
- A crust's buffer needs a crust. Under the rock's solidus at the surface (1,393 K, the mantle's melting curves of `tidal_heating`) the crust holds the air as before, to the last bit. From the liquidus (1,843 K) the surface is melt and the air is held at the body's own redox. Between the two the held level goes from the one to the other with the melt share, so nothing jumps where a surface starts to melt (`mixture_evolved.held_diw`).
- On the 17 Venus-like airs that 40 test seeds draw at 2,500 K under 5,000 bar the oxygen falls from 90 percent on every one to between 4 parts in 100,000 and 0.6 percent, and the air is carbon dioxide. At 1,400 K nothing moves.
- CENSUS LINE TO COME
- Of 60 hot planets built for the review (1, 3 and 6 Earth masses at 0.03 to 0.2 au of an M2, K5, G2 and F5 star) three change, all cooler and thinner: a 3 Earth-mass world at 0.03 au of the red dwarf goes from 3,557 K under 4,807 bar of an air that was 76 percent oxygen to 2,316 K under 963 bar of steam and carbon dioxide. Three others stay oxygen airs at 4,500 to 5,800 K: there even the planet's own redox, read past the 3,000 K its law is fitted to, asks for more oxygen than the air's pressure. Two of them stand at the star's limit of GEN.1957, and all three are on the hot branch that GEN.1964 is to remove (the published models of such airs put the ground at 1,200 to 2,000 K, where the oxygen is under 1 percent).

Reuse: `tidal_rheology.melt_fraction` with `tidal_heating.solidus_k` and `liquidus_k` (the mantle's melting curves); the hold itself is the one `mixture_rocky.cool` already takes (`held_diw`).

generation-affects: fill
generation-output: changed
