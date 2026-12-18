**Headline:** A world that needs a powered frame for its gravity no longer reads Blue or Green for habitability.

### Fixed
- **GEN.2036: a high-gravity world could be rated Blue or Green while its equipment line asked for a powered frame.** The Pressure score read only the air pressure; the gear read gravity on its own. The Pressure domain is now the lower of the air-pressure score and a gravity score whose edges are the equipment's own limits (`protection_limits`): Blue up to 1.25 g, Green up to 1.5 g, Yellow up to 3 g, Red beyond, 0 at 30 g (new row `gravity_outer_g`). The Pressure row's reason names the gravity from 1.25 g, a species' failing-Pressure message says when the pull is the cause, and the habitability reference page lists the gravity edges. Earth (1 g) is unchanged. Registered as LF76. On the 12-09 Sun-like Abundant meter sample, Blue worlds fall from 20 to 7 and Green from 42 to 28.

generation-affects: derived
