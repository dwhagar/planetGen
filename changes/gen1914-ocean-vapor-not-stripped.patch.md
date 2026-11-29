**Headline:** A world with an ocean under a steam-and-hydrogen air no longer loses the whole air to the escape pass and is stored dry: the vapor over a standing ocean stays, the hydrogen and nitrogen still go.

### Fixed
- **Seeded key 146 ended airless with the ocean flag on and its 6.5e22 kg of water unbooked (GEN.1914).** The escape pass compared the loss of every gas, water included, to the column that stands, so on a 0.44 Earth-mass body at 385 K around a K star with a strong XUV the steam of the air was stripped with the hydrogen, the air came out airless at 276 K, and the hydrosphere stored the body dry with its surface water in no reservoir. The vapor over a standing ocean is now left to the ocean that resupplies it (`mixture_escape.apply`): the water the ocean loses to space is the ledger `runaway_history` and `hydrosphere.draw_surface_water` keep before the air is made, so it is not counted twice. The gases nothing resupplies are filtered as before.

generation-affects: fill
