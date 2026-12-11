**Headline:** No starlit ground is stored hotter than the star that lights it.

### Fixed
- **A thick air could store its ground hotter than its star** (GEN.1957, bug). The greenhouse table lays all the starlight an air absorbs at the ground, and above the table's top pressure (1,000 bar) the deep-air rise carries the ground up the air's adiabat (registry row IR16). Nothing held the result under the temperature of the star that sends the light, which nothing that only absorbs and emits can pass (the second law of thermodynamics). In the review's census of 120 systems one body of 1,892 stood over it: a world of 3.7 Earth masses at 0.036 au of a 3,600 K red dwarf, under 18,400 bar of the oxygen its lost water left, stored 3,866 K.
- The solver's balance is `sigma T^4 = (A + F)(1 + G)`: the starlight absorbed A and the body's own heat F under the greenhouse factor G. The starlight's part `A (1 + G)` is now held at `sigma T_star^4`, and the own heat's part keeps the whole blanket, so a surface that asks for `T_asked` is stored at most at `T^4 = T_star^4 + F / (A + F) * T_asked^4` (`surface_air.star_limit_k`, registry row CC19). A body with much heat of its own can still stand hotter than its star, by what its own heat gives.
- The star is the hottest that lights the body: the host, each star of a close pair the host stands for, and each companion (`surface_air.hottest_star_k`). A body no star lights has no limit.
- A body held at the limit is not an error, as one at the ionization ceiling is: the normal log names it once ("Star's limit: ..."), with its mass, its distance, what its air asked for and the air. Its stored greenhouse factor is the one that gives the stored temperature back.
- Census of 200 systems (seeds 7000 to 7199): 194 identical, one body in system 7112 changes, a ground of 5,775 K round a 3,600 K star held at 3,600 K, with its bands and swing following; no class changes.
- How deep starlight reaches in a thick air, and so where the deep-air rise starts, is its own item (GEN.1964; Boss's choice of 8:33 PM EST 2026-12-01, "Star's limit now, light depth next").

Reuse: `radiation_field.sources_of` (the sources the starlight is already summed over), the held-temperature bookkeeping of `air_final.make` (`capped`, written for the ionization ceiling), `log.normal`.

generation-affects: fill
generation-output: changed
