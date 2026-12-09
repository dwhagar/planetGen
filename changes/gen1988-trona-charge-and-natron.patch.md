**Headline:** Trona is charge-balanced, and a brine of thin air dries as natron, thermonatrite or natrite, not as trona.

### Fixed
- GEN.1988 (bug): `evaporite_sequence.allocate` took trona (Na3H(CO3)2.2H2O) as three sodium to two carbonates, a formula with four negative charges against three positive; a carbonate and a bicarbonate stand to three sodium, 1.5 carbonates in charge (as a nahcolite is one sodium to half a carbonate), so the step took too much carbonate and left sodium unplaced. `sodium_carbonate_row` named trona below 305.65 K whatever the air and a carbonate hydrate above it, which no source supports and which left the module text, EV6 ("natron below, thermonatrite between, natrite above") and the code in three different states. Trona now holds from `TRONA_MIN_PCO2_PA` (1 Pa, the trona and thermonatrite boundary of Eugster 1966 and Monnin and Schott 1984, 10 to 20 ppm of 1 bar, as Liu and Fleet 2009 quote them, registry row EV12) up to the nahcolite boundary; below it the sodium carbonate dries as natron below 305.65 K, thermonatrite below 382.15 K and natrite above.

generation-affects: fill
generation-output: changed
