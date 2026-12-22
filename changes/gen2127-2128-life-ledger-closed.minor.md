**Headline:** The life ledger now closes its loops: every reaction product has an eater and every input a maker, or the loop is named open on purpose.

### Added
- Seven reactions in `life_ledger.json` (GEN.2128): fermentation to acetate and to hydrogen, acetate eaten with sulfate and with oxygen, ammonium to nitrite, elemental sulfur burned, and perchlorate reduced to chlorite. Each balances every element and the charge and carries its tier and tweak.
- Closing tables in the same file: `aliases` (ammonia with ammonium, hydrogen sulfide with bisulfide, carbon dioxide with bicarbonate), `abiotic_supplies` (hydrogen, ferrous iron, carbon monoxide, acetylene, perchlorate and the acid, each naming its supply), `abiotic_reactions` (nitrous oxide photolysis, sulfur dioxide in a cloud with no oxygen, chloride made into perchlorate) and `open_by_design` (ferric iron).
- `life_air.species_graph()` and `life_air.orphans()` (GEN.2127): who makes and who eats every species, and the report of products nobody eats and inputs nobody makes. `tests/test_life_ledger_cycles.py` holds the graph closed, keeps the open loops honest, and shows the orphans the audit found before the tables.

### Changed
- The loader refuses an alias that is not one proton or one hydroxide apart, an abiotic supply that is neither a supply of `life_supply.py` nor a ledger number, and an abiotic reaction that does not balance.
- No world's output changes: the air still reads the class rows, not the new reactions.
