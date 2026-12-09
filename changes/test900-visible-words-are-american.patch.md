**Headline:** Seven words a visitor reads are now spelled the American way, among them the tooltip of the theme switch ("Color theme"), the "Color" row of the System Map's info panel and the "Neighborhood" stop of the Galaxy Map's zoom ruler.

### Fixed
- TEST.900, the visible words: the tooltip of the theme switch says "Color theme" (`theme.js`); the row "Colour" of the System Map's info panel is "Color" (`systemmap.js`); the stop "Neighbourhood" of the Galaxy Map's zoom ruler is "Neighborhood" (`maplogruler.js`); the label of the Galaxy Map's step buttons and the sentence about them in the description a screen reader is given say "neighboring region" (`web/maps/galaxymap3d.py`); and the descriptions of the settings "Workers for long jobs" and "Sky limit built by charting" say "neighborhood" (`util/settings.py`, and with it `config.schema.json` and `docs/reference/config.md`, which are written from it).
- Nothing else changes. The spelling check could not see these seven: it does not read the page scripts, it knows a word with a few endings only, and it skips text in quotation marks, which in a page held in a Python string is every attribute value. It is widened in a later change of TEST.900, and the names in the code that are spelled the British way (the key of that stop of the zoom ruler among them) are renamed in a change of their own.

generation-affects: none
generation-output: unchanged
