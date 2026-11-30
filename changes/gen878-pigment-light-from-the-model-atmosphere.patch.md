**Headline:** A class that eats starlight now reads its pigment's band of the star's real spectrum, so Chlorophyll under a red dwarf loses the visible light the star's own atmosphere absorbs.

### Changed
- The light a life class eats is its pigment's band of the star's photons over the Sun's, read from the model-atmosphere library (`life_classes.star_band_share`, built on `stellar_spectra.spectrum`) in place of a blackbody, with the star's own surface gravity (`star_logg`, from its mass and radius). The blackbody fed a 3,000 K star's visible band 2.7 times too much light (5.7 times at 2,600 K), because the TiO and VO bands of a cool star take the visible light. Where the library's dataset is missing, or the star lies outside 2,300 to 50,000 K, the blackbody takes its place on both sides of the ratio (a run that disregards missing data records it). The same ratio sets the class energy term, the net primary production, the light gate of the class rules and the retinal supplement.
- Under a red dwarf the far-red and near-infrared pigments (classes 1c and 2) now score above Chlorophyll (class 1a), which is what the pigment classes were built to show.

generation-affects: fill
generation-output: changed
