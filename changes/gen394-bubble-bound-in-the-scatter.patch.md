**Headline:** The scatter's density bound now covers the superbubbles' shells for a shape that carries a bubble handle; no stored galaxy carries one yet, so nothing generated changes.

### Added

- GEN.394: `BubbleField.region_bounds` gives each region of the scatter (a band of a shell, a group of bands) a certified bound on the young factor: the shell's peak to the power of the most bubbles that can hold one point of the region at once (at most the bubbles that reach it, and at most one more than the most bubbles any one of them touches), 1 where no bubble reaches. `object_first.extent_majorants`, which every bound of the stars and of the phenomena pass goes through, adds the young stars' own bound times that factor less one, so `bright_stars._spots`' check (true density never above the bound) holds with the bubbles in the density; a shape with no handle is bounded exactly as before. On a Milky Way sized galaxy the bound is within 10 percent of the old one on every band of the shells measured (1.00 to 1.10) and costs 0.01 to 0.3 s a shell. The phenomena pass's thinning by position follows with GEN.395.

generation-output: unchanged
