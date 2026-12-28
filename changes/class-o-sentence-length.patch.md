**Headline:** The molten world's class page sentence is two sentences, so it keeps the plain-words length limit.

### Changed
- **`physics/data/planet_classes.json`**: the Class O sentence ("A molten world: its surface is an ocean of liquid rock, over half of it melted, under no air or an air of rock vapor and the gases the melt gave up.") was 31 words against the limit of 30 (UX.252); the same words now read as two sentences. `test_plain_words` was red on main for it.

**Generation affects:**
- nothing (class page text only; no stored value changes).
