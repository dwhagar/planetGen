**Headline:** A test process that finds no shared test galaxy now says which part of its key differs from the dump that was built.

### Changed
- **The shards of the full suite (12-25) still found no shared test galaxy and timed out rebuilding it, and nothing said why.** The key of the dump is now made of named parts, each dump keeps them beside it (`rich-<key>.parts.json`), and a process that finds none prints which parts differ (package, support files, datasets with the files that differ, settings, versions) to stderr.

**Generation affects:**
- nothing (test support only).
