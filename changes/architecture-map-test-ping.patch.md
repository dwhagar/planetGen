**Headline:** The architecture map test no longer depends on no method being called `ping`.

### Changed
- **`test_architecture_map.py`**: `submit`'s `connection.ping()` is text only while no method of the package is called `ping`; the engine service added one (`cli/engine.py`), so the map now resolves it by name (kind 1, the rule the next test checks). The test accepts either, and still fails for a call resolved to a function of another name.

**Generation affects:**
- nothing (test only).
