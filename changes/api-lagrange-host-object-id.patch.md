**Headline:** A planet at a giant's L4 or L5 names its giant by object ID in the API, not by row number.

### Changed
- **`api/ids.py`**: `lagrange_host_id` is a planet key in `KEY_KINDS`, so `/api/systems/<id>` answers `planets[].lagrange_host_id` with the giant's printed object ID (API.40: no row number where an ID belongs). `test_api_link_ids` was red on main for it.

**Generation affects:**
- nothing (API answer only; nothing stored changes).
