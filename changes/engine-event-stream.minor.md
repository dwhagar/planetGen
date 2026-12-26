**Headline:** The job engine now writes a live event stream that a page can follow without missing anything after a reconnect.

### Added
- **The engine's event stream (OPS.436).** A capped Redis stream says what the engine does as it does it (supervisor acts, failing duties, every run log line, each finished unit), and `GET /api/admin/work/events` serves it as Server-Sent Events with replay after `Last-Event-ID`, a snapshot for a fresh page, a resync after a hole and a `down` event with a polling interval when Redis does not answer.

### Changed
- The Generate page's job stream and the new one write their events through one function (`util/sse.py`).
