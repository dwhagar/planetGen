**Headline:** A belt of collisional rubble keeps the time of its collision in the database.

### Added
- `asteroid_belts.event_age_yr` (migration 0293, schema v293): the time of the collision behind a belt of collisional debris, years since the system formed. A belt read back from the database settles its rubble over the time since its collision, the same as when it was made. A belt of any other cause, and a belt made before v293, has NULL and keeps what it has; nothing is backfilled.
