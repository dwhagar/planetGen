**Headline:** The event record has its table: five new kinds, a time on the body-age clock and the forecast of a fuse.

### Added
- Schema v292 (migration 0292, GEN.2141): `orbital_events` takes the kinds `impact`, `instability`, `flyby`, `hop` and `secular_peak`, the event's time on the body-age clock (`event_age_yr`) and the forecast of an event stored before it happens (`forecast_basis`, `forecast_horizon_yr`, `forecast_integrator`, `forecast_grid`), with an index on the age; `orbital_event_bodies.fate` takes `ejected`. No row changes; the writers of the new kinds follow in the clock and impact bundles.
