**Headline:** One forward run for the orbit update and the time-forward view, built as a pure library.

### Added
- `physics/forward_run.py` (GEN.2169): moves a group of bodies forward through the tier rule (closed form, Wisdom-Holman, IAS15), returns one path per body and the first contact or Roche event marked as a preview.
- `propagator.Answer` now carries the event that ended an IAS15 span.

### Fixed
- The IAS15 step no longer stalls when two close planets far from the origin hit the rounding floor of their positions: a shortened step that does not cut the error is not shortened again.
