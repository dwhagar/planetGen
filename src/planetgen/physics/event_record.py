# planetgen/physics/event_record.py

"""
One event record with a time: kinds, bodies, outcome numbers and a forecast basis (GEN.2141, the pure half)
==============================================================================================================

Every event the generator makes or predicts (an impact, an instability, a flyby, a hop through a wide pair's L1 gate, a secular peak, and the kinds `db/orbital_events.py` already writes: collision,
merger, split, ejection, capture, unbind, warning) is one `EventRecord`: its `kind`, a `time_yr` on the body-age clock (years since the system formed, GEN.2142), the bodies that went into it and
came out of it, the outcome's numbers by name, and the seed its draws were taken with, so the same record can be replayed.

An event the generator only predicts (a *fuse*: the stored future time of an unstable pair, GEN.2152) carries a `Forecast`: its `basis` is `integrated` (a deterministic integration from the stored state
to the stated `horizon_yr` with the named `integrator` and `grid`; the stored time is a cache of that integration and is replaced as the clock nears the horizon) or `law` (a time drawn from a
seeded law, `seed_string`, for a pair no integration can follow that far, with the `horizon_yr` of predictability, `physics/collision_screen.predictability_horizon_yr`, past which no integration is trusted).

This module is the schema and its loader and checks, with no writer. The table is `orbital_events` of schema v292 (migration 0292): `db/orbital_events.EVENT_KINDS` is `KINDS` and the table's
`chk_orbital_events_kind` lists them, and the table holds `to_columns`' time and forecast columns. The first writers are GEN.2143, GEN.2147, GEN.2151, GEN.2152 and GEN.2153. `to_columns` names the
columns in the units of the table (years on the body-age clock, kilometres, seconds, kilograms), so a writer is a mapping and not a design.
"""

import dataclasses
import math

from planetgen.physics import perturbed_pass

STORED_KINDS = ("collision", "merger", "split", "ejection", "capture", "unbind", "warning")
"""tuple: The kinds `orbital_events` accepts today (`db/orbital_events.EVENT_KINDS`)."""
NEW_KINDS = ("impact", "instability", "flyby", "hop", "secular_peak")
"""tuple: The kinds this record adds (GEN.2141, orbit item C5)."""
KINDS = STORED_KINDS + NEW_KINDS
"""tuple: Every kind of event."""
FORECAST_BASES = ("integrated", "law")
"""tuple: How a predicted event's time was found."""
INTEGRATORS = (perturbed_pass.INTEGRATOR, "kepler", "wisdom_holman", "secular")
"""tuple: The integrators a forecast may name: the encounter pass (GEN.343), the closed-form clockwork, the symplectic map of the engine and the secular rates."""
ROLES = ("participant", "product")
FATES = ("destroyed", "survived", "absorbed", "created", "ejected")
"""tuple: What became of a body in an event."""
PREDICTED_KINDS = ("impact", "instability", "flyby", "hop", "secular_peak", "collision", "merger", "ejection")
"""tuple: The kinds that may be held as a fuse before they happen."""


class EventRecordError(ValueError):
    """A record that is refused."""


@dataclasses.dataclass(frozen=True)
class EventBody:
    """A body of an event: its object `uid` (printed form), whether it went in (`participant`) or came out (`product`), and its `fate`."""

    uid: str
    role: str
    fate: str


@dataclasses.dataclass(frozen=True)
class Forecast:
    """How a predicted event's time was found: `basis`, the `horizon_yr` it holds to, the `integrator` and its `grid` (the tolerance or the step it ran at, as text) for an integrated basis."""

    basis: str
    horizon_yr: float
    integrator: str | None = None
    grid: str | None = None


@dataclasses.dataclass(frozen=True)
class EventRecord:
    """One event: `kind`, `time_yr` on the body-age clock, `bodies`, `numbers` (outcome numbers by name), `seed_string`, and a `forecast` for a fuse (`None` for an event that has happened)."""

    kind: str
    time_yr: float
    bodies: tuple
    numbers: tuple = ()
    seed_string: str = ""
    forecast: Forecast | None = None

    def number(self, name):
        """The outcome number `name`."""
        return dict(self.numbers)[name]


def make(kind, time_yr, bodies, numbers=None, seed_string="", forecast=None):
    """A checked `EventRecord`; `numbers` is a mapping and is held sorted by name so two equal records are equal."""
    record = EventRecord(kind, float(time_yr), tuple(bodies), tuple(sorted((numbers or {}).items())), seed_string, forecast)
    check(record)
    return record


def check(record):
    """Refuses a record that does not hold together (the loader's checks)."""
    if record.kind not in KINDS:
        raise EventRecordError(f"the kind is one of {KINDS}, got {record.kind!r}")
    if not math.isfinite(record.time_yr) or record.time_yr < 0.0:
        raise EventRecordError("the time is on the body-age clock: finite and not before the system formed")
    if not record.bodies:
        raise EventRecordError("an event has at least one body")
    for body in record.bodies:
        if body.role not in ROLES or body.fate not in FATES or not body.uid:
            raise EventRecordError(f"a body has a uid, a role of {ROLES} and a fate of {FATES}, got {body!r}")
    for name, value in record.numbers:
        if not isinstance(value, (int, float)) or not math.isfinite(value):
            raise EventRecordError(f"the number {name!r} must be finite")
    forecast = record.forecast
    if forecast is None:
        return
    if record.kind not in PREDICTED_KINDS:
        raise EventRecordError(f"a {record.kind!r} is not held as a fuse")
    if forecast.basis not in FORECAST_BASES:
        raise EventRecordError(f"the forecast basis is one of {FORECAST_BASES}, got {forecast.basis!r}")
    if not math.isfinite(forecast.horizon_yr) or forecast.horizon_yr < 0.0:
        raise EventRecordError("the horizon is finite and not negative")
    if forecast.basis == "integrated":
        if forecast.integrator not in INTEGRATORS or not forecast.grid:
            raise EventRecordError(f"an integrated forecast names its integrator ({INTEGRATORS}) and its grid")
        if record.time_yr > forecast.horizon_yr:
            raise EventRecordError("an integrated event lies inside the horizon the integration reached")
    elif not record.seed_string:
        raise EventRecordError("a law forecast carries the seed its time was drawn with")


def to_columns(record):
    """The columns of the table this record will fill, as `{column: value}` (the writer's mapping, GEN.2143 and after)."""
    columns = {"kind": record.kind, "event_age_yr": record.time_yr, "seed_string": record.seed_string,
               "forecast_basis": record.forecast.basis if record.forecast else None,
               "forecast_horizon_yr": record.forecast.horizon_yr if record.forecast else None,
               "forecast_integrator": record.forecast.integrator if record.forecast else None,
               "forecast_grid": record.forecast.grid if record.forecast else None}
    columns.update(dict(record.numbers))
    return columns
