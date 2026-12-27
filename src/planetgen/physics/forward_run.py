# planetgen/physics/forward_run.py

"""
One forward run for the update and the time-forward view (GEN.2169; engine item C6, pure part)
============================================================================================

`forward_run` moves a group of bodies about a host from `from_s` to `to_s` in `samples` equal pieces, each by the tier rule of `propagator` (the closed form for a quiet group, the secular rates, the
Wisdom-Holman map for a flagged one, the IAS15-class pass for an encounter or an outside perturber), and returns the `Path` of every body (`orbit_path`, the dense output the diagram's `path` orbit model and the
event finder read), the first event, and the integrator and grid of each piece, so the monthly update and the view's time control run the same code and a stored result names what made it.

An event (a contact or a Roche crossing, from the pass) ends the run at its time: the paths stop there and the event is returned with the ids of the two bodies and `preview` true. What the view shows
of a collision is preview only (Boss, 6:45 PM EST 12-21): the stored world changes only when the real update clock passes the event, and the update applies it through `collision_apply` (GEN.2136); the
`preview` flag is the view's mark that it must not. A run with no flagged group and no perturbers is the closed form: one `clockwork` piece of the whole span, nothing integrated.

Pure and deterministic: the same inputs give the same bits.
"""

import dataclasses

from planetgen.physics import orbit_path, propagator


class ForwardRunError(ValueError):
    """An input the run cannot take."""


@dataclasses.dataclass(frozen=True)
class MarkedEvent:
    """A contact or Roche crossing the run met: `kind`, `time_s` from the start of the run's clock, the ids of the two bodies, and `preview` (always true for a run the view asks for)."""

    kind: str
    time_s: float
    first: str
    second: str
    preview: bool = True


@dataclasses.dataclass(frozen=True)
class Run:
    """The answer: `paths` (id to `orbit_path.Path`, the perturbers included under their ids), the first `event` or `None`, `pieces` (one `(tier, integrator, grid_s, steps)` per piece moved) and `end_s`, the time the run reached."""

    paths: dict
    event: MarkedEvent | None
    pieces: tuple
    end_s: float


def forward_run(host_mass_kg, bodies, ids, from_s, to_s, samples=16, secular_time_s=None, rates=None, flagged=False, perturbers=(), perturber_ids=()):
    """
    The group `bodies` (`perturbed_pass.Body`, with `ids` the same length) moved from `from_s` to `to_s` in `samples` pieces; `perturbers` (with `perturber_ids`) are the outside bodies the pass carries.
    A quiet group (no `flagged`, no `perturbers`, no pair in the encounter radius, no `secular_time_s` reached) is moved in one closed-form piece whatever `samples` asks.
    """
    bodies, perturbers = tuple(bodies), tuple(perturbers)
    if len(ids) != len(bodies) or len(perturber_ids) != len(perturbers) or samples < 1 or not to_s > from_s:
        raise ForwardRunError("one id for each body and perturber, at least one piece, and a span forward")
    span = to_s - from_s
    pieces_wanted = samples if propagator.choose_tier(host_mass_kg, bodies, span, secular_time_s, flagged, perturbers) != propagator.TIER_CLOCKWORK else 1
    all_ids = tuple(ids) + tuple(perturber_ids)
    times, states = [from_s], [[(b.position_m, b.velocity_m_s)] for b in bodies + perturbers]
    current, now, pieces, event = bodies, from_s, [], None
    carried = perturbers
    for _ in range(pieces_wanted):
        piece = span / pieces_wanted
        answer = propagator.advance(host_mass_kg, current, piece, secular_time_s, rates, flagged, carried)
        pieces.append((answer.tier, answer.integrator, answer.grid_s, answer.steps))
        moved = answer.bodies
        n = len(current)
        current, carried = tuple(moved[:n]), tuple(moved[n:])
        now += answer.time_s
        times.append(now)
        for row, body in zip(states, tuple(current) + carried):
            row.append((body.position_m, body.velocity_m_s))
        if answer.event is not None:
            pair = (answer.event.first, answer.event.second)
            event = MarkedEvent(answer.event.kind, now, all_ids[pair[0]], all_ids[pair[1]])
            break
    paths = {identifier: orbit_path.from_states(times, [(s[0], s[1]) for s in row], answer.integrator, f"{pieces[-1][2]}") for identifier, row in zip(all_ids, states)}
    return Run(paths, event, tuple(pieces), now)
