# planetgen/physics/air_integrator.py

"""
The integrator of an epoch-stepped air (GEN.2240, slice E4; design: docs/design/composition/epoch-stepped-air.md, section 5)
===============================================================================================================================

Steps an `air_state.AirState` through a series of ages under a list of **laws**. A law is a function `(state, years) -> Flux` (`air_fluxes`, `air_nitrogen`, or the caller's own): the change one law makes to the state over `years`
at the state it is given. The step is **backward Euler**, `x' = x + sum of the laws' terms at x'`, solved by a damped Newton iteration on the reservoirs the laws touch with a finite-difference Jacobian: the implicit step keeps every
reservoir at or above nothing and cannot overshoot on a short lifetime, as the design asks. Every law's terms balance on the ledger, so every element and the reducing equivalents are the same after a step as before it; `run` checks
that at every step and halves a step that does not converge, goes below zero or moves a reservoir by more than `MAX_RELATIVE_CHANGE`, never forcing it. A step that is under a tenth of that change is lengthened.

The integrator draws no random number: a state, a list of laws and a list of ages give the same history whenever they are run. **Events** (a flood basalt, a large impact, a snowball onset) are `(age_gyr, Flux)` pulses applied
when the step reaches their age, the step cut there. **Fast species** (radicals, vapor at saturation, methane under oxygen) are not integrated: a `settle` function `(state) -> state` the caller gives is applied after each step and
holds them at the balance of their sources and sinks. Nothing reads this module yet, so the stored output of a run is the one it was.
"""

import math
import time
from dataclasses import dataclass

import numpy

from planetgen.physics import air_state
from planetgen.physics.air_state import AirState, LedgerError

MAX_RELATIVE_CHANGE = 0.05
"""float: The most any reservoir holding over `SIGNIFICANT_SHARE` of its element may change in one step before the step is halved (the adaptive rule of the design's section 5: a step is cut when the largest relative change of a carried reservoir passes a tolerance). (a numerical setting of the steps, defined by the integration)"""
SIGNIFICANT_SHARE = 1.0e-6
"""float: A reservoir smaller than this share of the largest reservoir of the state does not set the step. (a numerical setting of the steps, defined by the integration)"""
NEWTON_TOLERANCE = 1.0e-10
"""float: The relative size of the last Newton correction under which a step has converged. (a numerical setting, defined by double precision and the finite-difference Jacobian)"""
MAX_NEWTON = 40
"""int: The most Newton iterations of one step before it is halved. (a numerical setting, defined by the Newton solve)"""
MIN_STEP_YR = 1.0
"""float: The shortest step, years; a step that must be shorter than this to converge raises `StepError`. (a numerical setting of the steps, defined by the integration)"""
JACOBIAN_EPSILON = 1.0e-6
"""float: The relative size of the finite-difference step of the Jacobian. (a numerical setting, defined by the Newton solve and double precision)"""
GROWTH = 2.0
"""float: The factor a step grows by once its largest change is under a tenth of `MAX_RELATIVE_CHANGE`. (a numerical setting of the steps, defined by the integration)"""


class StepError(LedgerError):
    """A step that cannot converge, or keep a reservoir at or above nothing, at the shortest step allowed."""


@dataclass(frozen=True)
class Record:
    """One recorded age of a run: the age, Gyr, the state after the step that ended there, the step's years and the Newton iterations it took."""

    age_gyr: float
    state: AirState
    years: float
    iterations: int


class _Iterate(AirState):
    """The state of a Newton iterate: `get` is the iterate (what a law's rate reads), `held` is the state at the start of the step (what a law may take from)."""

    def __init__(self, moles, start):
        super().__init__(moles, start.age_gyr)
        self.start = start

    def held(self, place, species):
        return self.start.get(place, species)


def _total(state, laws, years):
    delta = {}
    for law in laws:
        for term in law(state, years).terms:
            key = (term.place, term.species)
            delta[key] = delta.get(key, 0.0) + term.moles
    return delta


def _with(state, keys, values):
    out = _Iterate(dict(state.moles), getattr(state, "start", state))
    for key, value in zip(keys, values):
        out.moles[key] = float(value)
    return out


def step(state, laws, years):
    """
    One backward Euler step of `years` under `laws`: `(new state, Newton iterations)`.

    Raises:
        StepError: no convergence in `MAX_NEWTON` iterations, or the solution leaves a reservoir below zero.
    """
    keys = sorted({(t.place, t.species) for law in laws for t in law(state, years).terms})
    if not keys:
        return state.copy(), 0
    x0 = numpy.array([state.get(*key) for key in keys])
    scale = numpy.maximum(numpy.abs(x0), max(float(numpy.max(numpy.abs(x0))) * 1.0e-9, 1.0e-300))

    def residual(x):
        delta = _total(_with(state, keys, x), laws, years)
        return x - x0 - numpy.array([delta.get(key, 0.0) for key in keys])

    x = x0 + numpy.array([_total(state, laws, years).get(key, 0.0) for key in keys])
    x = numpy.where([key[0] == air_state.DELIVERED for key in keys], x, numpy.maximum(x, 0.0))
    for iteration in range(1, MAX_NEWTON + 1):
        f = residual(x)
        jacobian = numpy.empty((len(keys), len(keys)))
        for j in range(len(keys)):
            h = JACOBIAN_EPSILON * max(abs(x[j]), scale[j])
            bumped = x.copy()
            bumped[j] += h
            jacobian[:, j] = (residual(bumped) - f) / h
        try:
            correction = numpy.linalg.solve(jacobian, -f)
        except numpy.linalg.LinAlgError as error:
            raise StepError(f"the Jacobian of the step is singular: {error}") from error
        damping = 1.0
        while damping > 1.0e-6:
            trial = x + damping * correction
            if all(value >= -1.0e-12 * s or key[0] == air_state.DELIVERED for value, s, key in zip(trial, scale, keys)):
                break
            damping *= 0.5
        x = numpy.where([key[0] == air_state.DELIVERED for key in keys], x + damping * correction, numpy.maximum(x + damping * correction, 0.0))
        if float(numpy.max(numpy.abs(damping * correction) / scale)) < NEWTON_TOLERANCE:
            return AirState(dict(_with(state, keys, x).moles), state.age_gyr), iteration
    raise StepError(f"the step of {years:.6g} yr did not converge in {MAX_NEWTON} iterations")


def _largest_change(before, after):
    biggest = max((abs(v) for k, v in before.moles.items() if k[0] != air_state.DELIVERED), default=0.0)
    floor = SIGNIFICANT_SHARE * biggest
    worst = 0.0
    for key in set(before.moles) | set(after.moles):
        if key[0] == air_state.DELIVERED:
            continue
        old, new = before.get(*key), after.get(*key)
        if max(old, new) > floor:
            worst = max(worst, abs(new - old) / max(old, new))
    return worst


def _magnitudes(state):
    """The sum of the absolute atoms of each element over all places: the size a conservation error is measured against (the totals themselves are near zero when everything came from `DELIVERED`)."""
    total = {}
    for (_, species), value in state.moles.items():
        for symbol, count in air_state.atoms(species).items():
            total[symbol] = total.get(symbol, 0.0) + abs(count * value)
    return total


def _conserved(before, after, tolerance=air_state.BALANCE_TOLERANCE):
    a, b = before.elements(), after.elements()
    size_a, size_b = _magnitudes(before), _magnitudes(after)
    for symbol in set(a) | set(b):
        if abs(b.get(symbol, 0.0) - a.get(symbol, 0.0)) > tolerance * max(size_a.get(symbol, 0.0), size_b.get(symbol, 0.0), 1.0):
            return False
    size = max(math.fsum(abs(v * air_state.reducing_equivalents(k[1])) for k, v in state.moles.items()) for state in (before, after))
    return abs(after.electrons() - before.electrons()) <= tolerance * max(size, 1.0)


def run(state, laws, ages_gyr, events=(), settle=None, first_step_yr=None):
    """
    The history of `state` over `ages_gyr` (increasing, the first the age the state is at) under `laws`: a list of `Record`, one per recorded age.

    Between two recorded ages the integrator takes as many steps as the adaptive rule needs; `events` are `(age_gyr, Flux)` pulses applied when a step reaches that age; `settle` holds the fast species after each step.
    The run is deterministic.

    Raises:
        StepError: a step that cannot be made at `MIN_STEP_YR`.
        LedgerError: a step that does not conserve the elements or the reducing equivalents (a law that does not balance).
    """
    pending = sorted(events, key=lambda event: event[0])
    now = ages_gyr[0]
    records = [Record(now, state.copy(), 0.0, 0)]
    current = state.copy()
    for target in ages_gyr[1:]:
        years_left = (target - now) * 1.0e9
        trial = min(first_step_yr or years_left, years_left)
        while years_left > 1.0e-3:
            years = min(trial, years_left)
            cut = [event for event in pending if now < event[0] <= now + years / 1.0e9]
            if cut:
                years = cut[0][0] * 1.0e9 - now * 1.0e9
            current.age_gyr = now
            try:
                after, iterations = step(current, laws, years)
            except StepError:
                if years <= MIN_STEP_YR:
                    raise
                trial = years / 2.0
                continue
            change = _largest_change(current, after)
            if change > MAX_RELATIVE_CHANGE and years > MIN_STEP_YR:
                trial = years / 2.0
                continue
            if not _conserved(current, after):
                raise LedgerError("a step did not conserve the elements or the reducing equivalents: a law of the step does not balance")
            if settle is not None:
                after = settle(after)
            now += years / 1.0e9
            years_left -= years
            if cut:
                after = air_state.apply(after, cut[0][1])
                pending.remove(cut[0])
            current = after
            current.age_gyr = now
            if change < MAX_RELATIVE_CHANGE / 10.0:
                trial = years * GROWTH
        now = target
        records.append(Record(target, current.copy(), (target - records[-1].age_gyr) * 1.0e9, 0))
    return records


def timed(state, laws, ages_gyr, **options):
    """`(records, seconds)` of a `run`: the cost the design's section 9 puts a ceiling on."""
    start = time.perf_counter()
    records = run(state, laws, ages_gyr, **options)
    return records, time.perf_counter() - start
