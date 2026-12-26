# planetgen/physics/life_timeline.py

"""
The time to each stage of life on a world: five hard steps (GEN.750, docs/design/habitability/life-timeline-and-oxygen.md)
==========================================================================================================================

Nothing predicts when life takes each step, so the generator does what the statistics of rare events allow [R4642]: each
stage, in the order of `tuning.LIFE_MILESTONES`, is a step with an exponential waiting time whose mean (`tuning.LIFE_STEP_MEANS_GYR` times the
overall `tuning.LIFE_STEP_SCALE`) is set by hand and is often longer than the world is old. The waiting for a step starts when the one before
it is done, and for the first step the age its magma ocean has frozen after the world itself is whole (`start_gyr`: its `star_age.formation_delay_yr` plus `interior_heat.freeze_age_gyr`, GEN.2145, age fix E; `tuning.LIFE_START_AGE_GYR` for a body with no interior history). So a world has its own schedule, one age for
each stage, and it has reached every stage whose age is not past the age of its star. No Earth history is copied: Earth is a test point the
schedule can land near, not a preset.

Two things change a world's clock:

* **Temperature.** A step goes faster on a warm world and slower on a cold one by the Boltzmann factor of metabolic theory
  (`rate_factor`, activation energy `tuning.LIFE_ACTIVATION_ENERGY_EV`), kept inside `tuning.LIFE_RATE_FACTOR_RANGE`. Its pace
  ("fast", "normal", "slow") is a word for that factor.
* **Oxygen.** Complex cells need free oxygen, so the wait for them starts only when the air has some: at once if it already does, else when
  the world's oxygenic photosynthesis has built it (`biogenic_oxygen`). A world that never makes it is not closed: a share of such worlds
  (`tuning.LIFE_COMPLEXITY["anoxic_route_share"]`, GEN.2090) takes an anoxic route to complex cells (anaerobic eukaryotes, hydrogenosomes), starting
  at once and slower by `anoxic_route_slowdown`; the others never get there.

A request for a technological civilization (`INTELLIGENT_LIFE`) raises the odds of a timeline that finishes inside the world's age and forces none
(`raised_waits`; the draw is made on a stream of its own, so the run's stream moves by one draw however many tries it takes).
"""

import math

from planetgen import tuning
from planetgen.physics import constants
from planetgen.util import draw, request_odds

STEPS = len(tuning.LIFE_MILESTONES)
OXYGEN_STEP = tuning.LIFE_MILESTONES.index("complex_cells")
"""int: The step whose wait starts only when the air holds free oxygen."""


def rate_factor(temperature_k):
    """
    How much faster than at the reference temperature a step goes at `temperature_k` (the Boltzmann factor
    `exp(E / k (1 / T_ref - 1 / T))`), inside `tuning.LIFE_RATE_FACTOR_RANGE`; 1 for a world with no temperature.
    """
    if not temperature_k or temperature_k <= 0.0:
        return 1.0
    energy_j = tuning.LIFE_ACTIVATION_ENERGY_EV * constants.ELECTRON_VOLT_J
    exponent = energy_j / constants.BOLTZMANN * (1.0 / tuning.LIFE_REFERENCE_TEMPERATURE_K - 1.0 / temperature_k)
    low, high = tuning.LIFE_RATE_FACTOR_RANGE
    return min(max(math.exp(min(max(exponent, -50.0), 50.0)), low), high)


def pace_of(factor):
    """The word for a rate factor: `"fast"`, `"normal"` or `"slow"` (`tuning.LIFE_PACE_FAST_ABOVE`, `LIFE_PACE_SLOW_BELOW`)."""
    if factor > tuning.LIFE_PACE_FAST_ABOVE:
        return "fast"
    if factor < tuning.LIFE_PACE_SLOW_BELOW:
        return "slow"
    return "normal"


def unit_waits(stream=None):
    """Five waiting times of mean 1 (one exponential draw for each step), from `stream` (a `draw.Stream`) or the run's stream."""
    source = stream if stream is not None else draw
    return tuple(-math.log(1.0 - source.random()) for _ in range(STEPS))


def takes_anoxic_route(waits):
    """Whether a world that never has free oxygen still gets complex cells by the anoxic route (GEN.2090): a uniform number taken from the finer digits of its wait for the first producers
    (the draw the world already made, so no stream moves and an edit that keeps its waits keeps the answer) is under `tuning.LIFE_COMPLEXITY["anoxic_route_share"]`."""
    if len(waits) < 2:
        return False
    return math.modf(waits[1] * 1.0e9)[0] < tuning.LIFE_COMPLEXITY["anoxic_route_share"]


def takes_other_plan(ages):
    """Whether a world's life reaches sentience in a body plan other than the large active animal (GEN.2091: a cephalopod, a colony, a flock): a uniform
    number taken from the finer digits of its first age (the draw the world already made, so an edit that keeps its schedule keeps the answer) is under
    `tuning.LIFE_COMPLEXITY["other_plan_share"]`."""
    if not ages or ages[0] is None:
        return False
    return math.modf(ages[0] * 1.0e9)[0] < tuning.LIFE_COMPLEXITY["other_plan_share"]


def start_gyr(formation_delay_yr=0.0, freeze_age_gyr=None):
    """The age, Gyr, on the star's clock at which the wait for the first step starts (GEN.2145, age fix E): when the body is whole (`formation_delay_yr`, `star_age.formation_delay_yr`, after the star's birth) and its magma ocean has frozen
    (`freeze_age_gyr`, `interior_heat.freeze_age_gyr`, counted from the body's formation; Boss chose it with no cap, 2026-12-26: a small body's one-box mantle stays above its heat pipe for gigayears and its life clock waits that long). A body
    with no interior history (`None`: a giant, an icy body) takes `tuning.LIFE_START_AGE_GYR`."""
    settle = tuning.LIFE_START_AGE_GYR if freeze_age_gyr is None else freeze_age_gyr
    return formation_delay_yr / 1.0e9 + settle


def schedule(waits, factor, oxygen_delay_gyr=0.0, oxygen_at_start=False, start=None):
    """
    The age, Gyr, at which a world reaches each stage of `tuning.LIFE_MILESTONES`, from its `unit_waits` and its temperature `factor`
    (`rate_factor`). The wait for complex cells starts when the air holds free oxygen: at once if `oxygen_at_start` (an abiotic oxygen
    air), else `oxygen_delay_gyr` after photosynthesis (`biogenic_oxygen.Profile.delay_gyr`; `None` if the world never makes enough), in
    which case the stages from complex cells on are `None` (never reached) unless the world takes the anoxic route (`takes_anoxic_route`): then the wait for
    complex cells starts at once and is `tuning.LIFE_COMPLEXITY["anoxic_route_slowdown"]` times longer. Each age is later than the one before it.
    """
    ages = []
    now = tuning.LIFE_START_AGE_GYR if start is None else start
    slow = 1.0
    for step, (wait, mean) in enumerate(zip(waits, tuning.LIFE_STEP_MEANS_GYR)):
        if step == OXYGEN_STEP and not oxygen_at_start:
            if oxygen_delay_gyr is None:
                if not takes_anoxic_route(waits):
                    ages.extend([None] * (STEPS - step))
                    break
                slow = tuning.LIFE_COMPLEXITY["anoxic_route_slowdown"]
            else:
                now = max(now, ages[-1] + oxygen_delay_gyr)
        now += wait * mean * tuning.LIFE_STEP_SCALE * slow / factor
        slow = 1.0
        ages.append(now)
    return tuple(ages)


def raised_waits(age_gyr, factor, oxygen_delay_gyr=0.0, oxygen_at_start=False, tries=None, start=None):
    """
    The waiting times of a world under a request for a technological civilization (`INTELLIGENT_LIFE`, GEN.1130): timelines are drawn
    from one stream, and one that reaches the last stage inside `age_gyr` is kept, any other one time in `tuning.REQUEST_ODDS`
    (`util.request_odds.keeps`), else another is drawn, up to `tries` (`tuning.REQUEST_MAX_TIMELINE_TRIES`); the last stands, so the
    world may never get there (it never makes the oxygen, or only after the age is gone). The stream is seeded by a single draw of the
    run's, so the run moves by one draw whatever the outcome.
    """
    seed = draw.random()
    stream = draw.Stream(f"life-timeline-request:{seed!r}")
    for _ in range(tries if tries is not None else tuning.REQUEST_MAX_TIMELINE_TRIES):
        waits = unit_waits(stream)
        last = schedule(waits, factor, oxygen_delay_gyr, oxygen_at_start, start)[-1]
        if request_odds.keeps(last is not None and last <= age_gyr, stream):
            break
    return waits
