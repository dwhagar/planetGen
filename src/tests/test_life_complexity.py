# src/tests/test_life_complexity.py

"""The complexity index and the animal grades: the routes to sentience (GEN.2091)."""

from planetgen import tuning
from planetgen.physics import life_classes, life_complexity, life_timeline


def test_the_other_body_plan_route_gives_a_civilization_at_grade_two_and_a_lower_index():
    """GEN.2091: a small mobile animal (A2) with an index of `other_plan_index` is sentient on a world that took the route, and not on one that did not."""
    thresholds = tuning.LIFE_COMPLEXITY
    index = thresholds["other_plan_index"] * 2.0
    assert index < thresholds["thresholds"]["A3"]
    row = life_classes.BY_ID["1a"]
    npp = index / life_complexity.oxidant_yield(row, 21.0) / life_timeline.rate_factor(288.0)
    other = life_complexity.assess(row, npp, 21.0, 288.0, other_plan=True)
    plain = life_complexity.assess(row, npp, 21.0, 288.0)
    assert other.grade == plain.grade == 2
    assert other.top_stage == "technological_civilization" and plain.top_stage == "multicellularity"
