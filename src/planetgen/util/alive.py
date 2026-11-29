# planetgen.util.alive

"""
How deep physics says it is still working (OPS.311)
===================================================

A world's final pass (its air solves, its history, its seasons) runs for seconds under load, and the physics that does it cannot reach the unit that
runs it (`queue/unitbeat.py`, `generation/bodybeat.py`: the physics layer does not import the generation or the queue). So a solver says `moving()` at each
step it makes, and whoever runs it says where that goes: `with alive.reporting(bodybeat.settled):` makes every `moving()` inside the block a beat of the
running unit, so its quiet clock starts again at each step and no step is a silence of its own. Outside a block, or outside a unit, `moving()` does nothing.
"""

from contextlib import contextmanager

_report = None
"""callable or None: what `moving()` calls, set by `reporting`."""


def moving():
    """The work under way made a step: the caller of `reporting` is told, when there is one."""
    if _report is not None:
        _report()


@contextmanager
def reporting(report):
    """Inside the block every `moving()` calls `report()`; the block before it comes back at the end (blocks nest)."""
    global _report
    before, _report = _report, report
    try:
        yield
    finally:
        _report = before
