# tests/test_worker_warm.py

"""PERF.42: the warm set (the bright-star tables) is the table a cold call builds, and a unit run after it finds them all. OPS.235: the queue worker and its release check are gone; the
template of the supervisor (`planetgen.queue.template`) warms these functions."""


from planetgen.generation import star_population


def test_a_warm_table_is_the_table_a_cold_call_builds():
    from planetgen.queue import units
    star_population._bright_table.cache_clear()
    cold = star_population._bright_table(1000.0, star_population.POPULATIONS[0], None, None, -0.5)
    star_population._bright_table.cache_clear()
    units.warm_star_tables()
    assert star_population._bright_table(1000.0, star_population.POPULATIONS[0], None, None, -0.5) == cold
