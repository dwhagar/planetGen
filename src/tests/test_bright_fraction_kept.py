"""OPS.370: the share of a population's stars that are bright (`star_population._bright_fraction`) is kept across processes like the sampling tables are, so a unit forked from a template that holds
only the floor's tables reads the share of each band of its stage instead of working it out again (2 to 19 s a unit on a 4,699-component galaxy), and reads exactly the number that was worked out."""

from planetgen.generation import band_table_cache as cache
from planetgen.generation import star_population


def _ask():
    population = star_population.POPULATIONS[0]
    return star_population.bright_star_fraction(2500.0, population, (8.0, 150.0))


def test_a_second_process_reads_the_share_the_first_worked_out_and_it_is_the_same_number(monkeypatch, tmp_path):
    monkeypatch.setenv(cache.ENV, str(tmp_path / "kept"))
    star_population._bright_fraction.cache_clear()
    star_population._fraction_terms.cache_clear()
    worked = _ask()                                                                   # the first process works it out and keeps it
    star_population._bright_fraction.cache_clear()                                    # a second process: nothing in memory
    star_population._fraction_terms.cache_clear()
    monkeypatch.setattr(star_population, "_work_out_bright_fraction", lambda *args: (_ for _ in ()).throw(AssertionError("worked out again")))
    assert _ask() == worked                                                           # read, to the last digit


def test_without_a_folder_the_share_is_worked_out_as_before(monkeypatch):
    monkeypatch.setenv(cache.ENV, "")
    star_population._bright_fraction.cache_clear()
    star_population._fraction_terms.cache_clear()
    first = _ask()
    star_population._bright_fraction.cache_clear()
    assert _ask() == first
