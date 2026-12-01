# tests/test_ops337_small_edges.py

"""
OPS.337: five small edges the bug hunt found by reading, each with the value that broke it and its neighbors.

* `util/poisson.py`: a first draw of exactly 0.0 in the rejection method divided by zero.
* `util/format.py` and `static/unitladder.js`: a duration from half a second under a day read "24h".
* `util/star_count.py`: a digit `int` refuses ("²"), or a count of thousands of digits, raised `int`'s words in place of the filter's.
* `util/detmath.py`: `matmul` over an empty inner index raised IndexError, and an array wider than the matrix is tall gave the product of its first columns.
* `cli/datasets.py`: `datasets status` with a database that does not answer printed a traceback.
"""

import math
import random
import re
import shutil

import numpy as np
import pymysql
import pytest

from planetgen import tuning
from planetgen.util import detmath, poisson
from planetgen.util.format import YEAR_SECONDS, format_duration_seconds
from planetgen.util.star_count import parse_star_count, valid_text
from tests.test_speed_period_format import _run_node


class _First:
    """A generator that gives `first` and then what `rest` gives."""

    def __init__(self, first, rest):
        self.first, self.rest, self.drawn = list(first), rest, 0

    def random(self):
        self.drawn += 1
        return self.first.pop(0) if self.first else self.rest.random()


# --- Poisson ---------------------------------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("mean", [10.0, 50.0, 1.0e4, 1.0e9])
def test_a_first_draw_of_exactly_zero_is_rejected_and_the_count_is_the_one_the_next_draws_give(mean):
    """The reference rejects the pair (its division gives minus infinity, so k < 0) and draws again; both draws of the pair are used up."""
    rng = _First([0.0, 0.25], random.Random(7))
    count = poisson._transformed_rejection(mean, rng)
    assert count == poisson._transformed_rejection(mean, random.Random(7)), "the count of the stream from its third draw on"
    assert rng.drawn >= 4 and rng.drawn % 2 == 0, "the rejected pair took two draws, as every pair does"


def test_a_draw_of_zero_at_any_place_gives_a_count_and_no_error():
    for place in range(6):
        first = [0.37, 0.52, 0.81, 0.11, 0.64, 0.29][:place] + [0.0]
        for mean in (0.5, 3.0, tuning.POISSON_REJECTION_MEAN, 40.0, 1.0e6):
            count = poisson.poisson_count(mean, _First(first, random.Random(place)))
            assert isinstance(count, int) and count >= 0


def test_the_counts_of_a_seed_are_the_ones_they_were():
    """No other draw moved: the check for a zero takes no draw of its own."""
    rng = random.Random(20261201)
    assert [poisson.poisson_count(mean, rng) for mean in (0.0, 0.3, 4.0, 12.0, 250.0, 1.0e5, 3.0e7)] == [0, 0, 4, 18, 242, 100338, 30001958], "taken from main before the fix"


@pytest.mark.parametrize("mean", [float("nan"), float("inf"), float("-inf")])
def test_a_mean_that_is_no_number_is_refused(mean):
    with pytest.raises(ValueError, match="finite"):
        poisson.poisson_count(mean, random.Random(1))


@pytest.mark.parametrize("mean", [0.0, -0.0, -1.0, -1.0e300, 5.0e-324])
def test_a_mean_of_nothing_or_less_gives_no_count_or_almost_none(mean):
    assert poisson.poisson_count(mean, random.Random(1)) == 0


def test_a_huge_mean_gives_a_count_beside_it():
    mean = 1.0e15
    count = poisson.poisson_count(mean, random.Random(3))
    assert abs(count - mean) < 10.0 * math.sqrt(mean)


# --- Durations -------------------------------------------------------------------------------------------------------------------------------

DAY_EDGE = [(86398.5, "23h 59m 59s"), (86399.0, "23h 59m 59s"), (86399.4, "23h 59m 59s"), (86399.49, "23h 59m 59s"), (86399.5, "1d"), (86399.75, "1d"), (86399.999, "1d"),
            (86400.0, "1d"), (86400.4, "1d"), (86429.9, "1d"), (86430.0, "1d 0h 1m"), (-86399.5, "-1d"), (-86399.4, "-23h 59m 59s"), (172799.99, "2d")]


@pytest.mark.parametrize("seconds,expected", DAY_EDGE)
def test_half_a_second_under_a_day_is_a_day_not_24_hours(seconds, expected):
    assert format_duration_seconds(seconds) == expected


PART = re.compile(r"^-?(?:(\d+)d)? ?(?:(\d+)h)? ?(?:(\d+)m)? ?(?:(\d+)s)?$")


def _sweep():
    """Durations around every place a part carries into the next: the minute, the hour, the day, the days up to a week and the year."""
    edges = [60.0, 3600.0, 86400.0, 2 * 86400.0, 7 * 86400.0, 30 * 86400.0, 365 * 86400.0, YEAR_SECONDS]
    values = [edge * count + offset / 100.0 for edge in edges for count in (1, 2, 23, 24, 59, 60) for offset in range(-250, 251, 5)]
    return [value for value in values if 1.0 <= value < YEAR_SECONDS - 0.5]


def test_no_part_of_a_clock_time_reaches_the_size_of_the_part_above_it():
    """60s, 60m and 24h are never written: the part above takes them."""
    for seconds in _sweep():
        text = format_duration_seconds(seconds)
        found = PART.match(text)
        assert found, (seconds, text)
        days, hours, minutes, secs = (int(part) if part else 0 for part in found.groups())
        assert hours < 24 and minutes < 60 and secs < 60, (seconds, text)
        assert not (days and secs), (seconds, text)
        written = days * 86400 + hours * 3600 + minutes * 60 + secs
        assert abs(written - seconds) <= (30.0 if days else 0.5) + 1e-6, (seconds, text)


@pytest.mark.skipif(shutil.which("node") is None, reason="Node isn't installed")
def test_the_browser_copy_agrees_at_the_edge_of_a_day_and_everywhere_a_part_carries():
    values = [seconds for seconds, _expected in DAY_EDGE] + _sweep()[::7]
    assert _run_node("unitladder.js", "formatDurationSeconds", values) == [format_duration_seconds(value) for value in values]


@pytest.mark.parametrize("seconds,expected", [(None, "–"), (float("nan"), "–"), (0, "0s"), (0.0, "0s"), (-0.0, "0s"), (59.4, "59s"), (59.5, "1m"), (3599.4, "59m 59s"), (3599.5, "1h"),
                                              (1, "1s"), (True, "1s"), (86400, "1d"), (10**9, "31.7 years")])
def test_the_other_edges_read_as_they_did(seconds, expected):
    assert format_duration_seconds(seconds) == expected


# --- The stars filter ------------------------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("text", ["²", "²+", "3²", "①", "Ⅷ", "9" * 5000, "9" * 5000 + "+", "0", "00", "-1", "+", "++", "3++", "3 3", "3.0", "1e3", "three", "0x10", "٣٫٥"])
def test_text_that_is_no_count_is_refused_with_the_words_of_the_filter(text):
    with pytest.raises(ValueError, match="stars must be a count such as 3"):
        parse_star_count(text)
    assert valid_text(text) == ""


@pytest.mark.parametrize("text,expected", [("3", (3, 3)), (" 3 ", (3, 3)), ("3+", (3, None)), ("3 +", (3, None)), ("007", (7, 7)), ("٣", (3, 3)), ("３", (3, 3)), ("BINARY", (2, 2)),
                                           ("quintenary", (5, None)), ("Quintenary+", (5, None)), ("single+", (1, None)), ("99999999999999999999", (10**20 - 1, 10**20 - 1)),
                                           ("", None), ("   ", None), (None, None)])
def test_every_count_the_filter_read_is_read_as_before(text, expected):
    assert parse_star_count(text) == expected


# --- The matrix product ----------------------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("shape_a,shape_b", [((3, 0), (0, 4)), ((0,), (0, 4)), ((2, 3, 0), (0, 1)), ((0, 0), (0, 0)), ((0, 3), (3, 2)), ((3,), (3, 0)), ((2, 3), (3, 0))])
@pytest.mark.parametrize("kind", [float, complex])
def test_a_product_over_nothing_is_the_zeros_numpy_gives(shape_a, shape_b, kind):
    a, b = np.zeros(shape_a, dtype=kind), np.ones(shape_b)
    got, want = detmath.matmul(a, b), a @ b
    assert got.shape == want.shape and got.dtype == want.dtype and not got.any()


@pytest.mark.parametrize("shape_a,shape_b", [((2, 5), (3, 4)), ((2, 2), (3, 4)), ((5,), (3, 4)), ((2, 3), (3,)), ((3,), (3,)), ((2, 3), (3, 4, 5)), ((), (3, 4)), ((2, 3), ()),
                                             ((2, 6), (3, 4)), ((400, 1000), (999, 300))])
def test_shapes_that_do_not_fit_are_refused(shape_a, shape_b):
    """An array wider than the matrix is tall used to give the product of its first columns with no word (the first case: every 3.0 where the product has no meaning)."""
    with pytest.raises(ValueError, match="matmul takes an array of shape"):
        detmath.matmul(np.ones(shape_a), np.ones(shape_b))


@pytest.mark.parametrize("shape_a,shape_b", [((1,), (1, 1)), ((4, 3), (3, 2)), ((2, 5, 7), (7, 3)), ((6, 40), (40, 6)), ((3, 400), (400, 300))])
def test_a_product_that_fits_is_the_sum_added_left_to_right(shape_a, shape_b):
    """Every path of `matmul` (the loop, the accumulated products, the compiled kernel) against the plain sum, bit for bit."""
    rng = np.random.default_rng(337)
    a, b = rng.normal(size=shape_a) * 10.0 ** rng.integers(-8, 8, size=shape_a), rng.normal(size=shape_b)
    want = np.zeros(shape_a[:-1] + (shape_b[1],))
    flat_a, flat_want = a.reshape(-1, shape_a[-1]), want.reshape(-1, shape_b[1])
    for row in range(flat_a.shape[0]):
        for column in range(shape_b[1]):
            total = flat_a[row, 0] * b[0, column]
            for k in range(1, shape_b[0]):
                total = total + flat_a[row, k] * b[k, column]
            flat_want[row, column] = total
    got = detmath.matmul(a, b)
    assert got.shape == want.shape and (got.view(np.uint64) == want.view(np.uint64)).all()


@pytest.mark.parametrize("value", [float("nan"), float("inf"), -float("inf"), 1.0e308, 5.0e-324, -0.0])
def test_a_value_that_is_no_number_goes_through_the_product_as_numpy_carries_it(value):
    a, b = np.array([[1.0, value, 2.0]]), np.array([[1.0, 0.5], [2.0, 1.0], [3.0, 4.0]])
    with np.errstate(all="ignore"):
        got, want = detmath.matmul(a, b), a @ b
    assert np.array_equal(got, want, equal_nan=True)


# --- datasets status -------------------------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("error", [pymysql.err.OperationalError(2003, "Can't connect to MySQL server on '127.0.0.1' ([Errno 111] Connection refused)"),
                                   pymysql.err.OperationalError(1045, "Access denied for user 'planetgen'@'localhost' (using password: NO)"),
                                   pymysql.err.OperationalError(1049, "Unknown database 'planetgen_control'"),
                                   pymysql.err.ProgrammingError(1146, "Table 'planetgen_control.engine_runs' doesn't exist"),
                                   pymysql.err.InterfaceError(0, "")])
def test_the_data_check_says_in_one_line_that_it_could_not_run_when_the_database_does_not_answer(monkeypatch, caplog, error):
    """The run's rows are the ledger's, so the check needs the database as it needs Redis; it ended in a traceback (seen on a machine with no control database, where the test preflight then read every data set as missing)."""
    from planetgen.cli import datasets as datasets_cli
    from planetgen.queue import wrapper

    def down(*args, **kwargs):
        raise error

    monkeypatch.setattr(wrapper, "run", down)
    monkeypatch.setattr(datasets_cli, "_chosen", lambda keys: [])
    assert datasets_cli.run_status([], False) == 1
    said = [record.getMessage() for record in caplog.records]
    assert len(said) == 1 and said[0].startswith(f"The data check could not run: ({error.args[0]}, "), "one line with the database's own error number (the log masks the word after `password:`)"


def test_an_error_that_is_not_the_database_or_redis_is_not_swallowed_by_the_data_check(monkeypatch):
    from planetgen.cli import datasets as datasets_cli
    from planetgen.queue import wrapper

    def broken(*args, **kwargs):
        raise KeyError("a bug, not a server that is down")

    monkeypatch.setattr(wrapper, "run", broken)
    monkeypatch.setattr(datasets_cli, "_chosen", lambda keys: [])
    with pytest.raises(KeyError):
        datasets_cli.run_status([], False)
