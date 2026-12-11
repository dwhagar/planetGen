"""TEST.876: `checks.finite_domain` looks into a dict result and refuses a complex one, as it does a tuple or a list."""

import pytest

from planetgen.util.checks import finite_domain


@finite_domain()
def _as_dict(value):
    return {"ok": 1.0, "inner": {"deep": value * 1.0e10}}


@finite_domain()
def _as_complex(value):
    return value ** 0.5


@finite_domain()
def _as_pair(value):
    return (1.0, [value * 1.0e10])


def test_a_dict_result_with_a_non_finite_value_is_a_value_error():
    assert _as_dict(2.0) == {"ok": 1.0, "inner": {"deep": 2.0e10}}
    for big in (1.0e300, -1.0e300):                     # finite in, infinite out (a NaN in a dict is the same walk)
        with pytest.raises(ValueError, match="result out of range"):
            _as_dict(big)


def test_a_complex_result_is_a_value_error_and_a_real_root_still_passes():
    assert _as_complex(4.0) == 2.0
    with pytest.raises(ValueError, match="complex"):
        _as_complex(-4.0)


def test_a_tuple_or_list_result_is_still_walked():
    assert _as_pair(3.0) == (1.0, [3.0e10])
    with pytest.raises(ValueError):
        _as_pair(1.0e300)
