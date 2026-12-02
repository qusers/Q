"""The two state weights of every production window must sum to one."""

import pytest

from QligFEP.IO import get_lambdas
from QligFEP.qligfep import complementary_lambda


@pytest.mark.parametrize("sampling", ["sigmoidal", "linear", "exponential", "reverse_exponential"])
@pytest.mark.parametrize("windows", [10, 50])
def test_window_weights_sum_to_one(sampling, windows):
    for first in get_lambdas(windows, sampling):
        second = complementary_lambda(first)
        assert float(first) + float(second) == pytest.approx(1.0, abs=1e-9)
        assert not second.startswith("-")


def test_the_mirrored_window_is_not_the_complement_for_exponential_sampling():
    """Why the second weight cannot be read from the mirrored position of the schedule."""
    lambdas = get_lambdas(10, "exponential")
    mirrored = lambdas[len(lambdas) - 2]
    assert lambdas[1] == "0.990"
    assert mirrored == "0.550"
    assert complementary_lambda(lambdas[1]) == "0.010"
