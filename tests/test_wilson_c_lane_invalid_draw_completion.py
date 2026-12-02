from __future__ import annotations

import numpy as np
import pytest

from tasks.wilson_loop.c_lane_invalid_draw_completion import (
    worst_completion_order_interval,
    worst_completion_linear_quantile,
)


def test_no_invalid_draws_matches_inverted_cdf_ranks():
    values = np.linspace(-0.1, 0.1, 10_000)
    result = worst_completion_order_interval(values)
    assert result["lower_order_rank"] == 125
    assert result["upper_order_rank"] == 9875
    assert result["lower_bound"] == values[124]
    assert result["upper_bound"] == values[9874]
    assert result["status"] == "ABSTAIN_PRECISION_GATE"
    assert result["denominators"] == {
        "planned": 10_000, "valid": 10_000, "failed": 0, "abstained": 1,
    }


def test_one_percent_invalid_draws_widen_order_statistics_without_deleting_slots():
    valid = np.linspace(-0.01, 0.01, 9_900)
    estimates = [None] * 100 + valid.tolist()
    result = worst_completion_order_interval(estimates)
    valid_only = np.quantile(valid, [0.0125, 0.9875], method="linear")

    assert result["planned_draws"] == 10_000
    assert result["valid_draws"] == 9_900
    assert result["invalid_draws"] == 100
    assert result["lower_valid_rank"] == 25
    assert result["upper_valid_rank"] == 9_875
    assert result["lower_bound"] == valid[24]
    assert result["upper_bound"] == valid[9_874]
    assert result["lower_bound"] < valid_only[0]
    assert result["upper_bound"] > valid_only[1]
    assert result["status"] == "CONDITIONAL_WORST_COMPLETION_ORDER_INTERVAL"
    assert result["denominators"] == {
        "planned": 10_000, "valid": 9_900, "failed": 100, "abstained": 0,
    }
    assert result["confidence_coverage"] is None


def test_invalid_draws_can_make_an_endpoint_unbounded():
    values = [None] * 125 + list(np.linspace(-0.1, 0.1, 9_875))
    result = worst_completion_order_interval(values)
    assert result["lower_order_rank"] == 125
    assert result["lower_bound"] is None
    assert result["lower_extended_real"] == "-inf"
    assert result["upper_bound"] is not None
    assert result["status"] == "ABSTAIN_ORDER_STATISTIC_COMPLETION_UNBOUNDED"
    assert result["denominators"]["abstained"] == 1


def test_invalid_fraction_gate_is_retained_even_when_endpoints_are_finite():
    values = [None] * 101 + list(np.linspace(-0.001, 0.001, 9_899))
    result = worst_completion_order_interval(values)
    assert result["finite_interval"] is True
    assert result["invalid_fraction"] == pytest.approx(0.0101)
    assert result["status"] == "ABSTAIN_INVALID_DRAW_FRACTION"


@pytest.mark.parametrize(
    "values",
    [
        [],
        [[1.0, 2.0]],
        [1.0, "2.0"],
        [1.0, True],
        [1.0, 2.0j],
    ],
)
def test_malformed_draw_arrays_are_rejected(values):
    with pytest.raises(ValueError):
        worst_completion_order_interval(values)


def test_nonfinite_numeric_draws_count_as_invalid_and_alpha_is_validated():
    result = worst_completion_order_interval([0.0, 0.001, np.nan, np.inf])
    assert result["planned_draws"] == 4
    assert result["valid_draws"] == 2
    assert result["invalid_draws"] == 2
    with pytest.raises(ValueError, match="alpha"):
        worst_completion_order_interval([0.0, 1.0], alpha=1.0)


def test_linear_quantile_uses_planned_denominator_and_outward_rounding():
    values = [None, 0.0, 1.0, 2.0, 3.0]
    lower = worst_completion_linear_quantile(
        values, quantile=0.5, invalid_side="lower",
    )
    upper = worst_completion_linear_quantile(
        values, quantile=0.5, invalid_side="upper",
    )
    # h=(5-1)*.5=2. The lower completion places -inf first and selects 1;
    # the upper completion places +inf last and selects 2.
    assert lower["value"] <= 1.0 <= upper["value"]
    assert lower["planned_draws"] == upper["planned_draws"] == 5
    assert lower["invalid_draws"] == upper["invalid_draws"] == 1


def test_linear_quantile_returns_unbounded_when_invalids_cross_requested_tail():
    values = [None, None, 1.0, 2.0]
    result = worst_completion_linear_quantile(
        values, quantile=0.1, invalid_side="lower",
    )
    assert result["value"] is None
    assert not result["finite"]


@pytest.mark.parametrize("side", ["lower", "upper"])
def test_linear_quantile_without_invalids_matches_numpy_linear_quantile_outward(side):
    values = np.asarray([-0.3, -0.1, 0.0, 0.2, 0.9])
    quantile = 0.375
    result = worst_completion_linear_quantile(
        values, quantile=quantile, invalid_side=side,
    )
    target = float(np.quantile(values, quantile, method="linear"))
    assert result["finite"]
    if side == "lower":
        assert result["value"] <= target
    else:
        assert result["value"] >= target
