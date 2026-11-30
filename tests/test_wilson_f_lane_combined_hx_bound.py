from __future__ import annotations

import math

import pytest

from tasks.wilson_loop.f_lane_combined_hx_bound import (
    combined_hx_upper_from_nt_ratio,
)
from tasks.wilson_loop.force_budget import propagate_absolute_force_budget


def test_nt_ratio_yields_shared_nonnegative_h_plus_x_bound():
    result = combined_hx_upper_from_nt_ratio(q_upper=0.1, ratio_upper=0.2)
    expected = 1.1 * 0.2 / 0.8
    assert result["status"] == "CONDITIONAL_COMBINED_HX_BOUND_ONLY"
    assert result["h_plus_x_upper"] == pytest.approx(expected)
    assert result["h_upper"] == result["x_upper"] == pytest.approx(expected)
    assert result["duplicated_field_sum_upper"] == pytest.approx(2.0 * expected)
    assert result["separately_identified"] is False
    assert result["certified"] is False and result["physical_score"] is None


def test_zero_ratio_gives_zero_shared_bound():
    result = combined_hx_upper_from_nt_ratio(q_upper=5.0, ratio_upper=0.0)
    assert result["h_plus_x_upper"] == 0.0
    assert result["h_upper"] == result["x_upper"] == 0.0


def test_duplicated_hx_fields_remain_conservative_in_absolute_force_budget():
    q_upper = 0.1
    result = combined_hx_upper_from_nt_ratio(q_upper=q_upper, ratio_upper=0.2)
    shared = result["h_plus_x_upper"]
    budget = propagate_absolute_force_budget(
        {
            "q": [q_upper] * 4,
            "h": [result["h_upper"]] * 4,
            "x": [result["x_upper"]] * 4,
        },
        positive_force_scale_lower=1.0,
    )
    assert budget["combined_log_corner_bound"] == pytest.approx(
        4.0 * math.log1p(q_upper + 2.0 * shared)
    )
    assert budget["combined_log_corner_bound"] >= 4.0 * math.log1p(
        q_upper + shared
    )
    assert budget["force_estimand"] == "absolute_stout_ground_state_discrete_static_force"
    assert budget["physical_score"] is None


def test_extreme_finite_inputs_fail_closed_on_bound_overflow():
    result = combined_hx_upper_from_nt_ratio(
        q_upper=1e308, ratio_upper=0.9999999999999999,
    )
    assert result["status"] == "ABSTAIN_COMBINED_HX_BOUND_OVERFLOW"
    assert result["h_plus_x_upper"] is None
    assert result["physical_score"] is None


def test_finite_combined_bound_does_not_emit_overflowing_legacy_field_sum():
    result = combined_hx_upper_from_nt_ratio(q_upper=1e308, ratio_upper=0.5)
    assert result["status"] == "CONDITIONAL_COMBINED_HX_BOUND_JOINT_ONLY"
    assert math.isfinite(result["h_plus_x_upper"])
    assert result["h_upper"] is None and result["x_upper"] is None
    assert result["duplicated_field_sum_upper"] is None


@pytest.mark.parametrize(
    "q_upper,ratio_upper",
    [
        (-0.1, 0.2),
        (0.1, -0.01),
        (0.1, 1.0),
        (True, 0.2),
        (0.1, "0.2"),
        (0.1 + 0.2j, 0.2),
        (math.inf, 0.2),
    ],
)
def test_invalid_inputs_are_rejected(q_upper, ratio_upper):
    with pytest.raises(ValueError):
        combined_hx_upper_from_nt_ratio(
            q_upper=q_upper, ratio_upper=ratio_upper,
        )
