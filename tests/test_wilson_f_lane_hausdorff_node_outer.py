from __future__ import annotations

import numpy as np
import pytest

from tasks.wilson_loop.f_lane_hausdorff_node_outer import (
    ground_node_outer_projection,
)


def _two_state_fixture():
    ground_x, ground_w = 0.8, 0.7
    excited_x, excited_w = 0.3, 0.3
    moments = np.asarray([
        ground_w * ground_x**j + excited_w * excited_x**j
        for j in (1, 2, 3)
    ])
    q_upper = excited_w * excited_x / (ground_w * ground_x)
    return ground_x, moments, q_upper


def test_outer_projection_retains_known_feasible_ground_node():
    true_x, moments, q_upper = _two_state_fixture()
    result = ground_node_outer_projection(
        np.column_stack((moments, moments)),
        q_upper_at_t5=q_upper,
        x_tolerance=0.05,
        w_tolerance=0.05,
        max_boxes=1000,
    )

    assert result["status"] == "CONDITIONAL_OUTER_NODE_SET"
    assert any(lo <= true_x <= hi for lo, hi in result["outer_x_intervals"])
    counts = result["terminal_box_denominator"]
    assert counts["planned"] == counts["valid"] + counts["failed"] + counts["abstained"]
    assert result["hausdorff_range_condition"].startswith("not used to prune")
    assert result["certified"] is False
    assert result["physical_score"] is None


def test_budget_exhaustion_keeps_every_unexamined_x_region():
    true_x, moments, q_upper = _two_state_fixture()
    result = ground_node_outer_projection(
        np.column_stack((moments, moments)),
        q_upper_at_t5=q_upper,
        x_tolerance=1e-5,
        w_tolerance=1e-5,
        max_boxes=1,
    )

    lower, upper = result["outer_x_hull"]
    assert result["budget_exhausted"] is True
    assert lower <= true_x <= upper
    assert upper == 1.0
    assert result["terminal_box_denominator"]["abstained"] == 2


def test_q_and_residual_moment_conditions_can_prove_empty_outer_set():
    # This exact point box has m2 < m1**2 and q=0, so no positive measure
    # can satisfy the residual moment PSD conditions and the T=5 ratio cap.
    result = ground_node_outer_projection(
        [[0.5, 0.5], [0.2, 0.2], [0.1, 0.1]],
        q_upper_at_t5=0.0,
        x_tolerance=0.1,
        w_tolerance=0.1,
        max_boxes=1000,
    )

    assert result["status"] == "ABSTAIN_EMPTY_COMPATIBILITY_SET"
    assert result["outer_x_intervals"] == []
    counts = result["terminal_box_denominator"]
    assert counts["planned"] == counts["valid"] + counts["failed"] + counts["abstained"]
    assert counts["valid"] > 0
    assert counts["abstained"] == 0


@pytest.mark.parametrize(
    "kwargs",
    [
        {"q_upper_at_t5": -0.1},
        {"q_upper_at_t5": 0.1, "x_tolerance": 0.0},
        {"q_upper_at_t5": 0.1, "max_boxes": True},
        {"q_upper_at_t5": 0.1, "precision_dps": 39},
    ],
)
def test_invalid_configuration_fails_closed(kwargs):
    with pytest.raises(ValueError):
        ground_node_outer_projection([[0.5, 0.5], [0.3, 0.3], [0.2, 0.2]], **kwargs)


def test_moment_boxes_require_three_ordered_bounded_intervals():
    with pytest.raises(ValueError, match="shape"):
        ground_node_outer_projection([[0.5, 0.5], [0.3, 0.3]], q_upper_at_t5=0.1)
    with pytest.raises(ValueError, match="strictly positive"):
        ground_node_outer_projection([[0.0, 0.5], [0.3, 0.3], [0.2, 0.2]], q_upper_at_t5=0.1)
