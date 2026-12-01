from __future__ import annotations

import math
from fractions import Fraction

import numpy as np
import pytest

from tasks.wilson_loop.f_lane_hausdorff_node_outer import ground_node_outer_projection
from tasks.wilson_loop.f_lane_hausdorff_node_reduced import ground_node_outer_projection_reduced


def _moment_fixture(nodes, weights):
    moments = [
        sum(weight * node**degree for node, weight in zip(nodes, weights))
        for degree in (1, 2, 3)
    ]
    ground = nodes[-1]
    ground_weight = weights[-1]
    ratio = moments[0] / (ground * ground_weight) - 1
    q_upper = math.nextafter(float(ratio), math.inf) if ratio else 0.0
    assert Fraction(q_upper) >= ratio
    assert all(Fraction(float(value)) == value for value in moments)
    return float(ground), [[float(value)] * 2 for value in moments], q_upper


def _contains(result, value):
    return any(lo <= value <= hi for lo, hi in result["outer_x_intervals"])


def _width(result):
    lo, hi = result["outer_x_hull"]
    return hi - lo


def test_two_atom_support_and_q_bound_pin_the_true_node():
    x, box, q = _moment_fixture(
        [Fraction(1, 4), Fraction(3, 4)], [Fraction(1, 2)] * 2,
    )
    reduced = ground_node_outer_projection_reduced(
        box, q_upper_at_t5=q, x_tolerance=0.01,
    )
    old = ground_node_outer_projection(
        box, q_upper_at_t5=q, x_tolerance=0.01, w_tolerance=0.05,
    )
    assert _contains(reduced, x)
    assert _contains(old, x)
    assert _width(reduced) < _width(old)
    assert reduced["negative_certificate_counts"]["det_C"] > 0
    assert reduced["certified"] is False and reduced["physical_score"] is None


def test_budget_stop_retains_both_unvisited_children_of_initial_interval():
    x, box, q = _moment_fixture(
        [Fraction(1, 4), Fraction(3, 4)], [Fraction(1, 2)] * 2,
    )
    result = ground_node_outer_projection_reduced(
        box, q_upper_at_t5=q, x_tolerance=0.01, max_boxes=1,
    )
    assert result["budget_exhausted"]
    assert result["outer_x_intervals"] == [result["initial_x_interval"]]
    assert result["terminal_box_denominator"]["planned"] == 2
    assert result["terminal_box_denominator"]["abstained"] == 2
    assert _contains(result, x)


def test_q_zero_preserves_single_node_and_excludes_inconsistent_moments():
    x, box, q = _moment_fixture([Fraction(3, 4)], [Fraction(1)])
    valid = ground_node_outer_projection_reduced(box, q_upper_at_t5=q)
    assert _contains(valid, x)
    assert _width(valid) < 1e-12

    # The two-atom box above has positive variance under the T=5-tilted law.
    # q=0 permits a point mass at one positive node and arbitrary mass at zero.
    invalid = ground_node_outer_projection_reduced(
        [[0.5, 0.5], [0.3125, 0.3125], [0.21875, 0.21875]],
        q_upper_at_t5=0,
    )
    assert invalid["status"] == "ABSTAIN_EMPTY_COMPATIBILITY_SET"
    assert invalid["outer_x_intervals"] == []
    assert invalid["terminal_box_denominator"]["valid"] > 0


@pytest.mark.parametrize("half_width", [0.0, 2.0**-13])
def test_seeded_positive_witnesses_survive_both_outer_methods(half_width):
    rng = np.random.default_rng(20261202)
    for count in (2, 3, 4, 5) * 4:
        nodes = sorted(Fraction(int(node), 64) for node in rng.choice(
            np.arange(1, 64), size=count, replace=False,
        ))
        boundaries = sorted(int(weight) for weight in rng.choice(
            np.arange(1, 256), size=count - 1, replace=False,
        ))
        weights = [Fraction(int(weight), 256) for weight in np.diff([0, *boundaries, 256])]
        x, point_box, q = _moment_fixture(nodes, weights)
        box = [[max(0.0, lo - half_width), min(1.0, hi + half_width)]
               for lo, hi in point_box]
        reduced = ground_node_outer_projection_reduced(
            box, q_upper_at_t5=q, x_tolerance=0.025, max_boxes=400,
        )
        old = ground_node_outer_projection(
            box, q_upper_at_t5=q, x_tolerance=0.025, w_tolerance=0.05, max_boxes=400,
        )
        assert _contains(old, x)
        assert _contains(reduced, x)
        assert _width(reduced) <= _width(old) + reduced["x_tolerance"]


@pytest.mark.parametrize("value", [-0.1, float("inf"), "0.1", True])
def test_invalid_q_fails_closed(value):
    with pytest.raises(ValueError):
        ground_node_outer_projection_reduced(
            [[0.5, 0.5], [0.3125, 0.3125], [0.21875, 0.21875]],
            q_upper_at_t5=value,
        )
