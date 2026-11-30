from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

from tasks.wilson_loop.f_lane_three_time_moment_force import (
    ground_force_interval_from_three_time_moments,
)
from tasks.wilson_loop.f_lane_three_time_moment_force_diagnostic import (
    Q_UPPER_GRID,
    TRUE_FORCE,
    _two_state_moment_boxes,
    build as build_diagnostic,
)


def test_positive_two_state_fixture_force_truth_is_inside_all_q_upper_intervals():
    r_boxes, v_boxes, _ = _two_state_moment_boxes()
    widths = []
    for q_upper in Q_UPPER_GRID:
        result = ground_force_interval_from_three_time_moments(
            r_boxes, v_boxes, [q_upper, q_upper]
        )
        assert result["status"] == "CONDITIONAL_POSITIVE_SPECTRUM_FORCE_INTERVAL"
        lower, upper = result["ground_force_interval"]
        assert lower <= TRUE_FORCE <= upper
        assert result["certified"] is False
        assert result["physical_score"] is None
        assert result["physical_evidence_denominator"] == {
            "planned": 1, "valid": 0, "failed": 0, "abstained": 1,
        }
        widths.append(result["interval_width"])
    assert np.all(np.diff(widths) > 0.0)


def test_second_moment_improves_lower_node_bound_and_negative_variance_abstains():
    result = ground_force_interval_from_three_time_moments(
        [[0.60, 0.60], [0.60, 0.60]],
        [[0.20, 0.20], [0.20, 0.20]],
        [0.10, 0.10],
    )
    assert result["status"] == "ABSTAIN_INCONSISTENT_FIRST_SECOND_MOMENT_BOX"
    assert result["ground_force_interval"] is None


def test_infeasible_ground_node_box_abstains():
    result = ground_force_interval_from_three_time_moments(
        [[0.50, 0.50], [0.50, 0.50]],
        [[0.70, 0.70], [0.70, 0.70]],
        [0.0, 0.0],
    )
    assert result["status"] == "ABSTAIN_INCONSISTENT_GROUND_NODE_INTERVAL"
    assert result["ground_force_interval"] is None


@pytest.mark.parametrize(
    "kwargs,match",
    [
        ({"radii": (2, 4)}, "radii"),
        ({"time_extents": (4, 5, 6)}, "time_extents"),
    ],
)
def test_wrong_radius_or_time_grid_is_rejected(kwargs, match):
    r_boxes, v_boxes, _ = _two_state_moment_boxes()
    with pytest.raises(ValueError, match=match):
        ground_force_interval_from_three_time_moments(
            r_boxes, v_boxes, [0.1, 0.1], **kwargs
        )


def test_out_of_support_or_bad_intervals_fail_closed():
    result = ground_force_interval_from_three_time_moments(
        [[0.0, 1.01], [0.5, 0.6]],
        [[0.1, 0.2], [0.2, 0.3]],
        [0.1, 0.1],
    )
    assert result["status"] == "ABSTAIN_NONPOSITIVE_OR_OUT_OF_SUPPORT_MOMENT"
    with pytest.raises(ValueError, match="ordered intervals"):
        ground_force_interval_from_three_time_moments(
            [[0.7, 0.6], [0.5, 0.6]],
            [[0.4, 0.5], [0.3, 0.4]],
            [0.1, 0.1],
        )


def test_diagnostic_report_graph_and_hashes(tmp_path):
    output = tmp_path / "three-time-force"
    summary = build_diagnostic(output)
    assert summary["status"] == "SYNTHETIC_METHOD_DIAGNOSTIC_ONLY"
    assert summary["scenario_denominator"] == {
        "planned": 8, "valid": 6, "failed": 0, "abstained": 2,
        "meaning": "deterministic spectrum/metadata controls only",
    }
    assert summary["physical_evidence_denominator"]["valid"] == 0
    assert (output / "force_interval_vs_q_upper.png").is_file()
    protocol = json.loads((output / "protocol.json").read_text())
    root = Path(__file__).resolve().parents[1]
    assert all(
        hashlib.sha256((root / relative).read_bytes()).hexdigest() == expected
        for relative, expected in protocol["source_hashes"].items()
    )
    artifacts = json.loads((output / "artifact_hashes.json").read_text())
    assert all(
        hashlib.sha256((output / name).read_bytes()).hexdigest() == expected
        for name, expected in artifacts.items()
    )
