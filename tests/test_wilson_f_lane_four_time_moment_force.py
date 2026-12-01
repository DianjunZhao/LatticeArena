from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

from tasks.wilson_loop.f_lane_four_time_moment_force import (
    ground_force_interval_from_four_time_moments_iv,
)
from tasks.wilson_loop.f_lane_four_time_moment_force_diagnostic import (
    Q_UPPER_GRID,
    TRUE_FORCE,
    _build_two_state_moments,
    _positive_spectrum_moments,
    build,
)


ROOT = Path(__file__).resolve().parents[1]


def test_four_time_rayleigh_bound_contains_two_state_truth_and_tightens():
    moments, _ = _build_two_state_moments()
    widths = []
    baseline_widths = []
    improvements = []
    for q_upper in Q_UPPER_GRID:
        result = ground_force_interval_from_four_time_moments_iv(
            moments, [q_upper, q_upper], precision_dps=60,
        )
        interval = result["ground_force_interval"]
        baseline = result["three_time_force_interval"]
        assert result["status"] == "CONDITIONAL_POSITIVE_SPECTRUM_FORCE_INTERVAL"
        assert interval[0] <= TRUE_FORCE <= interval[1]
        assert result["physical_score"] is None
        assert result["physical_evidence_denominator"] == {
            "planned": 1, "valid": 0, "failed": 0, "abstained": 1,
        }
        widths.append(result["interval_width"])
        baseline_widths.append(baseline[1] - baseline[0])
        improvements.append(baseline[1] - baseline[0] - result["interval_width"])
    assert np.all(np.asarray(widths) <= np.asarray(baseline_widths) + 1e-14)
    assert max(improvements) > 0.0


def test_four_time_bound_contains_weak_overlap_three_state_truth():
    from tasks.wilson_loop.f_lane_three_time_moment_force_diagnostic import E0

    moments, _ = _positive_spectrum_moments(
        E0,
        [[0.45, 1.0], [0.55, 1.15]],
        [[3.0, 1.0], [3.0, 1.0]],
    )
    result = ground_force_interval_from_four_time_moments_iv(
        moments, [4.0, 4.0], precision_dps=60,
    )
    low, high = result["ground_force_interval"]
    assert result["status"] == "CONDITIONAL_POSITIVE_SPECTRUM_FORCE_INTERVAL"
    assert low <= TRUE_FORCE <= high


def test_rank_deficient_single_state_uses_safe_three_time_fallback():
    moments = np.asarray([[[0.5, 0.5], [0.25, 0.25], [0.125, 0.125]],
                          [[0.5, 0.5], [0.25, 0.25], [0.125, 0.125]]])
    result = ground_force_interval_from_four_time_moments_iv(
        moments, [0.0, 0.0], precision_dps=60,
    )
    assert result["status"] == "CONDITIONAL_POSITIVE_SPECTRUM_FORCE_INTERVAL"
    assert all(row["status"] == "ABSTAIN_RANK_DEFICIENT_OR_NONFINITE_CENTRE"
               for row in result["rayleigh_bounds"])


def test_bad_support_and_wrong_time_stencil_fail_closed():
    invalid = ground_force_interval_from_four_time_moments_iv(
        [[[0.7, 0.7], [0.8, 0.8], [0.4, 0.4]],
         [[0.7, 0.7], [0.8, 0.8], [0.4, 0.4]]],
        [0.1, 0.1],
    )
    assert invalid["status"] == "ABSTAIN_NONPOSITIVE_OR_OUT_OF_SUPPORT_MOMENT"
    moments, _ = _build_two_state_moments()
    with pytest.raises(ValueError, match="time_extents"):
        ground_force_interval_from_four_time_moments_iv(
            moments, [0.1, 0.1], time_extents=(5, 6, 7, 8),
        )
    with pytest.raises(ValueError, match="integer or floating-point"):
        ground_force_interval_from_four_time_moments_iv(
            [[['0.7', '0.7'], ['0.5', '0.5'], ['0.4', '0.4']]] * 2,
            [0.1, 0.1],
        )


def test_jointly_impossible_cubic_hausdorff_moments_abstain_before_fallback():
    impossible = np.asarray([[[0.8, 0.8], [0.6, 0.6], [0.5, 0.5]],
                             [[0.8, 0.8], [0.6, 0.6], [0.5, 0.5]]])
    result = ground_force_interval_from_four_time_moments_iv(
        impossible, [4.0, 4.0], precision_dps=80,
    )
    assert result["status"] == "ABSTAIN_HAUSDORFF_INFEASIBLE_MOMENT_BOX"
    assert result["ground_force_interval"] is None
    assert all(
        "M0_minus_M1_determinant" in row["negative_minor_witnesses"]
        for row in result["hausdorff_degree3_feasibility"]
    )
    assert result["physical_score"] is None


def test_four_time_diagnostic_graph_hashes_and_physical_boundary(tmp_path):
    output = tmp_path / "four-time-force"
    summary = build(output)
    assert summary["status"] == "SYNTHETIC_METHOD_DIAGNOSTIC_ONLY"
    assert summary["denominators"]["synthetic_cases"] == {
        "planned": 10, "valid": 8, "failed": 0, "abstained": 2,
    }
    assert summary["denominators"]["physical_evidence"] == {
        "planned": 1, "valid": 0, "failed": 0, "abstained": 1,
    }
    assert (output / "three_vs_four_time_force_bounds.png").is_file()
    protocol = json.loads((output / "protocol.json").read_text())
    assert all(
        hashlib.sha256((ROOT / relative).read_bytes()).hexdigest() == expected
        for relative, expected in protocol["source_hashes"].items()
    )
    artifacts = json.loads((output / "artifact_hashes.json").read_text())
    assert all(
        hashlib.sha256((output / name).read_bytes()).hexdigest() == expected
        for name, expected in artifacts.items()
    )
