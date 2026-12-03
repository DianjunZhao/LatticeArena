import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pytest

from tasks.wilson_loop.force_budget import (
    propagate_absolute_force_budget_with_joint_monotone_q_log,
    propagate_absolute_force_budget_with_monotone_qh_joint_log,
)
from tasks.wilson_loop.monotone_qh_joint_force_budget_diagnostic import build


Q = [0.55, 0.50, 0.60, 0.52]
H = [0.65, 0.80, 0.72, 0.90]
X = [0.30, 0.25, 0.28, 0.24]


def test_qh_joint_interval_uses_monotone_corner_endpoints():
    result = propagate_absolute_force_budget_with_monotone_qh_joint_log(
        Q, H, X, 1.0,
    )
    expected_r2 = [
        -math.log1p(H[1] + X[1]), math.log1p(Q[0] + X[0]),
    ]
    expected_r3 = [
        -math.log1p(H[3] + X[3]), math.log1p(Q[2] + X[2]),
    ]
    expected_force = [expected_r3[0] - expected_r2[1],
                      expected_r3[1] - expected_r2[0]]
    assert result["corner_order"] == ["R2_T5", "R2_T6", "R3_T5", "R3_T6"]
    assert result["per_R_total_log_intervals"]["R2"] == pytest.approx(expected_r2)
    assert result["per_R_total_log_intervals"]["R3"] == pytest.approx(expected_r3)
    assert result["joint_force_bias_interval"] == pytest.approx(expected_force)
    assert result["joint_force_bound"] == pytest.approx(max(map(abs, expected_force)))
    assert result["q_force_bias_interval"] == pytest.approx(
        [-math.log1p(Q[0]), math.log1p(Q[2])]
    )
    assert result["h_force_bias_interval"] == pytest.approx(
        [-math.log1p(H[3]), math.log1p(H[1])]
    )
    assert result["x_force_bias_interval"] == pytest.approx([
        -(math.log1p(X[3]) + math.log1p(X[0])),
        math.log1p(X[2]) + math.log1p(X[1]),
    ])
    assert result["physical_score"] is None
    assert result["certification_status"].startswith("CONDITIONAL_NOT_CERTIFIED")


def test_joint_qh_interval_contains_constructed_extreme_corner_biases():
    result = propagate_absolute_force_budget_with_monotone_qh_joint_log(
        Q, H, X, 1.0,
    )
    lower, upper = result["joint_force_bias_interval"]

    # Hit the lower endpoint: R3 lower, minus R2 upper.
    q_lower = [Q[0], 0.0, 0.0, 0.0]
    h_lower = [0.0, 0.0, 0.0, H[3]]
    x_lower = [X[0], 0.0, 0.0, X[3]]
    d2_lower_case = math.log1p(q_lower[0] + h_lower[0] + x_lower[0]) - math.log1p(
        q_lower[1] + h_lower[1] + x_lower[1]
    )
    d3_lower_case = math.log1p(q_lower[2] + h_lower[2] + x_lower[2]) - math.log1p(
        q_lower[3] + h_lower[3] + x_lower[3]
    )
    assert d3_lower_case - d2_lower_case == pytest.approx(lower)

    # Hit the upper endpoint: R3 upper, minus R2 lower.
    q_upper = [0.0, 0.0, Q[2], 0.0]
    h_upper = [0.0, H[1], 0.0, 0.0]
    x_upper = [0.0, X[1], X[2], 0.0]
    d2_upper_case = math.log1p(q_upper[0] + h_upper[0] + x_upper[0]) - math.log1p(
        q_upper[1] + h_upper[1] + x_upper[1]
    )
    d3_upper_case = math.log1p(q_upper[2] + h_upper[2] + x_upper[2]) - math.log1p(
        q_upper[3] + h_upper[3] + x_upper[3]
    )
    assert d3_upper_case - d2_upper_case == pytest.approx(upper)


def test_monotone_h_tightens_q_plus_hx_interval_without_changing_component_screens():
    old = propagate_absolute_force_budget_with_joint_monotone_q_log(
        Q, [h + x for h, x in zip(H, X)], 1.0,
    )
    new = propagate_absolute_force_budget_with_monotone_qh_joint_log(Q, H, X, 1.0)
    old_interval = old["joint_force_bias_interval"]
    new_interval = new["joint_force_bias_interval"]
    assert old_interval[0] <= new_interval[0]
    assert new_interval[1] <= old_interval[1]
    assert new["joint_force_bound"] < old["joint_force_bound"]
    assert new["factorized_total_relative_bound"] >= new["total_relative_bound"]
    assert new["component_force_bounds"]["q"] == pytest.approx(
        old["component_force_bounds"]["q"]
    )
    assert new["component_force_bounds"]["h"] >= 0.0
    assert new["component_force_bounds"]["x"] >= 0.0


def test_joint_bound_random_positive_spectra_are_enclosed():
    rng = np.random.default_rng(90210)
    result = propagate_absolute_force_budget_with_monotone_qh_joint_log(Q, H, X, 1.0)
    low, high = result["joint_force_bias_interval"]
    for _ in range(1500):
        by_r = []
        for r in range(2):
            amp = rng.uniform(0.0, 1.0, 3)
            gap = rng.uniform(0.02, 0.8, 3)
            q5_raw = float(np.sum(amp * np.exp(-5 * gap)))
            q_scale = 0.9 * Q[2 * r] / max(q5_raw, 1e-30)
            q5 = float(np.sum(amp * q_scale * np.exp(-5 * gap)))
            q6 = float(np.sum(amp * q_scale * np.exp(-6 * gap)))

            eps = rng.uniform(0.01, 0.4, 3)
            b = rng.uniform(0.0, 1.0, 3)
            h6_raw = float(np.sum(b * np.exp(-10 * eps)))
            h_scale = 0.9 * H[2 * r + 1] / max(h6_raw, 1e-30)
            h5 = float(np.sum(b * h_scale * np.exp(-11 * eps)))
            h6 = float(np.sum(b * h_scale * np.exp(-10 * eps)))

            x5 = float(rng.uniform(0.0, X[2 * r]))
            x6 = float(rng.uniform(0.0, X[2 * r + 1]))
            assert q6 <= q5 <= Q[2 * r]
            assert h5 <= h6 <= H[2 * r + 1]
            d = math.log1p(q5 + h5 + x5) - math.log1p(q6 + h6 + x6)
            by_r.append(d)
        force_bias = by_r[1] - by_r[0]
        assert low - 2e-14 <= force_bias <= high + 2e-14


def test_q_and_h_monotonicity_violations_are_not_claimed_as_covered():
    q_bad = propagate_absolute_force_budget_with_monotone_qh_joint_log(
        [0.0, 0.0, 0.10, 0.15], [0.0] * 4, [0.0] * 4, 1.0,
    )
    q_bias = math.log1p(0.10) - math.log1p(0.15)
    assert not q_bad["joint_force_bias_interval"][0] <= q_bias
    h_bad = propagate_absolute_force_budget_with_monotone_qh_joint_log(
        [0.0] * 4, [0.0, 0.0, 0.15, 0.10], [0.0] * 4, 1.0,
    )
    h_bias = math.log1p(0.15) - math.log1p(0.10)
    assert h_bias > h_bad["joint_force_bias_interval"][1]


@pytest.mark.parametrize(
    "q,h,x",
    [
        ([0.0] * 3, [0.0] * 4, [0.0] * 4),
        ([0.0] * 4, [0.0] * 5, [0.0] * 4),
        ([0.0] * 4, [0.0] * 4, [0.0] * 3),
        ([True] * 4, [0.0] * 4, [0.0] * 4),
        ([0.0] * 4, ["0.1"] * 4, [0.0] * 4),
        ([0.0] * 4, [-0.1] * 4, [0.0] * 4),
        ([0.0] * 4, [0.0] * 4, [math.inf] * 4),
    ],
)
def test_qh_joint_helper_rejects_invalid_bounds(q, h, x):
    with pytest.raises(ValueError):
        propagate_absolute_force_budget_with_monotone_qh_joint_log(q, h, x, 1.0)


def test_qh_joint_diagnostic_writes_plot_hashes_and_full_denominators(tmp_path):
    output = tmp_path / "monotone-qh"
    summary = build(output, replicates=512, seed=17)
    assert summary["physical_score"] is None
    assert summary["positive_spectrum_stress"]["all_biases_enclosed"]
    assert summary["positive_spectrum_stress"]["planned"] == 512
    assert summary["positive_spectrum_stress"]["valid"] == 512
    assert summary["interval_reduction_vs_q_plus_hx"]["new_interval_is_contained"]
    assert summary["negative_controls"]["nonmonotone_q"][
        "precondition_violation_excluded"
    ]
    assert summary["negative_controls"]["nonmonotone_h"][
        "precondition_violation_excluded"
    ]
    assert summary["physical_evidence_denominators"]["F_certification_gate"] == {
        "planned": 1, "valid": 0, "failed": 0, "abstained": 1,
    }
    assert (output / "monotone_qh_joint_bound.png").is_file()
    manifest = json.loads((output / "artifact_hashes.json").read_text())
    for name, digest in manifest.items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == digest
    root = Path(__file__).resolve().parents[1]
    for name, digest in summary["source_hashes"].items():
        assert hashlib.sha256((root / name).read_bytes()).hexdigest() == digest
    with pytest.raises(FileExistsError):
        build(output, replicates=512, seed=17)
