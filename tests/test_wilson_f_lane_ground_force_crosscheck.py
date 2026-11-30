from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pytest

from tasks.wilson_loop.f_lane_ground_force_crosscheck import (
    CORNER_ORDER,
    TRACE_NORMALIZATION,
    finite_t_creutz_ground_force_crosscheck,
)
from tasks.wilson_loop.f_lane_ground_force_crosscheck_diagnostic import (
    build as build_diagnostic,
)


def _metadata(**overrides):
    same_path = hashlib.sha256(b"same immutable path").hexdigest()
    values = dict(
        corner_order=CORNER_ORDER,
        kernel_ids=("spatial_stout_rho0.10_n5",) * 4,
        trace_normalization_ids=(TRACE_NORMALIZATION,) * 4,
        path_sha256_by_corner=(same_path,) * 4,
        finite_t_estimator_ids=("paired_config_mean_v1",) * 4,
        contamination_estimator_ids=("paired_config_mean_v1",) * 4,
        nt_pairs_by_corner=((16, 32),) * 4,
    )
    values.update(overrides)
    return values


def _ground_means(a2=1.8, a3=1.4, u2=0.31, u3=0.44):
    # Corner order W25, W26, W35, W36; chi=f0=U0(3)-U0(2).
    return np.asarray([
        a2 * math.exp(-u2 * 5),
        a2 * math.exp(-u2 * 6),
        a3 * math.exp(-u3 * 5),
        a3 * math.exp(-u3 * 6),
    ])


def _call(means=None, interval=None, **overrides):
    values = _ground_means() if means is None else means
    chi = (float(np.dot([-1.0, 1.0, 1.0, -1.0], np.log(values)))
           if np.all(np.asarray(values) > 0.0) else 0.0)
    kwargs = dict(
        q_upper=[0.0] * 4,
        remainder_ratio_upper=[0.0] * 4,
        **_metadata(),
    )
    kwargs.update(overrides)
    return finite_t_creutz_ground_force_crosscheck(
        values,
        [chi - 0.001, chi + 0.001] if interval is None else interval,
        **kwargs,
    )


def test_positive_ground_spectrum_cancels_amplitudes_and_matches_force():
    result = _call()
    assert result["status"] == "CONDITIONAL_GROUND_FORCE_CROSSCHECK"
    assert result["finite_t_creutz_value"] == pytest.approx(0.44 - 0.31)
    assert result["ground_force_interval"][0] <= 0.13 <= result["ground_force_interval"][1]
    assert result["signed_contamination_rectangle"][0] < 0.0
    assert result["signed_contamination_rectangle"][1] > 0.0
    assert result["physical_score"] is None and result["certified"] is False


def test_signed_rectangle_contains_direct_corner_contamination():
    rho = np.asarray([0.0010, 0.0011, 0.0009, 0.0012])
    thermal = np.asarray([0.00010, 0.00012, 0.00009, 0.00011])
    ground = _ground_means()
    observed = ground * (1.0 + rho) / (1.0 - thermal)
    actual_shift = float(np.dot([-1.0, 1.0, 1.0, -1.0], np.log(observed / ground)))
    result = _call(
        observed,
        q_upper=2.0 * rho,
        remainder_ratio_upper=2.0 * thermal,
    )
    lower, upper = result["signed_contamination_rectangle"]
    assert lower <= actual_shift <= upper
    assert result["ground_force_interval"][0] <= 0.13 <= result["ground_force_interval"][1]


def test_time_dependent_ground_amplitude_is_a_real_negative_control():
    means = _ground_means()
    means[1] *= 1.02  # A0(R=2,T=6) changes; the common-amplitude cancellation no longer holds.
    chi = float(np.dot([-1.0, 1.0, 1.0, -1.0], np.log(means)))
    assert abs(chi - 0.13) > 0.009


@pytest.mark.parametrize("metadata", [
    {"kernel_ids": ("stout", "stout", "identity", "stout")},
    {"trace_normalization_ids": (TRACE_NORMALIZATION, "ReTr(U)/2", TRACE_NORMALIZATION, TRACE_NORMALIZATION)},
    {"nt_pairs_by_corner": ((16, 32), (16, 24), (16, 32), (16, 32))},
    {"path_sha256_by_corner": ("a" * 64, "b" * 64, "a" * 64, "a" * 64)},
    {"contamination_estimator_ids": ("other",) * 4},
])
def test_estimator_kernel_trace_path_or_nt_mismatch_abstains(metadata):
    result = _call(**metadata)
    assert result["status"] == "ABSTAIN_ESTIMATOR_OR_PATH_MISMATCH"
    assert result["physical_evidence_denominator"] == {
        "planned": 1, "valid": 0, "failed": 0, "abstained": 1,
    }


def test_wrong_stencil_order_and_nonpositive_corner_are_rejected_before_log():
    with pytest.raises(ValueError, match="corner_order"):
        _call(corner_order=("W25", "W35", "W26", "W36"))
    means = _ground_means()
    means[0] = 0.0
    result = _call(means)
    assert result["status"] == "ABSTAIN_NONPOSITIVE_TRACE_CORNER"
    assert result["finite_t_creutz_value"] is None


def test_interval_must_contain_its_finite_t_point_estimate():
    result = _call(interval=[1.0, 1.1])
    assert result["status"] == "ABSTAIN_FINITET_INTERVAL_EXCLUDES_POINT"


def test_ground_force_diagnostic_artifact_hashes(tmp_path):
    output = tmp_path / "f-ground-force"
    summary = build_diagnostic(output)
    assert summary["status"] == "SYNTHETIC_METHOD_DIAGNOSTIC_ONLY"
    assert summary["cases"][0]["crosscheck_overlaps_joint_fit"] is True
    assert summary["cases"][1]["crosscheck_overlaps_joint_fit"] is False
    assert summary["cases"][-1]["status"] == "ABSTAIN_FINITET_INTERVAL_EXCLUDES_POINT"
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
