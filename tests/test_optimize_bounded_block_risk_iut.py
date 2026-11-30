from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

from tasks.optimize_gaussian.bounded_block_risk_iut import (
    bounded_block_risk_iut_decision,
)
from tasks.optimize_gaussian.bounded_block_risk_markov import (
    markov_bernstein_radius,
)
from tasks.optimize_gaussian.d06_bounded_block_risk_iut_diagnostic import (
    build as build_iut_diagnostic,
)


N = 16_384
EPSILON_NUM = 1.0e-12
NUMERICAL_RECEIPT = hashlib.sha256(b"synthetic score arithmetic bound").hexdigest()


def _ids(n: int = N) -> np.ndarray:
    return np.tile(np.arange(n, dtype=np.int64)[:, None], (1, 3))


def _call(scores, *, ids=None, failures=None, **overrides):
    kwargs = dict(
        block_ids_by_arm=_ids(len(scores)) if ids is None else ids,
        gamma_ps_lower=1.0,
        tv_bound_after_burn_in=0.001,
        burn_in_blocks=8,
        epsilon_num=EPSILON_NUM,
        numerical_error_receipt_sha256=NUMERICAL_RECEIPT,
        arm_failure_mask=failures,
    )
    kwargs.update(overrides)
    return bounded_block_risk_iut_decision(scores, **kwargs)


def test_iut_joint_release_uses_full_alpha_per_true_null_and_returns_no_ratio():
    scores = np.tile(np.array([0.10, 0.50, 0.60]), (N, 1))
    result = _call(scores)

    assert result["status"] == "CONDITIONAL_IUT_JOINT_PASS"
    assert result["alpha_stationary_per_true_null_component"] == pytest.approx(0.049)
    assert result["false_joint_release_bound_under_any_fixed_null_component"] == pytest.approx(0.05)
    assert result["contrast_tests"]["same_budget_slsqp"]["family_size_for_fixed_null_component"] == 1
    assert result["contrast_tests"]["degree4_chebyshev"]["alpha_stationary"] == pytest.approx(0.049)
    assert result["positive_denominator_witness"]["observed"] is True
    assert result["ratio_interval"] is None
    assert result["certified"] is False and result["physical_score"] is None


@pytest.mark.parametrize("value", [0.0, EPSILON_NUM / 2.0])
def test_zero_and_numerically_unresolved_denominator_abstain(value):
    scores = np.tile(np.array([value, 0.50, 0.50]), (N, 1))
    result = _call(scores)
    assert result["status"] == "CONDITIONAL_IUT_JOINT_ABSTAIN"
    assert result["positive_denominator_witness"]["observed"] is False
    assert result["decision_denominators"]["joint_released"] == 0


@pytest.mark.parametrize("failed_arm", [1, 2])
def test_either_fixed_comparator_null_blocks_joint_release(failed_arm):
    scores = np.tile(np.array([0.10, 0.50, 0.50]), (N, 1))
    scores[:, failed_arm] = 0.0
    result = _call(scores)
    assert result["status"] == "CONDITIONAL_IUT_JOINT_ABSTAIN"
    assert result["contrast_tests"]["same_budget_slsqp"]["pass"] is (failed_arm == 2)
    assert result["contrast_tests"]["degree4_chebyshev"]["pass"] is (failed_arm == 1)
    assert result["positive_denominator_witness"]["observed"] is True


def test_maximum_loss_failure_stays_in_paired_denominator_and_can_witness_positive_risk():
    scores = np.tile(np.array([0.0, 0.50, 0.60]), (N, 1))
    failures = np.zeros_like(scores, dtype=bool)
    failures[0, 0] = True
    scores[0, 0] = 1.0
    result = _call(scores, failures=failures)
    assert result["status"] == "CONDITIONAL_IUT_JOINT_PASS"
    assert result["paired_macroblock_denominator"] == {
        "planned": N, "valid": N, "failed": 0, "abstained": 0,
    }
    assert result["algorithm_failure_counts"]["trainable_w"] == 1
    assert result["positive_denominator_witness"]["witness_block_ids"] == [0]


def test_mismatched_or_duplicate_paired_ids_abstain_before_contrasts():
    scores = np.tile(np.array([0.10, 0.50, 0.60]), (N, 1))
    ids = _ids()
    ids[:, 1] = ids[::-1, 1]
    result = _call(scores, ids=ids)
    assert result["status"] == "ABSTAIN_PAIRED_BLOCK_ID_MISMATCH"
    assert result["paired_macroblock_denominator"] == {
        "planned": N, "valid": 0, "failed": 0, "abstained": N,
    }


def test_iut_abstains_without_gap_or_when_tv_spends_alpha():
    scores = np.tile(np.array([0.10, 0.50, 0.60]), (N, 1))
    assert _call(scores, gamma_ps_lower=None)["status"] == "ABSTAIN_MISSING_BLOCK_CHAIN_GAP_RECEIPT"
    assert _call(scores, tv_bound_after_burn_in=0.05)["status"] == "ABSTAIN_TV_BUDGET_EXHAUSTS_ALPHA"


def test_markov_radius_matches_explicit_fixed_component_calculation():
    scores = np.tile(np.array([0.10, 0.50, 0.60]), (N, 1))
    result = _call(scores)
    radius = markov_bernstein_radius(
        blocks=N, gamma_ps_lower=1.0, alpha=0.049,
        lower=-10.0 / 9.0, upper=1.0,
    )
    expected = float(np.mean(scores[:, 1] - (10.0 / 9.0) * scores[:, 0])) - radius
    contrast = result["contrast_tests"]["same_budget_slsqp"]
    assert contrast["lower_bound_before_numerical_margin"] == pytest.approx(expected)
    assert contrast["lower_bound"] < expected
    assert contrast["score_evaluation_error_margin"] == pytest.approx(
        (1.0 + 10.0 / 9.0) * EPSILON_NUM
    )


def test_per_arm_score_error_cannot_turn_a_true_boundary_null_into_iut_pass():
    true_scores = np.asarray([0.45, 0.50, 0.50])
    observed_scores = np.asarray([0.35, 0.60, 0.60])
    assert true_scores[1] - (10.0 / 9.0) * true_scores[0] == pytest.approx(0.0)
    assert true_scores[2] - (10.0 / 9.0) * true_scores[0] == pytest.approx(0.0)

    result = _call(
        np.tile(observed_scores, (N, 1)),
        epsilon_num=0.10,
        tv_bound_after_burn_in=0.0,
    )

    assert result["status"] == "CONDITIONAL_IUT_JOINT_ABSTAIN"
    for arm in ("same_budget_slsqp", "degree4_chebyshev"):
        contrast = result["contrast_tests"][arm]
        assert contrast["lower_bound_before_numerical_margin"] > 0.0
        assert contrast["score_evaluation_error_margin"] == pytest.approx(19.0 / 9.0 * 0.10)
        assert contrast["lower_bound"] < 0.0


def test_iut_diagnostic_binds_source_and_artifact_hashes(tmp_path):
    output = tmp_path / "d06-iut"
    summary = build_iut_diagnostic(output)
    assert summary["synthetic_cases"] == 8
    assert summary["physical_score"] is None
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
