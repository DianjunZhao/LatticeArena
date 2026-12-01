from __future__ import annotations

from fractions import Fraction

import numpy as np
import pytest

from tasks.optimize_gaussian.bounded_block_risk import ARMS, R_STAR
from tasks.optimize_gaussian.bounded_block_risk import bounded_block_scores
from tasks.optimize_gaussian.d06_reference_f0_robust import (
    _extreme_loss_sum,
    _loss,
    reference_box_block_lower_envelopes,
    reference_robust_iut_decision,
)


def _loss_float(q: float, scale: float) -> float:
    return min((q / scale - 1.0) ** 2, 1.0)


def _fixture() -> tuple[np.ndarray, np.ndarray]:
    q = np.array([
        [[1.05, 1.10, 1.15, 1.20], [1.40, 1.45, 1.50, 1.55], [1.32, 1.38, 1.42, 1.48]],
        [[1.08, 1.12, 1.18, 1.22], [1.44, 1.48, 1.53, 1.58], [1.35, 1.40, 1.45, 1.50]],
        [[1.02, 1.09, 1.17, 1.19], [1.38, 1.47, 1.52, 1.56], [1.30, 1.36, 1.44, 1.49]],
    ], dtype=np.float64)
    bounds = np.array([
        [0.93, 1.06], [0.88, 1.12], [0.96, 1.08], [0.90, 1.15],
    ], dtype=np.float64)
    return q, bounds


def test_piecewise_fraction_extremum_matches_dense_reference():
    terms = (
        (Fraction.from_float(1.47), Fraction(1)),
        (Fraction.from_float(1.13), -Fraction(10, 9)),
    )
    lower_s, upper_s = 0.58, 1.41
    lower_x = Fraction(1, 1) / Fraction.from_float(upper_s)
    upper_x = Fraction(1, 1) / Fraction.from_float(lower_s)
    exact_min = _extreme_loss_sum(
        terms, x_lower=lower_x, x_upper=upper_x, sense="min",
    )
    grid = np.linspace(lower_s, upper_s, 100_001)
    grid_min = min(
        _loss_float(1.47, float(s)) - R_STAR * _loss_float(1.13, float(s))
        for s in grid
    )
    exact_float = float(exact_min)
    assert exact_float <= grid_min + 2e-15
    assert grid_min - exact_float < 2e-8


def test_blockwise_box_envelope_is_below_every_shared_reference_draw():
    q, bounds = _fixture()
    result = reference_box_block_lower_envelopes(q, f0_scale_bounds=bounds)
    rng = np.random.default_rng(20261202)
    for _ in range(30):
        scale = rng.uniform(bounds[:, 0], bounds[:, 1])
        for block in range(q.shape[0]):
            w_risk = np.mean([_loss_float(q[block, 0, t], scale[t]) for t in range(4)])
            assert result["blockwise_trainable_risk_lower"][block] <= w_risk + 2e-15
            for arm in (ARMS[1], ARMS[2]):
                contrast = np.mean([
                    _loss_float(q[block, ARMS.index(arm), t], scale[t])
                    - R_STAR * _loss_float(q[block, 0, t], scale[t])
                    for t in range(4)
                ])
                assert result["blockwise_contrast_lower"][arm][block] <= contrast + 2e-15


def test_time_box_hull_is_below_the_common_scale_diagonal():
    q, _ = _fixture()
    half_width = 0.2
    box_result = reference_box_block_lower_envelopes(
        q,
        f0_scale_bounds=np.tile([1.0 - half_width, 1.0 + half_width], (4, 1)),
    )
    grid = np.linspace(1.0 - half_width, 1.0 + half_width, 201)
    for arm in (ARMS[1], ARMS[2]):
        point_contrasts = []
        for scale in grid:
            risks = bounded_block_scores(q / scale).mean(axis=0)
            point_contrasts.append(risks[ARMS.index(arm)] - R_STAR * risks[0])
        assert box_result["empirical_contrast_lower"][arm] <= min(point_contrasts) + 2e-15


def test_each_time_uses_one_shared_reference_for_paired_contrast():
    q_arm = Fraction.from_float(1.47)
    q_w = Fraction.from_float(1.13)
    lo_s, hi_s = 0.7, 1.3
    x_lo = Fraction(1, 1) / Fraction.from_float(hi_s)
    x_hi = Fraction(1, 1) / Fraction.from_float(lo_s)
    paired = _extreme_loss_sum(
        ((q_arm, Fraction(1)), (q_w, -Fraction(10, 9))),
        x_lower=x_lo, x_upper=x_hi, sense="min",
    )
    independently_varied = (
        _extreme_loss_sum(((q_arm, Fraction(1)),), x_lower=x_lo, x_upper=x_hi, sense="min")
        - Fraction(10, 9) * _extreme_loss_sum(
            ((q_w, Fraction(1)),), x_lower=x_lo, x_upper=x_hi, sense="max",
        )
    )
    assert paired > independently_varied
    assert _loss(q_arm, x_lo) == min((q_arm * x_lo - 1) ** 2, Fraction(1))


def test_failed_arms_keep_unit_score_inside_f0_envelope():
    q, bounds = _fixture()
    q[0, 0, :] = np.nan
    q[0, 1, :] = np.nan
    failures = np.zeros((q.shape[0], 3), dtype=bool)
    failures[0, 0:2] = True
    result = reference_box_block_lower_envelopes(
        q, f0_scale_bounds=bounds, arm_failure_mask=failures,
    )
    assert result["blockwise_trainable_risk_lower"][0] == 1.0
    assert result["blockwise_contrast_lower"][ARMS[1]][0] == pytest.approx(1.0 - R_STAR)
    assert result["failed_arm_counts"][ARMS[0]] == 1
    assert result["failed_arm_counts"][ARMS[1]] == 1


def test_reference_alpha_and_iut_denominators_are_separate():
    q, bounds = _fixture()
    decision = reference_robust_iut_decision(
        q,
        f0_scale_bounds=bounds,
        block_ids=np.array([10, 20, 30], dtype=np.int64),
        f0_confidence_set_receipt_sha256="a" * 64,
        reference_score_independence_receipt_sha256="b" * 64,
        numerical_error_receipt_sha256="c" * 64,
        alpha_reference=0.01,
        gamma_ps_lower=0.4,
        tv_bound_after_burn_in=0.002,
        burn_in_blocks=0,
        epsilon_num=1e-8,
        alpha_total=0.05,
    )
    assert decision["alpha_ledger"]["reference_set_miss"] == pytest.approx(0.01)
    assert decision["alpha_ledger"]["stationary_markov_iut"] == pytest.approx(0.038)
    assert decision["alpha_ledger"]["path_tv_once"] == pytest.approx(0.002)
    assert decision["alpha_ledger"]["total"] == pytest.approx(0.05)
    assert decision["alpha_ledger"]["IUT_comparator_multiplicity_division"] == 1
    assert decision["physical_score"] is None
    assert decision["certified"] is False
    assert len(decision["assumptions"]) == 7
    assert decision["status"].startswith("CONDITIONAL_F0_ROBUST_IUT_")


def test_missing_independence_receipt_abstains_closed():
    q, bounds = _fixture()
    decision = reference_robust_iut_decision(
        q,
        f0_scale_bounds=bounds,
        block_ids=np.array([10, 20, 30], dtype=np.int64),
        f0_confidence_set_receipt_sha256="a" * 64,
        reference_score_independence_receipt_sha256=None,
        numerical_error_receipt_sha256="c" * 64,
        alpha_reference=0.01,
        gamma_ps_lower=0.4,
        tv_bound_after_burn_in=0.002,
        burn_in_blocks=0,
        epsilon_num=1e-8,
        alpha_total=0.05,
    )
    assert decision["status"] == "ABSTAIN_MISSING_OR_MALFORMED_RECEIPT"
    assert decision["missing_or_malformed_receipts"] == [
        "reference_score_independence_receipt_sha256",
    ]
    assert decision["decision_denominators"]["evaluated_components"] == 0


def test_positive_f0_scale_bounds_required():
    q, bounds = _fixture()
    bounds[2, 0] = 0.0
    with pytest.raises(ValueError, match="strictly positive"):
        reference_box_block_lower_envelopes(q, f0_scale_bounds=bounds)
