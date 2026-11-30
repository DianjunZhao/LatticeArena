"""Decision-only intersection-union test for Optimize bounded block-risk.

This is an optional CPU reducer for the joint statement that trainable-W risk
is positive and beats both fixed comparators by ``r_star``. It does not return
risk intervals or replace the three-event simultaneous interval route.
"""
from __future__ import annotations

import math
import re
from fractions import Fraction
from typing import Any

import numpy as np

from core.numerics import as_finite_real, as_real_float_array

from .bounded_block_risk import ARMS, R_STAR
from .bounded_block_risk_markov import markov_bernstein_radius


_SHA256_RE = re.compile(r"^[0-9a-f]{64}$")


def _contrast_roundoff_margin(blocks: int, radius: float) -> float:
    """Conservative float64 margin for contrast construction and reduction.

    The score receipt covers per-arm score evaluation. This separate margin
    covers the binary64 representation of 10/9, one multiplication and
    subtraction per block, a standard gamma_n reduction bound, division by n,
    and evaluation of the closed-form Markov radius. A production numerical
    receipt must still verify the runtime's arithmetic assumptions.
    """
    unit_roundoff = np.finfo(np.float64).eps / 2.0
    min_subnormal = float(np.nextafter(0.0, 1.0))
    n_u = blocks * unit_roundoff
    if n_u >= 0.5:
        return math.inf
    gamma_n = n_u / (1.0 - n_u)
    r_float = float(R_STAR)
    r_repr = float(abs(Fraction.from_float(r_float) - Fraction(10, 9)))
    per_block = (
        r_repr
        + unit_roundoff * r_float
        + unit_roundoff * (1.0 + r_float + unit_roundoff * r_float)
        + 2.0 * min_subnormal
    )
    reduction = gamma_n * (1.0 + r_float) + unit_roundoff * (1.0 + r_float)
    radius_eval = 32.0 * unit_roundoff * max(1.0, abs(radius))
    margin = per_block + reduction + radius_eval + 4.0 * min_subnormal
    return float(np.nextafter(margin, math.inf))


def bounded_block_risk_iut_decision(
    block_scores: object,
    *,
    block_ids_by_arm: object,
    gamma_ps_lower: float | None,
    tv_bound_after_burn_in: float,
    burn_in_blocks: int,
    epsilon_num: float,
    numerical_error_receipt_sha256: str,
    alpha_total: float = 0.05,
    arm_failure_mask: object | None = None,
) -> dict[str, Any]:
    """Return a conditional pass/abstain for a joint bounded-risk claim.

    The denominator null is special because scores are nonnegative: under a
    stationary law with ``E[X_W] == 0``, ``X_W`` is zero almost surely. A
    planned block with observed ``X_W > epsilon_num`` is therefore a positive
    denominator witness, conditional on the caller's absolute score-roundoff
    bound. The two contrast tests each use the full stationary score budget
    ``alpha_total - TV``. Each contrast LCB also subtracts
    ``(1+r_star)*epsilon_num`` for per-arm score error and a separate float64
    contrast/reduction margin. Under the composite joint null, one fixed true null
    component controls false joint release; adding the one full-path TV cost
    gives ``alpha_total``. This IUT produces no risk or ratio interval.

    The ID matrix is required so every arm's row in a paired contrast is tied
    to the same macroblock. Solver failures remain in the planned denominator
    and must already carry score 1 for that arm.
    """
    scores = as_real_float_array(block_scores, name="block_scores")
    ids = np.asarray(block_ids_by_arm)
    if scores.ndim != 2 or scores.shape[1] != len(ARMS):
        raise ValueError("block_scores must have shape (blocks, 3 arms)")
    if not np.isfinite(scores).all() or np.any(scores < 0.0) or np.any(scores > 1.0):
        raise ValueError("block_scores must be finite and lie in [0, 1]")
    n = int(scores.shape[0])
    if ids.shape != scores.shape or ids.dtype.kind not in "iu":
        raise ValueError("block_ids_by_arm must be an integer matrix matching block_scores")
    if arm_failure_mask is None:
        failures = np.zeros(scores.shape, dtype=bool)
    else:
        failures = np.asarray(arm_failure_mask)
        if failures.dtype.kind != "b" or failures.shape != scores.shape:
            raise ValueError("arm_failure_mask must be boolean with shape matching block_scores")
        if np.any(scores[failures] != 1.0):
            raise ValueError("failed arm blocks must carry maximum loss score 1")

    alpha = as_finite_real(alpha_total, name="alpha_total")
    tv = as_finite_real(tv_bound_after_burn_in, name="tv_bound_after_burn_in")
    epsilon = as_finite_real(epsilon_num, name="epsilon_num")
    if not 0.0 < alpha < 1.0:
        raise ValueError("alpha_total must be finite and in (0, 1)")
    if not 0.0 <= tv <= 1.0:
        raise ValueError("tv_bound_after_burn_in must be finite and in [0, 1]")
    if epsilon < 0.0:
        raise ValueError("epsilon_num must be finite and nonnegative")
    if (isinstance(burn_in_blocks, bool) or not isinstance(burn_in_blocks, int)
            or burn_in_blocks < 0):
        raise ValueError("burn_in_blocks must be a nonnegative integer")
    if (not isinstance(numerical_error_receipt_sha256, str)
            or not _SHA256_RE.fullmatch(numerical_error_receipt_sha256)):
        raise ValueError("numerical_error_receipt_sha256 must be a lowercase SHA-256")

    failure_counts = {
        arm: int(np.count_nonzero(failures[:, index]))
        for index, arm in enumerate(ARMS)
    }
    common: dict[str, Any] = {
        "schema": "optimize-bounded-block-risk-iut-v1",
        "estimand": "decision-only joint claim for bounded block-risk and both fixed D06 contrasts",
        "decision_scope": "joint pass/abstain only; no risk interval and no ratio interval",
        "r_star": R_STAR,
        "alpha_total": alpha,
        "alpha_stationary_per_true_null_component": None,
        "tv_probability_cost_once": tv,
        "tv_payment_scope": "one full scored-path law event",
        "gamma_ps_lower_assumed": gamma_ps_lower,
        "burn_in_blocks_excluded_from_scored_denominator": burn_in_blocks,
        "epsilon_num": epsilon,
        "numerical_error_receipt_sha256": numerical_error_receipt_sha256,
        "planned_scored_blocks": n,
        "paired_macroblock_denominator": {
            "planned": n, "valid": n, "failed": 0, "abstained": 0,
        },
        "algorithm_failure_counts": failure_counts,
        "certified": False,
        "physical_score": None,
        "ratio_interval": None,
        "data_access": "caller-supplied finite score and ID arrays only; this helper reads no files",
        "assumptions": [
            "all three arm scores are the frozen bounded block-risk map and each row is one paired macroblock",
            "the scored macroblock states are a homogeneous stationary-law Markov chain with the supplied pseudo-gap lower bound",
            "the scored-path initial law is within the supplied TV bound of stationarity",
            "the numerical error receipt bounds the absolute score evaluation error by epsilon_num",
            "epsilon_num bounds each arm score separately; contrast propagation uses (1+r_star)*epsilon_num",
            "the reported float64 margin covers affine contrast and reduction under IEEE-754 assumptions",
            "failed assigned arm runs remain in the denominator with score 1",
            "reference, candidate selection, and all score maps are frozen before the scored path",
        ],
    }

    if n == 0:
        return _abstain(
            common, "ABSTAIN_NO_SCORED_BLOCKS", planned_components=3,
            paired_valid=0, paired_abstained=0,
        )
    ids_match = all(np.array_equal(ids[:, 0], ids[:, index]) for index in (1, 2))
    ids_unique = all(np.unique(ids[:, index]).size == n for index in range(3))
    if not ids_match or not ids_unique:
        common["paired_macroblock_denominator"] = {
            "planned": n, "valid": 0, "failed": 0, "abstained": n,
        }
        return _abstain(
            common, "ABSTAIN_PAIRED_BLOCK_ID_MISMATCH", planned_components=3,
            paired_valid=0, paired_abstained=n,
            id_columns_match=ids_match, id_columns_unique=ids_unique,
        )
    if gamma_ps_lower is None:
        return _abstain(
            common, "ABSTAIN_MISSING_BLOCK_CHAIN_GAP_RECEIPT", planned_components=3,
            paired_valid=n, paired_abstained=0,
        )
    gamma = as_finite_real(gamma_ps_lower, name="gamma_ps_lower")
    if not 0.0 < gamma <= 1.0:
        raise ValueError("gamma_ps_lower must be finite and in (0, 1]")
    alpha_stationary = alpha - tv
    if alpha_stationary <= 0.0:
        return _abstain(
            common, "ABSTAIN_TV_BUDGET_EXHAUSTS_ALPHA", planned_components=3,
            paired_valid=n, paired_abstained=0,
        )

    radius = markov_bernstein_radius(
        blocks=n,
        gamma_ps_lower=gamma,
        alpha=alpha_stationary,
        lower=-R_STAR,
        upper=1.0,
    )
    contrast_results: dict[str, Any] = {}
    floating_point_margin = _contrast_roundoff_margin(n, radius)
    for index, arm in ((1, ARMS[1]), (2, ARMS[2])):
        contrast = scores[:, index] - R_STAR * scores[:, 0]
        mean = float(np.mean(contrast))
        score_error_margin = (1.0 + R_STAR) * epsilon
        nominal_lower = mean - radius
        lower = float(np.nextafter(
            nominal_lower - score_error_margin - floating_point_margin,
            -math.inf,
        ))
        contrast_results[arm] = {
            "sample_mean": mean,
            "support": [-R_STAR, 1.0],
            "family_size_for_fixed_null_component": 1,
            "alpha_stationary": alpha_stationary,
            "radius": radius,
            "lower_bound_before_numerical_margin": nominal_lower,
            "score_evaluation_error_margin": score_error_margin,
            "float64_contrast_and_reduction_margin": floating_point_margin,
            "lower_bound": lower,
            "pass": lower > 0.0,
        }
    positive_witness_rows = np.flatnonzero(scores[:, 0] > epsilon)
    positive_witness = positive_witness_rows.size > 0
    comparison_passes = {
        arm: item["pass"] for arm, item in contrast_results.items()
    }
    joint_pass = positive_witness and all(comparison_passes.values())
    common.update({
        "status": "CONDITIONAL_IUT_JOINT_PASS" if joint_pass
        else "CONDITIONAL_IUT_JOINT_ABSTAIN",
        "alpha_stationary_per_true_null_component": alpha_stationary,
        "iut_multiplicity_rule": (
            "no division by two contrasts; joint release implies rejection of one fixed true null component"
        ),
        "false_joint_release_bound_under_any_fixed_null_component": min(
            1.0, alpha_stationary + tv,
        ),
        "positive_denominator_witness": {
            "observed": bool(positive_witness),
            "epsilon_num": epsilon,
            "witness_block_ids": ids[positive_witness_rows, 0].tolist(),
            "interpretation": (
                "positive X_W proves E[X_W]>0 under stationarity when the numerical-error bound holds"
            ),
        },
        "contrast_tests": contrast_results,
        "decision_denominators": {
            "planned_components": 3,
            "evaluated_components": 3,
            "positive_denominator_witness": int(positive_witness),
            "contrast_components_passed": int(sum(comparison_passes.values())),
            "joint_released": int(joint_pass),
            "abstained": int(not joint_pass),
        },
    })
    return common


def _abstain(
    common: dict[str, Any],
    status: str,
    *,
    planned_components: int,
    paired_valid: int,
    paired_abstained: int,
    **extra: Any,
) -> dict[str, Any]:
    return {
        **common,
        "status": status,
        "decision_denominators": {
            "planned_components": planned_components,
            "evaluated_components": 0,
            "positive_denominator_witness": 0,
            "contrast_components_passed": 0,
            "joint_released": 0,
            "abstained": planned_components,
        },
        "paired_macroblock_denominator": {
            "planned": common["planned_scored_blocks"],
            "valid": paired_valid,
            "failed": 0,
            "abstained": paired_abstained,
        },
        **extra,
    }
