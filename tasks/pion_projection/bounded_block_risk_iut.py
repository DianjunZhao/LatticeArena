"""Decision-only intersection-union route for bounded Pion block scores.

This helper tests one joint claim: every predeclared comparator exceeds the
score threshold at the fixed physical target. It does not return simultaneous
confidence bands over the prediction domain. The random anchor set may depend
on the score path because, when it covers the fixed target, joint release is
a subset of the pointwise rejection event for any true null comparator.
"""
from __future__ import annotations

import math
from fractions import Fraction
from typing import Any

import numpy as np

from core.numerics import as_finite_real, as_real_float_array
from .bounded_block_risk_endpoint_markov import _interval, _sha256
from .bounded_block_risk_markov_gap import _validate_alpha_allocation
from .bounded_block_risk_markov_varying import (
    markov_time_varying_score_lcb_from_gap_bound,
)
from .bounded_block_risk_setwise import _normalized_difference


def iut_joint_markov_score_decision(
    reference_values: object,
    candidate_values: object,
    *,
    valid_blocks: object,
    target_interval: object,
    prediction_domain: object,
    target_domain_policy: str,
    score_scale_R: float,
    gamma_ps_lower: float,
    alpha_score: float,
    alpha_anchor: float,
    alpha_total: float,
    initial_law_mode: str,
    burn_in_blocks: int,
    initial_law_tv_bound: float,
    anchor_score_shift_bound: float,
    gamma_ps_lower_receipt_sha256: str,
    dependence_evidence_receipt_sha256: str,
    block_chain_receipt_sha256: str,
    initial_law_receipt_sha256: str,
    anchor_shift_receipt_sha256: str,
    score_schedule_receipt_sha256: str,
    target_set_coverage_receipt_sha256: str,
    prediction_domain_receipt_sha256: str,
    threshold: float = 0.05,
) -> dict[str, Any]:
    """Return a decision-only IUT result for a random common target interval.

    At a fixed true target ``m_star``, if comparator ``j0`` is null, then
    releasing all comparisons while ``m_star`` lies in the reported target
    interval implies that the pointwise test for ``(j0, m_star)`` rejected.
    Thus the joint false-release probability is at most ``alpha_score`` on the
    score event, plus ``alpha_anchor`` for target-set noncoverage. No factor of
    the number of comparisons is applied. The score is affine in its target
    argument on the fixed support domain, and the support-gap Markov radius is
    target-independent, so only the two target-set endpoints need evaluation.

    The returned endpoint values are decision statistics, not simultaneous
    confidence bands. Hashes bind caller-supplied evidence identifiers only;
    all physics and coverage receipts remain unverified here.
    """
    reference = as_real_float_array(reference_values, name="reference_values")
    candidate = as_real_float_array(candidate_values, name="candidate_values")
    valid = np.asarray(valid_blocks)
    if (reference.ndim != 2 or reference.shape[0] == 0
            or reference.shape[1] == 0):
        raise ValueError(
            "reference_values must have shape (planned_blocks, comparisons)"
        )
    if candidate.shape != reference.shape:
        raise ValueError("candidate_values must match reference_values")
    if valid.shape != (reference.shape[0],) or valid.dtype != np.bool_:
        raise ValueError("valid_blocks must be a matching boolean vector")
    if (not np.isfinite(reference[valid]).all()
            or not np.isfinite(candidate[valid]).all()):
        raise ValueError("valid-block predictions must be finite")

    target_lower, target_upper = _interval(
        target_interval, name="target_interval",
    )
    domain_lower, domain_upper = _interval(
        prediction_domain, name="prediction_domain",
    )
    if domain_lower >= domain_upper:
        raise ValueError("prediction_domain must have positive width")
    if target_domain_policy not in {
        "external_mstar_domain_receipt",
        "coverage_interval_subset_of_domain",
    }:
        raise ValueError(
            "target_domain_policy must be external_mstar_domain_receipt or "
            "coverage_interval_subset_of_domain"
        )
    threshold_value = as_finite_real(threshold, name="threshold")
    scale = as_finite_real(score_scale_R, name="score_scale_R")
    if (scale <= 0.0 or not math.isfinite(scale * scale)
            or scale * scale <= 0.0):
        raise ValueError("score_scale_R must have a finite, positive square")
    domain_width = Fraction(str(domain_upper)) - Fraction(str(domain_lower))
    if domain_width > Fraction(str(scale)):
        raise ValueError("prediction_domain width must not exceed score_scale_R")
    if (np.any(reference[valid] < domain_lower)
            or np.any(reference[valid] > domain_upper)
            or np.any(candidate[valid] < domain_lower)
            or np.any(candidate[valid] > domain_upper)):
        raise ValueError("valid predictions must lie inside prediction_domain")

    target_receipt = _sha256(
        target_set_coverage_receipt_sha256,
        name="target_set_coverage_receipt_sha256",
    )
    domain_receipt = _sha256(
        prediction_domain_receipt_sha256,
        name="prediction_domain_receipt_sha256",
    )
    _validate_alpha_allocation(
        alpha_score=alpha_score,
        alpha_anchor=alpha_anchor,
        alpha_total=alpha_total,
    )
    gamma = as_finite_real(gamma_ps_lower, name="gamma_ps_lower")
    if not 0.0 < gamma <= 1.0:
        raise ValueError("gamma_ps_lower must be finite and in (0, 1]")
    tv = as_finite_real(initial_law_tv_bound, name="initial_law_tv_bound")
    if not 0.0 <= tv <= 1.0:
        raise ValueError("initial_law_tv_bound must be finite and in [0, 1]")
    shift = as_finite_real(
        anchor_score_shift_bound, name="anchor_score_shift_bound",
    )
    if shift < 0.0:
        raise ValueError("anchor_score_shift_bound must be nonnegative")
    if (not isinstance(initial_law_mode, str)
            or initial_law_mode not in {"stationary", "post_burn_in_tv"}):
        raise ValueError("initial_law_mode must be stationary or post_burn_in_tv")
    if (isinstance(burn_in_blocks, bool) or not isinstance(burn_in_blocks, int)
            or burn_in_blocks < 0):
        raise ValueError("burn_in_blocks must be a nonnegative integer")
    if initial_law_mode == "stationary" and (burn_in_blocks != 0 or tv != 0.0):
        raise ValueError("stationary initial law requires zero burn-in and zero TV bound")
    for value, name in (
        (gamma_ps_lower_receipt_sha256, "gamma_ps_lower_receipt_sha256"),
        (dependence_evidence_receipt_sha256, "dependence_evidence_receipt_sha256"),
        (block_chain_receipt_sha256, "block_chain_receipt_sha256"),
        (initial_law_receipt_sha256, "initial_law_receipt_sha256"),
        (anchor_shift_receipt_sha256, "anchor_shift_receipt_sha256"),
        (score_schedule_receipt_sha256, "score_schedule_receipt_sha256"),
    ):
        _sha256(value, name=name)
    n_blocks, n_comparisons = reference.shape
    intersection = (
        max(target_lower, domain_lower),
        min(target_upper, domain_upper),
    )
    target_interval_contained = (
        target_lower >= domain_lower and target_upper <= domain_upper
    )
    domain_abstention = (
        target_domain_policy == "coverage_interval_subset_of_domain"
        and not target_interval_contained
    )
    no_valid = not np.any(valid)

    comparisons: list[dict[str, Any]] = []
    if not no_valid and not domain_abstention and intersection[0] <= intersection[1]:
        for comparison in range(n_comparisons):
            endpoint_rows = []
            for target in intersection:
                scores = np.full(n_blocks, -1.0, dtype=float)
                for index in np.flatnonzero(valid):
                    scores[index] = _normalized_difference(
                        target,
                        float(reference[index, comparison]),
                        float(candidate[index, comparison]),
                        scale,
                    )
                bound = markov_time_varying_score_lcb_from_gap_bound(
                    scores,
                    valid_blocks=valid,
                    gamma_ps_lower=gamma,
                    family=1,
                    alpha_score=alpha_score,
                    alpha_anchor=alpha_anchor,
                    alpha_total=alpha_total,
                    initial_law_mode=initial_law_mode,
                    burn_in_blocks=burn_in_blocks,
                    initial_law_tv_bound=tv,
                    anchor_score_shift_bound=shift,
                    gamma_ps_lower_receipt_sha256=gamma_ps_lower_receipt_sha256,
                    dependence_evidence_receipt_sha256=dependence_evidence_receipt_sha256,
                    block_chain_receipt_sha256=block_chain_receipt_sha256,
                    initial_law_receipt_sha256=initial_law_receipt_sha256,
                    anchor_shift_receipt_sha256=anchor_shift_receipt_sha256,
                    score_schedule_receipt_sha256=score_schedule_receipt_sha256,
                )
                endpoint_rows.append({
                    "target": target,
                    "sample_mean": bound["planned_mean"],
                    "pointwise_lcb": bound["normalized_lower_bound"],
                    "radius": bound["radius"],
                    "family_size": 1,
                    "stationary_alpha": bound["stationary_alpha"],
                    "familywise_tv_cost": bound["familywise_tv_cost"],
                    "mean_shift_penalty": bound["initial_law_mean_shift_penalty"],
                    "status": bound["status"],
                })
            # The support-gap radius and additive penalties do not depend on
            # target. Enforce that premise before taking the affine endpoint
            # minimum used by the decision-only IUT.
            if (endpoint_rows[0]["radius"] != endpoint_rows[1]["radius"]
                    or endpoint_rows[0]["stationary_alpha"]
                    != endpoint_rows[1]["stationary_alpha"]
                    or endpoint_rows[0]["mean_shift_penalty"]
                    != endpoint_rows[1]["mean_shift_penalty"]):
                raise ArithmeticError(
                    "pointwise IUT endpoints must share one Markov radius and error ledger"
                )
            lower_envelope = min(
                float(row["pointwise_lcb"]) for row in endpoint_rows
            )
            comparisons.append({
                "comparison_index": comparison,
                "target_interval_endpoint_tests": endpoint_rows,
                "decision_lower_envelope": lower_envelope,
                "threshold": threshold_value,
                "threshold_exceeded": lower_envelope > threshold_value,
            })

    if no_valid:
        status = "ABSTAIN_NO_VALID_BLOCKS"
    elif domain_abstention:
        status = "ABSTAIN_TARGET_SET_NOT_CONTAINED_IN_DOMAIN"
    elif intersection[0] > intersection[1]:
        status = "ABSTAIN_TARGET_SET_DISJOINT_FROM_DOMAIN"
    elif all(row["threshold_exceeded"] for row in comparisons):
        status = "CONDITIONAL_IUT_JOINT_PASS"
    else:
        status = "CONDITIONAL_IUT_JOINT_ABSTAIN"

    passed = sum(bool(row["threshold_exceeded"]) for row in comparisons)
    decision_valid = bool(comparisons)
    tv_cost = tv
    return {
        "schema": "pion-bounded-block-risk-pointwise-iut-v1",
        "status": status,
        "estimand": "joint decision that all predeclared bounded-score comparisons exceed threshold at fixed m_star",
        "decision_scope": "joint pass/abstain only; no simultaneous confidence band over the prediction domain",
        "fixed_prediction_domain": [domain_lower, domain_upper],
        "target_interval": [target_lower, target_upper],
        "target_domain_policy": target_domain_policy,
        "target_interval_contained_in_domain": target_interval_contained,
        "target_set_intersection": (
            None if intersection[0] > intersection[1] else list(intersection)
        ),
        "prediction_domain_receipt_sha256": domain_receipt,
        "target_set_coverage_receipt_sha256": target_receipt,
        "target_set_score_independence_required": False,
        "target_set_coverage": "caller-supplied marginal coverage; not verified here",
        "score_family_size_per_pointwise_test": 1,
        "iut_component_count": n_comparisons,
        "alpha_allocation": {
            "pointwise_score_alpha": float(alpha_score),
            "initial_law_tv_cost_for_pointwise_test": tv_cost,
            "score_false_release_bound": float(alpha_score),
            "anchor_miss_bound": float(alpha_anchor),
            "joint_false_release_bound": float(alpha_score + alpha_anchor),
            "total_alpha": float(alpha_total),
            "multiplicity_division": "none; intersection-union logic tests the fixed true null component",
            "finite_plan_mean_shift_penalty": 2.0 * tv_cost,
        },
        "comparisons": comparisons,
        "decision_denominators": {
            "planned_comparisons": n_comparisons,
            "evaluated_comparisons": len(comparisons),
            "threshold_exceeded": passed,
            "not_exceeded": len(comparisons) - passed,
            "abstained": n_comparisons - len(comparisons),
        },
        "block_denominators": {
            "planned_blocks": int(n_blocks),
            "valid_blocks": int(valid.sum()),
            "failed_blocks": int(n_blocks - valid.sum()),
        },
        "confidence_coverage": None,
        "certified": False,
        "physical_score": None,
        "data_access": "none",
        "assumptions": [
            "the physical m_star is a fixed parameter, not a random draw from the anchor procedure",
            "the full random target interval has caller-supplied marginal coverage at least 1-alpha_anchor",
            "the complete target interval lies in the prediction domain, or an external m_star-in-domain receipt is supplied",
            "candidate identities, predictions, score maps, and failure mask are fixed before confirmation scoring",
            "scores are affine in m_star on the fixed support domain and the support-gap Markov radius is target-independent",
            "Markov pseudo-gap, initial-law TV, score-schedule, anchor-shift, and source receipts apply",
            "receipt hashes identify evidence only and are not authenticated here",
        ],
        "text_flow": [
            "freeze all comparison maps and the planned failure mask",
            "obtain full target interval A_star with marginal coverage 1-alpha_anchor",
            "require A_star subset of the fixed prediction domain or reviewed external target support",
            "for each fixed comparison, compute pointwise Markov LCBs at A_star endpoints with family size one",
            "take the minimum endpoint LCB; affine score and target-independent radius cover A_star for the decision only",
            "joint release implies rejection at a fixed true null component; combine alpha_score and alpha_anchor by a union bound",
            "report joint pass/abstain, never an all-domain confidence band",
        ],
    }
