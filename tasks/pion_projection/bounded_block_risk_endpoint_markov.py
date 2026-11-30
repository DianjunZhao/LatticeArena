"""Endpoint-uniform Markov LCB over a random common target interval.

The fixed-domain endpoint event bounds every target when predictions and the
failure mask are target-invariant and clipping is inactive over that domain.
The target interval may depend on the score data if its marginal coverage is
valid; the resulting confidence statement uses a union bound.
"""
from __future__ import annotations

import math
from fractions import Fraction
from typing import Any

import numpy as np

from core.numerics import as_finite_real, as_real_float_array
from .bounded_block_risk_markov_varying import (
    markov_time_varying_score_lcb_from_gap_bound,
)
from .bounded_block_risk_setwise import _normalized_difference


def _interval(value: object, *, name: str) -> tuple[float, float]:
    if not isinstance(value, (list, tuple)) or len(value) != 2:
        raise ValueError(f"{name} must be a two-element [lower, upper] interval")
    lower = as_finite_real(value[0], name=f"{name}.lower")
    upper = as_finite_real(value[1], name=f"{name}.upper")
    if lower > upper:
        raise ValueError(f"{name} lower endpoint exceeds its upper endpoint")
    return lower, upper


def _sha256(value: object, *, name: str) -> str:
    if (not isinstance(value, str) or len(value) != 64
            or any(character not in "0123456789abcdef" for character in value)):
        raise ValueError(f"{name} must be a lowercase SHA-256 hex string")
    return value


def _interpolate_lower(
    target: float,
    domain: tuple[float, float],
    endpoint_lcbs: tuple[float, float],
) -> float:
    """Interpolate exact binary-float inputs and round the LCB downward."""
    lo, hi = domain
    flo, fhi = Fraction.from_float(lo), Fraction.from_float(hi)
    lam = (Fraction.from_float(target) - flo) / (fhi - flo)
    exact_value = ((1 - lam) * Fraction.from_float(endpoint_lcbs[0])
                   + lam * Fraction.from_float(endpoint_lcbs[1]))
    result = float(exact_value)
    if Fraction.from_float(result) > exact_value:
        result = math.nextafter(result, -math.inf)
    return result


def endpoint_uniform_markov_score_lcb(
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
    """Return endpoint LCBs for arrays shaped (planned blocks, comparisons).

    Each valid reference/candidate prediction and the common target must lie in
    the fixed prediction domain. Its width must be no greater than R, so the
    normalized squared-error contrast is in [-1,1] and clipping is inactive.
    Failed blocks remain -1. The two fixed endpoint bounds for each comparison
    use one simultaneous family of size 2F. ``target_domain_policy`` makes
    explicit whether the caller relies on an external proof that the true
    target lies in the domain or uses coverage of a wholly contained random
    target interval to imply that fact.

    Hashes are syntax-checked identifiers only. This helper does not validate
    target-set coverage, source authority, chain assumptions, or physics, and
    always leaves physical_score unset.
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
    if target_domain_policy not in {
        "external_mstar_domain_receipt",
        "coverage_interval_subset_of_domain",
    }:
        raise ValueError(
            "target_domain_policy must be external_mstar_domain_receipt or "
            "coverage_interval_subset_of_domain"
        )
    threshold_value = as_finite_real(threshold, name="threshold")
    domain_lower, domain_upper = _interval(
        prediction_domain, name="prediction_domain",
    )
    if domain_lower >= domain_upper:
        raise ValueError("prediction_domain must have positive width")
    scale = as_finite_real(score_scale_R, name="score_scale_R")
    if (scale <= 0.0 or not math.isfinite(scale * scale)
            or scale * scale <= 0.0):
        raise ValueError("score_scale_R must have a finite, positive square")
    # Protocol metadata uses decimal literals (for example 0.1, 3.0, 2.9).
    # Compare their shortest round-trip decimal forms so the intended equality
    # 3.0 - 0.1 == 2.9 is not rejected by binary representation noise.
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

    n_blocks, n_comparisons = reference.shape
    family = 2 * n_comparisons
    route = {
        "gamma_ps_lower": gamma_ps_lower,
        "family": family,
        "alpha_score": alpha_score,
        "alpha_anchor": alpha_anchor,
        "alpha_total": alpha_total,
        "initial_law_mode": initial_law_mode,
        "burn_in_blocks": burn_in_blocks,
        "initial_law_tv_bound": initial_law_tv_bound,
        "anchor_score_shift_bound": anchor_score_shift_bound,
        "gamma_ps_lower_receipt_sha256": gamma_ps_lower_receipt_sha256,
        "dependence_evidence_receipt_sha256": dependence_evidence_receipt_sha256,
        "block_chain_receipt_sha256": block_chain_receipt_sha256,
        "initial_law_receipt_sha256": initial_law_receipt_sha256,
        "anchor_shift_receipt_sha256": anchor_shift_receipt_sha256,
        "score_schedule_receipt_sha256": score_schedule_receipt_sha256,
    }

    endpoint_rows: list[list[dict[str, Any]]] = [
        [] for _ in range(n_comparisons)
    ]
    for j in range(n_comparisons):
        for side, target in (
            ("lower", domain_lower),
            ("upper", domain_upper),
        ):
            scores = np.full(n_blocks, -1.0, dtype=float)
            for i in np.flatnonzero(valid):
                scores[i] = _normalized_difference(
                    target, float(reference[i, j]),
                    float(candidate[i, j]), scale,
                )
            bound = markov_time_varying_score_lcb_from_gap_bound(
                scores, valid_blocks=valid, **route,
            )
            endpoint_rows[j].append({
                "side": side,
                "target": target,
                "sample_mean": bound["planned_mean"],
                "normalized_lower_bound": bound["normalized_lower_bound"],
                "concentration_radius": bound["radius"],
                "family_size": family,
                "familywise_tv_cost": bound["familywise_tv_cost"],
                "stationary_alpha": bound["stationary_alpha"],
                "status": bound["status"],
                "denominators": bound["denominators"],
            })

    intersection = (
        max(target_lower, domain_lower),
        min(target_upper, domain_upper),
    )
    target_interval_contained = (
        target_lower >= domain_lower and target_upper <= domain_upper
    )
    target_domain_failure = (
        target_domain_policy == "coverage_interval_subset_of_domain"
        and not target_interval_contained
    )
    block_counts = {
        "planned_blocks": int(n_blocks),
        "valid_blocks": int(valid.sum()),
        "failed_blocks": int(n_blocks - valid.sum()),
        "abstained_blocks": 0,
    }
    if not np.any(valid):
        status = "ABSTAIN_NO_VALID_BLOCKS"
        comparison_rows: list[dict[str, Any]] = []
    elif target_domain_failure:
        status = "ABSTAIN_TARGET_SET_NOT_CONTAINED_IN_DOMAIN"
        comparison_rows = []
    elif intersection[0] > intersection[1]:
        status = "ABSTAIN_TARGET_SET_DISJOINT_FROM_DOMAIN"
        comparison_rows = []
    else:
        status = "CONDITIONAL_ENDPOINT_UNIFORM_BOUND_ONLY"
        comparison_rows = []
        for j, rows in enumerate(endpoint_rows):
            endpoint_lcbs = (
                float(rows[0]["normalized_lower_bound"]),
                float(rows[1]["normalized_lower_bound"]),
            )
            interval_lcbs = [
                _interpolate_lower(point, (domain_lower, domain_upper), endpoint_lcbs)
                for point in intersection
            ]
            lower_bound = min(interval_lcbs)
            comparison_rows.append({
                "comparison_index": j,
                "endpoint_bounds": rows,
                "target_set_intersection": list(intersection),
                "interpolated_lcb_at_intersection_endpoints": interval_lcbs,
                "uniform_target_set_lower_bound": lower_bound,
                "threshold": threshold_value,
                "threshold_exceeded": lower_bound > threshold_value,
            })

    valid_results = len(comparison_rows)
    result_denominators = {
        "planned": n_comparisons,
        "valid": valid_results,
        "failed": 0,
        "abstained": n_comparisons - valid_results,
    }
    familywise_tv_cost = family * float(initial_law_tv_bound)
    stationary_familywise_alpha = float(alpha_score) - familywise_tv_cost
    assumptions = [
        "the target interval has marginal coverage at least 1-alpha_anchor",
        "valid predictions and the fixed failure mask do not depend on the target argument",
        "Markov-chain, pseudo-gap, initial-law TV, and score-schedule receipts apply",
        "any anchor score-shift bound holds uniformly over the fixed domain",
        "all comparisons are fixed before confirmation evaluation",
        "receipt hashes identify evidence only and are not authenticated here",
    ]
    if target_domain_policy == "coverage_interval_subset_of_domain":
        assumptions.insert(
            0,
            "the complete target interval is contained in the fixed prediction domain, so its marginal coverage event implies the true target lies in that domain",
        )
    else:
        assumptions.insert(
            0,
            "an external reviewed receipt establishes that the true common target lies in the fixed prediction domain",
        )
    return {
        "schema": "pion-bounded-block-risk-endpoint-markov-v2",
        "status": status,
        "estimand": "expected bounded block-risk uniformly over a common target set",
        "score_definition": (
            "clip(((m-reference)^2-(m-candidate)^2)/R^2,-1,1); "
            "failed planned blocks score -1"
        ),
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
        "simultaneous_endpoint_family_size": family,
        "alpha_allocation": {
            "score": float(alpha_score),
            "anchor": float(alpha_anchor),
            "total": float(alpha_total),
            "score_events": family,
            "familywise_tv_cost": familywise_tv_cost,
            "stationary_familywise_alpha": stationary_familywise_alpha,
            "radius_log_tail": math.log(
                2.0 * family / stationary_familywise_alpha
            ),
        },
        "comparisons": comparison_rows,
        "confidence_coverage": None,
        "certified": False,
        "physical_score": None,
        "data_access": "none",
        "block_denominators": block_counts,
        "result_denominators": result_denominators,
        "assumptions": assumptions,
        "text_flow": [
            "freeze prediction domain and planned failure mask",
            "compute two fixed endpoint score vectors for every comparison",
            "apply Markov LCBs with simultaneous family size 2F",
            "interpolate the endpoint LCBs over the entire fixed domain",
            (
                "require the full marginally covering target interval to lie in the domain"
                if target_domain_policy == "coverage_interval_subset_of_domain"
                else "intersect the marginally covering target interval with the domain after an external m_star-in-domain receipt"
            ),
            "take the minimum interpolated LCB at the intersection endpoints",
            "combine score and target-set events by a union bound; retain conditional status",
        ],
    }
