"""Opt-in pointwise IUT using target-specific bounded-score support.

This is an experimental CPU reducer. It leaves the existing fixed-support IUT
and evidence adapter unchanged, and never authenticates caller receipts.
"""
from __future__ import annotations

from typing import Any

import numpy as np

from core.numerics import as_real_float_array
from .bounded_block_risk_iut import iut_joint_markov_score_decision
from .bounded_block_risk_endpoint_markov import _sha256
from .bounded_block_risk_markov_varying import (
    markov_time_varying_score_lcb_from_gap_bound,
)
from .bounded_block_risk_setwise import _normalized_difference


def iut_joint_markov_score_decision_adaptive_support(
    reference_values: object,
    candidate_values: object,
    *,
    adaptive_score_map_receipt_sha256: str,
    deviation_tail: str = "two_sided",
    **decision_kwargs: Any,
) -> dict[str, Any]:
    """Evaluate a decision-only IUT with a target-specific support rescaling.

    ``decision_kwargs`` are the same required keyword arguments accepted by
    :func:`iut_joint_markov_score_decision`. The extra receipt must bind the
    complete target-dependent score map and failure convention. For a target
    coordinate ``t`` in the fixed prediction domain, valid raw scores obey
    ``|s(t)| <= M(t)=max(t^2,(1-t)^2)``; planned failures remain ``-1``. The
    affine map from ``[-1,M]`` to ``[-1,1]`` reduces the Markov radius and TV
    mean-shift penalty by ``lambda=(1+M)/2``. The anchor/common-bias shift
    stays in original score units.

    The resulting lower envelope is
    ``mean(s(t)) - lambda(t)*(radius+2*TV) - anchor_shift``. Since the sample
    mean is affine in ``t`` and ``lambda`` is convex, this envelope is concave;
    its minimum over a target interval is attained at one of the two endpoints.
    The result is only a joint pass/abstain statistic, not a confidence band or
    a physical score. This prototype is not connected to the evidence adapter.

    ``deviation_tail="upper"`` is an opt-in one-sided concentration route for
    the lower confidence bound: under a fixed null, false release requires an
    upward deviation of the planned score mean. The historical two-sided
    radius remains the default. A source-bound run must include this choice in
    the immutable decision-contract receipt.
    """
    if deviation_tail not in {"two_sided", "upper"}:
        raise ValueError("deviation_tail must be two_sided or upper")
    map_receipt = _sha256(
        adaptive_score_map_receipt_sha256,
        name="adaptive_score_map_receipt_sha256",
    )
    # Reuse the existing fixed-support route as the complete fail-closed input
    # validator and retain its result as a baseline for side-by-side auditing.
    legacy = iut_joint_markov_score_decision(
        reference_values, candidate_values, **decision_kwargs
    )
    reference = as_real_float_array(reference_values, name="reference_values")
    candidate = as_real_float_array(candidate_values, name="candidate_values")
    valid = np.asarray(decision_kwargs["valid_blocks"])
    domain = tuple(legacy["fixed_prediction_domain"])
    target_intersection = legacy["target_set_intersection"]
    n_blocks, n_comparisons = reference.shape

    common: dict[str, Any] = {
        "schema": "pion-bounded-block-risk-target-adaptive-iut-v1",
        "route": "experimental_opt_in_target_specific_support_rescaling",
        "deviation_tail": deviation_tail,
        "status": legacy["status"],
        "estimand": legacy["estimand"],
        "decision_scope": "joint pass/abstain only; no simultaneous confidence band",
        "fixed_prediction_domain": legacy["fixed_prediction_domain"],
        "target_interval": legacy["target_interval"],
        "target_set_intersection": target_intersection,
        "target_domain_policy": legacy["target_domain_policy"],
        "target_interval_contained_in_domain": legacy[
            "target_interval_contained_in_domain"
        ],
        "target_set_score_independence_required": False,
        "score_family_size_per_pointwise_test": 1,
        "iut_component_count": n_comparisons,
        "adaptive_score_map_receipt_sha256": map_receipt,
        "score_schedule_receipt_sha256": decision_kwargs[
            "score_schedule_receipt_sha256"
        ],
        "prediction_domain_receipt_sha256": legacy[
            "prediction_domain_receipt_sha256"
        ],
        "target_set_coverage_receipt_sha256": legacy[
            "target_set_coverage_receipt_sha256"
        ],
        "fixed_support_baseline": legacy,
        "confidence_coverage": None,
        "certified": False,
        "physical_score": None,
        "data_access": "caller-supplied arrays only; no physical files read",
        "block_denominators": legacy["block_denominators"],
        "decision_denominators": {
            "planned_comparisons": n_comparisons,
            "evaluated_comparisons": 0,
            "threshold_exceeded": 0,
            "not_exceeded": 0,
            "abstained": n_comparisons,
        },
    }
    if not legacy["comparisons"]:
        return {**common, "comparisons": [], "alpha_allocation": legacy["alpha_allocation"]}

    domain_width = domain[1] - domain[0]
    lower_target, upper_target = target_intersection
    endpoints = (float(lower_target), float(upper_target))
    alpha_score = float(decision_kwargs["alpha_score"])
    alpha_anchor = float(decision_kwargs["alpha_anchor"])
    alpha_total = float(decision_kwargs["alpha_total"])
    tv = float(decision_kwargs["initial_law_tv_bound"])
    anchor_shift = float(decision_kwargs["anchor_score_shift_bound"])
    threshold = float(decision_kwargs.get("threshold", 0.05))
    endpoint_results: list[list[dict[str, Any]]] = [
        [] for _ in range(n_comparisons)
    ]

    for comparison in range(n_comparisons):
        for target in endpoints:
            t = (target - domain[0]) / domain_width
            m_bound = max(t * t, (1.0 - t) * (1.0 - t))
            lam = (1.0 + m_bound) / 2.0
            raw_scores = np.full(n_blocks, -1.0, dtype=float)
            for index in np.flatnonzero(valid):
                raw_scores[index] = _normalized_difference(
                    target,
                    float(reference[index, comparison]),
                    float(candidate[index, comparison]),
                    float(decision_kwargs["score_scale_R"]),
                )
            roundoff_slack = 32.0 * np.finfo(float).eps
            if np.any(np.abs(raw_scores[valid]) > m_bound + roundoff_slack):
                raise ArithmeticError(
                    "target-specific valid score exceeded its proven support bound"
                )
            transformed = np.full(n_blocks, -1.0, dtype=float)
            transformed[valid] = (
                raw_scores[valid] + (1.0 - m_bound) / 2.0
            ) / lam
            if (np.any(transformed[valid] < -1.0 - roundoff_slack)
                    or np.any(transformed[valid] > 1.0 + roundoff_slack)):
                raise ArithmeticError("affine support rescaling escaped [-1,1]")
            # The mathematical map has support [-1,1]. Clamp only a possible
            # final-rounding ulp after the explicit support check above.
            transformed[valid] = np.clip(transformed[valid], -1.0, 1.0)
            bound = markov_time_varying_score_lcb_from_gap_bound(
                transformed,
                valid_blocks=valid,
                gamma_ps_lower=decision_kwargs["gamma_ps_lower"],
                family=1,
                deviation_tail=deviation_tail,
                alpha_score=alpha_score,
                alpha_anchor=alpha_anchor,
                alpha_total=alpha_total,
                initial_law_mode=decision_kwargs["initial_law_mode"],
                burn_in_blocks=decision_kwargs["burn_in_blocks"],
                initial_law_tv_bound=tv,
                anchor_score_shift_bound=anchor_shift / lam,
                gamma_ps_lower_receipt_sha256=decision_kwargs[
                    "gamma_ps_lower_receipt_sha256"
                ],
                dependence_evidence_receipt_sha256=decision_kwargs[
                    "dependence_evidence_receipt_sha256"
                ],
                block_chain_receipt_sha256=decision_kwargs[
                    "block_chain_receipt_sha256"
                ],
                initial_law_receipt_sha256=decision_kwargs[
                    "initial_law_receipt_sha256"
                ],
                anchor_shift_receipt_sha256=decision_kwargs[
                    "anchor_shift_receipt_sha256"
                ],
                score_schedule_receipt_sha256=decision_kwargs[
                    "score_schedule_receipt_sha256"
                ],
            )
            normalized_lcb = float(bound["normalized_lower_bound"])
            original_lcb = lam * normalized_lcb + (m_bound - 1.0) / 2.0
            legacy_endpoint = legacy["comparisons"][comparison][
                "target_interval_endpoint_tests"
            ][0 if target == endpoints[0] else 1]
            endpoint_results[comparison].append({
                "target": target,
                "normalized_target_t": t,
                "valid_score_support_bound_M": m_bound,
                "affine_scale_lambda": lam,
                "raw_planned_sample_mean": float(raw_scores.mean()),
                "transformed_planned_sample_mean": bound["planned_mean"],
                "adaptive_lcb": original_lcb,
                "legacy_fixed_support_lcb": legacy_endpoint["pointwise_lcb"],
                "adaptive_radius_in_original_score_units": lam * bound["radius"],
                "adaptive_tv_mean_penalty_in_original_score_units": (
                    lam * bound["initial_law_mean_shift_penalty"]
                ),
                "anchor_shift_in_original_score_units": anchor_shift,
                "stationary_alpha": bound["stationary_alpha"],
                "log_tail": bound["log_tail"],
                "status": bound["status"],
            })

    comparisons = []
    for comparison, rows in enumerate(endpoint_results):
        envelope = min(float(row["adaptive_lcb"]) for row in rows)
        legacy_envelope = float(legacy["comparisons"][comparison][
            "decision_lower_envelope"
        ])
        comparisons.append({
            "comparison_index": comparison,
            "endpoint_bounds": rows,
            "concave_envelope_minimum": envelope,
            "legacy_fixed_support_envelope_minimum": legacy_envelope,
            "threshold": threshold,
            "threshold_exceeded": envelope > threshold,
            "interval_minimum_attained_at_endpoint": True,
        })

    passed = sum(bool(row["threshold_exceeded"]) for row in comparisons)
    status = (
        "CONDITIONAL_TARGET_ADAPTIVE_IUT_JOINT_PASS"
        if passed == n_comparisons
        else "CONDITIONAL_TARGET_ADAPTIVE_IUT_JOINT_ABSTAIN"
    )
    return {
        **common,
        "status": status,
        "target_specific_support": {
            "M_of_t": "max(t^2,(1-t)^2)",
            "lambda_of_t": "(1+M(t))/2",
            "valid_score_support": "[-M(t),M(t)]",
            "planned_failure_score": -1.0,
            "affine_map_to_unit_support": "z=(s+(1-M)/2)/lambda",
            "inverse_lcb_map": "L_s=lambda*L_z+(M-1)/2",
            "anchor_common_bias_units": "original score units; not rescaled",
        },
        "concavity_argument": (
            "For each fixed comparison the planned raw score mean is affine in t. "
            "lambda(t) is convex and the nonnegative radius+2TV is target-independent; "
            "subtracting lambda(t)*(radius+2TV) and the fixed anchor shift gives a concave LCB. "
            "Its minimum over the full target interval is at an endpoint."
        ),
        "comparisons": comparisons,
        "alpha_allocation": legacy["alpha_allocation"],
        "decision_denominators": {
            "planned_comparisons": n_comparisons,
            "evaluated_comparisons": n_comparisons,
            "threshold_exceeded": passed,
            "not_exceeded": n_comparisons - passed,
            "abstained": 0,
        },
        "assumptions": [
            "the full random target interval has caller-supplied marginal coverage at least 1-alpha_anchor",
            "the physical target is a fixed parameter and the score map is frozen before the score path",
            "the target-dependent score-map receipt binds M(t), lambda(t), failure score, and the predeclared source map",
            "pseudo-gap, initial-law TV, chain, anchor shift, schedule, and prediction-domain assumptions hold",
            "target-specific support bounds assume domain width is no larger than score_scale_R and unclipped valid scores",
            "receipt hashes identify evidence but are not authenticated here; this reducer is not connected to the evidence adapter",
        ],
        "text_flow": [
            "freeze target-dependent support map and failed-block score, bind its receipt",
            "obtain target interval and its marginal coverage receipt; reject partial target-domain coverage when required",
            "at each endpoint compute M(t), lambda(t), and map valid scores to [-1,1] while failures remain -1",
            "apply pointwise family-one Markov LCB, then map its radius and TV penalty back by lambda; keep anchor shift in raw units",
            "use concavity to take the interval minimum at its two endpoints and report the three-comparison IUT decision only",
            "retain the fixed-support route as baseline; physical source/coverage gates remain external",
        ],
        "confidence_coverage": None,
        "certified": False,
        "physical_score": None,
        "data_access": "caller-supplied arrays only; no physical files read",
    }
