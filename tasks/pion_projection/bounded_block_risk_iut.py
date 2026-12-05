"""Decision-only intersection-union route for bounded Pion block scores.

This helper tests one joint claim: every predeclared comparator exceeds the
score threshold at the fixed physical target. It does not return simultaneous
confidence bands over the prediction domain. The random anchor set may depend
on the score path because, when it covers the fixed target, joint release is
a subset of the pointwise rejection event for any true null comparator.
"""
from __future__ import annotations

import math
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
from typing import Any

import numpy as np

from core.numerics import as_finite_real, as_real_float_array
from .bounded_block_risk_endpoint_markov import _interval, _sha256
from .bounded_block_risk_markov_gap import _validate_alpha_allocation
from .bounded_block_risk_markov_varying import (
    markov_time_varying_score_lcb_from_gap_bound,
)


_EXACT_DECIMAL_PRECISION = 160


def _exact_fraction(value: object, *, name: str) -> Fraction:
    if isinstance(value, bool):
        raise ValueError(f"{name} must be a non-boolean finite real")
    if isinstance(value, Fraction):
        return value
    if isinstance(value, Decimal):
        if not value.is_finite():
            raise ValueError(f"{name} must be finite")
        return Fraction(value)
    try:
        return Fraction(str(value))
    except (ValueError, TypeError, ZeroDivisionError) as exc:
        raise ValueError(f"{name} must have an exact decimal or rational representation") from exc


def _fraction_to_float(value: Fraction, *, lower: bool) -> float:
    try:
        result = float(value)
    except OverflowError as exc:
        raise ValueError("exact IUT output is outside finite float64 range") from exc
    if not math.isfinite(result):
        raise ValueError("exact IUT output is outside finite float64 range")
    represented = Fraction.from_float(result)
    if lower and represented > value:
        result = math.nextafter(result, -math.inf)
    elif not lower and represented < value:
        result = math.nextafter(result, math.inf)
    return result


def _decimal_from_fraction(value: Fraction, *, rounding: str) -> Decimal:
    with localcontext() as context:
        context.prec = _EXACT_DECIMAL_PRECISION
        context.rounding = rounding
        return Decimal(value.numerator) / Decimal(value.denominator)


def _sqrt_decimal_upper(value: Decimal, context) -> Decimal:
    # Decimal.sqrt is correctly rounded to nearest; one adjacent Decimal is
    # therefore an outward upper endpoint for the exact positive square root.
    return value.sqrt(context=context).next_plus(context=context)


def _gap_radius_upper_exact(
    *, blocks: int, gamma: Fraction, stationary_alpha: Fraction, family: int,
) -> Fraction:
    """Return an exact rational upper endpoint for the support-only radius.

    This mirrors ``time_varying_markov_radius_from_gap_bound``. The log and
    square roots are expanded upward in Decimal arithmetic; all intervening
    positive operations round upward, while the gap in the denominator rounds
    downward. The returned finite Decimal is exactly representable as a
    Fraction and is used for the strict IUT decision.
    """
    if blocks < 1 or family < 1 or gamma <= 0 or stationary_alpha <= 0:
        raise ValueError("invalid exact Markov radius inputs")
    k_upper = (gamma.denominator + gamma.numerator - 1) // gamma.numerator
    variance_sum_upper = blocks + k_upper - 1
    log_argument = Fraction(2 * family, 1) / stationary_alpha
    log_argument_upper = _decimal_from_fraction(
        log_argument, rounding=ROUND_CEILING,
    )
    gamma_upper = _decimal_from_fraction(gamma, rounding=ROUND_CEILING)
    gamma_lower = _decimal_from_fraction(gamma, rounding=ROUND_FLOOR)
    if gamma_lower <= 0:
        raise ValueError("exact Markov gap is below the decimal arithmetic range")
    with localcontext() as context:
        context.prec = _EXACT_DECIMAL_PRECISION
        context.rounding = ROUND_CEILING
        log_upper = log_argument_upper.ln(context=context).next_plus(context=context)
        linear = Decimal(40) * log_upper
        variance_term = Decimal(8) * log_upper * Decimal(variance_sum_upper)
        root_variance = (
            Decimal(2)
            * _sqrt_decimal_upper(gamma_upper, context)
            * _sqrt_decimal_upper(variance_term, context)
        )
        hypot_argument = linear * linear + root_variance * root_variance
        hypot_upper = _sqrt_decimal_upper(hypot_argument, context)
        numerator = linear + hypot_upper
        with localcontext() as lower_context:
            lower_context.prec = _EXACT_DECIMAL_PRECISION
            lower_context.rounding = ROUND_FLOOR
            denominator = Decimal(2) * gamma_lower
        radius_upper = numerator / denominator / Decimal(blocks)
    if not radius_upper.is_finite() or radius_upper < 0:
        raise ValueError("exact Markov radius is outside finite decimal range")
    return Fraction(radius_upper)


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
    finite_plan_tv_bounds: object | None = None,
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
    the number of comparisons is applied. If the target and all valid
    predictions lie in a common interval of width at most ``score_scale_R``,
    each squared loss is in ``[0, R**2]`` and clipping is inactive. The score is
    then affine in the target; with a target-independent Markov radius and
    additive error ledger, only the two enclosing target-set endpoints need
    evaluation.

    ``valid_blocks`` may be shared by all comparisons or give a separate mask
    per comparison. False entries must already have been classified upstream
    as authenticated failures and are coded as ``-1``. Missing or unresolved
    rows must be rejected by the caller rather than represented as failures.
    Optional ``finite_plan_tv_bounds`` contains one source-bound marginal-TV
    upper bound per planned block; absent those values, the whole-path TV is a
    conservative fallback for the mean-shift penalty.

    The returned endpoint values are decision statistics, not simultaneous
    confidence bands. Hashes bind caller-supplied evidence identifiers only;
    all physics and coverage receipts remain unverified here.
    """
    reference = as_real_float_array(reference_values, name="reference_values")
    candidate = as_real_float_array(candidate_values, name="candidate_values")
    raw_valid = np.asarray(valid_blocks)
    if (reference.ndim != 2 or reference.shape[0] == 0
            or reference.shape[1] == 0):
        raise ValueError(
            "reference_values must have shape (planned_blocks, comparisons)"
        )
    if candidate.shape != reference.shape:
        raise ValueError("candidate_values must match reference_values")
    if raw_valid.dtype != np.bool_:
        raise ValueError("valid_blocks must be a boolean vector or matrix")
    shared_valid_mask = raw_valid.shape == (reference.shape[0],)
    if shared_valid_mask:
        valid = np.broadcast_to(raw_valid[:, None], reference.shape).copy()
    elif raw_valid.shape == reference.shape:
        valid = raw_valid.copy()
    else:
        raise ValueError(
            "valid_blocks must match planned blocks or (planned blocks, comparisons)"
        )
    if (not np.isfinite(reference[valid]).all()
            or not np.isfinite(candidate[valid]).all()):
        raise ValueError("valid-block predictions must be finite")

    _interval(target_interval, name="target_interval")
    domain_lower, domain_upper = _interval(prediction_domain, name="prediction_domain")
    target_lower_exact, target_upper_exact = (
        _exact_fraction(target_interval[index], name=f"target_interval[{index}]")
        for index in range(2)
    )
    domain_lower_exact, domain_upper_exact = (
        _exact_fraction(prediction_domain[index], name=f"prediction_domain[{index}]")
        for index in range(2)
    )
    scale_exact = _exact_fraction(score_scale_R, name="score_scale_R")
    threshold_exact = _exact_fraction(threshold, name="threshold")
    if target_lower_exact > target_upper_exact:
        raise ValueError("exact target interval lower endpoint exceeds upper endpoint")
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
    if (domain_lower_exact >= domain_upper_exact or scale_exact <= 0
            or domain_upper_exact - domain_lower_exact > scale_exact):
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
    tv_exact = Fraction.from_float(tv)
    alpha_score_exact = Fraction.from_float(float(alpha_score))
    stationary_alpha_exact = alpha_score_exact - tv_exact
    if stationary_alpha_exact <= 0:
        raise ValueError("initial-law path TV leaves no stationary score alpha")
    if finite_plan_tv_bounds is None:
        finite_plan_tv_penalty_exact = 2 * tv_exact
    else:
        raw_tv_bounds = np.asarray(finite_plan_tv_bounds, dtype=object)
        if raw_tv_bounds.shape != (reference.shape[0],):
            raise ValueError("finite_plan_tv_bounds must have one entry per planned block")
        exact_tv_bounds = []
        for value in raw_tv_bounds:
            bound = as_finite_real(value, name="finite_plan_tv_bounds entry")
            if not 0.0 <= bound <= 1.0:
                raise ValueError("finite_plan_tv_bounds entries must lie in [0, 1]")
            # Production readers convert exact decimal bounds outward. Treat
            # each encoded float as the exact upper endpoint it supplies.
            exact_tv_bounds.append(Fraction.from_float(bound))
        finite_plan_tv_penalty_exact = (
            2 * sum(exact_tv_bounds, Fraction()) / reference.shape[0]
        )
    finite_plan_tv_penalty = _fraction_to_float(
        finite_plan_tv_penalty_exact, lower=False,
    )
    shift = as_finite_real(
        anchor_score_shift_bound, name="anchor_score_shift_bound",
    )
    if shift < 0.0:
        raise ValueError("anchor_score_shift_bound must be nonnegative")
    shift_exact = Fraction.from_float(shift)
    gamma_exact = Fraction.from_float(gamma)
    exact_radius_upper = _gap_radius_upper_exact(
        blocks=reference.shape[0], gamma=gamma_exact,
        stationary_alpha=stationary_alpha_exact, family=1,
    )
    exact_radius_float = _fraction_to_float(exact_radius_upper, lower=False)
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
    intersection_exact = (
        max(target_lower_exact, domain_lower_exact),
        min(target_upper_exact, domain_upper_exact),
    )
    target_interval_contained = (
        target_lower_exact >= domain_lower_exact
        and target_upper_exact <= domain_upper_exact
    )
    domain_abstention = (
        target_domain_policy == "coverage_interval_subset_of_domain"
        and not target_interval_contained
    )
    no_valid = not np.any(valid)

    comparisons: list[dict[str, Any]] = []
    if (not no_valid and not domain_abstention
            and intersection_exact[0] <= intersection_exact[1]):
        for comparison in range(n_comparisons):
            comparison_valid = valid[:, comparison]
            comparison_valid_count = int(comparison_valid.sum())
            comparison_denominators = {
                "planned_blocks": int(n_blocks),
                "valid_blocks": comparison_valid_count,
                "failed_blocks": int(n_blocks - comparison_valid_count),
            }
            if comparison_valid_count == 0:
                comparisons.append({
                    "comparison_index": comparison,
                    "status": "ABSTAIN_NO_VALID_BLOCKS",
                    "target_interval_endpoint_tests": [],
                    "decision_lower_envelope": None,
                    "threshold": threshold_value,
                    "threshold_exceeded": False,
                    "block_denominators": comparison_denominators,
                })
                continue
            endpoint_rows = []
            comparison_lcbs: list[Fraction] = []
            for target_exact in intersection_exact:
                exact_scores = []
                for index in np.flatnonzero(comparison_valid):
                    exact_reference = Fraction.from_float(
                        float(reference[index, comparison]),
                    )
                    exact_candidate = Fraction.from_float(
                        float(candidate[index, comparison]),
                    )
                    exact_score = (
                        (exact_candidate - exact_reference)
                        * (2 * target_exact - exact_reference - exact_candidate)
                        / (scale_exact * scale_exact)
                    )
                    exact_scores.append(max(Fraction(-1), min(Fraction(1), exact_score)))
                planned_scores_exact = [Fraction(-1)] * n_blocks
                for local_index, plan_index in enumerate(np.flatnonzero(comparison_valid)):
                    planned_scores_exact[int(plan_index)] = exact_scores[local_index]
                exact_mean = sum(planned_scores_exact, Fraction()) / n_blocks
                scores = np.asarray(
                    [_fraction_to_float(value, lower=True) for value in planned_scores_exact],
                    dtype=np.float64,
                )
                bound = markov_time_varying_score_lcb_from_gap_bound(
                    scores,
                    valid_blocks=comparison_valid,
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
                # The reducer's initial-law mean-shift term is cancelled by
                # the decision-only path-event transfer: alpha is reduced by
                # the whole-path TV, while the per-block TV ledger remains a
                # separate finite-plan mean correction below.
                exact_lcb = (
                    exact_mean - exact_radius_upper
                    - finite_plan_tv_penalty_exact - shift_exact
                )
                comparison_lcbs.append(exact_lcb)
                endpoint_rows.append({
                    "target": _fraction_to_float(target_exact, lower=True),
                    "target_exact": str(target_exact),
                    "sample_mean": _fraction_to_float(exact_mean, lower=True),
                    "sample_mean_exact": str(exact_mean),
                    "pointwise_lcb": _fraction_to_float(exact_lcb, lower=True),
                    "pointwise_lcb_exact_lower": str(exact_lcb),
                    "radius": exact_radius_float,
                    "radius_exact_upper": str(exact_radius_upper),
                    "family_size": 1,
                    "stationary_alpha": _fraction_to_float(
                        stationary_alpha_exact, lower=True,
                    ),
                    "stationary_alpha_exact": str(stationary_alpha_exact),
                    "familywise_tv_cost": bound["familywise_tv_cost"],
                    "mean_shift_penalty": finite_plan_tv_penalty,
                    "mean_shift_penalty_exact": str(finite_plan_tv_penalty_exact),
                    "path_tv_event_cost": bound["familywise_tv_cost"],
                    "arithmetic_contract": (
                        "exact dyadic prediction decode and rational target-score sum; "
                        "Decimal log/sqrt radius expanded upward; strict Fraction threshold compare"
                    ),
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
            lower_envelope_exact = min(comparison_lcbs)
            lower_envelope = _fraction_to_float(lower_envelope_exact, lower=True)
            comparisons.append({
                "comparison_index": comparison,
                "status": "CONDITIONAL_POINTWISE_LCB",
                "target_interval_endpoint_tests": endpoint_rows,
                "decision_lower_envelope": lower_envelope,
                "decision_lower_envelope_exact_lower": str(lower_envelope_exact),
                "threshold": threshold_value,
                "threshold_exceeded": lower_envelope_exact > threshold_exact,
                "block_denominators": comparison_denominators,
            })

    if no_valid:
        status = "ABSTAIN_NO_VALID_BLOCKS"
    elif domain_abstention:
        status = "ABSTAIN_TARGET_SET_NOT_CONTAINED_IN_DOMAIN"
    elif intersection_exact[0] > intersection_exact[1]:
        status = "ABSTAIN_TARGET_SET_DISJOINT_FROM_DOMAIN"
    elif all(row["threshold_exceeded"] for row in comparisons):
        status = "CONDITIONAL_IUT_JOINT_PASS"
    else:
        status = "CONDITIONAL_IUT_JOINT_ABSTAIN"

    passed = sum(bool(row["threshold_exceeded"]) for row in comparisons)
    evaluated = sum(bool(row["target_interval_endpoint_tests"]) for row in comparisons)
    tv_cost = tv
    return {
        "schema": "pion-bounded-block-risk-pointwise-iut-v3",
        "status": status,
        "estimand": "joint decision that all predeclared bounded-score comparisons exceed threshold at fixed m_star",
        "decision_scope": "joint pass/abstain only; no simultaneous confidence band over the prediction domain",
        "fixed_prediction_domain": [domain_lower, domain_upper],
        "target_interval": [
            _fraction_to_float(target_lower_exact, lower=True),
            _fraction_to_float(target_upper_exact, lower=False),
        ],
        "target_domain_policy": target_domain_policy,
        "target_interval_contained_in_domain": target_interval_contained,
        "target_set_intersection": (
            None if intersection_exact[0] > intersection_exact[1] else [
                _fraction_to_float(intersection_exact[0], lower=True),
                _fraction_to_float(intersection_exact[1], lower=False),
            ]
        ),
        "prediction_domain_receipt_sha256": domain_receipt,
        "target_set_coverage_receipt_sha256": target_receipt,
        "target_set_score_independence_required": False,
        "target_set_coverage": "caller-supplied marginal coverage; not verified here",
        "score_family_size_per_pointwise_test": 1,
        "numeric_decision_contract": (
            "exact encoded predictions and rational target endpoints; outward Decimal "
            "Markov radius and finite-plan TV penalty; strict rational comparison to threshold"
        ),
        "iut_component_count": n_comparisons,
        "alpha_allocation": {
            "pointwise_score_alpha": float(alpha_score),
            "initial_law_tv_cost_for_pointwise_test": tv_cost,
            "score_false_release_bound": float(alpha_score),
            "anchor_miss_bound": float(alpha_anchor),
            "joint_false_release_bound": float(alpha_score + alpha_anchor),
            "total_alpha": float(alpha_total),
            "multiplicity_division": "none; intersection-union logic tests the fixed true null component",
            "finite_plan_mean_shift_penalty": finite_plan_tv_penalty,
            "finite_plan_tv_source": (
                "per_block_marginal_bounds"
                if finite_plan_tv_bounds is not None else "whole_path_tv_fallback"
            ),
        },
        "comparisons": comparisons,
        "decision_denominators": {
            "planned_comparisons": n_comparisons,
            "evaluated_comparisons": evaluated,
            "threshold_exceeded": passed,
            "not_exceeded": evaluated - passed,
            "abstained": n_comparisons - evaluated,
        },
        "block_denominators": {
            "planned_blocks": int(n_blocks),
            **({
                "valid_blocks": int(raw_valid.sum()),
                "failed_blocks": int(n_blocks - raw_valid.sum()),
            } if shared_valid_mask else {}),
            "valid_blocks_by_comparison": [
                int(valid[:, index].sum()) for index in range(n_comparisons)
            ],
            "failed_blocks_by_comparison": [
                int(n_blocks - valid[:, index].sum())
                for index in range(n_comparisons)
            ],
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
            "target and valid predictions lie in a common interval of width at most R, so each squared loss lies in [0,R^2], clipping is inactive, and the score is affine in m_star",
            "each comparison has its own authenticated validity mask; failed planned blocks remain -1 in that comparison's full denominator",
            "Markov pseudo-gap, initial-law TV, score-schedule, anchor-shift, and source receipts apply",
            "finite-plan mean shift uses 2/N times the sum of the supplied per-block marginal TV bounds, or the whole-path TV fallback",
            "receipt hashes identify evidence only and are not authenticated here",
        ],
        "text_flow": [
            "freeze all comparison maps and the planned failure mask",
            "obtain full target interval A_star with marginal coverage 1-alpha_anchor",
            "require A_star subset of the fixed prediction domain or reviewed external target support",
            "for each fixed comparison, use its own complete planned-block mask and compute pointwise Markov LCBs at the enclosing A_star endpoints with family size one",
            "take the minimum endpoint LCB; the score is affine on the frozen domain and the Markov radius and additive error ledger are target-independent",
            "joint release implies rejection at a fixed true null component; combine alpha_score and alpha_anchor by a union bound",
            "report joint pass/abstain, never an all-domain confidence band",
        ],
    }
