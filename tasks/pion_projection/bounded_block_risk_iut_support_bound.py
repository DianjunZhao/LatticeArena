"""Analytic feasibility screen for a target-specific bounded-score IUT route.

This module does not replace the existing IUT or validate any physical chain.
It computes an optimistic upper bound on the LCB attainable at one target,
using the tighter score support implied by the fixed prediction domain.
"""
from __future__ import annotations

import math
from typing import Any

from core.numerics import as_finite_real
from .bounded_block_risk_markov_varying import time_varying_markov_radius_from_gap_bound


def target_score_support(
    target: float, *, prediction_domain: object, score_scale_R: float,
) -> dict[str, float]:
    """Return the exact target-position support envelope for clipped risk score.

    For normalized coordinate ``t=(m-L)/(U-L)``, squared-error contrast
    scores on ``[L,U]`` satisfy ``|score| <= M(t)=max(t^2,(1-t)^2)`` when
    ``U-L <= R``. Failed planned blocks remain at -1.
    """
    if (not isinstance(prediction_domain, (list, tuple))
            or len(prediction_domain) != 2):
        raise ValueError("prediction_domain must be a two-element interval")
    lower = as_finite_real(prediction_domain[0], name="prediction_domain.lower")
    upper = as_finite_real(prediction_domain[1], name="prediction_domain.upper")
    value = as_finite_real(target, name="target")
    scale_r = as_finite_real(score_scale_R, name="score_scale_R")
    if not lower < upper:
        raise ValueError("prediction_domain must have positive width")
    if not lower <= value <= upper:
        raise ValueError("target must lie inside prediction_domain")
    if not math.isfinite(scale_r) or scale_r <= 0.0:
        raise ValueError("score_scale_R must be positive and finite")
    if upper - lower > scale_r:
        raise ValueError("prediction_domain width must not exceed score_scale_R")
    t = (value - lower) / (upper - lower)
    support_magnitude = max(t * t, (1.0 - t) ** 2)
    return {
        "normalized_target": t,
        "valid_score_abs_bound": support_magnitude,
        "score_affine_rescale": (1.0 + support_magnitude) / 2.0,
    }


def iut_best_case_support_bound(
    *,
    blocks: int,
    target: float,
    prediction_domain: object,
    score_scale_R: float,
    gamma_ps_lower: float,
    alpha_score: float,
    initial_law_tv_bound: float,
    failed_fraction: float = 0.0,
    anchor_score_shift_bound: float = 0.0,
    threshold: float = 0.05,
) -> dict[str, Any]:
    """Compute optimistic LCB ceilings for old and target-adaptive support.

    The score mean ceiling is ``(1-f)M-f`` with failure fraction ``f``.
    The current support-only route pays the full radius and ``2 TV``. The
    candidate adaptive route maps its target-specific support to ``[-1,1]``,
    which scales both the Markov radius and finite-plan mean-TV penalty by
    ``(1+M)/2``. The anchor/common-bias shift remains in original score units.

    A ceiling at or below ``threshold`` proves that no observed path can pass
    at this target under the declared assumptions. A ceiling above threshold
    is only necessary, never sufficient, for a data-dependent IUT pass.
    """
    if isinstance(blocks, bool) or not isinstance(blocks, int) or blocks < 1:
        raise ValueError("blocks must be a positive integer")
    gamma = as_finite_real(gamma_ps_lower, name="gamma_ps_lower")
    alpha = as_finite_real(alpha_score, name="alpha_score")
    tv = as_finite_real(initial_law_tv_bound, name="initial_law_tv_bound")
    failed = as_finite_real(failed_fraction, name="failed_fraction")
    shift = as_finite_real(anchor_score_shift_bound, name="anchor_score_shift_bound")
    threshold_value = as_finite_real(threshold, name="threshold")
    if not 0.0 < gamma <= 1.0:
        raise ValueError("gamma_ps_lower must be in (0, 1]")
    if not 0.0 < alpha < 1.0 or not 0.0 <= tv < alpha:
        raise ValueError("require 0 <= TV < alpha_score < 1")
    if not 0.0 <= failed <= 1.0:
        raise ValueError("failed_fraction must be in [0, 1]")
    if shift < 0.0:
        raise ValueError("anchor_score_shift_bound must be nonnegative")

    support = target_score_support(
        target, prediction_domain=prediction_domain, score_scale_R=score_scale_R,
    )
    magnitude = support["valid_score_abs_bound"]
    rescale = support["score_affine_rescale"]
    radius = time_varying_markov_radius_from_gap_bound(
        blocks=blocks, gamma_ps_lower=gamma, family=1,
        alpha_stationary=alpha - tv,
    )["radius"]
    score_mean_ceiling = (1.0 - failed) * magnitude - failed
    legacy_lcb_ceiling = score_mean_ceiling - radius - 2.0 * tv - shift
    adaptive_lcb_ceiling = (
        score_mean_ceiling - rescale * (radius + 2.0 * tv) - shift
    )
    return {
        "status": "ANALYTIC_BEST_CASE_CEILING_ONLY",
        "blocks": blocks,
        "support": support,
        "failed_fraction": failed,
        "best_case_planned_mean_ceiling": score_mean_ceiling,
        "markov_radius_unscaled": radius,
        "mean_tv_penalty_unscaled": 2.0 * tv,
        "anchor_score_shift_bound": shift,
        "legacy_support_only_lcb_ceiling": legacy_lcb_ceiling,
        "target_adaptive_support_lcb_ceiling": adaptive_lcb_ceiling,
        "threshold": threshold_value,
        "legacy_can_pass_at_target": legacy_lcb_ceiling > threshold_value,
        "target_adaptive_can_pass_at_target": adaptive_lcb_ceiling > threshold_value,
        "interpretation": (
            "ceiling <= threshold proves pass impossible at this target; "
            "ceiling > threshold is necessary but not sufficient"
        ),
        "physical_score": None,
        "physical_measurements": 0,
    }


def minimum_blocks_for_adaptive_support_feasibility(
    *, target: float, prediction_domain: object, score_scale_R: float,
    gamma_ps_lower: float, alpha_score: float,
    initial_law_tv_bound: float, threshold: float = 0.05,
    failed_fraction: float = 0.0, anchor_score_shift_bound: float = 0.0,
    maximum_blocks: int = 10_000_000,
) -> int | None:
    """Find the first planned block count whose optimistic ceiling exceeds gate."""
    if (isinstance(maximum_blocks, bool) or not isinstance(maximum_blocks, int)
            or maximum_blocks < 1):
        raise ValueError("maximum_blocks must be a positive integer")

    def can_pass(blocks: int) -> bool:
        return bool(iut_best_case_support_bound(
            blocks=blocks, target=target, prediction_domain=prediction_domain,
            score_scale_R=score_scale_R, gamma_ps_lower=gamma_ps_lower,
            alpha_score=alpha_score, initial_law_tv_bound=initial_law_tv_bound,
            failed_fraction=failed_fraction,
            anchor_score_shift_bound=anchor_score_shift_bound,
            threshold=threshold,
        )["target_adaptive_can_pass_at_target"])

    if not can_pass(maximum_blocks):
        return None
    lower, upper = 1, 1
    while upper < maximum_blocks and not can_pass(upper):
        lower = upper + 1
        upper = min(maximum_blocks, upper * 2)
    if upper == maximum_blocks and not can_pass(upper):
        return None
    while lower < upper:
        midpoint = (lower + upper) // 2
        if can_pass(midpoint):
            upper = midpoint
        else:
            lower = midpoint + 1
    return lower
