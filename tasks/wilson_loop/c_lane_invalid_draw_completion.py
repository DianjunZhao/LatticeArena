"""Worst-completion order-statistic intervals for invalid C-lane draws.

This helper repairs finite-draw censoring only. It does not calibrate a moving
block bootstrap under Markov dependence, validate a Creutz model, or certify a
physical measurement.
"""
from __future__ import annotations

import math
from fractions import Fraction
from numbers import Real
from typing import Any

import numpy as np


def worst_completion_order_interval(
    estimates: object,
    *,
    alpha: float = 0.025,
    invalid_fraction_max: float = 0.01,
    halfwidth_target: float = 0.02,
) -> dict[str, Any]:
    """Return empirical equal-tail order statistics with worst invalid fills.

    Each planned draw must be a finite real estimate or an explicit failed
    value (``None``/NaN/inf). For the lower endpoint, each invalid draw is
    completed as ``-infinity``; for the upper endpoint it is completed as
    ``+infinity``. The full planned count determines both ranks. A finite
    interval still requires the existing invalid-fraction and precision gates.
    """
    raw = np.asarray(estimates, dtype=object)
    if raw.ndim != 1 or raw.size < 1:
        raise ValueError("estimates must be a non-empty one-dimensional sequence")
    if (isinstance(alpha, bool) or not isinstance(alpha, Real)
            or not math.isfinite(float(alpha)) or not 0.0 < float(alpha) < 1.0):
        raise ValueError("alpha must be finite and in (0, 1)")
    if (isinstance(invalid_fraction_max, bool)
            or not isinstance(invalid_fraction_max, Real)
            or not math.isfinite(float(invalid_fraction_max))
            or not 0.0 <= float(invalid_fraction_max) <= 1.0):
        raise ValueError("invalid_fraction_max must be finite and in [0, 1]")
    if (isinstance(halfwidth_target, bool) or not isinstance(halfwidth_target, Real)
            or not math.isfinite(float(halfwidth_target))
            or float(halfwidth_target) <= 0.0):
        raise ValueError("halfwidth_target must be finite and positive")

    valid: list[float] = []
    invalid = 0
    for index, value in enumerate(raw.tolist()):
        if value is None:
            invalid += 1
            continue
        if not isinstance(value, Real) or isinstance(value, bool):
            raise ValueError(f"estimates[{index}] must be a real scalar or failed value")
        try:
            converted = float(value)
        except (OverflowError, TypeError, ValueError) as exc:
            raise ValueError(f"estimates[{index}] must be a real scalar or failed value") from exc
        if math.isfinite(converted):
            valid.append(converted)
        else:
            invalid += 1

    planned = int(raw.size)
    valid_count = len(valid)
    invalid_fraction = invalid / planned
    ordered = np.sort(np.asarray(valid, dtype=np.float64))
    alpha_fraction = Fraction(str(float(alpha)))
    lower_rank_fraction = planned * alpha_fraction / 2
    upper_rank_fraction = planned * (1 - alpha_fraction / 2)
    lower_rank = (
        lower_rank_fraction.numerator + lower_rank_fraction.denominator - 1
    ) // lower_rank_fraction.denominator
    upper_rank = (
        upper_rank_fraction.numerator + upper_rank_fraction.denominator - 1
    ) // upper_rank_fraction.denominator

    lower = None
    if lower_rank > invalid:
        lower = float(ordered[lower_rank - invalid - 1])
    upper = None
    if upper_rank <= valid_count:
        upper = float(ordered[upper_rank - 1])
    finite_interval = lower is not None and upper is not None
    halfwidth = (upper - lower) / 2.0 if finite_interval else None

    if not finite_interval:
        status = "ABSTAIN_ORDER_STATISTIC_COMPLETION_UNBOUNDED"
    elif invalid_fraction > float(invalid_fraction_max):
        status = "ABSTAIN_INVALID_DRAW_FRACTION"
    elif halfwidth > float(halfwidth_target):
        status = "ABSTAIN_PRECISION_GATE"
    else:
        status = "CONDITIONAL_WORST_COMPLETION_ORDER_INTERVAL"

    return {
        "schema": "wilson-c-lane-worst-completion-order-interval-v1",
        "status": status,
        "interval_method": "planned-draw empirical inverse-CDF order statistic; invalid lower endpoints=-inf and upper endpoints=+inf",
        "alpha": float(alpha),
        "planned_draws": planned,
        "valid_draws": valid_count,
        "invalid_draws": invalid,
        "invalid_fraction": invalid_fraction,
        "invalid_fraction_max": float(invalid_fraction_max),
        "lower_order_rank": lower_rank,
        "upper_order_rank": upper_rank,
        "lower_valid_rank": (lower_rank - invalid) if lower_rank > invalid else None,
        "upper_valid_rank": upper_rank if upper_rank <= valid_count else None,
        "lower_bound": lower,
        "upper_bound": upper,
        "lower_extended_real": lower if lower is not None else "-inf",
        "upper_extended_real": upper if upper is not None else "+inf",
        "halfwidth": halfwidth,
        "halfwidth_target": float(halfwidth_target),
        "finite_interval": finite_interval,
        "confidence_coverage": None,
        "calibration_status": "not calibrated for moving-block Markov dependence, log-curvature, or block-length selection",
        "certified": False,
        "physical_score": None,
        "denominators": {
            "planned": planned,
            "valid": valid_count,
            "failed": invalid,
            "abstained": int(not finite_interval or status != "CONDITIONAL_WORST_COMPLETION_ORDER_INTERVAL"),
        },
        "text_flow": [
            "retain all B planned bootstrap slots and sort only finite valid estimates",
            "for the lower endpoint, reserve the first m ranks for invalid=-infinity and select rank ceil(B*alpha/2)-m",
            "for the upper endpoint, select rank ceil(B*(1-alpha/2)) among valid values or return +infinity if that rank exceeds v",
            "apply invalid-fraction and halfwidth gates without dropping failed draws",
            "require separate dependence-aware coverage calibration before interpreting the interval physically",
        ],
    }
