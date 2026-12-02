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


def worst_completion_linear_quantile(
    estimates: object, *, quantile: float, invalid_side: str,
) -> dict[str, Any]:
    """Compute a linear empirical quantile with invalid slots completed worst-case.

    ``invalid_side='lower'`` inserts invalid planned draws as ``-infinity``;
    ``'upper'`` inserts them as ``+infinity``. Interpolation is evaluated as
    exact rational arithmetic over the stored binary64 endpoints and rounded
    outward once. ``value=None`` means the requested quantile is unbounded.
    """
    raw = np.asarray(estimates, dtype=object)
    if raw.ndim != 1 or raw.size < 1:
        raise ValueError("estimates must be a non-empty one-dimensional sequence")
    if (isinstance(quantile, bool) or not isinstance(quantile, Real)
            or not math.isfinite(float(quantile)) or not 0.0 < float(quantile) < 1.0):
        raise ValueError("quantile must be finite and in (0, 1)")
    if invalid_side not in {"lower", "upper"}:
        raise ValueError("invalid_side must be 'lower' or 'upper'")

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
    ordered = sorted(valid)
    # Match NumPy's binary64 linear-quantile rank convention, then perform
    # interpolation over the resulting exact binary64 fraction.
    rank_float = float((planned - 1) * float(quantile))
    exact_rank = Fraction.from_float(rank_float)
    lower_rank = exact_rank.numerator // exact_rank.denominator
    fraction = exact_rank - lower_rank

    def outward_float(value: Fraction, *, lower: bool) -> float:
        try:
            rounded = float(value)
        except (OverflowError, ValueError) as exc:
            raise ValueError("linear quantile is outside binary64 range") from exc
        if not math.isfinite(rounded):
            raise ValueError("linear quantile is outside binary64 range")
        represented = Fraction.from_float(rounded)
        if lower and represented > value:
            rounded = math.nextafter(rounded, -math.inf)
        elif not lower and represented < value:
            rounded = math.nextafter(rounded, math.inf)
        return rounded

    result = None
    lower_index = upper_index = None
    if invalid_side == "lower":
        # Invalid values precede all finite values in the completed sample.
        if lower_rank >= invalid:
            lower_index = lower_rank - invalid
            if fraction == 0 or lower_index + 1 < valid_count:
                if lower_index < valid_count:
                    if fraction == 0:
                        exact = Fraction.from_float(ordered[lower_index])
                    else:
                        upper_index = lower_index + 1
                        first = Fraction.from_float(ordered[lower_index])
                        second = Fraction.from_float(ordered[upper_index])
                        exact = first + fraction * (second - first)
                    result = outward_float(exact, lower=True)
    else:
        # Invalid values follow all finite values in the completed sample.
        if lower_rank < valid_count:
            lower_index = lower_rank
            if fraction == 0:
                exact = Fraction.from_float(ordered[lower_index])
                result = outward_float(exact, lower=False)
            elif lower_rank + 1 < valid_count:
                upper_index = lower_rank + 1
                first = Fraction.from_float(ordered[lower_index])
                second = Fraction.from_float(ordered[upper_index])
                exact = first + fraction * (second - first)
                result = outward_float(exact, lower=False)

    return {
        "schema": "wilson-c-lane-worst-completion-linear-quantile-v1",
        "value": result,
        "quantile": float(quantile),
        "invalid_side": invalid_side,
        "planned_draws": planned,
        "valid_draws": valid_count,
        "invalid_draws": invalid,
        "finite": result is not None,
        "lower_completed_rank_zero_based": lower_rank,
        "interpolation_fraction": float(fraction),
        "lower_valid_index_zero_based": lower_index,
        "upper_valid_index_zero_based": upper_index,
    }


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
