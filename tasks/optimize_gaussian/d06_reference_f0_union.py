"""Diagnostic outer reducer for a union of positive D06 reference boxes.

The boxes may be built from mass subintervals of a periodic PP reference shape.
The geometry and exact-dyadic outward product helper are used by the immutable
source reader; the diagnostic reducer reuses the exact shared-reference
reducer on each box and takes the worst lower bound over their union. This
module does not create or validate a statistical confidence set.
"""
from __future__ import annotations

import math
from collections.abc import Iterable
from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR, ROUND_HALF_EVEN, localcontext
from fractions import Fraction
from typing import Any

import numpy as np

from .bounded_block_risk import ARMS
from .d06_reference_f0_robust import (
    reference_box_block_lower_envelopes,
    reference_box_shared_mean_envelopes,
)


_DECIMAL_PRECISION = 120


def _fraction_interval(value: Fraction) -> tuple[Decimal, Decimal]:
    with localcontext(Context(prec=_DECIMAL_PRECISION, rounding=ROUND_FLOOR)) as ctx:
        lower = ctx.divide(Decimal(value.numerator), Decimal(value.denominator))
    with localcontext(Context(prec=_DECIMAL_PRECISION, rounding=ROUND_CEILING)) as ctx:
        upper = ctx.divide(Decimal(value.numerator), Decimal(value.denominator))
    return lower, upper


def _decimal_binary(left: Decimal, right: Decimal, operation, rounding: str) -> Decimal:
    with localcontext(Context(prec=_DECIMAL_PRECISION, rounding=rounding)):
        return operation(left, right)


def _decimal_add(
    left: tuple[Decimal, Decimal], right: tuple[Decimal, Decimal],
) -> tuple[Decimal, Decimal]:
    return (
        _decimal_binary(left[0], right[0], lambda x, y: x + y, ROUND_FLOOR),
        _decimal_binary(left[1], right[1], lambda x, y: x + y, ROUND_CEILING),
    )


def _decimal_mul(
    left: tuple[Decimal, Decimal], right: tuple[Decimal, Decimal],
) -> tuple[Decimal, Decimal]:
    products = [
        _decimal_binary(x, y, lambda a, b: a * b, ROUND_FLOOR)
        for x in left for y in right
    ]
    lower = min(products)
    products = [
        _decimal_binary(x, y, lambda a, b: a * b, ROUND_CEILING)
        for x in left for y in right
    ]
    return lower, max(products)


def _decimal_div(
    left: tuple[Decimal, Decimal], right: tuple[Decimal, Decimal],
) -> tuple[Decimal, Decimal]:
    if right[0] <= 0 <= right[1]:
        raise ValueError("directed Decimal denominator must exclude zero")
    quotients = [
        _decimal_binary(x, y, lambda a, b: a / b, ROUND_FLOOR)
        for x in left for y in right
    ]
    lower = min(quotients)
    quotients = [
        _decimal_binary(x, y, lambda a, b: a / b, ROUND_CEILING)
        for x in left for y in right
    ]
    return lower, max(quotients)


def _decimal_exp(value: Fraction) -> tuple[Decimal, Decimal]:
    argument = _fraction_interval(value)

    def enclose(endpoint: Decimal) -> tuple[Decimal, Decimal]:
        nearest = endpoint.exp(
            context=Context(prec=_DECIMAL_PRECISION, rounding=ROUND_HALF_EVEN)
        )
        lower = nearest.next_minus(
            context=Context(prec=_DECIMAL_PRECISION, rounding=ROUND_FLOOR)
        )
        upper = nearest.next_plus(
            context=Context(prec=_DECIMAL_PRECISION, rounding=ROUND_CEILING)
        )
        return max(Decimal(0), lower), upper

    return enclose(argument[0])[0], enclose(argument[1])[1]


def _float_outward(value: Decimal, direction: str) -> float:
    if direction not in {"down", "up"}:
        raise ValueError("direction must be 'down' or 'up'")
    try:
        result = float(value)
    except (OverflowError, ValueError) as exc:
        raise ValueError("outward binary64 conversion overflowed") from exc
    if not math.isfinite(result):
        raise ValueError("outward binary64 conversion overflowed")
    represented = Decimal.from_float(result)
    if direction == "down" and represented > value:
        result = math.nextafter(result, -math.inf)
    elif direction == "up" and represented < value:
        result = math.nextafter(result, math.inf)
    if not math.isfinite(result):
        raise ValueError("outward binary64 conversion overflowed")
    return result


def multiply_positive_scale_intervals_outward(
    left_bounds: object,
    right_bounds: object,
) -> np.ndarray:
    """Multiply positive 4-time interval boxes with exact dyadic products."""
    operands = []
    for value, name in ((left_bounds, "left_bounds"), (right_bounds, "right_bounds")):
        raw = np.asarray(value)
        if (raw.shape != (4, 2) or raw.dtype.kind not in "iuf"
                or not np.isfinite(raw).all()):
            raise ValueError(f"{name} must be a finite real 4-by-2 array")
        bounds = raw.astype(np.float64, copy=False)
        if np.any(bounds[:, 0] <= 0.0) or np.any(bounds[:, 1] < bounds[:, 0]):
            raise ValueError(f"{name} must contain positive ordered intervals")
        operands.append(bounds)

    result = np.empty((4, 2), dtype=np.float64)
    for time in range(4):
        lower = Fraction.from_float(float(operands[0][time, 0])) * Fraction.from_float(
            float(operands[1][time, 0])
        )
        upper = Fraction.from_float(float(operands[0][time, 1])) * Fraction.from_float(
            float(operands[1][time, 1])
        )
        for value, direction in ((lower, "down"), (upper, "up")):
            try:
                rounded = float(value)
            except (OverflowError, ValueError) as exc:
                raise ValueError("outward scale-box product overflowed binary64") from exc
            if not math.isfinite(rounded):
                raise ValueError("outward scale-box product overflowed binary64")
            represented = Fraction.from_float(rounded)
            if direction == "down" and represented > value:
                rounded = math.nextafter(rounded, -math.inf)
            elif direction == "up" and represented < value:
                rounded = math.nextafter(rounded, math.inf)
            if not math.isfinite(rounded):
                raise ValueError("outward scale-box product overflowed binary64")
            result[time, 0 if direction == "down" else 1] = rounded
    if np.any(result[:, 0] <= 0.0) or np.any(result[:, 1] < result[:, 0]):
        raise ValueError("outward scale-box product is not positive and ordered in binary64")
    return result


def _positive_vector(value, *, name: str, size: int | None = None) -> np.ndarray:
    raw = np.asarray(value)
    if raw.dtype.kind not in "iuf" or raw.ndim != 1 or not np.isfinite(raw).all():
        raise ValueError(f"{name} must be a finite real vector")
    vector = raw.astype(np.float64, copy=False)
    if (size is not None and vector.size != size) or np.any(vector <= 0.0):
        raise ValueError(f"{name} must have the required length and be strictly positive")
    return vector


def periodic_pp_mass_subinterval_scale_box(
    mass_interval: object,
    *,
    nt: int,
    times: object,
    f0_hat: object,
    discrepancy_multipliers: object,
) -> np.ndarray:
    """Outer-bound ``f0_true(t)/f0_hat(t)`` for a periodic PP mass interval.

    For positive mass and ``0<t<nt``,
    ``f0(t;m)=exp(-m*t)+exp(-m*(nt-t))`` is monotonically decreasing in m.
    ``discrepancy_multipliers[t]`` is a positive multiplicative interval. The
    Each binary64 input is treated as an exact dyadic rational. `Decimal.exp`
    is evaluated at 120 digits using correctly-rounded nearest mode, expanded
    to neighboring Decimal values, then quotient/product operations are
    directed and binary64 outputs rounded outward. This encloses the arithmetic
    for the stated periodic shape and inputs; it does not certify the mass
    confidence set, PP normalization, or discrepancy receipt.
    """
    interval = np.asarray(mass_interval)
    if (interval.shape != (2,) or interval.dtype.kind not in "iuf"
            or not np.isfinite(interval).all()):
        raise ValueError("mass_interval must contain two finite real endpoints")
    lower, upper = (float(interval[0]), float(interval[1]))
    if lower <= 0.0 or upper < lower:
        raise ValueError("mass_interval must satisfy 0 < lower <= upper")
    if isinstance(nt, (bool, np.bool_)) or not isinstance(nt, (int, np.integer)) or nt < 2:
        raise ValueError("nt must be an integer >= 2")
    time_values = np.asarray(times)
    if (time_values.ndim != 1 or time_values.dtype.kind not in "iu"
            or time_values.size == 0 or np.any(time_values <= 0)
            or np.any(time_values >= nt) or np.unique(time_values).size != time_values.size):
        raise ValueError("times must be unique integer points strictly between 0 and nt")
    reference = _positive_vector(f0_hat, name="f0_hat", size=time_values.size)
    discrepancy = np.asarray(discrepancy_multipliers)
    if (discrepancy.shape != (time_values.size, 2)
            or discrepancy.dtype.kind not in "iuf" or not np.isfinite(discrepancy).all()
            or np.any(discrepancy <= 0.0)
            or np.any(discrepancy[:, 1] < discrepancy[:, 0])):
        raise ValueError("discrepancy_multipliers must be positive ordered intervals by time")

    lower_mass = Fraction.from_float(lower)
    upper_mass = Fraction.from_float(upper)
    reference_fraction = [Fraction.from_float(float(value)) for value in reference]
    discrepancy_fraction = [
        (Fraction.from_float(float(row[0])), Fraction.from_float(float(row[1])))
        for row in discrepancy
    ]

    def shape(mass: Fraction, time: int) -> tuple[Decimal, Decimal]:
        return _decimal_add(
            _decimal_exp(-mass * time),
            _decimal_exp(-mass * (int(nt) - time)),
        )

    bounds = np.empty((time_values.size, 2), dtype=np.float64)
    for index, time in enumerate(time_values):
        f_min = shape(upper_mass, int(time))
        f_max = shape(lower_mass, int(time))
        reference_interval = _fraction_interval(reference_fraction[index])
        lower_scale = _decimal_mul(
            _decimal_div(f_min, reference_interval),
            _fraction_interval(discrepancy_fraction[index][0]),
        )
        upper_scale = _decimal_mul(
            _decimal_div(f_max, reference_interval),
            _fraction_interval(discrepancy_fraction[index][1]),
        )
        bounds[index, 0] = _float_outward(lower_scale[0], "down")
        bounds[index, 1] = _float_outward(upper_scale[1], "up")
    if not np.isfinite(bounds).all() or np.any(bounds <= 0.0):
        raise ValueError("mass-derived scale interval is non-finite or nonpositive")
    return bounds


def union_box_reference_envelopes(
    q_snapshot: object,
    *,
    f0_scale_boxes: Iterable[object],
    arm_failure_mask: object | None = None,
) -> dict[str, Any]:
    """Take the conservative minimum of exact shared-reference bounds per box.

    The union of outer boxes must contain the accepted joint reference set.
    Since ``inf`` over a covering superset cannot exceed ``inf`` over the set,
    the minimum of boxwise lower envelopes is valid (possibly conservative).
    """
    boxes = [np.asarray(box) for box in f0_scale_boxes]
    if not boxes:
        raise ValueError("at least one positive f0 scale box is required")
    shared_rows = []
    block_rows = []
    for box in boxes:
        shared_rows.append(reference_box_shared_mean_envelopes(
            q_snapshot, f0_scale_bounds=box, arm_failure_mask=arm_failure_mask,
        ))
        block_rows.append(reference_box_block_lower_envelopes(
            q_snapshot, f0_scale_bounds=box, arm_failure_mask=arm_failure_mask,
        ))
    arms = ARMS[1:]
    n_blocks = len(block_rows[0]["blockwise_trainable_risk_lower"])
    block_trainable = [
        min(row["blockwise_trainable_risk_lower"][block] for row in block_rows)
        for block in range(n_blocks)
    ]
    block_contrasts = {
        arm: [
            min(row["blockwise_contrast_lower"][arm][block] for row in block_rows)
            for block in range(n_blocks)
        ] for arm in arms
    }
    shared_trainable = min(
        row["shared_reference_trainable_risk_lower"] for row in shared_rows
    )
    shared_contrasts = {
        arm: min(row["shared_reference_contrast_lower"][arm] for row in shared_rows)
        for arm in arms
    }
    return {
        "schema": "optimize-d06-reference-f0-union-box-envelope-v1",
        "envelope_scope": "minimum over a finite union of positive outer product boxes",
        "box_count": len(boxes),
        "boxwise_shared_reference_envelopes": shared_rows,
        "shared_reference_trainable_risk_lower": shared_trainable,
        "shared_reference_contrast_lower": shared_contrasts,
        "union_blockwise_trainable_risk_lower": block_trainable,
        "union_blockwise_contrast_lower": block_contrasts,
        "positive_denominator_witness_candidates": [
            index for index, value in enumerate(block_trainable) if value > 0.0
        ],
        "box_cover_is_caller_assertion": True,
        "certified": False,
        "physical_score": None,
    }
