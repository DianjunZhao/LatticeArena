"""Conditional support bounds for finite-precision SU(3) loop factors.

The helper propagates a *declared uniform* Gram-defect and determinant-phase
bound from individual 3x3 factors to rectangular Wilson loops.  It does not
infer those bounds from observed links and does not establish MBB/Markov
coverage.  The polar projection used in the proof is an auxiliary SU(3)
comparison; a canonical stout-kernel output needs its own source- and
kernel-bound factor error receipt.
"""
from __future__ import annotations

import math
from fractions import Fraction
from numbers import Real
from typing import Any

import numpy as np


CORNER_LENGTHS = {"W25": 14, "W26": 16, "W35": 16, "W36": 18}
SU3_TRACE_SUPPORT = (-0.5, 1.0)


def _fraction_to_float_bound(value: Fraction, *, lower: bool) -> float:
    """Round an exact rational outward to one binary64 endpoint."""
    try:
        rounded = float(value)
    except (OverflowError, ValueError) as exc:
        raise ValueError("exact mean endpoint is outside binary64 range") from exc
    if not math.isfinite(rounded):
        raise ValueError("exact mean endpoint is outside binary64 range")
    represented = Fraction.from_float(rounded)
    if lower and represented > value:
        rounded = math.nextafter(rounded, -math.inf)
    elif not lower and represented < value:
        rounded = math.nextafter(rounded, math.inf)
    return rounded


def dyadic_mean_enclosures(values: object, indices: object) -> tuple[np.ndarray, np.ndarray]:
    """Enclose exact means of stored binary64 samples for each index row.

    The input floats are treated as exact dyadic rationals. Integer scaling and
    Python integer reductions avoid the cancellation error possible in
    ``numpy.mean`` when deciding whether a logarithm's argument is positive.
    ``indices`` may repeat entries, as required by a bootstrap draw.
    """
    raw = np.asarray(values)
    if (raw.ndim != 1 or raw.size < 1 or raw.dtype.kind != "f"
            or raw.dtype.itemsize > np.dtype(np.float64).itemsize):
        raise ValueError("values must be a non-empty one-dimensional binary floating array no wider than float64")
    numeric = raw.astype(np.float64, copy=False)
    if not np.isfinite(numeric).all():
        raise ValueError("values must be finite")

    index_rows = np.asarray(indices)
    if (index_rows.ndim != 2 or index_rows.shape[1] < 1
            or index_rows.dtype.kind not in "iu"):
        raise ValueError("indices must be a two-dimensional integer array with non-empty rows")
    if np.any(index_rows < 0) or np.any(index_rows >= numeric.size):
        raise ValueError("indices contain an out-of-range sample index")

    ratios = [float(value).as_integer_ratio() for value in numeric]
    powers = [denominator.bit_length() - 1 for _, denominator in ratios]
    common_power = max(powers, default=0)
    units = np.asarray([
        numerator << (common_power - power)
        for (numerator, _), power in zip(ratios, powers)
    ], dtype=object)
    integer_sums = np.sum(units[index_rows], axis=1, dtype=object)
    denominator = (1 << common_power) * int(index_rows.shape[1])

    lower = np.empty(index_rows.shape[0], dtype=np.float64)
    upper = np.empty(index_rows.shape[0], dtype=np.float64)
    for row, integer_sum in enumerate(integer_sums):
        exact_mean = Fraction(int(integer_sum), denominator)
        lower[row] = _fraction_to_float_bound(exact_mean, lower=True)
        upper[row] = _fraction_to_float_bound(exact_mean, lower=False)
    return lower, upper


def canonical_mean_enclosure(mean_lower: float, mean_upper: float,
                             pointwise_error: float) -> tuple[float, float]:
    """Outward-expand a computed-mean interval by an exact dyadic error bound."""
    lower = _real(mean_lower, "mean_lower")
    upper = _real(mean_upper, "mean_upper")
    error = _real(pointwise_error, "pointwise_error")
    if lower > upper:
        raise ValueError("mean_upper must be >= mean_lower")
    if error < 0.0:
        raise ValueError("pointwise_error must be nonnegative")
    exact_error = Fraction.from_float(error)
    lower_exact = Fraction.from_float(lower) - exact_error
    upper_exact = Fraction.from_float(upper) + exact_error
    return (
        _fraction_to_float_bound(lower_exact, lower=True),
        _fraction_to_float_bound(upper_exact, lower=False),
    )


def _real(value: Any, name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, Real):
        raise ValueError(f"{name} must be a real scalar")
    result = float(value)
    if not math.isfinite(result):
        raise ValueError(f"{name} must be finite")
    return result


def factor_polar_su3_distance(*, gram_defect: float,
                              determinant_phase: float) -> dict[str, float]:
    """Bound ``||M-Q||_2`` for a nearby SU(3) polar factor ``Q``.

    Inputs are assumed uniform bounds for the actual stored factor:
    ``||M†M-I||_2 <= gram_defect < 1`` and
    ``|arg(det(M))| <= determinant_phase <= pi`` (principal phase in radians).
    The returned binary64 values are for conditional sensitivity calculations;
    production certification must outward-enclose these operations and bind
    the inputs to the captured source bytes.
    """
    epsilon = _real(gram_defect, "gram_defect")
    theta = _real(determinant_phase, "determinant_phase")
    if not 0.0 <= epsilon < 1.0:
        raise ValueError("gram_defect must be in [0, 1)")
    if not 0.0 <= theta <= math.pi:
        raise ValueError("determinant_phase must be in [0, pi]")
    gram_distance = epsilon / (1.0 + math.sqrt(1.0 - epsilon))
    phase_distance = 2.0 * math.sin(theta / 6.0)
    total = gram_distance + phase_distance
    if not all(math.isfinite(value) for value in (gram_distance, phase_distance, total)):
        raise ValueError("factor distance overflowed")
    return {
        "gram_distance_upper": gram_distance,
        "phase_distance_upper": phase_distance,
        "factor_distance_upper": total,
    }


def rectangle_path_error_bound(*, gram_defect: float,
                               determinant_phase: float,
                               factor_count: int,
                               loop_arithmetic_error: float = 0.0) -> dict[str, float | int | list[float]]:
    """Propagate one uniform factor bound to one normalized real loop.

    ``loop_arithmetic_error`` is an additional operator-norm-equivalent bound
    for product/trace/normalization arithmetic.  It must itself be supplied by
    an outward error analysis; the default zero is only a factor-only
    sensitivity calculation.
    """
    if isinstance(factor_count, bool) or not isinstance(factor_count, int) or factor_count < 1:
        raise ValueError("factor_count must be a positive integer")
    arithmetic = _real(loop_arithmetic_error, "loop_arithmetic_error")
    if arithmetic < 0.0:
        raise ValueError("loop_arithmetic_error must be nonnegative")
    factor = factor_polar_su3_distance(
        gram_defect=gram_defect, determinant_phase=determinant_phase,
    )
    d = factor["factor_distance_upper"]
    # expm1/log1p preserves small departures from one for the sensitivity grid.
    factor_only = math.expm1(factor_count * math.log1p(d))
    total = factor_only + arithmetic
    if not math.isfinite(total):
        raise ValueError("path error bound overflowed")
    return {
        **factor,
        "factor_count": factor_count,
        "factor_only_error_upper": factor_only,
        "loop_arithmetic_error_upper": arithmetic,
        "total_error_upper": total,
        "computed_trace_support": [SU3_TRACE_SUPPORT[0] - total,
                                   SU3_TRACE_SUPPORT[1] + total],
    }


def rectangle_canonical_transfer_bound(
    *,
    gram_defect: float,
    determinant_phase: float,
    canonical_factor_error: float,
    factor_count: int,
    loop_arithmetic_error: float,
) -> dict[str, float | int | list[float]]:
    """Outward factor-to-canonical path bound for the C reader.

    ``canonical_factor_error`` bounds the operator-norm distance from the
    auxiliary polar SU(3) factor to the frozen canonical stout factor, uniformly
    over every factor/configuration. The Gram term uses
    ``||M-Q||_2 <= epsilon`` for ``||M†M-I||_2 <= epsilon < 1``; this is
    looser than the sharp ``epsilon/(2-epsilon)`` envelope but avoids a rounded
    denominator. The determinant-phase term uses
    ``2 sin(theta/6) <= theta/3``. Positive
    binary64 arithmetic is rounded upward after each operation; the returned
    trace-support endpoints are rounded outward.
    """
    epsilon = _real(gram_defect, "gram_defect")
    theta = _real(determinant_phase, "determinant_phase")
    canonical = _real(canonical_factor_error, "canonical_factor_error")
    arithmetic = _real(loop_arithmetic_error, "loop_arithmetic_error")
    if not 0.0 <= epsilon < 1.0:
        raise ValueError("gram_defect must be in [0, 1)")
    if not 0.0 <= theta <= math.pi:
        raise ValueError("determinant_phase must be in [0, pi]")
    if canonical < 0.0 or arithmetic < 0.0:
        raise ValueError("canonical factor and loop arithmetic errors must be nonnegative")
    if isinstance(factor_count, bool) or not isinstance(factor_count, int) or factor_count < 1:
        raise ValueError("factor_count must be a positive integer")

    def up(value: float) -> float:
        if not math.isfinite(value):
            raise ValueError("outward arithmetic overflowed")
        return 0.0 if value == 0.0 else math.nextafter(value, math.inf)

    gram = epsilon
    phase = 0.0 if theta == 0.0 else up(theta / 3.0)
    polar = up(gram + phase) if gram or phase else 0.0
    factor_error = up(polar + canonical) if polar or canonical else 0.0
    factor_norm = up(1.0 + factor_error) if factor_error else 1.0
    product_upper = 1.0
    if factor_error:
        for _ in range(factor_count):
            product_upper = up(product_upper * factor_norm)
    factor_path = 0.0 if factor_error == 0.0 else up(product_upper - 1.0)
    total = up(factor_path + arithmetic) if factor_path or arithmetic else 0.0
    support_lower = math.nextafter(SU3_TRACE_SUPPORT[0] - total, -math.inf)
    support_upper = math.nextafter(SU3_TRACE_SUPPORT[1] + total, math.inf)
    return {
        "gram_distance_upper": gram,
        "phase_distance_upper": phase,
        "polar_to_canonical_factor_error_upper": canonical,
        "per_factor_error_upper": factor_error,
        "factor_count": factor_count,
        "factor_path_error_upper": factor_path,
        "loop_arithmetic_error_upper": arithmetic,
        "total_error_upper": total,
        "computed_trace_support": [support_lower, support_upper],
    }


def transfer_mean_box_to_canonical(*, computed_lower: float,
                                   computed_upper: float,
                                   pointwise_error: float) -> dict[str, float | str]:
    """Transfer one already-covered computed-loop mean box deterministically.

    If every paired observation differs from its canonical target by at most
    ``pointwise_error``, the same coverage event implies this expanded box.
    No new alpha or TV payment is needed.  Strict positivity is required before
    any logarithm is taken.
    """
    lower = _real(computed_lower, "computed_lower")
    upper = _real(computed_upper, "computed_upper")
    error = _real(pointwise_error, "pointwise_error")
    if lower > upper:
        raise ValueError("computed_upper must be >= computed_lower")
    if error < 0.0:
        raise ValueError("pointwise_error must be nonnegative")
    canonical_lower = lower - error
    canonical_upper = upper + error
    if canonical_lower <= 0.0:
        return {
            "status": "ABSTAIN_CANONICAL_MEAN_NOT_POSITIVE",
            "lower": canonical_lower,
            "upper": canonical_upper,
        }
    return {
        "status": "CONDITIONAL_SAME_EVENT_TRANSFER",
        "lower": canonical_lower,
        "upper": canonical_upper,
    }


def signed_log_shift_bound(*, mean_lower: float,
                           pointwise_error: float) -> tuple[float, float]:
    """Bound ``log(mu_canonical)-log(mu_computed)`` from a positive floor."""
    lower = _real(mean_lower, "mean_lower")
    error = _real(pointwise_error, "pointwise_error")
    if error < 0.0:
        raise ValueError("pointwise_error must be nonnegative")
    if lower <= error:
        raise ValueError("mean_lower must be strictly larger than pointwise_error")
    return (math.log1p(-error / lower), math.log1p(error / lower))
