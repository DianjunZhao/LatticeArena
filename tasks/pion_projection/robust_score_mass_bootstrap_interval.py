"""Outward mass enclosures for the complete variance + departure risk.

Inputs are a fixed synthetic block panel, fixed bootstrap indices and frozen
bootstrap masses. This is a CPU method diagnostic, not coverage or a
production score.
"""
from __future__ import annotations

from decimal import Decimal
from typing import Any

import numpy as np

from tasks.pion_projection.robust_score_mass_interval import (
    Interval,
    _binary,
    _interval_json,
    add,
    div_positive,
    mul,
    point,
    square,
)
from tasks.pion_projection.robust_score_mass_taylor import (
    Jet2,
    _jet_add,
    _jet_constant,
    _jet_div_positive,
    _jet_mul,
    _jet_sub,
    _midpoint_and_radius,
    _outward_width,
    _periodic_shape_jet,
)


def _d(value: float | np.floating) -> Decimal:
    return Decimal.from_float(float(value))


def _average(value: Jet2, count: int) -> Jet2:
    return _jet_div_positive(value, _jet_constant(count))


def _jet_square(value: Jet2) -> Jet2:
    """Square a jet without losing the nonnegative value range to dependency."""
    first = mul(point(2), mul(value[0], value[1]))
    second = add(
        mul(point(2), square(value[1])),
        mul(point(2), mul(value[0], value[2])),
    )
    return square(value[0]), first, second


def _shape_vector(mass: Jet2, times: tuple[int, ...], temporal: int) -> list[Jet2]:
    return [_periodic_shape_jet(mass, time, temporal) for time in times]


def _fit_amplitude_jet(
    shape: list[Jet2],
    mean: np.ndarray,
    inverse: np.ndarray,
) -> Jet2:
    numerator = _jet_constant(0)
    denominator = _jet_constant(0)
    for i in range(len(shape)):
        for j in range(len(shape)):
            metric = _jet_constant(_d(inverse[i, j]))
            numerator = _jet_add(
                numerator,
                _jet_mul(_jet_mul(shape[i], metric), _jet_constant(_d(mean[j]))),
            )
            denominator = _jet_add(
                denominator,
                _jet_mul(_jet_mul(shape[i], metric), shape[j]),
            )
    return _jet_div_positive(numerator, denominator)


def complete_bootstrap_variance_interval(
    *,
    bootstrap_means: np.ndarray,
    inverse: np.ndarray,
    bootstrap_masses: np.ndarray,
    temporal: int = 16,
    amplitude_times: tuple[int, ...] = (6, 7, 8),
    score_times: tuple[int, ...] = (2, 3, 4, 5),
) -> Interval:
    """Outward variance component; frozen bootstrap masses make it m-invariant."""
    if bootstrap_means.ndim != 2 or len(bootstrap_means) < 2:
        raise ValueError("at least two frozen bootstrap mean rows are required")
    if len(bootstrap_masses) != len(bootstrap_means):
        raise ValueError("bootstrap masses and mean rows must have identical lengths")
    if inverse.shape != (len(amplitude_times), len(amplitude_times)):
        raise ValueError("late-time inverse covariance has the wrong shape")
    if not all(np.isfinite(array).all()
               for array in (bootstrap_means, inverse, bootstrap_masses)):
        raise ValueError("nonfinite frozen bootstrap input")
    if max(amplitude_times + score_times) >= bootstrap_means.shape[1]:
        raise ValueError("requested time lies outside the frozen panel")

    q_rows_by_time: list[list[Jet2]] = [[] for _ in score_times]
    for row, bootstrap_mass in zip(bootstrap_means, bootstrap_masses):
        mass_jet = _jet_constant(_d(bootstrap_mass))
        fit_shape = _shape_vector(mass_jet, amplitude_times, temporal)
        amp = _fit_amplitude_jet(fit_shape, row[list(amplitude_times)], inverse)
        for time_index, time in enumerate(score_times):
            shape = _periodic_shape_jet(mass_jet, time, temporal)
            q_rows_by_time[time_index].append(
                _jet_div_positive(_jet_constant(_d(row[time])), _jet_mul(amp, shape))
            )

    variance = _jet_constant(0)
    for q_rows in q_rows_by_time:
        pair_sum = _jet_constant(0)
        for left in range(len(q_rows)):
            for right in range(left + 1, len(q_rows)):
                difference = _jet_sub(q_rows[left], q_rows[right])
                pair_sum = _jet_add(pair_sum, _jet_square(difference))
        pair_denominator = len(q_rows) * (len(q_rows) - 1)
        variance = _jet_add(
            variance, _jet_div_positive(pair_sum, _jet_constant(pair_denominator)),
        )
    return _average(variance, len(score_times))[0]


def complete_risk_jet(
    mass: Interval,
    *,
    mean: np.ndarray,
    bootstrap_means: np.ndarray,
    inverse: np.ndarray,
    bootstrap_masses: np.ndarray,
    bootstrap_variance: Interval | None = None,
    temporal: int = 16,
    amplitude_times: tuple[int, ...] = (6, 7, 8),
    score_times: tuple[int, ...] = (2, 3, 4, 5),
) -> Jet2:
    """Jet for variance(q_boot) + mean((q_central - 1)^2)."""
    if bootstrap_means.ndim != 2 or len(bootstrap_means) < 2:
        raise ValueError("at least two frozen bootstrap mean rows are required")
    if len(bootstrap_masses) != len(bootstrap_means):
        raise ValueError("bootstrap masses and mean rows must have identical lengths")
    if inverse.shape != (len(amplitude_times), len(amplitude_times)):
        raise ValueError("late-time inverse covariance has the wrong shape")
    if mean.ndim != 1 or bootstrap_means.shape[1] != len(mean):
        raise ValueError("mean and bootstrap mean time axes differ")
    if max(amplitude_times + score_times) >= len(mean):
        raise ValueError("requested time lies outside the frozen panel")
    if not all(np.isfinite(array).all() for array in (mean, bootstrap_means, inverse, bootstrap_masses)):
        raise ValueError("nonfinite frozen panel input")

    mass_jet: Jet2 = (mass, point(1), point(0))
    amplitude_shape = _shape_vector(mass_jet, amplitude_times, temporal)
    amp = _fit_amplitude_jet(
        amplitude_shape, mean[list(amplitude_times)], inverse,
    )
    q_central: list[Jet2] = []
    for time in score_times:
        shape = _periodic_shape_jet(mass_jet, time, temporal)
        denominator = _jet_mul(amp, shape)
        q_central.append(_jet_div_positive(_jet_constant(_d(mean[time])), denominator))

    departure = _jet_constant(0)
    for q in q_central:
        residual = _jet_sub(q, _jet_constant(1))
        departure = _jet_add(departure, _jet_square(residual))
    departure = _average(departure, len(score_times))

    variance = bootstrap_variance or complete_bootstrap_variance_interval(
        bootstrap_means=bootstrap_means, inverse=inverse,
        bootstrap_masses=bootstrap_masses, temporal=temporal,
        amplitude_times=amplitude_times, score_times=score_times,
    )
    variance_jet: Jet2 = (variance, point(0), point(0))
    return _jet_add(variance_jet, departure)


def _natural_risk_interval(mass: Interval, **kwargs: Any) -> Interval:
    return complete_risk_jet(mass, **kwargs)[0]


def complete_risk_taylor2_interval(mass: Interval, **kwargs: Any) -> Interval:
    midpoint, radius = _midpoint_and_radius(mass)
    point_jet = complete_risk_jet((midpoint, midpoint), **kwargs)
    whole_jet = complete_risk_jet(mass, **kwargs)
    delta = (Decimal(0) - radius, radius)
    quadratic = mul(mul(point("0.5"), whole_jet[2]), square(delta))
    linear = mul(point_jet[1], delta)
    taylor = add(add(point_jet[0], linear), quadratic)
    natural = whole_jet[0]
    result = max(taylor[0], natural[0]), min(taylor[1], natural[1])
    if result[0] > result[1]:
        raise ArithmeticError("natural and complete-risk Taylor enclosures are disjoint")
    return result


def complete_risk_ratio_interval(
    mass: Interval,
    *,
    local: dict[str, Any],
    candidate: dict[str, Any],
    method: str = "taylor2",
) -> Interval:
    if method not in {"natural", "taylor2"}:
        raise ValueError("method must be natural or taylor2")
    risk = complete_risk_taylor2_interval if method == "taylor2" else _natural_risk_interval
    return div_positive(risk(mass, **local), risk(mass, **candidate))


def enclose_complete_risk_ratio(
    *,
    local: dict[str, Any],
    candidate: dict[str, Any],
    mass_domain: tuple[str, str],
    method: str,
    target_ratio_width: str = "0.10",
    max_cells: int = 256,
) -> dict[str, Any]:
    left, right, target = map(Decimal, (*mass_domain, target_ratio_width))
    if left < 0 or right <= left or target <= 0 or max_cells < 1:
        raise ValueError("invalid interval target or cell budget")
    if method not in {"natural", "taylor2"}:
        raise ValueError("method must be natural or taylor2")
    pending = [(left, right)]
    cells: list[dict[str, Any]] = []
    unresolved: list[tuple[Decimal, Decimal, str]] = []
    while pending:
        lo, hi = pending.pop()
        try:
            interval = complete_risk_ratio_interval(
                (lo, hi), local=local, candidate=candidate, method=method,
            )
            failure = ""
        except (ValueError, ZeroDivisionError) as exc:
            interval, failure = None, str(exc)
        width = _outward_width(interval) if interval is not None else None
        if interval is not None and width <= target:
            cells.append({"mass": (lo, hi), "ratio": interval, "reason": ""})
            continue
        if len(cells) + len(pending) + 2 > max_cells:
            reason = ("SUBDIVISION_BUDGET" if interval is not None else
                      f"SUBDIVISION_BUDGET_AND_UNPROVEN_DENOMINATOR: {failure}")
            unresolved.append((lo, hi, reason))
            if interval is not None:
                cells.append({"mass": (lo, hi), "ratio": interval, "reason": reason})
            continue
        midpoint, _ = _midpoint_and_radius((lo, hi))
        if midpoint in {lo, hi}:
            unresolved.append((lo, hi, "MASS_PRECISION_LIMIT"))
            continue
        pending.extend(((midpoint, hi), (lo, midpoint)))
    cells.sort(key=lambda row: row["mass"][0])
    has_unbounded_gap = any(reason != "SUBDIVISION_BUDGET" for _, _, reason in unresolved)
    outer = None
    if cells and not has_unbounded_gap:
        outer = min(row["ratio"][0] for row in cells), max(row["ratio"][1] for row in cells)
    return {
        "method": method,
        "status": "CONTINUOUS_INTERVAL_ENCLOSED" if not unresolved else "ABSTAIN_UNRESOLVED_SUBBOX",
        "mass_domain": [str(left), str(right)],
        "target_ratio_width": str(target),
        "max_cells": max_cells,
        "cell_count": len(cells),
        "unresolved_count": len(unresolved),
        "unresolved_mass_intervals": [[str(lo), str(hi), reason]
                                       for lo, hi, reason in unresolved],
        "outer_enclosure_complete": outer is not None,
        "global_risk_ratio_outer_enclosure": _interval_json(outer) if outer else None,
        "global_score_outer_enclosure_100": (
            _interval_json((
                _binary(outer[0], Decimal(100), "mul", "ROUND_FLOOR"),
                _binary(outer[1], Decimal(100), "mul", "ROUND_CEILING"),
            )) if outer else None
        ),
        "cell_enclosures": [
            {"mass_interval": [str(row["mass"][0]), str(row["mass"][1])],
             "risk_ratio": _interval_json(row["ratio"]),
             "status": "UNRESOLVED" if row["reason"] else "ENCLOSED",
             "reason": row["reason"]}
            for row in cells
        ],
    }
