"""Second-order Taylor enclosures for the synthetic continuous-mass Pion probe.

The shared mass variable is kept through interval automatic differentiation:
the midpoint value and first derivative are point intervals, while the second
derivative is enclosed over the whole cell.  This remains a deterministic,
synthetic amplitude-departure diagnostic, not the Pion v1 score.
"""
from __future__ import annotations

from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction
from typing import Callable

from .robust_score_mass_interval import (
    Interval,
    _binary,
    _interval_json,
    _risk_interval,
    _signal,
    add,
    div_positive,
    exp_negative,
    mul,
    point,
    risk_ratio_interval,
    square,
    sub,
)


Jet2 = tuple[Interval, Interval, Interval]  # value, first derivative, second derivative


def _jet_constant(value: Decimal | str | int) -> Jet2:
    zero = point(0)
    return point(value), zero, zero


def _jet_add(left: Jet2, right: Jet2) -> Jet2:
    return tuple(add(a, b) for a, b in zip(left, right))  # type: ignore[return-value]


def _jet_sub(left: Jet2, right: Jet2) -> Jet2:
    return tuple(sub(a, b) for a, b in zip(left, right))  # type: ignore[return-value]


def _jet_mul(left: Jet2, right: Jet2) -> Jet2:
    value = mul(left[0], right[0])
    first = add(mul(left[1], right[0]), mul(left[0], right[1]))
    second = add(
        add(mul(left[2], right[0]), mul(point(2), mul(left[1], right[1]))),
        mul(left[0], right[2]),
    )
    return value, first, second


def _jet_reciprocal(value: Jet2) -> Jet2:
    inverse = div_positive(point(1), value[0])
    value_sq = square(value[0])
    value_cubed = mul(value_sq, value[0])
    first = sub(point(0), div_positive(value[1], value_sq))
    second = sub(
        div_positive(mul(point(2), square(value[1])), value_cubed),
        div_positive(value[2], value_sq),
    )
    return inverse, first, second


def _jet_div_positive(numerator: Jet2, denominator: Jet2) -> Jet2:
    return _jet_mul(numerator, _jet_reciprocal(denominator))


def _jet_scale(value: Jet2, factor: int | Decimal) -> Jet2:
    constant = _jet_constant(factor)
    return _jet_mul(value, constant)


def _jet_exp_negative(argument: Jet2) -> Jet2:
    result = exp_negative(argument[0])
    first = mul(sub(point(0), result), argument[1])
    second = sub(
        mul(result, square(argument[1])),
        mul(result, argument[2]),
    )
    return result, first, second


def _periodic_shape_jet(mass: Jet2, time: int, temporal: int = 16) -> Jet2:
    first = _jet_exp_negative(_jet_scale(mass, time))
    second = _jet_exp_negative(_jet_scale(mass, temporal - time))
    return _jet_add(first, second)


def _departure_jet(
    mass_value: Interval,
    mass_first: Interval,
    *,
    ground_mass: float,
    excited_ratio: float,
    excited_mass: float,
    score_times: tuple[int, ...] = (1, 2, 3, 4),
    late_times: tuple[int, ...] = (5, 6, 7, 8),
) -> Jet2:
    mass = mass_value, mass_first, point(0)
    late_shapes = [_periodic_shape_jet(mass, time) for time in late_times]
    numerator = _jet_constant(0)
    denominator = _jet_constant(0)
    for time, shape in zip(late_times, late_shapes):
        signal = _jet_constant(_signal(ground_mass, excited_ratio, excited_mass, time))
        numerator = _jet_add(numerator, _jet_mul(signal, shape))
        denominator = _jet_add(denominator, _jet_mul(shape, shape))
    amplitude = _jet_div_positive(numerator, denominator)

    loss = _jet_constant(0)
    for time in score_times:
        shape = _periodic_shape_jet(mass, time)
        signal = _jet_constant(_signal(ground_mass, excited_ratio, excited_mass, time))
        ratio = _jet_div_positive(signal, _jet_mul(amplitude, shape))
        departure = _jet_sub(ratio, _jet_constant(1))
        loss = _jet_add(loss, _jet_mul(departure, departure))
    return _jet_scale(loss, Decimal(1) / Decimal(len(score_times)))


def _fraction_decimal_exact(value: Fraction) -> Decimal:
    """Convert a terminating rational to Decimal without context rounding."""
    if value < 0:
        return -_fraction_decimal_exact(-value)
    denominator = value.denominator
    count2 = count5 = 0
    while denominator % 2 == 0:
        denominator //= 2
        count2 += 1
    while denominator % 5 == 0:
        denominator //= 5
        count5 += 1
    if denominator != 1:
        raise ValueError("mass endpoint midpoint is not a terminating decimal")
    scale = max(count2, count5)
    integer = value.numerator * (2 ** (scale - count2)) * (5 ** (scale - count5))
    digits = tuple(int(character) for character in str(integer)) if integer else (0,)
    return Decimal((0, digits, -scale))


def _midpoint_and_radius(interval: Interval) -> tuple[Decimal, Decimal]:
    left, right = map(Fraction, interval)
    midpoint = _fraction_decimal_exact((left + right) / 2)
    radius = _fraction_decimal_exact((right - left) / 2)
    return midpoint, radius


def _departure_taylor2_interval(
    mass: Interval,
    *,
    ground_mass: float,
    excited_ratio: float,
    excited_mass: float = 0.90,
) -> Interval:
    """Intersect the natural enclosure with a rigorous second-order Taylor form."""
    midpoint, radius = _midpoint_and_radius(mass)
    point_jet = _departure_jet(
        point(midpoint), point(1), ground_mass=ground_mass,
        excited_ratio=excited_ratio, excited_mass=excited_mass,
    )
    whole_jet = _departure_jet(
        mass, point(1), ground_mass=ground_mass,
        excited_ratio=excited_ratio, excited_mass=excited_mass,
    )
    delta = (Decimal(0) - radius, radius)
    delta_squared = square(delta)
    linear = mul(point_jet[1], delta)
    quadratic = mul(mul(point("0.5"), whole_jet[2]), delta_squared)
    taylor = add(add(point_jet[0], linear), quadratic)
    natural = _risk_interval(
        mass, ground_mass=ground_mass, excited_ratio=excited_ratio,
        excited_mass=excited_mass,
    )
    result = max(natural[0], taylor[0]), min(natural[1], taylor[1])
    if result[0] > result[1]:
        raise ArithmeticError("natural and second-order Taylor enclosures are disjoint")
    return result


def risk_ratio_taylor2_interval(
    mass: Interval,
    *,
    ground_mass: float,
    local_ratio: float,
    candidate_ratio: float,
    excited_mass: float = 0.90,
) -> Interval:
    """Enclose D(local;m)/D(candidate;m) with second-order shared-mass Taylor forms."""
    local = _departure_taylor2_interval(
        mass, ground_mass=ground_mass, excited_ratio=local_ratio,
        excited_mass=excited_mass,
    )
    candidate = _departure_taylor2_interval(
        mass, ground_mass=ground_mass, excited_ratio=candidate_ratio,
        excited_mass=excited_mass,
    )
    return div_positive(local, candidate)


def _outward_width(interval: Interval) -> Decimal:
    return _binary(interval[1], interval[0], "sub", ROUND_CEILING)


def enclose_continuous_mass_taylor2(
    *,
    ground_mass: float,
    local_ratio: float,
    candidate_ratio: float,
    mass_domain: tuple[str, str] = ("0.30", "0.60"),
    target_ratio_width: str = "0.05",
    max_cells: int = 1024,
    method: str = "taylor2",
) -> dict:
    """Run a no-clobber-compatible cell encloser using natural or Taylor2 bounds."""
    left, right = map(Decimal, mass_domain)
    target = Decimal(target_ratio_width)
    if left < 0 or right <= left or target <= 0 or max_cells < 1:
        raise ValueError("invalid mass interval, target width, or cell budget")
    if method not in {"natural", "taylor2"}:
        raise ValueError("method must be natural or taylor2")
    ratio_function: Callable[..., Interval] = (
        risk_ratio_interval if method == "natural" else risk_ratio_taylor2_interval
    )
    pending = [(left, right)]
    cells: list[dict] = []
    unresolved: list[tuple[Decimal, Decimal, str]] = []
    while pending:
        lo, hi = pending.pop()
        ratio: Interval | None
        try:
            ratio = ratio_function(
                (lo, hi), ground_mass=ground_mass,
                local_ratio=local_ratio, candidate_ratio=candidate_ratio,
            )
            failure = ""
        except (ValueError, ZeroDivisionError) as exc:
            ratio, failure = None, str(exc)
        width = _outward_width(ratio) if ratio is not None else None
        if ratio is not None and width <= target:
            cells.append({"mass": (lo, hi), "ratio": ratio, "reason": ""})
            continue
        if len(cells) + len(pending) + 2 > max_cells:
            reason = "SUBDIVISION_BUDGET" if ratio is not None else failure
            unresolved.append((lo, hi, reason))
            if ratio is not None:
                cells.append({"mass": (lo, hi), "ratio": ratio, "reason": reason})
            continue
        midpoint, _ = _midpoint_and_radius((lo, hi))
        if midpoint in {lo, hi}:
            unresolved.append((lo, hi, "MASS_PRECISION_LIMIT"))
            continue
        pending.append((midpoint, hi))
        pending.append((lo, midpoint))
    cells.sort(key=lambda row: row["mass"][0])
    has_unbounded = any(reason != "SUBDIVISION_BUDGET" for _, _, reason in unresolved)
    outer = None
    if cells and not has_unbounded:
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
                _binary(outer[0], Decimal(100), "mul", ROUND_FLOOR),
                _binary(outer[1], Decimal(100), "mul", ROUND_CEILING),
            )) if outer else None
        ),
        "cell_enclosures": [
            {"mass_interval": [str(row["mass"][0]), str(row["mass"][1])],
             "risk_ratio": _interval_json(row["ratio"]),
             "status": "UNRESOLVED" if row["reason"] else "ENCLOSED",
             "reason": row["reason"]}
            for row in cells
        ],
        "unresolved_without_ratio": [
            [str(lo), str(hi), reason]
            for lo, hi, reason in unresolved
            if not any(row["mass"] == (lo, hi) for row in cells)
        ],
        "limitations": [
            "synthetic deterministic amplitude-fit departure only; not the v1 bootstrap risk or physical score",
            "Taylor theorem is conditional on the differentiable amplitude model and every interval denominator being proved positive",
            "no PP/A4P, production, validation, or sealed data were accessed",
        ],
    }
