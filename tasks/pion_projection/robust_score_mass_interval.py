"""Outward decimal-interval bounds for a noiseless continuous-mass control.

This is deliberately not the Pion v1 score: it bounds only the deterministic
amplitude-fit departure component for a frozen synthetic two-state signal.
"""
from __future__ import annotations

from decimal import (
    Decimal, ROUND_CEILING, ROUND_FLOOR, ROUND_HALF_EVEN, localcontext,
)
from dataclasses import dataclass


Interval = tuple[Decimal, Decimal]
_PRECISION = 64
_ONE = Decimal(1)
_ZERO = Decimal(0)


def point(value: Decimal | int | str) -> Interval:
    x = value if isinstance(value, Decimal) else Decimal(value)
    return x, x


def _binary(a: Decimal, b: Decimal, op: str, rounding: str) -> Decimal:
    with localcontext() as ctx:
        ctx.prec = _PRECISION
        ctx.rounding = rounding
        if op == "add":
            return a + b
        if op == "sub":
            return a - b
        if op == "mul":
            return a * b
        if op == "div":
            return a / b
        raise ValueError(f"unknown interval operation {op}")


def add(a: Interval, b: Interval) -> Interval:
    return (_binary(a[0], b[0], "add", ROUND_FLOOR),
            _binary(a[1], b[1], "add", ROUND_CEILING))


def sub(a: Interval, b: Interval) -> Interval:
    return (_binary(a[0], b[1], "sub", ROUND_FLOOR),
            _binary(a[1], b[0], "sub", ROUND_CEILING))


def mul(a: Interval, b: Interval) -> Interval:
    lower = [_binary(x, y, "mul", ROUND_FLOOR) for x in a for y in b]
    upper = [_binary(x, y, "mul", ROUND_CEILING) for x in a for y in b]
    return min(lower), max(upper)


def div_positive(a: Interval, b: Interval) -> Interval:
    if b[0] <= 0:
        raise ZeroDivisionError("interval denominator is not proven positive")
    reciprocal = (
        _binary(_ONE, b[1], "div", ROUND_FLOOR),
        _binary(_ONE, b[0], "div", ROUND_CEILING),
    )
    return mul(a, reciprocal)


def square(a: Interval) -> Interval:
    if a[0] <= 0 <= a[1]:
        lo = _ZERO
    else:
        lo = min(_binary(a[0], a[0], "mul", ROUND_FLOOR),
                 _binary(a[1], a[1], "mul", ROUND_FLOOR))
    hi = max(_binary(a[0], a[0], "mul", ROUND_CEILING),
             _binary(a[1], a[1], "mul", ROUND_CEILING))
    return lo, hi


def _exp_neg_point(x: Decimal) -> Interval:
    if x < 0:
        raise ValueError("exp(-x) helper requires x >= 0")
    if x == 0:
        return point(1)
    with localcontext() as ctx:
        ctx.prec = _PRECISION
        ctx.rounding = ROUND_HALF_EVEN
        nearest = (-x).exp()
        # Decimal.exp is correctly rounded; adjacent context values enclose it.
        return nearest.next_minus(ctx), nearest.next_plus(ctx)


def exp_negative(x: Interval) -> Interval:
    """Outward enclosure of exp(-x) for a nonnegative interval."""
    if x[0] < 0:
        raise ValueError("mass-time interval must be nonnegative")
    lo = _exp_neg_point(x[1])[0]
    hi = _exp_neg_point(x[0])[1]
    return lo, hi


def periodic_shape(mass: Interval, time: int, temporal: int = 16) -> Interval:
    if not 0 <= time <= temporal:
        raise ValueError("time is outside the periodic lattice extent")
    return add(
        exp_negative(mul(mass, point(time))),
        exp_negative(mul(mass, point(temporal - time))),
    )


def _signal(ground_mass: float, excited_ratio: float, excited_mass: float, time: int) -> Decimal:
    import math

    temporal = 16
    ground = math.exp(-ground_mass * time) + math.exp(-ground_mass * (temporal - time))
    excited = math.exp(-excited_mass * time) + math.exp(-excited_mass * (temporal - time))
    # Freeze each generated synthetic correlator as its exact binary64 value.
    return Decimal.from_float(ground + excited_ratio * excited)


def _risk_interval(
    mass: Interval,
    *,
    ground_mass: float,
    excited_ratio: float,
    excited_mass: float = 0.90,
    late_times: tuple[int, ...] = (5, 6, 7, 8),
    score_times: tuple[int, ...] = (1, 2, 3, 4),
) -> Interval:
    late_shapes = [periodic_shape(mass, t) for t in late_times]
    late_signal = [_signal(ground_mass, excited_ratio, excited_mass, t) for t in late_times]
    numerator: Interval = point(0)
    denominator: Interval = point(0)
    for f, c in zip(late_shapes, late_signal):
        numerator = add(numerator, mul(f, point(c)))
        denominator = add(denominator, square(f))
    amplitude = div_positive(numerator, denominator)
    loss: Interval = point(0)
    for time in score_times:
        f = periodic_shape(mass, time)
        q = div_positive(point(_signal(ground_mass, excited_ratio, excited_mass, time)),
                         mul(amplitude, f))
        loss = add(loss, square(sub(q, point(1))))
    count = Decimal(len(score_times))
    return (_binary(loss[0], count, "div", ROUND_FLOOR),
            _binary(loss[1], count, "div", ROUND_CEILING))


def risk_ratio_interval(
    mass: Interval,
    *,
    ground_mass: float,
    local_ratio: float,
    candidate_ratio: float,
    excited_mass: float = 0.90,
) -> Interval:
    """Enclose noiseless D(local)/D(candidate) for one mass interval."""
    local = _risk_interval(mass, ground_mass=ground_mass,
                           excited_ratio=local_ratio, excited_mass=excited_mass)
    candidate = _risk_interval(mass, ground_mass=ground_mass,
                               excited_ratio=candidate_ratio, excited_mass=excited_mass)
    return div_positive(local, candidate)


def _decimal_outward(value: Decimal, digits: int, *, upper: bool) -> str:
    quantum = Decimal(1).scaleb(-digits)
    with localcontext() as ctx:
        ctx.prec = _PRECISION
        ctx.rounding = ROUND_CEILING if upper else ROUND_FLOOR
        rounded = value.quantize(quantum)
    return format(rounded, f".{digits}f")


def _interval_json(interval: Interval, digits: int = 12) -> list[str]:
    return [_decimal_outward(interval[0], digits, upper=False),
            _decimal_outward(interval[1], digits, upper=True)]


@dataclass(frozen=True)
class Cell:
    left: Decimal
    right: Decimal
    ratio: Interval


def enclose_continuous_mass(
    *,
    ground_mass: float,
    local_ratio: float,
    candidate_ratio: float,
    mass_domain: tuple[str, str] = ("0.30", "0.60"),
    target_ratio_width: str = "0.01",
    max_cells: int = 1024,
) -> dict:
    """Subdivide the full closed interval; retain all cells at the cell budget."""
    left, right = map(Decimal, mass_domain)
    target = Decimal(target_ratio_width)
    if left < 0 or right <= left or target <= 0 or max_cells < 1:
        raise ValueError("invalid interval, tolerance, or cell budget")
    pending: list[tuple[Decimal, Decimal]] = [(left, right)]
    cells: list[Cell] = []
    failures: list[tuple[Decimal, Decimal, str]] = []
    while pending:
        lo, hi = pending.pop()
        try:
            ratio = risk_ratio_interval(
                (lo, hi), ground_mass=ground_mass, local_ratio=local_ratio,
                candidate_ratio=candidate_ratio,
            )
        except (ValueError, ZeroDivisionError) as exc:
            ratio = None
            failure = str(exc)
        ratio_width_upper = (
            _binary(ratio[1], ratio[0], "sub", ROUND_CEILING)
            if ratio is not None else None
        )
        if ratio is not None and ratio_width_upper <= target:
            cells.append(Cell(lo, hi, ratio))
            continue
        if len(cells) + len(pending) + 2 > max_cells:
            reason = "SUBDIVISION_BUDGET" if ratio is not None else failure
            failures.append((lo, hi, reason))
            if ratio is not None:
                cells.append(Cell(lo, hi, ratio))
            continue
        with localcontext() as ctx:
            ctx.prec = _PRECISION
            ctx.rounding = ROUND_HALF_EVEN
            mid = (lo + hi) / Decimal(2)
        pending.append((mid, hi))
        pending.append((lo, mid))
    cells.sort(key=lambda cell: cell.left)
    complete = not failures and len(cells) > 0
    has_unbounded_gap = any(reason != "SUBDIVISION_BUDGET" for _, _, reason in failures)
    global_ratio = None
    if cells and not has_unbounded_gap:
        global_ratio = (min(cell.ratio[0] for cell in cells),
                        max(cell.ratio[1] for cell in cells))
    return {
        "status": "CONTINUOUS_INTERVAL_ENCLOSED" if complete else "ABSTAIN_UNRESOLVED_SUBBOX",
        "certified_arithmetic": True,
        "interpretation": "outward decimal enclosure of noiseless synthetic amplitude-fit departure ratio only",
        "mass_domain": [str(left), str(right)],
        "target_cell_ratio_width": str(target),
        "max_cells": max_cells,
        "cell_count": len(cells),
        "unresolved_count": len(failures),
        "unresolved_mass_intervals": [[str(lo), str(hi), reason] for lo, hi, reason in failures],
        "outer_enclosure_complete": global_ratio is not None,
        "global_risk_ratio_outer_enclosure": _interval_json(global_ratio) if global_ratio else None,
        "global_score_outer_enclosure_100": (
            _interval_json((
                _binary(global_ratio[0], Decimal(100), "mul", ROUND_FLOOR),
                _binary(global_ratio[1], Decimal(100), "mul", ROUND_CEILING),
            )) if global_ratio else None
        ),
        "cell_enclosures": [
            {"mass_interval": [str(cell.left), str(cell.right)],
             "risk_ratio": _interval_json(cell.ratio)}
            for cell in cells
        ],
    }
