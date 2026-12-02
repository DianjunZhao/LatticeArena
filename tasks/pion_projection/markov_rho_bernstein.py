"""Exact Bernstein-polynomial bounds for Markov count tails over rho intervals."""
from __future__ import annotations

from fractions import Fraction
from heapq import heappop, heappush
from itertools import count
import math
from typing import Any


def _as_fraction(value: object, name: str) -> Fraction:
    if isinstance(value, bool):
        raise ValueError(f"{name} must be a finite real scalar")
    if isinstance(value, Fraction):
        return value
    if isinstance(value, int):
        return Fraction(value)
    if isinstance(value, float):
        if not math.isfinite(value):
            raise ValueError(f"{name} must be finite")
        return Fraction.from_float(value)
    raise ValueError(f"{name} must be a finite real scalar")


def _add(left: tuple[Fraction, ...], right: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    if not left:
        return right
    if not right:
        return left
    if len(left) != len(right):
        raise ValueError("Bernstein polynomial degrees must match")
    return tuple(a + b for a, b in zip(left, right))


def _scale(values: tuple[Fraction, ...], factor: Fraction) -> tuple[Fraction, ...]:
    return tuple(factor * value for value in values)


def _multiply_rho(
    coefficients: tuple[Fraction, ...], rho_lower: Fraction, rho_upper: Fraction,
) -> tuple[Fraction, ...]:
    """Multiply a Bernstein polynomial by rho on the mapped local interval."""
    if not coefficients:
        return tuple()
    degree = len(coefficients) - 1
    width = rho_upper - rho_lower
    result = []
    for index in range(degree + 2):
        elevated = Fraction(0)
        if index <= degree:
            elevated += Fraction(degree + 1 - index, degree + 1) * coefficients[index]
        if index > 0:
            elevated += Fraction(index, degree + 1) * coefficients[index - 1]
        times_u = (Fraction(index, degree + 1) * coefficients[index - 1]
                   if index > 0 else Fraction(0))
        result.append(rho_lower * elevated + width * times_u)
    return tuple(result)


def _multiply_one_minus_rho(
    coefficients: tuple[Fraction, ...], rho_lower: Fraction, rho_upper: Fraction,
) -> tuple[Fraction, ...]:
    """Multiply a Bernstein polynomial by 1-rho on the local interval."""
    if not coefficients:
        return tuple()
    degree = len(coefficients) - 1
    width = rho_upper - rho_lower
    result = []
    for index in range(degree + 2):
        elevated = Fraction(0)
        if index <= degree:
            elevated += Fraction(degree + 1 - index, degree + 1) * coefficients[index]
        if index > 0:
            elevated += Fraction(index, degree + 1) * coefficients[index - 1]
        times_u = (Fraction(index, degree + 1) * coefficients[index - 1]
                   if index > 0 else Fraction(0))
        result.append((1 - rho_lower) * elevated - width * times_u)
    return tuple(result)


def count_tail_bernstein_coefficients(
    n: int,
    theta: object,
    rho_interval: tuple[object, object],
    *,
    tail: str,
    count_threshold: int,
) -> tuple[Fraction, ...]:
    """Return degree-(n-1) Bernstein coefficients of a two-state count tail.

    The chain starts at its stationary law, has mean ``theta``, and transition
    matrix ``rho I + (1-rho) 1 pi_theta^T``. ``tail='lower'`` means
    ``P(K<=count_threshold)``; ``tail='upper'`` means
    ``P(K>=count_threshold)``. Every coefficient and recurrence operation is
    exact rational arithmetic for exact stored input values.
    """
    if isinstance(n, bool) or not isinstance(n, int) or n < 2:
        raise ValueError("n must be an integer >= 2")
    if tail not in {"lower", "upper"}:
        raise ValueError("tail must be 'lower' or 'upper'")
    if isinstance(count_threshold, bool) or not isinstance(count_threshold, int) or not 0 <= count_threshold <= n:
        raise ValueError("count_threshold must be an integer in [0,n]")
    if not isinstance(rho_interval, (tuple, list)) or len(rho_interval) != 2:
        raise ValueError("rho_interval must contain two endpoints")
    rho_lower = _as_fraction(rho_interval[0], "rho_lower")
    rho_upper = _as_fraction(rho_interval[1], "rho_upper")
    if not 0 <= rho_lower < rho_upper < 1:
        raise ValueError("rho interval must satisfy 0 <= lower < upper < 1")
    mean = _as_fraction(theta, "theta")
    if not -1 <= mean <= 1:
        raise ValueError("theta must lie in [-1,1]")
    p_plus = (1 + mean) / 2
    p_minus = 1 - p_plus

    # Each active entry is a Bernstein coefficient tuple on the same rho cell.
    distribution: list[list[tuple[Fraction, ...]]] = [
        [tuple(), tuple()] for _ in range(n + 1)
    ]
    distribution[0][0] = (p_minus,)
    distribution[1][1] = (p_plus,)
    for step in range(1, n):
        next_distribution: list[list[tuple[Fraction, ...]]] = [
            [tuple(), tuple()] for _ in range(n + 1)
        ]
        for positive_count in range(step + 1):
            minus = distribution[positive_count][0]
            plus = distribution[positive_count][1]
            if not minus and not plus:
                continue
            total = _add(minus, plus)
            new_minus = _add(
                _multiply_rho(minus, rho_lower, rho_upper),
                _scale(_multiply_one_minus_rho(total, rho_lower, rho_upper), p_minus),
            )
            new_plus = _add(
                _multiply_rho(plus, rho_lower, rho_upper),
                _scale(_multiply_one_minus_rho(total, rho_lower, rho_upper), p_plus),
            )
            next_distribution[positive_count][0] = new_minus
            next_distribution[positive_count + 1][1] = new_plus
        distribution = next_distribution

    if tail == "lower":
        selected = range(0, count_threshold + 1)
    else:
        selected = range(count_threshold, n + 1)
    total = tuple(Fraction(0) for _ in range(n))
    for positive_count in selected:
        for state in range(2):
            polynomial = distribution[positive_count][state]
            if polynomial:
                total = _add(total, polynomial)
    if len(total) != n:
        raise ArithmeticError("count-tail polynomial has an invalid degree")
    return total


def evaluate_bernstein(coefficients: tuple[Fraction, ...], coordinate: Fraction) -> Fraction:
    """Evaluate a Bernstein polynomial exactly at local coordinate in [0,1]."""
    if not isinstance(coordinate, Fraction) or not 0 <= coordinate <= 1:
        raise ValueError("coordinate must be a Fraction in [0,1]")
    degree = len(coefficients) - 1
    return sum(
        coefficients[index] * math.comb(degree, index)
        * coordinate**index * (1 - coordinate)**(degree - index)
        for index in range(degree + 1)
    )


def split_bernstein_half(
    coefficients: tuple[Fraction, ...],
) -> tuple[tuple[Fraction, ...], tuple[Fraction, ...]]:
    """Return exact de Casteljau left/right coefficients at local midpoint."""
    if not coefficients:
        raise ValueError("coefficients must be nonempty")
    levels = [coefficients]
    while len(levels[-1]) > 1:
        previous = levels[-1]
        levels.append(tuple((previous[i] + previous[i + 1]) / 2
                            for i in range(len(previous) - 1)))
    degree = len(coefficients) - 1
    left = tuple(levels[level][0] for level in range(degree + 1))
    right = tuple(levels[degree - level][level] for level in range(degree + 1))
    return left, right


def continuous_rho_tail_supremum_bound(
    n: int,
    theta: object,
    rho_interval: tuple[object, object],
    *,
    tail: str,
    count_threshold: int,
    tolerance: object = Fraction(1, 10**8),
    max_subdivisions: int = 4096,
) -> dict[str, Any]:
    """Bound a count-tail supremum on continuous rho by Bernstein subdivision.

    For every leaf cell, the polynomial lies between the minimum and maximum
    Bernstein coefficients. The supremum lower bound is the largest exact
    midpoint evaluation and the upper bound is the largest leaf coefficient.
    A budget stop still returns a valid outer supremum interval.
    """
    tol = _as_fraction(tolerance, "tolerance")
    if tol <= 0:
        raise ValueError("tolerance must be positive")
    if isinstance(max_subdivisions, bool) or not isinstance(max_subdivisions, int) or max_subdivisions < 0:
        raise ValueError("max_subdivisions must be an integer >= 0")
    coefficients = count_tail_bernstein_coefficients(
        n, theta, rho_interval, tail=tail, count_threshold=count_threshold,
    )
    root_mid = evaluate_bernstein(coefficients, Fraction(1, 2))
    serial = count()
    # Heap key is negative coefficient upper bound, so the largest-upper-bound cell is first.
    heap: list[tuple[Fraction, int, tuple[Fraction, ...], Fraction, Fraction]] = []
    heappush(heap, (-max(coefficients), next(serial), coefficients,
                    Fraction(0), Fraction(1)))
    lower_bound = root_mid
    subdivisions = 0
    trace = [{"subdivisions": 0, "lower": lower_bound,
              "upper": max(coefficients)}]
    while heap:
        upper_bound = -heap[0][0]
        if upper_bound - lower_bound <= tol:
            break
        if subdivisions >= max_subdivisions:
            break
        _, _, parent, local_lower, local_upper = heappop(heap)
        left, right = split_bernstein_half(parent)
        local_mid = (local_lower + local_upper) / 2
        lower_bound = max(
            lower_bound,
            evaluate_bernstein(left, Fraction(1, 2)),
            evaluate_bernstein(right, Fraction(1, 2)),
        )
        heappush(heap, (-max(left), next(serial), left,
                        local_lower, local_mid))
        heappush(heap, (-max(right), next(serial), right,
                        local_mid, local_upper))
        subdivisions += 1
        if subdivisions % 8 == 0 or subdivisions == max_subdivisions:
            trace.append({"subdivisions": subdivisions,
                          "lower": lower_bound,
                          "upper": -heap[0][0]})
    upper_bound = -heap[0][0]
    converged = upper_bound - lower_bound <= tol
    rho_lower = _as_fraction(rho_interval[0], "rho_lower")
    rho_upper = _as_fraction(rho_interval[1], "rho_upper")
    leaf_cells = []
    for negative_cell_upper, _, _, local_lower, local_upper in sorted(
        heap, key=lambda row: row[3],
    ):
        leaf_cells.append({
            "local_interval": [str(local_lower), str(local_upper)],
            "rho_interval": [str(rho_lower + (rho_upper - rho_lower) * local_lower),
                             str(rho_lower + (rho_upper - rho_lower) * local_upper)],
            "supremum_upper_bound_exact": str(-negative_cell_upper),
        })

    def lower_float(value: Fraction) -> float:
        result = float(value)
        return math.nextafter(result, -math.inf) if Fraction.from_float(result) > value else result

    def upper_float(value: Fraction) -> float:
        result = float(value)
        return math.nextafter(result, math.inf) if Fraction.from_float(result) < value else result

    return {
        "status": "CONDITIONAL_BERNSTEIN_SUP_BOUND" if converged else "ABSTAIN_SUBDIVISION_BUDGET",
        "tail": tail,
        "count_threshold": count_threshold,
        "n": n,
        "theta": str(_as_fraction(theta, "theta")),
        "rho_interval": [str(rho_lower), str(rho_upper)],
        "supremum_lower_bound": lower_float(lower_bound),
        "supremum_upper_bound": upper_float(upper_bound),
        "supremum_lower_bound_exact": f"{lower_bound.numerator}/{lower_bound.denominator}",
        "supremum_upper_bound_exact": f"{upper_bound.numerator}/{upper_bound.denominator}",
        "width": upper_float(upper_bound) - lower_float(lower_bound),
        "requested_tolerance": str(tol),
        "subdivisions": subdivisions,
        "remaining_cells": len(heap),
        "leaf_cells": leaf_cells,
        "max_subdivisions": max_subdivisions,
        "subdivision_trace": [
            {"subdivisions": row["subdivisions"],
             "lower": lower_float(row["lower"]),
             "upper": upper_float(row["upper"])}
            for row in trace
        ],
        "coefficient_count": len(coefficients),
        "arithmetic": "exact Fraction coefficient recursion, exact de Casteljau subdivision, outward float endpoints",
        "theorem_scope": "stationary two-state refresh chain; fixed theta; true rho lies in the declared interval",
    }
