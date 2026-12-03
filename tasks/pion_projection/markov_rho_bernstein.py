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
        result = value
    elif isinstance(value, int):
        result = Fraction(value)
    elif isinstance(value, float):
        if not math.isfinite(value):
            raise ValueError(f"{name} must be finite")
        result = Fraction.from_float(value)
    else:
        raise ValueError(f"{name} must be a finite real scalar")
    # Keep exact scalar telemetry within Python's standard decimal conversion
    # limit. This is an explicit API bound, not a probability approximation.
    if max(result.numerator.bit_length(), result.denominator.bit_length()) > 12000:
        raise ValueError(f"{name} exceeds the supported exact scalar size")
    return result


def _fraction_text(value: Fraction) -> str | None:
    """Serialize ordinary exact telemetry; omit pathological decimal integers."""
    if max(value.numerator.bit_length(), value.denominator.bit_length()) > 12000:
        return None
    return f"{value.numerator}/{value.denominator}"


def count_distribution_bernstein_coefficients(
    n: int, theta: object, rho_interval: tuple[object, object],
) -> tuple[tuple[Fraction, ...], ...]:
    """Return exact degree-(n-1) Bernstein coefficients for every count.

    The coefficient of index ``i`` is the count law averaged over masks with
    exactly ``n-1-i`` refreshed links. The dynamic program tracks refresh
    count, positive-state count, and final state, then exactly restricts the
    full-domain Bernstein polynomials to ``rho_interval``.
    """
    if isinstance(n, bool) or not isinstance(n, int) or n < 2:
        raise ValueError("n must be an integer >= 2")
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

    # Sum conditional state probabilities over all masks with the same refresh count.
    distribution: list[list[list[Fraction]]] = [
        [[Fraction(0)] for _ in range(2)] for _ in range(n + 1)
    ]
    distribution[0][0][0] = p_minus
    distribution[1][1][0] = p_plus
    for step in range(1, n):
        next_distribution: list[list[list[Fraction]]] = [
            [[Fraction(0) for _ in range(step + 1)] for _ in range(2)]
            for _ in range(n + 1)
        ]
        for positive_count in range(step + 1):
            for previous_state in range(2):
                for refresh_count, mass in enumerate(distribution[positive_count][previous_state]):
                    if not mass:
                        continue
                    # A non-refresh edge preserves the state and count.
                    next_count = positive_count + previous_state
                    next_distribution[next_count][previous_state][refresh_count] += mass
                    # A refresh edge draws an independent state from pi_theta.
                    next_distribution[positive_count][0][refresh_count + 1] += mass * p_minus
                    next_distribution[positive_count + 1][1][refresh_count + 1] += mass * p_plus
        distribution = next_distribution

    degree = n - 1
    full_domain = []
    for positive_count in range(n + 1):
        coefficients = []
        for bernstein_index in range(degree + 1):
            refresh_count = degree - bernstein_index
            mass = (distribution[positive_count][0][refresh_count]
                    + distribution[positive_count][1][refresh_count])
            coefficients.append(mass / math.comb(degree, refresh_count))
        full_domain.append(tuple(coefficients))
    return tuple(_restrict_bernstein(coefficients, rho_lower, rho_upper)
                 for coefficients in full_domain)


def _split_bernstein_at(
    coefficients: tuple[Fraction, ...], coordinate: Fraction,
) -> tuple[tuple[Fraction, ...], tuple[Fraction, ...]]:
    if not coefficients:
        raise ValueError("Bernstein coefficients must be nonempty")
    if not isinstance(coordinate, Fraction) or not 0 <= coordinate <= 1:
        raise ValueError("split coordinate must be a Fraction in [0,1]")
    level = list(coefficients)
    left = [level[0]]
    right = [level[-1]]
    while len(level) > 1:
        level = [(1 - coordinate) * level[index] + coordinate * level[index + 1]
                 for index in range(len(level) - 1)]
        left.append(level[0])
        right.append(level[-1])
    return tuple(left), tuple(reversed(right))


def _restrict_bernstein(
    coefficients: tuple[Fraction, ...], lower: Fraction, upper: Fraction,
) -> tuple[Fraction, ...]:
    if not 0 <= lower < upper < 1:
        raise ValueError("rho interval must satisfy 0 <= lower < upper < 1")
    if lower == 0 and upper == 1:
        return coefficients
    if lower == 0:
        right = coefficients
    else:
        _, right = _split_bernstein_at(coefficients, lower)
    if upper == 1:
        return right
    local_upper = (upper - lower) / (1 - lower)
    left, _ = _split_bernstein_at(right, local_upper)
    return left


def count_tail_bernstein_coefficients(
    n: int,
    theta: object,
    rho_interval: tuple[object, object],
    *,
    tail: str,
    count_threshold: int,
) -> tuple[Fraction, ...]:
    """Return exact degree-(n-1) Bernstein coefficients of one count tail."""
    if isinstance(n, bool) or not isinstance(n, int) or n < 2:
        raise ValueError("n must be an integer >= 2")
    if tail not in {"lower", "upper"}:
        raise ValueError("tail must be 'lower' or 'upper'")
    if (isinstance(count_threshold, bool) or not isinstance(count_threshold, int)
            or not 0 <= count_threshold <= n):
        raise ValueError("count_threshold must be an integer in [0,n]")
    distribution = count_distribution_bernstein_coefficients(n, theta, rho_interval)
    selected = (range(0, count_threshold + 1) if tail == "lower"
                else range(count_threshold, n + 1))
    return tuple(sum((distribution[k][index] for k in selected), Fraction(0))
                 for index in range(n))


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
    return _split_bernstein_at(coefficients, Fraction(1, 2))


def continuous_rho_tail_supremum_bound(
    n: int,
    theta: object,
    rho_interval: tuple[object, object],
    *,
    tail: str,
    count_threshold: int,
    tolerance: object = Fraction(1, 10**8),
    max_subdivisions: int = 4096,
    comparison_target: object | None = None,
) -> dict[str, Any]:
    """Bound a count-tail supremum on continuous rho by Bernstein subdivision.

    For every leaf cell, the polynomial lies between the minimum and maximum
    Bernstein coefficients. The supremum lower bound is the largest exact
    midpoint evaluation and the upper bound is the largest leaf coefficient.
    A budget stop still returns a valid outer supremum interval.
    """
    tol = _as_fraction(tolerance, "tolerance")
    target = None if comparison_target is None else _as_fraction(
        comparison_target, "comparison_target",
    )
    if target is not None and not 0 <= target <= 1:
        raise ValueError("comparison_target must lie in [0,1]")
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
    # The endpoint coefficients are the exact values at the closed rho-domain
    # endpoints. Including them makes endpoint maximizers detectable (and can
    # resolve an exact alpha/2 equality without futile midpoint refinement).
    lower_bound = max(root_mid, coefficients[0], coefficients[-1])
    subdivisions = 0
    trace = [{"subdivisions": 0, "lower": lower_bound,
              "upper": max(coefficients)}]
    comparison = "not_requested"
    while heap:
        upper_bound = -heap[0][0]
        if target is not None:
            if upper_bound < target:
                comparison = "below"
                break
            if lower_bound == upper_bound == target:
                comparison = "equal"
                break
            if lower_bound >= target:
                comparison = "above"
                break
        if target is None and upper_bound - lower_bound <= tol:
            break
        if subdivisions >= max_subdivisions:
            break
        _, _, parent, local_lower, local_upper = heappop(heap)
        left, right = split_bernstein_half(parent)
        local_mid = (local_lower + local_upper) / 2
        lower_bound = max(
            lower_bound,
            left[-1],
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
    if target is not None and comparison == "not_requested":
        if upper_bound < target:
            comparison = "below"
        elif lower_bound == upper_bound == target:
            comparison = "equal"
        elif lower_bound >= target:
            comparison = "above"
        else:
            comparison = "ambiguous"
    comparison_resolved = target is not None and comparison != "ambiguous"
    rho_lower = _as_fraction(rho_interval[0], "rho_lower")
    rho_upper = _as_fraction(rho_interval[1], "rho_upper")
    leaf_cells = []
    for negative_cell_upper, _, _, local_lower, local_upper in sorted(
        heap, key=lambda row: row[3],
    ):
        leaf_cells.append({
            "local_interval": [_fraction_text(local_lower), _fraction_text(local_upper)],
            "rho_interval": [
                _fraction_text(rho_lower + (rho_upper - rho_lower) * local_lower),
                _fraction_text(rho_lower + (rho_upper - rho_lower) * local_upper),
            ],
            "supremum_upper_bound_exact": _fraction_text(-negative_cell_upper),
        })
    exact_telemetry_complete = (
        _fraction_text(lower_bound) is not None
        and _fraction_text(upper_bound) is not None
        and all(
            value is not None
            for cell in leaf_cells
            for value in (
                cell["local_interval"][0], cell["local_interval"][1],
                cell["rho_interval"][0], cell["rho_interval"][1],
                cell["supremum_upper_bound_exact"],
            )
        )
    )
    if not exact_telemetry_complete:
        comparison = "ambiguous" if target is not None else comparison
    comparison_resolved = target is not None and comparison != "ambiguous"

    def lower_float(value: Fraction) -> float:
        result = float(value)
        return math.nextafter(result, -math.inf) if Fraction.from_float(result) > value else result

    def upper_float(value: Fraction) -> float:
        result = float(value)
        return math.nextafter(result, math.inf) if Fraction.from_float(result) < value else result

    return {
        "status": "ABSTAIN_EXACT_TELEMETRY_LIMIT" if not exact_telemetry_complete else (
            "CONDITIONAL_BERNSTEIN_COMPARISON" if comparison_resolved
            else "CONDITIONAL_BERNSTEIN_SUP_BOUND" if converged
            else "ABSTAIN_SUBDIVISION_BUDGET"
        ),
        "tail": tail,
        "count_threshold": count_threshold,
        "n": n,
        "theta": str(_as_fraction(theta, "theta")),
        "rho_interval": [str(rho_lower), str(rho_upper)],
        "supremum_lower_bound": lower_float(lower_bound),
        "supremum_upper_bound": upper_float(upper_bound),
        "supremum_lower_bound_exact": _fraction_text(lower_bound),
        "supremum_upper_bound_exact": _fraction_text(upper_bound),
        "width": upper_float(upper_bound) - lower_float(lower_bound),
        "requested_tolerance": str(tol),
        "comparison_target": None if target is None else str(target),
        "comparison": comparison,
        "comparison_resolved": comparison_resolved,
        "exact_telemetry_complete": exact_telemetry_complete,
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
