"""Conservative equal-tail inversion using continuous-rho Bernstein bounds."""
from __future__ import annotations

from fractions import Fraction
import math
from typing import Any

from .markov_rho_bernstein import (
    _as_fraction,
    continuous_rho_tail_supremum_bound,
)


def _outward_lower(value: Fraction) -> float:
    rounded = float(value)
    if Fraction.from_float(rounded) > value:
        rounded = math.nextafter(rounded, -math.inf)
    return rounded


def _outward_upper(value: Fraction) -> float:
    rounded = float(value)
    if Fraction.from_float(rounded) < value:
        rounded = math.nextafter(rounded, math.inf)
    return rounded


def _classify_tail(
    n: int,
    theta: Fraction,
    rho_interval: tuple[object, object],
    *,
    tail: str,
    count_threshold: int,
    target: Fraction,
    rho_tolerance: Fraction,
    max_rho_subdivisions: int,
) -> tuple[str, dict[str, Any]]:
    bound = continuous_rho_tail_supremum_bound(
        n, theta, rho_interval, tail=tail,
        count_threshold=count_threshold,
        tolerance=rho_tolerance,
        max_subdivisions=max_rho_subdivisions,
        comparison_target=target,
    )
    relation = bound["comparison"]
    return relation, {
        "theta": str(theta),
        "tail": tail,
        "bound_status": bound["status"],
        "supremum_interval_exact": [
            bound["supremum_lower_bound_exact"],
            bound["supremum_upper_bound_exact"],
        ],
        "target": str(target),
        "relation": relation,
        "subdivisions": bound["subdivisions"],
        "remaining_cells": bound["remaining_cells"],
        "comparison_resolved": bound["comparison_resolved"],
        "subdivision_trace": bound["subdivision_trace"],
    }


def _invert_one_tail(
    n: int,
    count_threshold: int,
    rho_interval: tuple[object, object],
    target: Fraction,
    *,
    tail: str,
    theta_tolerance: Fraction,
    rho_tolerance: Fraction,
    max_theta_iterations: int,
    max_rho_subdivisions: int,
) -> dict[str, Any]:
    calls: list[dict[str, Any]] = []

    def evaluate(theta: Fraction) -> str:
        relation, row = _classify_tail(
            n, theta, rho_interval, tail=tail,
            count_threshold=count_threshold, target=target,
            rho_tolerance=rho_tolerance,
            max_rho_subdivisions=max_rho_subdivisions,
        )
        calls.append(row)
        return relation

    left = Fraction(-1)
    right = Fraction(1)
    left_relation = evaluate(left)
    right_relation = evaluate(right)
    if "ambiguous" in {left_relation, right_relation}:
        return {
            "status": "ABSTAIN_RHO_BOUND_UNRESOLVED",
            "tail": tail,
            "root_bracket_exact": None,
            "iterations": 0,
            "calls": calls,
        }

    if tail == "upper":
        # The upper tail is nondecreasing in theta. Its confidence-set lower
        # endpoint is the crossing from below alpha/2 to above alpha/2.
        if left_relation in {"above", "equal"}:
            return {
                "status": "CONDITIONAL_BERNSTEIN_ROOT",
                "tail": tail,
                "root_bracket_exact": ["-1", "-1"],
                "iterations": 0,
                "calls": calls,
            }
        if right_relation == "below":
            return {
                "status": "ABSTAIN_ROOT_NOT_BRACKETED",
                "tail": tail,
                "root_bracket_exact": None,
                "iterations": 0,
                "calls": calls,
            }
        left_state, right_state = "below", "above"
    else:
        # The lower tail is nonincreasing in theta. Its crossing supplies the
        # conservative upper endpoint of the confidence set.
        if left_relation == "below":
            return {
                "status": "ABSTAIN_ROOT_NOT_BRACKETED",
                "tail": tail,
                "root_bracket_exact": None,
                "iterations": 0,
                "calls": calls,
            }
        if right_relation in {"above", "equal"}:
            return {
                "status": "CONDITIONAL_BERNSTEIN_ROOT",
                "tail": tail,
                "root_bracket_exact": ["1", "1"],
                "iterations": 0,
                "calls": calls,
            }
        left_state, right_state = "above", "below"

    iterations = 0
    while right - left > theta_tolerance and iterations < max_theta_iterations:
        midpoint = (left + right) / 2
        relation = evaluate(midpoint)
        if relation == "ambiguous":
            return {
                "status": "ABSTAIN_RHO_BOUND_UNRESOLVED",
                "tail": tail,
                "root_bracket_exact": [str(left), str(right)],
                "iterations": iterations,
                "calls": calls,
            }
        if relation == "equal":
            left = right = midpoint
            iterations += 1
            break
        if relation == left_state:
            left = midpoint
        elif relation == right_state:
            right = midpoint
        else:
            raise ArithmeticError("monotone theta root changed orientation")
        iterations += 1
    if right - left > theta_tolerance:
        return {
            "status": "ABSTAIN_THETA_INVERSION_BUDGET",
            "tail": tail,
            "root_bracket_exact": [str(left), str(right)],
            "iterations": iterations,
            "calls": calls,
        }
    return {
        "status": "CONDITIONAL_BERNSTEIN_ROOT",
        "tail": tail,
        "root_bracket_exact": [str(left), str(right)],
        "iterations": iterations,
        "calls": calls,
    }


def continuous_rho_bernstein_mean_interval(
    positive_count: int,
    n: int,
    rho_interval: tuple[object, object],
    *,
    alpha: object,
    theta_tolerance: object = Fraction(1, 100),
    rho_tolerance: object = Fraction(1, 10**8),
    max_theta_iterations: int = 64,
    max_rho_subdivisions: int = 4096,
) -> dict[str, Any]:
    """Invert nuisance-supremum equal-tail tests over a continuous rho interval.

    At each candidate theta, the upper and lower Markov count-tail
    probabilities are maximized over the declared rho interval with the exact
    Bernstein branch bound. Inclusive tails receive alpha/2 each. Under the
    stationary two-state refresh model, counts are stochastically increasing
    in theta, so these supremum tails are monotone and their roots can be
    bracketed. Any unresolved rho sign or theta iteration budget returns the
    full [-1,1] interval with explicit abstention.
    """
    if isinstance(n, bool) or not isinstance(n, int) or n < 2:
        raise ValueError("n must be an integer >= 2")
    if isinstance(positive_count, bool) or not isinstance(positive_count, int) or not 0 <= positive_count <= n:
        raise ValueError("positive_count must be an integer in [0,n]")
    risk = _as_fraction(alpha, "alpha")
    theta_tol = _as_fraction(theta_tolerance, "theta_tolerance")
    rho_tol = _as_fraction(rho_tolerance, "rho_tolerance")
    if not 0 < risk < 1:
        raise ValueError("alpha must lie in (0,1)")
    if theta_tol <= 0 or rho_tol <= 0:
        raise ValueError("theta_tolerance and rho_tolerance must be positive")
    if (isinstance(max_theta_iterations, bool) or not isinstance(max_theta_iterations, int)
            or max_theta_iterations < 0):
        raise ValueError("max_theta_iterations must be an integer >= 0")
    if (isinstance(max_rho_subdivisions, bool) or not isinstance(max_rho_subdivisions, int)
            or max_rho_subdivisions < 0):
        raise ValueError("max_rho_subdivisions must be an integer >= 0")

    target = risk / 2
    lower_root = _invert_one_tail(
        n, positive_count, rho_interval, target, tail="upper",
        theta_tolerance=theta_tol, rho_tolerance=rho_tol,
        max_theta_iterations=max_theta_iterations,
        max_rho_subdivisions=max_rho_subdivisions,
    )
    upper_root = _invert_one_tail(
        n, positive_count, rho_interval, target, tail="lower",
        theta_tolerance=theta_tol, rho_tolerance=rho_tol,
        max_theta_iterations=max_theta_iterations,
        max_rho_subdivisions=max_rho_subdivisions,
    )
    endpoint_statuses = {lower_root["status"], upper_root["status"]}
    success = endpoint_statuses == {"CONDITIONAL_BERNSTEIN_ROOT"}
    if success:
        lower_exact = Fraction(lower_root["root_bracket_exact"][0])
        upper_exact = Fraction(upper_root["root_bracket_exact"][1])
        status = "CONDITIONAL_CONTINUOUS_RHO_BERNSTEIN_INTERVAL"
        interval = [_outward_lower(lower_exact), _outward_upper(upper_exact)]
    else:
        status = next(
            (value for value in (
                "ABSTAIN_RHO_BOUND_UNRESOLVED",
                "ABSTAIN_THETA_INVERSION_BUDGET",
                "ABSTAIN_ROOT_NOT_BRACKETED",
            ) if value in endpoint_statuses),
            "ABSTAIN_THETA_INVERSION_BUDGET",
        )
        interval = [-1.0, 1.0]

    return {
        "status": status,
        "positive_count": positive_count,
        "n": n,
        "rho_interval": [str(_as_fraction(value, "rho_endpoint"))
                         for value in rho_interval],
        "alpha": str(risk),
        "tail_alpha_each": str(target),
        "interval": interval,
        "lower_root": {
            "status": lower_root["status"],
            "bracket_exact": lower_root["root_bracket_exact"],
            "iterations": lower_root["iterations"],
            "supremum_calls": len(lower_root["calls"]),
            "call_trace": lower_root["calls"],
        },
        "upper_root": {
            "status": upper_root["status"],
            "bracket_exact": upper_root["root_bracket_exact"],
            "iterations": upper_root["iterations"],
            "supremum_calls": len(upper_root["calls"]),
            "call_trace": upper_root["calls"],
        },
        "theta_tolerance": str(theta_tol),
        "rho_tolerance": str(rho_tol),
        "theorem_scope": "the full procedure, including ABSTAIN outcomes returned as [-1,1], has coverage >=1-alpha under the stationary two-state refresh model when true rho lies in the declared interval; coverage conditional on solver success is not guaranteed",
        "physical_score": None,
    }
