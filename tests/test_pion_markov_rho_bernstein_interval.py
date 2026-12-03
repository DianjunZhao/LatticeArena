from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path
import math

import pytest

from tasks.pion_projection.markov_rho_bernstein import (
    continuous_rho_tail_supremum_bound,
)
from tasks.pion_projection.markov_rho_bernstein_interval import (
    continuous_rho_bernstein_mean_interval,
)
from tasks.pion_projection.markov_rho_bernstein_interval_diagnostic import build


def _exact_law(n: int, theta: Fraction, rho: Fraction) -> tuple[Fraction, ...]:
    p_plus = (1 + theta) / 2
    stationary = {-1: 1 - p_plus, 1: p_plus}
    probabilities = [Fraction(0) for _ in range(n + 1)]
    for mask in range(1 << n):
        states = tuple(1 if mask & (1 << index) else -1 for index in range(n))
        count_plus = sum(state == 1 for state in states)
        probability = stationary[states[0]]
        for previous, current in zip(states, states[1:]):
            probability *= rho * (previous == current) + (1 - rho) * stationary[current]
        probabilities[count_plus] += probability
    assert sum(probabilities) == 1
    return tuple(probabilities)


def test_endpoint_maximum_equal_to_target_resolves_without_subdivision():
    result = continuous_rho_tail_supremum_bound(
        2, Fraction(-1, 2), (Fraction(0), Fraction(1, 2)),
        tail="upper", count_threshold=2, comparison_target=Fraction(5, 32),
        tolerance=Fraction(1, 10**12), max_subdivisions=0,
    )
    assert result["status"] == "CONDITIONAL_BERNSTEIN_COMPARISON"
    assert result["comparison"] == "equal"
    assert result["supremum_lower_bound_exact"] == "5/32"
    assert result["supremum_upper_bound_exact"] == "5/32"
    assert result["subdivisions"] == 0


def test_comparison_search_uses_one_monotone_subdivision_budget():
    target = Fraction(293, 1000)
    result = continuous_rho_tail_supremum_bound(
        4, Fraction(-1, 2), (Fraction(0), Fraction(7, 8)),
        tail="upper", count_threshold=2, comparison_target=target,
        tolerance=Fraction(1, 700), max_subdivisions=3,
    )
    assert result["comparison"] == "below"
    assert result["subdivisions"] == 3
    assert Fraction(result["supremum_upper_bound_exact"]) < target

    budget = continuous_rho_tail_supremum_bound(
        4, Fraction(-1, 2), (Fraction(0), Fraction(7, 8)),
        tail="upper", count_threshold=2, comparison_target=target,
        tolerance=Fraction(1, 10**12), max_subdivisions=0,
    )
    assert budget["comparison"] == "ambiguous"
    assert budget["comparison_resolved"] is False
    assert budget["subdivisions"] == 0


def test_full_interval_procedure_covers_when_theta_solver_abstains():
    n = 2
    theta = Fraction(-63, 64)
    rho = Fraction(1, 4)
    alpha = Fraction(127, 2048)
    intervals = [
        continuous_rho_bernstein_mean_interval(
            k, n, (Fraction(0), Fraction(1, 2)), alpha=alpha,
            theta_tolerance=Fraction(1, 1000),
            rho_tolerance=Fraction(1, 100),
            max_theta_iterations=6,
            max_rho_subdivisions=0,
        )
        for k in range(n + 1)
    ]
    probabilities = _exact_law(n, theta, rho)
    covered = sum(
        probability
        for probability, result in zip(probabilities, intervals)
        if Fraction.from_float(result["interval"][0]) <= theta
        <= Fraction.from_float(result["interval"][1])
    )
    successful_mass = sum(
        probability for probability, result in zip(probabilities, intervals)
        if result["status"] == "CONDITIONAL_CONTINUOUS_RHO_BERNSTEIN_INTERVAL"
    )
    successful_covered_mass = sum(
        probability
        for probability, result in zip(probabilities, intervals)
        if result["status"] == "CONDITIONAL_CONTINUOUS_RHO_BERNSTEIN_INTERVAL"
        and Fraction.from_float(result["interval"][0]) <= theta
        <= Fraction.from_float(result["interval"][1])
    )
    assert covered == Fraction(32387, 32768)
    assert covered >= 1 - alpha
    assert successful_mass == Fraction(381, 32768)
    assert successful_covered_mass == 0
    assert sum(result["interval"] == [-1.0, 1.0] for result in intervals) == 2


def test_outward_rounding_covers_roots_between_adjacent_floats():
    h = Fraction(1, 2) + Fraction(1, 2**56)
    q = (1 - h) / 2
    alpha = q + q * q
    lower_case = continuous_rho_bernstein_mean_interval(
        2, 2, (Fraction(0), Fraction(1, 2)), alpha=alpha,
        theta_tolerance=Fraction(1, 2**58), max_theta_iterations=60,
        max_rho_subdivisions=0,
    )
    upper_case = continuous_rho_bernstein_mean_interval(
        0, 2, (Fraction(0), Fraction(1, 2)), alpha=alpha,
        theta_tolerance=Fraction(1, 2**58), max_theta_iterations=60,
        max_rho_subdivisions=0,
    )
    assert Fraction(upper_case["upper_root"]["bracket_exact"][0]) == h
    assert upper_case["interval"][1] == math.nextafter(0.5, math.inf)
    assert Fraction(lower_case["lower_root"]["bracket_exact"][0]) == -h
    assert lower_case["interval"][0] == math.nextafter(-0.5, -math.inf)


def test_pathological_exact_scalar_fails_before_decimal_telemetry():
    with pytest.raises(ValueError, match="supported exact scalar size"):
        continuous_rho_tail_supremum_bound(
            2, 0, (0, Fraction(1, 10**4500)), tail="upper",
            count_threshold=1,
        )


def test_interval_report_has_exact_coverage_plot_and_hashes(tmp_path):
    output = tmp_path / "continuous-rho-interval"
    summary = build(output)
    assert summary["classification"] == "SYNTHETIC_CONTINUOUS_RHO_INTERVAL_METHOD_DIAGNOSTIC"
    assert summary["physical_score"] is None
    assert summary["all_K_roots_resolved"]
    assert summary["all_exact_coverages_at_least_nominal"]
    negative = summary["solver_selection_negative_control"]
    assert Fraction(negative["full_procedure_coverage"]) >= 1 - Fraction(negative["alpha"])
    assert Fraction(negative["success_conditioned_coverage"]) == 0
    assert Fraction(negative["success_probability_mass"]) > 0
    assert (output / "continuous_rho_interval_coverage.png").is_file()
    assert (output / "README.md").is_file()
    for name, expected in json.loads((output / "artifact_hashes.json").read_text()).items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == expected
    for name, expected in summary["source_hashes"].items():
        assert hashlib.sha256(Path(name).read_bytes()).hexdigest() == expected
