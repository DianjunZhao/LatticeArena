from fractions import Fraction
import hashlib
import json
from pathlib import Path

import pytest

from tasks.pion_projection.markov_rho_bernstein import (
    continuous_rho_tail_supremum_bound,
    count_tail_bernstein_coefficients,
    evaluate_bernstein,
    split_bernstein_half,
)
from tasks.pion_projection.markov_rho_bernstein_diagnostic import build


def _enumerated_tail(n, theta, rho, tail, threshold):
    p_plus = (1 + theta) / 2
    stationary = {-1: 1 - p_plus, 1: p_plus}
    result = Fraction(0)
    for mask in range(1 << n):
        states = tuple(1 if mask & (1 << i) else -1 for i in range(n))
        count_plus = sum(state == 1 for state in states)
        selected = (count_plus <= threshold if tail == "lower"
                    else count_plus >= threshold)
        if not selected:
            continue
        probability = stationary[states[0]]
        for previous, current in zip(states, states[1:]):
            probability *= rho * (previous == current) + (1 - rho) * stationary[current]
        result += probability
    return result


@pytest.mark.parametrize("tail,threshold", [
    ("lower", 0), ("lower", 3), ("upper", 3), ("upper", 6),
])
def test_bernstein_count_tail_matches_independent_exact_path_enumeration(tail, threshold):
    theta = Fraction(1, 5)
    rho_lower, rho_upper = Fraction(1, 10), Fraction(4, 5)
    coefficients = count_tail_bernstein_coefficients(
        6, theta, (rho_lower, rho_upper), tail=tail,
        count_threshold=threshold,
    )
    for coordinate in (Fraction(0), Fraction(1, 4), Fraction(1, 2),
                       Fraction(3, 4), Fraction(1)):
        rho = rho_lower + (rho_upper - rho_lower) * coordinate
        assert evaluate_bernstein(coefficients, coordinate) == _enumerated_tail(
            6, theta, rho, tail, threshold,
        )


def test_de_casteljau_children_preserve_parent_polynomial():
    coefficients = tuple(map(Fraction, (2, -3, 5, 7)))
    left, right = split_bernstein_half(coefficients)
    for coordinate in (Fraction(0), Fraction(1, 5), Fraction(1, 2),
                       Fraction(4, 5), Fraction(1)):
        assert evaluate_bernstein(left, coordinate) == evaluate_bernstein(
            coefficients, coordinate / 2,
        )
        assert evaluate_bernstein(right, coordinate) == evaluate_bernstein(
            coefficients, (1 + coordinate) / 2,
        )


def test_continuous_rho_supremum_encloses_dense_exact_law_and_budget_stop():
    n, theta, threshold = 8, Fraction(1, 5), 4
    result = continuous_rho_tail_supremum_bound(
        n, theta, (Fraction(0), Fraction(9, 10)), tail="upper",
        count_threshold=threshold, tolerance=Fraction(1, 1000),
        max_subdivisions=128,
    )
    assert result["status"] == "CONDITIONAL_BERNSTEIN_SUP_BOUND"
    lower = Fraction(result["supremum_lower_bound_exact"])
    upper = Fraction(result["supremum_upper_bound_exact"])
    assert Fraction.from_float(result["supremum_lower_bound"]) <= lower
    assert Fraction.from_float(result["supremum_upper_bound"]) >= upper
    leaf_cells = result["leaf_cells"]
    assert len(leaf_cells) == result["remaining_cells"]
    local_cells = [tuple(map(Fraction, row["local_interval"]))
                   for row in leaf_cells]
    assert local_cells[0][0] == 0
    assert local_cells[-1][1] == 1
    assert all(left[1] == right[0]
               for left, right in zip(local_cells, local_cells[1:]))
    assert max(Fraction(row["supremum_upper_bound_exact"])
               for row in leaf_cells) == upper
    coefficients = count_tail_bernstein_coefficients(
        n, theta, (Fraction(0), Fraction(9, 10)), tail="upper",
        count_threshold=threshold,
    )
    for index in range(101):
        coordinate = Fraction(index, 100)
        point = evaluate_bernstein(coefficients, coordinate)
        if index == 0:
            dense_exact_max = point
        else:
            dense_exact_max = max(dense_exact_max, point)
        assert point <= upper
    assert lower <= dense_exact_max <= upper

    budget = continuous_rho_tail_supremum_bound(
        6, Fraction(1, 2), (Fraction(0), Fraction(9, 10)), tail="lower",
        count_threshold=3, tolerance=Fraction(1, 10**12),
        max_subdivisions=0,
    )
    assert budget["status"] == "ABSTAIN_SUBDIVISION_BUDGET"
    assert budget["subdivisions"] == 0
    budget_coefficients = count_tail_bernstein_coefficients(
        6, Fraction(1, 2), (Fraction(0), Fraction(9, 10)),
        tail="lower", count_threshold=3,
    )
    assert budget["supremum_lower_bound_exact"] == "53979863/204800000"
    assert Fraction(budget["supremum_upper_bound_exact"]) >= max(
        evaluate_bernstein(budget_coefficients, Fraction(index, 100))
        for index in range(101)
    )


def test_invalid_inputs_are_rejected():
    with pytest.raises(ValueError):
        count_tail_bernstein_coefficients(
            1, 0, (0, Fraction(1, 2)), tail="upper", count_threshold=1,
        )
    with pytest.raises(ValueError):
        count_tail_bernstein_coefficients(
            4, 0, (Fraction(1, 2), Fraction(1, 2)), tail="upper",
            count_threshold=2,
        )
    with pytest.raises(ValueError):
        continuous_rho_tail_supremum_bound(
            4, 0, (0, Fraction(1, 2)), tail="upper", count_threshold=2,
            tolerance=0,
        )


def test_diagnostic_writes_plot_text_and_source_artifact_receipts(tmp_path):
    output = tmp_path / "bernstein-rho"
    summary = build(output)
    assert summary["classification"] == "SYNTHETIC_CONTINUOUS_RHO_BERNSTEIN_METHOD_DIAGNOSTIC"
    assert summary["physical_score"] is None
    assert summary["all_scenarios_converged"]
    assert summary["dense_grid_is_not_proof"] is True
    assert (output / "continuous_rho_supremum_bounds.png").is_file()
    assert (output / "README.md").is_file()
    artifacts = json.loads((output / "artifact_hashes.json").read_text())
    for name, digest in artifacts.items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == digest
    root = Path(__file__).resolve().parents[1]
    for name, digest in summary["source_hashes"].items():
        assert hashlib.sha256((root / name).read_bytes()).hexdigest() == digest
