from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import pytest

from tasks.optimize_gaussian.local_learned_smear_rational_sqrt import (
    fixed_neumann_operator_contract,
    fixed_neumann_root_error_upper,
    fixed_neumann_sqrt_lower,
    fixed_neumann_truncation_error_upper,
    rational_sqrt_gap_identity,
    rational_sqrt_lower,
    rational_sqrt_operator_contract,
    rational_sqrt_uniform_gap_upper,
)
from tasks.optimize_gaussian.local_learned_smear_rational_sqrt_diagnostic import build


def test_rational_root_is_positive_contractive_and_below_sqrt_on_exact_grid():
    for index in range(101):
        x = Fraction(index, 100)
        q = rational_sqrt_lower(x)
        assert 0 <= q <= 1
        assert q * q <= x
    assert rational_sqrt_lower(Fraction(0)) == 0
    assert rational_sqrt_lower(Fraction(1)) == 1


def test_exact_gap_identity_and_uniform_bound():
    upper = rational_sqrt_uniform_gap_upper()
    assert upper == Fraction(4, 27)
    for index in range(101):
        t = Fraction(index, 100)
        gap = rational_sqrt_gap_identity(t)
        identity = t * (1 - t) ** 2 / (1 + t * t)
        assert gap == identity
        assert 0 <= gap <= upper
    assert rational_sqrt_gap_identity(Fraction(1, 3)) < upper


def test_operator_contract_keeps_inner_solve_scope_explicit():
    contract = rational_sqrt_operator_contract()
    assert contract["operator_form"] == "Q(U)=2[I-(I+U)^(-1)]=2U(I+U)^(-1)"
    assert contract["uniform_root_error_upper_exact"] == "4/27"
    assert "uniformly over all unit RHS" in contract["inner_solver_residual_scope"]


def test_fixed_neumann_polynomial_has_uniform_bound_and_exact_endpoints():
    for iterations in (1, 2, 4, 8, 16):
        assert fixed_neumann_sqrt_lower(Fraction(0), iterations) == 0
        assert fixed_neumann_sqrt_lower(Fraction(1), iterations) == 1
        bound = fixed_neumann_root_error_upper(iterations)
        assert bound == Fraction(4, 27) + fixed_neumann_truncation_error_upper(iterations)
        assert fixed_neumann_truncation_error_upper(iterations) <= Fraction(1, 2**iterations)
        for index in range(101):
            t = Fraction(index, 100)
            x = t * t
            q_m = fixed_neumann_sqrt_lower(x, iterations)
            assert 0 <= q_m <= 1
            assert q_m * q_m <= x
            assert 0 <= t - q_m <= bound
        contract = fixed_neumann_operator_contract(iterations)
        assert "linear and uniform over every RHS" in contract["right_hand_side_scope"]
        assert contract["root_error_upper_exact"] == str(bound)


def test_fixed_neumann_operator_shadow_is_all_rhs_bounded_and_counts_y_actions():
    from tasks.optimize_gaussian.local_learned_smear_rational_sqrt_diagnostic import (
        _fixed_neumann_operator_shadow,
    )

    result = _fixed_neumann_operator_shadow((1, 4, 8))
    assert result["classification"] == "SYNTHETIC_DENSE_BACKED_CALLABLE_Y_OPERATOR_SHADOW"
    assert result["total_counted_Y_actions_for_all_basis_RHS_and_all_m"] == 9 * 2 * (1 + 4 + 8)
    for row in result["rows"]:
        assert row["observed_all_rhs_operator_error_for_this_fixture"] <= row["proved_uniform_root_error_upper"] + 1e-12
        assert row["positivity_min_eigenvalue"] >= -1e-12
        assert row["contraction_max_eigenvalue"] <= 1 + 1e-12
        assert row["full_odd_root_pair_Y_actions_plus_existing_base16"] == 16 + 4 * row["iterations"]


@pytest.mark.parametrize("value", [0.5, True, Fraction(-1, 2), Fraction(3, 2)])
def test_invalid_scalar_inputs_fail_closed(value):
    with pytest.raises(ValueError):
        rational_sqrt_lower(value)


def test_rational_candidate_report_plot_and_hashes(tmp_path):
    output = tmp_path / "rational-root"
    summary = build(output)
    assert summary["physical_score"] is None
    assert summary["method_denominator"] == {
        "planned": 103, "valid": 101, "failed": 0, "abstained": 2,
    }
    assert summary["fixed_polynomial_grid_denominator"] == {
        "planned": 606, "valid": 606, "failed": 0, "abstained": 0,
    }
    assert summary["operator_shadow_denominator"] == {
        "planned": 6, "valid": 6, "failed": 0, "abstained": 0,
    }
    assert summary["proof"]["odd_term_exact_arithmetic_error"] == "||Q K Q - sqrt(U) K sqrt(U)||<=2*(4/27)=8/27 for 0<=K<=I"
    assert (output / "rational_sqrt_error_and_cost.png").stat().st_size > 10_000
    for name, digest in json.loads((output / "artifact_hashes.json").read_text()).items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == digest
    root = Path(__file__).resolve().parents[1]
    for name, digest in summary["source_hashes"].items():
        assert hashlib.sha256((root / name).read_bytes()).hexdigest() == digest
