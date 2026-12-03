from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from math import comb

import pytest

from tasks.optimize_gaussian.local_learned_smear_clenshaw import _lower_sqrt_control
from tasks.optimize_gaussian.local_learned_smear_full_operator_error_budget import (
    bernstein_sqrt_error_components,
    compose_uniform_clenshaw_residual_bound,
    propagate_factorized_d11_operator_error,
    propagate_fixed_neumann_factorized_d11_operator_error,
)
from tasks.optimize_gaussian.local_learned_smear_fixed_neumann import (
    combine_fixed_neumann_uniform_residuals,
)
from tasks.optimize_gaussian.local_learned_smear_rational_sqrt import (
    fixed_neumann_root_error_upper,
)
from tasks.optimize_gaussian.local_learned_smear_full_operator_error_budget_diagnostic import build


def _rows():
    stage = {
        "y_first_action": Fraction(1, 100),
        "y_second_action": Fraction(1, 200),
        "u_arithmetic": Fraction(1, 500),
        "z_arithmetic": Fraction(1, 1000),
        "clenshaw_double": Fraction(1, 1000),
        "clenshaw_subtract": Fraction(1, 2000),
        "coefficient_product": Fraction(1, 4000),
        "clenshaw_add": Fraction(1, 8000),
    }
    output = {
        "y_first_action": Fraction(0),
        "y_second_action": Fraction(0),
        "u_arithmetic": Fraction(1, 10_000),
        "z_arithmetic": Fraction(1, 20_000),
        "output_subtract": Fraction(1, 10_000),
        "coefficient_product": Fraction(1, 20_000),
        "output_add": Fraction(1, 40_000),
    }
    return [{"k": 1, "residuals": stage}], output


def _clenshaw(**overrides):
    stages, output = _rows()
    arguments = {
        "degree": 1,
        "stage_rows": stages,
        "output_row": output,
        "residual_bound_scope": "uniform_operator_norm",
        "operator_hash": "a" * 64,
        "coefficient_hash": "b" * 64,
        "residual_receipt_sha256": "c" * 64,
        "spectrum_receipt_sha256": "d" * 64,
        "spectrum_interval": (Fraction(0), Fraction(1)),
    }
    arguments.update(overrides)
    return compose_uniform_clenshaw_residual_bound(**arguments)


def _full_arguments():
    direct = {
        name: {
            "root_error": Fraction(1, 100),
            "control_error": Fraction(1, 200),
            "sandwich_arithmetic_error": Fraction(1, 1000),
        }
        for name in ("R0", "R2", "R4")
    }
    arguments = {
        "direct_terms": direct,
        "shared_root_approximation_error": Fraction(1, 50),
        "shared_root_implementation_error": Fraction(1, 1000),
        "y_operator_error": Fraction(1, 100),
        "d1_control_error": Fraction(1, 500),
        "d3_control_error": Fraction(3, 1000),
        "k_arithmetic_error": Fraction(1, 1000),
        "odd_sandwich_arithmetic_error": Fraction(1, 1000),
        "p_accumulation_error": Fraction(1, 1000),
        "gaussian_norm_upper": Fraction(3, 2),
        "gaussian_operator_error": Fraction(1, 100),
        "g2_application_arithmetic_error": Fraction(1, 500),
        "outer_sandwich_arithmetic_error": Fraction(1, 1000),
        "uniform_bound_scope": "uniform_operator_norm",
        "operator_hash": "1" * 64,
        "controls_hash": "2" * 64,
        "factorization_receipt_sha256": "3" * 64,
        "residual_receipt_sha256": "4" * 64,
        "spectrum_receipt_sha256": "5" * 64,
        "gaussian_receipt_sha256": "6" * 64,
    }
    return arguments


def _full(**overrides):
    arguments = _full_arguments()
    arguments.update(overrides)
    return propagate_factorized_d11_operator_error(**arguments)


def test_bernstein_scalar_error_contains_exact_rational_grid():
    for degree in (4, 8, 16):
        epsilon = bernstein_sqrt_error_components(degree)["bernstein_scalar_approximation_error"]
        controls = [_lower_sqrt_control(k, degree) for k in range(degree + 1)]
        for j in range(101):
            y = Fraction(j, 100)
            u = 4 * y * (1 - y)
            p = sum(
                controls[k] * comb(degree, k) * u**k * (1 - u)**(degree - k)
                for k in range(degree + 1)
            )
            assert p >= 0
            assert p * p <= u
            assert u <= (p + epsilon) ** 2


def test_uniform_clenshaw_residuals_are_summed_with_exact_fractions():
    result = _clenshaw()
    assert result["stage_bounds"][0]["Z_action_error_upper_exact"] == "41/200"
    assert result["stage_bounds"][0]["Clenshaw_stage_error_upper_exact"] == "659/1600"
    assert result["output_error_upper_exact"] == "17/40000"
    assert result["uniform_Clenshaw_operator_error_upper_exact"] == "4123/10000"


def test_fixed_vector_only_residual_cannot_enter_uniform_operator_budget():
    with pytest.raises(ValueError, match="requires uniform_operator_norm"):
        _clenshaw(residual_bound_scope="single_vector_2norm")


def test_full_factorized_and_gaussian_error_budget_uses_exact_terms():
    result = _full()
    direct = Fraction(result["direct_sandwich_sum_error_upper_exact"])
    e_y = Fraction(1, 100)
    e_k = Fraction(1, 25) + Fraction(1, 5000) + Fraction(101, 20000) + Fraction(1, 1000)
    assert Fraction(result["odd_factorization"]["K_operator_error_upper_exact"]) == e_k
    e_s = Fraction(1, 50) + Fraction(1, 1000)
    e_odd = (Fraction(1, 1000) * (1 + e_k) * (2 + Fraction(1, 1000))
             + e_k + 2 * Fraction(1, 50) + Fraction(1, 1000))
    assert Fraction(result["odd_factorization"]["shared_root_error_upper_exact"]) == e_s
    e_p = direct + e_odd + Fraction(1, 1000)
    assert Fraction(result["P_operator_error_upper_exact"]) == e_p
    h = Fraction(9, 4)
    e_h = Fraction(1, 100) * (3 + Fraction(1, 100)) + Fraction(1, 500)
    h_hat = h + e_h
    expected = (e_h * (1 + e_p) * h_hat + h * e_p * h_hat
                + h * e_h + Fraction(1, 1000))
    assert Fraction(result["G2_P_G2_operator_error_upper_exact"]) == expected
    assert set(result["gaussian_outer"]["G2_P_G2_error_terms_exact"]) == {
        "left_G2_error_exact", "P_error_exact", "right_G2_error_exact",
        "outer_arithmetic_error_exact",
    }


def test_fixed_neumann_residual_ledger_composes_into_full_gaussian_budget():
    inputs = _full_arguments()
    inputs.pop("shared_root_approximation_error")
    inputs.pop("shared_root_implementation_error")
    scope = inputs.pop("uniform_bound_scope")
    stage_residuals = [Fraction(1, 10_000), Fraction(1, 20_000), Fraction(1, 40_000)]
    output_residual = Fraction(1, 80_000)
    residual = combine_fixed_neumann_uniform_residuals(
        4,
        stage_residuals,
        output_residual=output_residual,
        input_error=0,
        uniform_bound_scope=scope,
    )
    result = propagate_fixed_neumann_factorized_d11_operator_error(
        iterations=4,
        stage_residuals=stage_residuals,
        output_residual=output_residual,
        input_error=0,
        uniform_bound_scope=scope,
        **inputs,
    )
    expected = propagate_factorized_d11_operator_error(
        **inputs,
        shared_root_approximation_error=fixed_neumann_root_error_upper(4),
        shared_root_implementation_error=residual["total_uniform_root_error_exact"],
        uniform_bound_scope=scope,
    )
    assert result["G2_P_G2_operator_error_upper_exact"] == expected[
        "G2_P_G2_operator_error_upper_exact"
    ]
    assert result["fixed_neumann_root"]["implementation_error_upper_exact"] == str(
        residual["total_uniform_root_error_exact"].numerator
    ) + "/" + str(residual["total_uniform_root_error_exact"].denominator)
    assert result["cost_contract"]["P_Y_actions_per_rhs"] == 32
    assert result["cost_contract"]["G2_P_G2_Y_actions_per_rhs"] == 36
    assert len(result["fixed_neumann_root"]["root_contract_sha256"]) == 64


def test_fixed_neumann_full_budget_rejects_vector_scope_and_nonzero_input_residual():
    inputs = _full_arguments()
    inputs.pop("shared_root_approximation_error")
    inputs.pop("shared_root_implementation_error")
    inputs.pop("uniform_bound_scope")
    common = {
        "iterations": 3,
        "stage_residuals": [Fraction(0), Fraction(0)],
        "output_residual": Fraction(0),
        "uniform_bound_scope": "uniform_operator_norm",
        **inputs,
    }
    with pytest.raises(ValueError, match="input_error must be zero"):
        propagate_fixed_neumann_factorized_d11_operator_error(
            **common, input_error=Fraction(1, 10**12),
        )
    with pytest.raises(ValueError, match="uniform operator-norm"):
        propagate_fixed_neumann_factorized_d11_operator_error(
            **{**common, "uniform_bound_scope": "single_vector_2norm"},
        )


@pytest.mark.parametrize(
    "overrides",
    [
        {"uniform_bound_scope": "single_vector_2norm"},
        {"gaussian_norm_upper": Fraction(8, 5) + Fraction(1, 1000)},
        {"direct_terms": {"R0": {"root_error": -1}}},
        {"factorization_receipt_sha256": "0" * 64},
    ],
)
def test_full_budget_rejects_missing_contracts_and_bad_receipts(overrides):
    with pytest.raises(ValueError):
        _full(**overrides)


def test_diagnostic_contains_plot_text_negative_control_and_hashes(tmp_path):
    output = tmp_path / "full-operator-budget"
    summary = build(output)
    assert summary["physical_score"] is None
    assert summary["production_status"] == "NOT_READY/UNCERTIFIED"
    assert summary["method_denominator"] == {
        "planned": 8, "valid": 7, "failed": 0, "abstained": 1,
    }
    assert summary["negative_control"]["status"] == "ABSTAIN_SINGLE_VECTOR_BOUND_NOT_UNIFORM"
    assert len(summary["text_flow"]) >= 8
    assert (output / "root_to_gaussian_error_budget.png").stat().st_size > 10_000
    for name, digest in json.loads((output / "artifact_hashes.json").read_text()).items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == digest
    root = __import__("pathlib").Path(__file__).resolve().parents[1]
    for name, digest in summary["source_hashes"].items():
        assert hashlib.sha256((root / name).read_bytes()).hexdigest() == digest
