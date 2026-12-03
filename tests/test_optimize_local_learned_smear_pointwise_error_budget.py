from fractions import Fraction

import pytest

from tasks.optimize_gaussian.local_learned_smear_pointwise_error_budget import (
    propagate_pointwise_absolute_residuals,
)


def _call(**overrides):
    arguments = {
        "stage_rows": [
            {
                "stage_index": 0,
                "stage_name": "Y",
                "operator_norm_upper": Fraction(1),
                "absolute_residual_upper": Fraction(1, 10),
            },
            {
                "stage_index": 1,
                "stage_name": "G",
                "operator_norm_upper": Fraction(3, 2),
                "absolute_residual_upper": Fraction(1, 20),
            },
        ],
        "initial_input_error": Fraction(1, 100),
        "residual_scope": "pointwise_named_rhs",
        "named_input_sha256": "a" * 64,
        "operator_chain_sha256": "b" * 64,
        "residual_receipt_sha256": "c" * 64,
    }
    arguments.update(overrides)
    return propagate_pointwise_absolute_residuals(**arguments)


def test_pointwise_absolute_residuals_propagate_in_order_exactly() -> None:
    result = _call()

    # e_Y = 1 * 1/100 + 1/10 = 11/100
    # e_G = 3/2 * 11/100 + 1/20 = 43/200
    assert [row["output_error_upper_exact"] for row in result["stage_bounds"]] == [
        "11/100", "43/200",
    ]
    assert result["output_error_l2_upper_exact"] == "43/200"
    assert result["scope"] == "pointwise_named_rhs"
    assert result["physical_score"] is None


def test_pointwise_reader_rejects_scope_hash_and_stage_mismatches() -> None:
    with pytest.raises(ValueError, match="pointwise_named_rhs"):
        _call(residual_scope="uniform_operator_norm")
    with pytest.raises(ValueError, match="SHA-256"):
        _call(named_input_sha256="not-a-hash")
    with pytest.raises(ValueError, match="contiguous and ordered"):
        _call(stage_rows=[
            {"stage_index": 1, "stage_name": "Y", "operator_norm_upper": 1,
             "absolute_residual_upper": Fraction(1, 10)},
        ])
    with pytest.raises(ValueError, match="exact int or Fraction"):
        _call(stage_rows=[
            {"stage_index": 0, "stage_name": "Y", "operator_norm_upper": 1.0,
             "absolute_residual_upper": Fraction(1, 10)},
        ])
