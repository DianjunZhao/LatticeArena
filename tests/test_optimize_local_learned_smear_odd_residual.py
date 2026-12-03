from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import pytest

from tasks.optimize_gaussian.local_learned_smear_odd_residual import (
    compose_odd_clenshaw_residual_bound,
)
from tasks.optimize_gaussian.local_learned_smear_odd_residual_diagnostic import (
    build,
)


def _one_stage_inputs():
    row = {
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
    return row, output


def _valid(**overrides):
    row, output = _one_stage_inputs()
    arguments = {
        "degree": 1,
        "stage_rows": [{"k": 1, "residuals": row}],
        "output_row": output,
        "coefficient_l1_upper_bound": Fraction(3),
        "input_vector_error_norm_upper_bound": Fraction(1, 100_000),
        "operator_hash": "a" * 64,
        "coefficient_hash": "b" * 64,
        "input_vector_hash": "c" * 64,
        "spectrum_receipt_sha256": "d" * 64,
        "spectrum_interval": (Fraction(0), Fraction(1)),
    }
    arguments.update(overrides)
    return compose_odd_clenshaw_residual_bound(**arguments)


def test_y_to_u_to_z_and_clenshaw_residuals_accumulate_exactly():
    result = _valid()
    assert result["stage_residuals"][0]["z_action_residual_upper_bound_exact"] == "41/200"
    assert result["stage_residuals"][0]["clenshaw_stage_residual_upper_bound_exact"] == "659/1600"
    assert result["output_residual_upper_bound_exact"] == "17/40000"
    assert result["input_vector_error_contribution_exact"] == "3/100000"
    assert result["total_output_error_norm_upper_bound_exact"] == "41233/100000"
    assert result["status"].startswith("CONDITIONAL_ARITHMETIC_BOUND")


@pytest.mark.parametrize(
    "overrides",
    [
        {"stage_rows": []},
        {"stage_rows": [{"k": 0, "residuals": _one_stage_inputs()[0]}]},
        {"coefficient_l1_upper_bound": 0.1},
        {"operator_hash": "0" * 64},
        {"spectrum_interval": (Fraction(0), Fraction(11, 10))},
    ],
)
def test_incomplete_or_unbound_residual_receipts_fail_closed(overrides):
    with pytest.raises(ValueError):
        _valid(**overrides)


def test_diagnostic_plot_text_and_hashes(tmp_path):
    output = tmp_path / "odd-residual-composition"
    summary = build(output)
    assert summary["physical_score"] is None
    assert summary["method_denominator"] == {
        "planned": 3, "valid": 1, "failed": 0, "abstained": 2,
    }
    assert [row["status"] for row in summary["negative_controls"]] == [
        "ABSTAIN_INCOMPLETE_STAGE_LEDGER",
        "ABSTAIN_INVALID_SPECTRUM_BOUND",
    ]
    assert (output / "odd_factorization_residual_composition.png").is_file()
    for name, digest in json.loads((output / "artifact_hashes.json").read_text()).items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == digest
    root = Path(__file__).resolve().parents[1]
    for name, digest in summary["source_hashes"].items():
        assert hashlib.sha256((root / name).read_bytes()).hexdigest() == digest
