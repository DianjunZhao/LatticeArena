from __future__ import annotations

import hashlib
import json
from decimal import Decimal
from fractions import Fraction

import pytest

from tasks.optimize_gaussian.local_learned_smear_y_roundoff_bound import (
    OperatorError,
    propagate_y_callback_error,
    run,
    y_componentwise_envelope,
)


def test_conditional_y_envelope_has_explicit_relative_and_absolute_terms() -> None:
    envelope = y_componentwise_envelope(volume=64, nrhs=1, link_radius=Fraction(1, 10**16))
    assert Decimal(envelope["alpha_per_input_norm"]) > 0
    assert Decimal(envelope["beta_absolute"]) > 0
    assert envelope["real_ops_per_dot_component_upper"] == 11
    assert "DBL_MAX/16" in envelope["input_dynamic_range_condition"]


def test_callback_bound_propagates_through_frozen_degree_four_map() -> None:
    result = propagate_y_callback_error(OperatorError(Decimal(1), Decimal("1e-15"), Decimal("1e-320")))
    assert result["Y_action_count_full_sandwich"] == 36
    assert result["spectral_Y_lower"] == "1/8"
    assert result["spectral_U_lower"] == "7/16"
    assert Fraction(result["norm_P_upper"]) < 4
    assert Decimal(result["callback_only_alpha"]) > Decimal("1e-15")
    assert Decimal(result["callback_only_beta"]) > 0
    with pytest.raises(ValueError, match="degree 4"):
        propagate_y_callback_error(OperatorError(Decimal(1)), degree=3)


def test_roundoff_envelope_report_carries_exact_residuals_and_hashes(tmp_path) -> None:
    output = tmp_path / "roundoff"
    summary = run(output, exponents=(-500, 0, 500), random_seeds=(20261203,))
    saved = json.loads((output / "summary.json").read_text(encoding="utf-8"))
    assert saved["runtime_uniform_receipt"] is False
    assert saved["physical_score"] is None
    assert saved["falsification"]["planned"] == 9
    assert saved["falsification"]["failed"] == 0
    assert all(row["inside_conditional_bound"] for row in saved["case_rows"])
    assert (output / "roundoff_envelope.png").stat().st_size > 1000
    for name, digest in summary["artifact_sha256"].items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == digest
    for name, digest in saved["source_sha256"].items():
        assert hashlib.sha256(run.__globals__["ROOT"].joinpath(name).read_bytes()).hexdigest() == digest
