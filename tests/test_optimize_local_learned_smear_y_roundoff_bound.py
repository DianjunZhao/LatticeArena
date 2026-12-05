from __future__ import annotations

import hashlib
import json
from decimal import Decimal
from fractions import Fraction

import numpy as np
import pytest

from tasks.optimize_gaussian.local_learned_smear_y_roundoff_bound import (
    OperatorError,
    _sqrt_fraction_upper,
    complex_division_control,
    propagate_y_callback_error,
    run,
    y_componentwise_envelope,
)
from tasks.optimize_gaussian.kernels import _divide_complex_by_real


def test_conditional_y_envelope_has_explicit_relative_and_absolute_terms() -> None:
    envelope = y_componentwise_envelope(volume=64, nrhs=1, link_radius=Fraction(1, 10**16))
    assert Decimal(envelope["alpha_per_input_norm"]) > 0
    assert Decimal(envelope["beta_absolute"]) > 0
    assert envelope["real_ops_per_dot_component_upper"] == 11
    assert envelope["real_division_rounding_multiple_upper"] == "3/2"
    assert envelope["real_division_absolute_half_min_subnormal_multiple"] == 1
    assert "DBL_MAX/16" in envelope["input_dynamic_range_condition"]


def test_sqrt_bound_is_outward_without_decimal_sqrt_rounding_assumption() -> None:
    for value in (Fraction(6), Fraction(384), Fraction(2, 3), Fraction(10**30 + 1, 7)):
        upper = Fraction(_sqrt_fraction_upper(value))
        assert upper * upper >= value
        if value:
            assert (upper * upper - value) / value < Fraction(1, 2**240)


def test_native_complex_division_control_exposes_single_rounding_miss() -> None:
    control = complex_division_control()
    assert control["exceeds_one_u"] is True
    assert control["within_two_u"] is True
    assert control["observed_hex"] != control["direct_exact_division_round_hex"]
    source = float.fromhex(control["input_hex"])
    componentwise = _divide_complex_by_real(
        np.asarray([complex(source, -source)], dtype=np.complex128), 12.0,
    )
    assert float(componentwise[0].real).hex() == control["direct_exact_division_round_hex"]
    assert float(componentwise[0].imag).hex() == float(-float.fromhex(
        control["direct_exact_division_round_hex"],
    )).hex()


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
    assert saved["native_complex_division_control"]["exceeds_one_u"] is True
    assert saved["physical_score"] is None
    assert saved["falsification"]["planned"] == 9
    assert saved["falsification"]["failed"] == 0
    assert all(row["inside_conditional_bound"] for row in saved["case_rows"])
    for name, digest in summary["artifact_sha256"].items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == digest
    for name, digest in saved["source_sha256"].items():
        assert hashlib.sha256(run.__globals__["ROOT"].joinpath(name).read_bytes()).hexdigest() == digest
