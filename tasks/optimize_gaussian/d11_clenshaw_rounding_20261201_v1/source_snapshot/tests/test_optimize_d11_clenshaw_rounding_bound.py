from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

from tasks.optimize_gaussian.chebyshev_baseline import (
    _clenshaw_apply,
    bernstein_to_chebyshev,
)
from tasks.optimize_gaussian.d11_clenshaw_rounding_bound import (
    audit_clenshaw_rounding,
    to_jsonable,
)


def _case() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    operator = np.asarray(
        [[0.9, 0.05, 0.0], [0.05, 0.5, 0.05], [0.0, 0.05, 0.3]],
        dtype=np.float64,
    )
    controls = np.asarray([0.2, 0.35, 0.6, 0.8, 1.0], dtype=np.float64)
    field = np.asarray([0.123456789, -0.7, 1.2], dtype=np.float64)
    return operator, controls, field


def test_error_decomposition_matches_actual_cpu_clenshaw_and_contains_exact_target() -> None:
    operator, controls, field = _case()
    result = audit_clenshaw_rounding(controls, operator, field)
    coefficients = bernstein_to_chebyshev(controls)
    baseline = _clenshaw_apply(coefficients, lambda value: operator @ value, field)
    assert np.array_equal(result["actual_output"], baseline)
    assert result["error_identity_verified"] is True
    assert result["bound_contains_exact_output"] is True
    assert result["actual_error_squared"] <= result["total_error_bound"] ** 2
    assert result["local_error_bound"] > 0
    assert result["coefficient_error_bound"] >= 0


def test_operator_norm_upper_uses_symmetric_row_sum_and_chebyshev_bounds() -> None:
    operator, controls, field = _case()
    result = audit_clenshaw_rounding(controls, operator, field)
    assert result["operator_norm_upper"] == Fraction(1)
    assert result["chebyshev_scalar_bounds"] == [Fraction(1)] * 5
    assert len(result["step_error_contributions"]) == 5
    assert result["total_error_bound"] == (
        result["local_error_bound"] + result["coefficient_error_bound"]
    )


@pytest.mark.parametrize(
    "operator,field",
    [
        (np.asarray([[1.0, 0.2], [0.1, 0.8]]), np.ones(2)),
        (np.asarray([[1.0, np.nan], [np.nan, 0.8]]), np.ones(2)),
        (np.eye(2, dtype=np.complex128), np.ones(2)),
        (np.eye(2), np.ones(3)),
    ],
)
def test_nonfinite_nonsymmetric_or_mismatched_inputs_are_rejected(operator, field) -> None:
    with pytest.raises(ValueError):
        audit_clenshaw_rounding(np.asarray([0.0, 0.2, 0.5, 0.8, 1.0]), operator, field)


def test_report_artifact_and_source_hashes(tmp_path) -> None:
    from tasks.optimize_gaussian.d11_clenshaw_rounding_diagnostic import build

    out = tmp_path / "rounding-report"
    summary = build(out)
    assert summary["status"] == "CONDITIONAL_DYADIC_CLENSHAW_ROUNDING_SCREEN"
    assert summary["physical_score"] is None
    protocol = json.loads((out / "protocol.json").read_text())
    for relative_name, digest in protocol["source_hashes"].items():
        current = Path(__file__).parents[1] / relative_name
        snapshot = out / "source_snapshot" / relative_name
        assert hashlib.sha256(current.read_bytes()).hexdigest() == digest
        assert hashlib.sha256(snapshot.read_bytes()).hexdigest() == digest
    hashes = json.loads((out / "artifact_hashes.json").read_text())
    for name, digest in hashes.items():
        if name == "source_snapshot_manifest":
            assert digest == hashlib.sha256(
                json.dumps(protocol["source_hashes"], sort_keys=True).encode("utf-8")
            ).hexdigest()
        else:
            assert hashlib.sha256((out / name).read_bytes()).hexdigest() == digest
    assert (out / "clenshaw_error_budget.png").stat().st_size > 10_000
    with pytest.raises(FileExistsError):
        build(out)


def test_json_summary_conversion_preserves_exact_fraction_labels() -> None:
    assert to_jsonable({"x": Fraction(5, 7)}) == {"x": "5/7"}
