from __future__ import annotations

from fractions import Fraction
import hashlib
import json
from pathlib import Path

import pytest

from tasks.optimize_gaussian.local_learned_smear_clenshaw_residual import (
    clenshaw_residual_error_bound,
)
from tasks.optimize_gaussian.local_learned_smear_clenshaw_residual_diagnostic import (
    _fixture,
    build,
)


def test_residual_bounds_sum_exactly_and_keep_output_residual_separate():
    result = clenshaw_residual_error_bound(
        [Fraction(1, 10), Fraction(1, 20), Fraction(1, 40)],
        degree=3,
        output_residual_norm_upper_bound=Fraction(1, 80),
    )
    assert result["total_residual_norm_upper_bound_exact"] == "3/16"
    assert result["recurrence_stage_count"] == 3
    assert result["receipt_status"].startswith("ARITHMETIC_ONLY")


@pytest.mark.parametrize(
    "values,degree,output",
    [
        ([Fraction(0)] * 2, 3, Fraction(0)),
        ([Fraction(0), -Fraction(1, 5)], 2, Fraction(0)),
        ([Fraction(0), Fraction(0)], 2, 0.0),
        ([0.0, 0.0], 2, Fraction(0)),
    ],
)
def test_residual_helper_rejects_incomplete_float_or_negative_bounds(values, degree, output):
    with pytest.raises(ValueError):
        clenshaw_residual_error_bound(
            values, degree=degree, output_residual_norm_upper_bound=output,
        )


def test_exact_rational_fixture_satisfies_residual_transfer_and_bound():
    fixture = _fixture()
    assert fixture["algebraic_identity_verified_exactly"]
    error_squared = Fraction(fixture["observed_output_error_norm2_squared_exact"])
    radius = Fraction(fixture["certificate"]["total_residual_norm_upper_bound_exact"])
    assert error_squared <= radius * radius
    assert radius > 0


def test_diagnostic_report_and_source_artifact_hashes(tmp_path):
    output = tmp_path / "clenshaw-residual"
    summary = build(output)
    protocol = json.loads((output / "protocol.json").read_text())
    assert summary["physical_score"] is None
    assert summary["method_denominator"] == {
        "planned": 3, "valid": 2, "failed": 0, "abstained": 1,
    }
    assert (output / "clenshaw_residual_envelope.png").is_file()
    source_paths = {
        name: Path(name) for name in protocol["source_hashes"]
    }
    for name, expected in protocol["source_hashes"].items():
        assert hashlib.sha256(source_paths[name].read_bytes()).hexdigest() == expected
    artifacts = json.loads((output / "artifact_hashes.json").read_text())["artifacts"]
    for name, expected in artifacts.items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == expected
