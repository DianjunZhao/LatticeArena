from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

from tasks.optimize_gaussian.d11_gaussian_sandwich_diagnostic import (
    _field,
    _fixtures,
    build,
)
from tasks.optimize_gaussian.d11_matrix_free_clenshaw_diagnostic import (
    build as build_matrix_free,
)
from tasks.optimize_gaussian.d11_gaussian_sandwich_rounding import (
    audit_gaussian_sandwich_rounding,
)


CONTROLS = np.asarray([0.2, 0.35, 0.6, 0.8, 1.0], dtype=np.float64)


@pytest.mark.parametrize("fixture_index", [0, 1, 2])
def test_end_to_end_sandwich_decomposition_bounds_exact_cpu_output(fixture_index) -> None:
    fixture = _fixtures()[fixture_index]
    result = audit_gaussian_sandwich_rounding(
        CONTROLS, fixture["links"], _field(), alpha=0.1, steps=2,
    )
    assert result["operator_dimension"] == 24
    assert result["exact_link_unitarity_verified"] is True
    assert result["error_decomposition_verified"] is True
    assert result["bound_contains_exact_output"] is True
    assert result["actual_error_squared"] <= result["total_error_bound"] ** 2


def test_zero_steps_reduces_to_audited_filter_without_g_amplification() -> None:
    fixture = _fixtures()[1]
    result = audit_gaussian_sandwich_rounding(
        CONTROLS, fixture["links"], _field(), alpha=0.1, steps=0,
    )
    assert result["pre_difference_norm_upper"] == 0
    assert result["post_difference_norm_upper"] == 0
    assert result["total_error_bound"] == result["filter_difference_norm_upper"]


def test_nonunitary_links_and_invalid_step_counts_are_rejected() -> None:
    fixture = _fixtures()[0]
    links = fixture["links"].copy()
    links[0, 0, 0, 0, 0, 0] = 1.001
    with pytest.raises(ValueError, match="exactly unitary"):
        audit_gaussian_sandwich_rounding(
            CONTROLS, links, _field(), alpha=0.1, steps=2,
        )
    with pytest.raises(ValueError, match="steps"):
        audit_gaussian_sandwich_rounding(
            CONTROLS, fixture["links"], _field(), alpha=0.1, steps=True,
        )


@pytest.mark.parametrize(
    ("builder", "report_name"),
    [(build, "sandwich-report"), (build_matrix_free, "matrix-free-report")],
)
def test_report_hashes_and_no_clobber(tmp_path, builder, report_name) -> None:
    output = tmp_path / report_name
    summary = builder(output)
    assert summary["cases"] == {"planned": 3, "valid": 3, "failed": 0, "abstained": 0}
    assert summary["physical_status"] == "NOT_READY/UNCERTIFIED"
    assert summary["physical_score"] is None
    protocol = json.loads((output / "protocol.json").read_text())
    for relative, expected in protocol["source_hashes"].items():
        current = Path(__file__).parents[1] / relative
        snapshot = output / "source_snapshot" / relative
        assert hashlib.sha256(current.read_bytes()).hexdigest() == expected
        assert hashlib.sha256(snapshot.read_bytes()).hexdigest() == expected
    hashes = json.loads((output / "artifact_hashes.json").read_text())
    assert hashes["source_snapshot_manifest"] == hashlib.sha256(
        json.dumps(protocol["source_hashes"], sort_keys=True).encode()
    ).hexdigest()
    for relative, expected in hashes.items():
        if relative != "source_snapshot_manifest":
            assert hashlib.sha256((output / relative).read_bytes()).hexdigest() == expected
    with pytest.raises(FileExistsError):
        builder(output)
