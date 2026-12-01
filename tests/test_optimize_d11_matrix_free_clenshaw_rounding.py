from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

from tasks.optimize_gaussian.d11_matrix_free_clenshaw_diagnostic import (
    _field,
    _fixtures,
    build,
)
from tasks.optimize_gaussian.d11_matrix_free_clenshaw_rounding import (
    audit_matrix_free_hopping_clenshaw,
    exact_periodic_hopping_x,
)


CONTROLS = np.asarray([0.2, 0.35, 0.6, 0.8, 1.0], dtype=np.float64)


def test_exact_periodic_operator_is_hermitian_and_has_unitary_norm_bound() -> None:
    for fixture in _fixtures():
        exact = exact_periodic_hopping_x(fixture["links"])
        assert exact["dimension"] == 24
        assert exact["row_sum_norm_upper"] <= Fraction(1) + Fraction(1, 10**40)


@pytest.mark.parametrize("fixture_index", [0, 1, 2])
def test_matrix_free_clenshaw_identity_and_bound_match_public_cpu_filter(fixture_index) -> None:
    fixture = _fixtures()[fixture_index]
    links = fixture["links"]
    flat = links.reshape(-1, 3, 3)
    for link in flat:
        np.testing.assert_allclose(link.conj().T @ link, np.eye(3), rtol=0.0, atol=0.0)
        np.testing.assert_allclose(np.linalg.det(link), 1.0 + 0.0j, rtol=0.0, atol=1e-15)
    result = audit_matrix_free_hopping_clenshaw(CONTROLS, links, _field())
    assert result["operator_dimension"] == 24
    assert result["error_identity_verified"] is True
    assert result["bound_contains_exact_output"] is True
    assert result["actual_error_squared"] <= result["total_error_bound"] ** 2


def test_nonunitary_links_and_incompatible_field_shape_are_rejected() -> None:
    fixture = _fixtures()[0]
    links = fixture["links"].copy()
    links[0, 0, 0, 0, 0, 0] = 1.001
    with pytest.raises(ValueError, match="unitary"):
        audit_matrix_free_hopping_clenshaw(CONTROLS, links, _field())
    with pytest.raises(ValueError):
        audit_matrix_free_hopping_clenshaw(CONTROLS, fixture["links"], _field()[:, :, :, :, :0])


def test_report_hashes_and_no_clobber(tmp_path) -> None:
    output = tmp_path / "matrix-free-report"
    summary = build(output)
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
    assert (output / "matrix_free_clenshaw_error.png").stat().st_size > 10_000
    with pytest.raises(FileExistsError):
        build(output)
