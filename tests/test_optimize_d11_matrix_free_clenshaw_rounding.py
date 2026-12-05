from __future__ import annotations

from fractions import Fraction

import numpy as np
import pytest

from tasks.optimize_gaussian.d11_matrix_free_clenshaw_diagnostic import (
    _field,
    _fixtures,
)
from tasks.optimize_gaussian.d11_matrix_free_clenshaw_rounding import (
    audit_matrix_free_hopping_clenshaw,
    exact_encoded_dense_sandwich_reference,
    exact_encoded_hopping_clenshaw_reference,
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


def test_exact_rational_reference_handles_extreme_finite_binary64_values() -> None:
    largest = np.finfo(np.float64).max
    smallest = np.nextafter(np.float64(0.0), np.float64(1.0))
    links = np.zeros((3, 1, 1, 1, 3, 3), dtype=np.complex128)
    for direction in range(3):
        links[direction, 0, 0, 0] = largest * np.eye(3, dtype=np.complex128)
    field = np.zeros((1, 1, 1, 3, 1), dtype=np.complex128)
    field[0, 0, 0, 0, 0] = complex(largest, 0.0)
    field[0, 0, 0, 1, 0] = complex(smallest, 0.0)

    result = exact_encoded_hopping_clenshaw_reference(
        np.asarray([0.0, 0.0, 0.0, 0.0, 1.0]), links, field,
    )

    assert result["status"] == "EXACT_ENCODED_OPERATOR_REFERENCE_NOT_PRODUCTION_PROOF"
    assert result["arithmetic_error_exact"] == "0/1"
    outputs = result["outputs_real_imag_rational"][0]
    large_output = Fraction(*map(int, outputs[0]["real"]))
    subnormal_output = Fraction(*map(int, outputs[1]["real"]))
    assert large_output > Fraction.from_float(largest)
    assert subnormal_output > 0

    identity = np.eye(3, dtype=np.complex128)
    dense = exact_encoded_dense_sandwich_reference(
        2.0 * identity, identity,
        np.asarray([complex(largest, 0.0), complex(smallest, 0.0), 0.0j]),
    )
    dense_outputs = dense["outputs_real_imag_rational"][0]
    assert Fraction(*map(int, dense_outputs[0]["real"])) == 16 * Fraction.from_float(largest)
    assert Fraction(*map(int, dense_outputs[1]["real"])) == 16 * Fraction.from_float(smallest)
