"""Tests for exact Bernstein-to-Chebyshev conversion and O(d) Clenshaw action."""
import hashlib
import json
from fractions import Fraction
from math import comb, isqrt

import numpy as np
import pytest

from tasks.optimize_gaussian.local_learned_smear import local_bernstein_smear
from tasks.optimize_gaussian.local_learned_smear_matrix_free import (
    bernstein_sqrt_parameters,
)
from tasks.optimize_gaussian.local_learned_smear_clenshaw import (
    _lower_sqrt_control,
    apply_local_bernstein_smear_clenshaw,
    bernstein_sqrt_chebyshev_coefficients,
    bernstein_sqrt_clenshaw_parameters,
    apply_sqrt_bernstein_clenshaw,
)
from tasks.optimize_gaussian.local_learned_smear_clenshaw_diagnostic import run


def _bernstein_scalar(x: float, degree: int) -> float:
    controls = [float(_lower_sqrt_control(k, degree)) for k in range(degree + 1)]
    return sum(
        controls[k] * comb(degree, k) * x**k * (1.0 - x) ** (degree - k)
        for k in range(degree + 1)
    )


@pytest.mark.parametrize("degree", [1, 2, 4, 8, 16, 32, 64])
def test_exact_chebyshev_coefficients_represent_downward_bernstein_polynomial(degree):
    coefficients = bernstein_sqrt_chebyshev_coefficients(degree)
    assert sum(coefficients) == 1  # p(1)=1 exactly
    assert sum(((-1) ** k) * value for k, value in enumerate(coefficients)) == 0
    for x in (0.0, 0.03125, 0.2, 0.5, 0.875, 1.0):
        z = 2 * x - 1
        chebyshev = sum(
            float(value) * np.cos(k * np.arccos(z))
            for k, value in enumerate(coefficients)
        )
        assert abs(chebyshev - _bernstein_scalar(x, degree)) < 2e-12
    for k in range(degree + 1):
        control = _lower_sqrt_control(k, degree)
        assert control >= 0
        assert control * control <= Fraction(k, degree)


def test_clenshaw_scalar_bounds_and_action_count_are_linear_in_degree():
    y = np.diag(np.linspace(0.0, 1.0, 17))
    identity = np.eye(y.shape[0])
    for degree in (1, 4, 16, 64):
        calls = [0]

        def apply_y(value):
            calls[0] += 1
            return y @ value

        for index in range(5):
            result = apply_sqrt_bernstein_clenshaw(
                apply_y, identity, index=index, degree=degree,
            )
            eigenvalues = np.diag(y)
            block = comb(4, index) * eigenvalues**index * (1 - eigenvalues) ** (4-index)
            expected = np.polynomial.chebyshev.chebval(
                2 * block - 1,
                [float(value) for value in bernstein_sqrt_chebyshev_coefficients(degree)],
            )
            assert np.allclose(np.diag(result), expected, atol=2e-11, rtol=2e-11)
        assert calls[0] == 5 * 4 * degree
        parameters = bernstein_sqrt_clenshaw_parameters(degree)
        assert parameters["y_operator_applications_per_smear_vector"] == 40 * degree
        assert not parameters["runtime_rounding_certified"]


def test_clenshaw_smear_matches_dense_target_and_preserves_toy_contraction():
    rng = np.random.default_rng(8301)
    raw = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8))
    unitary, _ = np.linalg.qr(raw)
    y = unitary @ np.diag([0.0, 0.08, 0.2, 0.35, 0.55, 0.72, 0.9, 1.0]) @ unitary.conj().T
    controls = rng.uniform(0.1, 0.9, size=(5, 1, 1, 8))
    controls[4] = 1.0
    degree = 16
    calls = [0]

    def apply_y(value):
        calls[0] += 1
        return y @ value

    result = apply_local_bernstein_smear_clenshaw(
        apply_y, np.eye(8), controls, degree=degree, ncolor=1,
    )
    result = 0.5 * (result + result.conj().T)
    eigenvalues = np.linalg.eigvalsh(result)
    exact = local_bernstein_smear(y, controls, ncolor=1)
    params = bernstein_sqrt_clenshaw_parameters(degree)
    assert calls[0] == params["y_operator_applications_per_smear_vector"]
    assert eigenvalues[0] >= -1e-10
    assert eigenvalues[-1] <= 1.0 + 1e-10
    assert np.linalg.norm(result - exact, ord=2) <= (
        params["smear_operator_error_upper_exact_polynomial"] + 2e-10
    )
    assert np.linalg.norm(result @ unitary[:, -1] - unitary[:, -1]) < 2e-10


def test_clenshaw_diagnostic_writes_hash_bound_figure_and_reports_quadratic_savings(tmp_path):
    output = tmp_path / "clenshaw"
    summary = run(output)
    rows = summary["degrees"]
    assert summary["certified"] is False
    assert summary["denominator"] == {"planned": 7, "valid": 7, "failed": 0, "abstained": 0}
    assert rows[-1]["y_operator_applications_clenshaw"] == 2560
    assert rows[-1]["y_operator_applications_de_casteljau"] == 83200
    assert rows[-1]["action_count_ratio_de_casteljau_over_clenshaw"] == 32.5
    assert (output / "clenshaw_error_cost.png").is_file()
    manifest = json.loads((output / "artifact_hashes.json").read_text())["artifacts"]
    for name, expected in manifest.items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == expected


@pytest.mark.parametrize("degree", [0, -1, True, 1.5])
def test_clenshaw_rejects_invalid_degree(degree):
    with pytest.raises(ValueError):
        bernstein_sqrt_clenshaw_parameters(degree)

