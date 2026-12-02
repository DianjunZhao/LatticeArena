"""Tests for matrix-free Bernstein square-root approximation diagnostics."""
import hashlib
import json
import math

import numpy as np

from tasks.optimize_gaussian.local_learned_smear import (
    gaussian_two_step_sandwich,
    local_bernstein_smear,
)
from tasks.optimize_gaussian.local_learned_smear_matrix_free import (
    apply_gaussian_sandwich,
    apply_local_bernstein_smear,
    apply_sqrt_bernstein_polynomial,
    bernstein_sqrt_parameters,
)
from tasks.optimize_gaussian.local_learned_smear_matrix_free_diagnostic import run


def test_de_casteljau_sqrt_bernstein_action_is_below_sqrt_and_within_uniform_bound():
    y = np.diag(np.linspace(0.0, 1.0, 13))
    apply_y = lambda value: y @ value
    identity = np.eye(y.shape[0])

    for degree in (1, 2, 4, 16, 64):
        delta = bernstein_sqrt_parameters(degree)["sqrt_sup_error_upper"]
        for index in range(5):
            root_approx = apply_sqrt_bernstein_polynomial(
                apply_y, identity, index=index, degree=degree,
            )
            b = (math.comb(4, index) * np.diag(y) ** index
                 * (1.0 - np.diag(y)) ** (4 - index))
            exact_root = np.sqrt(b)
            diagonal_approx = np.real(np.diag(root_approx))
            assert np.all(diagonal_approx <= exact_root + 1e-13)
            assert np.all(diagonal_approx >= exact_root - delta - 1e-13)
            assert np.isclose(diagonal_approx[0], np.sqrt(float(index == 0)), atol=1e-13)
            assert np.isclose(diagonal_approx[-1], np.sqrt(float(index == 4)), atol=1e-13)


def test_matrix_free_smear_preserves_contraction_endpoint_and_declared_call_count():
    rng = np.random.default_rng(661)
    raw = rng.normal(size=(6, 6)) + 1j * rng.normal(size=(6, 6))
    vectors, _ = np.linalg.qr(raw)
    y = vectors @ np.diag([0.0, 0.1, 0.25, 0.6, 0.9, 1.0]) @ vectors.conj().T
    controls = rng.uniform(0.1, 0.9, size=(5, 1, 1, 2))
    controls[4] = 1.0
    degree = 8
    calls = [0]

    def apply_y(value):
        calls[0] += 1
        return y @ value

    approximate = apply_local_bernstein_smear(
        apply_y, np.eye(6), controls, degree=degree,
    )
    approximate = 0.5 * (approximate + approximate.conj().T)
    exact = local_bernstein_smear(y, controls)
    eigenvalues = np.linalg.eigvalsh(approximate)
    parameters = bernstein_sqrt_parameters(degree)

    assert calls[0] == parameters["y_matvecs_per_smear_vector"]
    assert eigenvalues[0] >= -1e-12
    assert eigenvalues[-1] <= 1.0 + 1e-12
    assert np.linalg.norm(approximate - exact, ord=2) <= (
        parameters["smear_operator_error_upper"] + 1e-12
    )
    endpoint = vectors[:, -1]
    assert np.linalg.norm(approximate @ endpoint - endpoint) < 1e-12


def test_matrix_free_gaussian_sandwich_uses_four_extra_y_calls_and_is_bounded():
    y = np.diag(np.linspace(0.0, 1.0, 6)).astype(np.complex128)
    controls = np.tile(np.linspace(0.1, 0.9, 5)[:, None, None, None], (1, 1, 1, 2))
    controls[4] = 1.0
    degree = 4
    calls = [0]

    def apply_y(value):
        calls[0] += 1
        return y @ value

    sandwich = apply_gaussian_sandwich(
        apply_y, np.eye(6), controls, degree=degree,
    )
    sandwich = 0.5 * (sandwich + sandwich.conj().T)
    exact = gaussian_two_step_sandwich(
        y, local_bernstein_smear(y, controls),
    )
    parameters = bernstein_sqrt_parameters(degree)
    eigenvalues = np.linalg.eigvalsh(sandwich)

    assert calls[0] == parameters["y_matvecs_per_gaussian_sandwich_vector"]
    assert eigenvalues[0] >= -1e-12
    assert eigenvalues[-1] <= 1.6**4 + 1e-12
    assert np.linalg.norm(sandwich - exact, ord=2) <= (
        parameters["gaussian_sandwich_error_upper"] + 1e-12
    )


def test_matrix_free_diagnostic_writes_hashed_error_and_cost_figure(tmp_path):
    output = tmp_path / "matrix-free-diagnostic"
    summary = run(output)
    manifest = json.loads((output / "artifact_hashes.json").read_text())["artifacts"]
    readme = (output / "README.md").read_text()

    assert summary["certified"] is False
    assert summary["denominator"] == {
        "planned": 7, "valid": 7, "failed": 0, "abstained": 0,
    }
    assert all(
        row["y_operator_calls_for_dense_multi_rhs_P"] == row["y_matvecs_per_smear_vector"]
        for row in summary["degrees"]
    )
    assert all(row["p_eigenvalue_range_observed"][0] >= -1e-10
               for row in summary["degrees"])
    assert all(row["p_eigenvalue_range_observed"][1] <= 1.0 + 1e-10
               for row in summary["degrees"])
    assert "quadratic-work" in readme
    assert (output / "sqrt_error_and_cost.png").is_file()
    for name, expected in manifest.items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == expected
