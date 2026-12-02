import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

from tasks.optimize_gaussian.local_learned_smear import local_bernstein_smear
from tasks.optimize_gaussian.local_learned_smear_clenshaw import (
    apply_local_bernstein_smear_clenshaw,
)
from tasks.optimize_gaussian.local_learned_smear_odd_factorization import (
    apply_local_bernstein_smear_factorized_clenshaw,
    factorized_clenshaw_parameters,
)
from tasks.optimize_gaussian.local_learned_smear_odd_factorization_diagnostic import (
    build,
)


def _fixture(seed=20261203):
    rng = np.random.default_rng(seed)
    raw = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8))
    vectors, _ = np.linalg.qr(raw)
    eigenvalues = np.linspace(0.03, 0.97, 8)
    y = (vectors * eigenvalues) @ vectors.conj().T
    controls = rng.uniform(0.05, 0.95, size=(5, 4, 1, 1))
    controls[4] = 1.0
    return y, controls


def _matrix_from_action(action, dimension):
    identity = np.eye(dimension, dtype=np.complex128)
    return np.column_stack([action(identity[:, i]) for i in range(dimension)])


def test_factorized_matrix_free_action_matches_dense_target_and_saves_calls():
    y, controls = _fixture()
    target = local_bernstein_smear(y, controls, ncolor=2)
    degree = 32
    calls = 0

    def apply_y(vector):
        nonlocal calls
        calls += 1
        return y @ vector

    actual = _matrix_from_action(
        lambda vector: apply_local_bernstein_smear_factorized_clenshaw(
            apply_y, vector, controls, degree=degree, ncolor=2,
        ),
        y.shape[0],
    )
    per_vector_calls = calls // y.shape[0]
    assert calls == y.shape[0] * per_vector_calls
    assert per_vector_calls == 4 * degree + 16
    epsilon = factorized_clenshaw_parameters(degree)["sqrt_sup_error_upper"]
    observed_error = np.linalg.norm(actual - target, ord=2)
    assert observed_error <= 2 * epsilon + epsilon * epsilon + 5e-10
    eigenvalues = np.linalg.eigvalsh(0.5 * (actual + actual.conj().T))
    assert eigenvalues[0] >= -5e-10
    assert eigenvalues[-1] <= 1.0 + 5e-10


def test_factorized_action_keeps_y_equals_identity_endpoint_and_multiple_rhs():
    dimension = 6
    y = np.eye(dimension, dtype=np.complex128)
    controls = np.ones((5, 3, 1, 1), dtype=np.float64)
    vector = np.arange(dimension * 2, dtype=np.float64).reshape(dimension, 2)
    result = apply_local_bernstein_smear_factorized_clenshaw(
        lambda value: y @ value, vector, controls, degree=16, ncolor=2,
    )
    assert np.allclose(result, vector, rtol=0.0, atol=2e-12)


def test_factorized_action_rejects_malformed_apply_y_and_keeps_cost_ledger():
    y, controls = _fixture()
    with pytest.raises(ValueError, match="matching the input shape"):
        apply_local_bernstein_smear_factorized_clenshaw(
            lambda value: value[:-1], np.ones(8), controls, degree=8, ncolor=2,
        )
    parameters = factorized_clenshaw_parameters(64)
    assert parameters["y_applications_per_smear_vector"] == 272
    assert parameters["baseline_clenshaw_y_applications_per_smear_vector"] == 2560
    assert parameters["runtime_rounding_certified"] is False


def test_factorization_diagnostic_writes_error_cost_plot_and_hashes(tmp_path):
    output = tmp_path / "odd-factorization"
    summary = build(output, degrees=(8, 16, 32))
    assert summary["physical_score"] is None
    rows = summary["degrees"]
    assert rows[-1]["factorized_y_applications_per_smear_vector"] == 144
    assert rows[-1]["baseline_y_applications_per_smear_vector"] == 1280
    assert rows[-1]["factorized_operator_error"] <= (
        rows[-1]["factorized_error_upper_before_runtime_rounding"] + 1e-8
    )
    assert (output / "factorized_error_cost.png").is_file()
    artifacts = json.loads((output / "artifact_hashes.json").read_text())
    for name, digest in artifacts.items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == digest
    root = Path(__file__).resolve().parents[1]
    for name, digest in summary["source_hashes"].items():
        assert hashlib.sha256((root / name).read_bytes()).hexdigest() == digest
