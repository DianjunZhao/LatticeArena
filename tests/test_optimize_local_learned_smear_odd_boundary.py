import hashlib
import json
from pathlib import Path

import numpy as np

from tasks.optimize_gaussian.local_learned_smear import local_bernstein_smear
from tasks.optimize_gaussian.local_learned_smear_odd_boundary_diagnostic import build
from tasks.optimize_gaussian.local_learned_smear_odd_factorization import (
    apply_local_bernstein_smear_factorized_clenshaw,
    factorized_clenshaw_parameters,
)


def test_factorized_action_handles_spectral_edges_noncommuting_controls_and_multi_rhs():
    rng = np.random.default_rng(20261203)
    dimension, n_rhs, degree = 6, 3, 32
    raw = rng.normal(size=(dimension, dimension)) + 1j * rng.normal(
        size=(dimension, dimension)
    )
    unitary, _ = np.linalg.qr(raw)
    eigenvalues = np.asarray([0.0, 1e-8, 0.17, 0.73, 1 - 1e-8, 1.0])
    y = (unitary * eigenvalues) @ unitary.conj().T
    controls = rng.uniform(0.03, 0.97, size=(5, dimension, 1, 1))
    controls[4] = 1.0
    vectors = rng.normal(size=(dimension, n_rhs)) + 1j * rng.normal(
        size=(dimension, n_rhs)
    )
    batched = apply_local_bernstein_smear_factorized_clenshaw(
        lambda value: y @ value, vectors, controls, degree=degree, ncolor=1,
    )
    separate = np.column_stack([
        apply_local_bernstein_smear_factorized_clenshaw(
            lambda value: y @ value, vectors[:, index], controls,
            degree=degree, ncolor=1,
        ) for index in range(n_rhs)
    ])
    assert np.allclose(batched, separate, rtol=2e-12, atol=2e-12)
    target = local_bernstein_smear(y, controls, ncolor=1)
    actual = np.column_stack([
        apply_local_bernstein_smear_factorized_clenshaw(
            lambda value: y @ value, np.eye(dimension, dtype=np.complex128)[:, i],
            controls, degree=degree, ncolor=1,
        ) for i in range(dimension)
    ])
    bound = factorized_clenshaw_parameters(degree)[
        "coefficient_converted_polynomial_smear_error_upper"
    ]
    assert np.linalg.norm(actual - target, ord=2) <= bound + 1e-8
    spectrum = np.linalg.eigvalsh(0.5 * (actual + actual.conj().T))
    assert spectrum[0] >= -1e-9
    assert spectrum[-1] <= 1.0 + 1e-9


def test_factorized_action_matches_analytic_Y_zero_and_identity_endpoints():
    dimension, degree = 6, 24
    controls = np.zeros((5, dimension, 1, 1), dtype=np.float64)
    controls[0, :, 0, 0] = np.linspace(0.1, 0.9, dimension)
    controls[1:4, :, 0, 0] = 0.37
    controls[4] = 1.0
    rng = np.random.default_rng(12)
    vectors = rng.normal(size=(dimension, 2)) + 1j * rng.normal(
        size=(dimension, 2)
    )
    at_zero = apply_local_bernstein_smear_factorized_clenshaw(
        lambda value: np.zeros_like(value), vectors, controls,
        degree=degree, ncolor=1,
    )
    assert np.allclose(at_zero, controls[0, :, 0, 0, None] * vectors,
                       rtol=0.0, atol=2e-12)
    at_identity = apply_local_bernstein_smear_factorized_clenshaw(
        lambda value: value, vectors, controls, degree=degree, ncolor=1,
    )
    assert np.allclose(at_identity, vectors, rtol=0.0, atol=2e-12)


def test_boundary_diagnostic_writes_text_plot_and_hashes(tmp_path):
    output = tmp_path / "odd-boundary"
    summary = build(output)
    assert summary["physical_score"] is None
    assert summary["denominators"]["cpu_synthetic_cases"] == {
        "planned": 3, "valid": 3, "failed": 0, "abstained": 0,
    }
    assert summary["spectral_edge_results"][
        "multi_rhs_batch_vs_separate_frobenius_error"
    ] < 1e-10
    assert summary["spectral_edge_results"][
        "factorized_y_applications_per_vector"
    ] == 4 * summary["degree"] + 16
    assert summary["spectral_edge_results"][
        "baseline_y_applications_per_vector"
    ] == 40 * summary["degree"]
    assert summary["exact_operator_endpoints"]["Y_zero_observed_frobenius_error"] < 1e-10
    assert summary["exact_operator_endpoints"]["Y_identity_observed_frobenius_error"] < 1e-10
    assert "canonical" in " ".join(summary["boundary"]).lower()
    assert (output / "spectral_boundary_and_cost.png").is_file()
    artifacts = json.loads((output / "artifact_hashes.json").read_text())
    for name, digest in artifacts.items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == digest
    root = Path(__file__).resolve().parents[1]
    for name, digest in summary["source_hashes"].items():
        assert hashlib.sha256((root / name).read_bytes()).hexdigest() == digest
