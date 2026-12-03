import numpy as np
import pytest
from fractions import Fraction

from tasks.optimize_gaussian.local_learned_smear_fixed_neumann import (
    combine_fixed_neumann_uniform_residuals,
    apply_local_fixed_neumann_smear_factorized,
    apply_sqrt_u_fixed_neumann,
)
from tasks.optimize_gaussian.local_learned_smear_odd_factorization import (
    apply_sqrt_u_bernstein_clenshaw,
)
from tasks.optimize_gaussian.local_learned_smear_rational_sqrt import (
    fixed_neumann_sqrt_lower,
    fixed_neumann_root_error_upper,
)


def test_fixed_neumann_root_matches_scalar_polynomial_for_batched_rhs():
    y_exact = [Fraction(0), Fraction(1, 40), Fraction(1, 10), Fraction(1, 5),
               Fraction(2, 5), Fraction(3, 5), Fraction(4, 5),
               Fraction(39, 40), Fraction(1)]
    y_values = np.array([float(value) for value in y_exact])
    matrix = np.diag(y_values)
    rhs = np.eye(y_values.size, dtype=np.complex128)
    calls = 0

    def apply_y(value):
        nonlocal calls
        calls += 1
        return matrix @ value

    observed = apply_sqrt_u_fixed_neumann(apply_y, rhs, iterations=4)
    u_values = [4 * value * (1 - value) for value in y_exact]
    expected = np.array([
        float(fixed_neumann_sqrt_lower(value, 4)) for value in u_values
    ])
    np.testing.assert_allclose(observed, np.diag(expected), rtol=0.0, atol=4e-16)
    assert calls == 8


def test_fixed_neumann_and_bernstein_have_equal_degree_four_y_action_budget():
    rng = np.random.default_rng(20261204)
    raw = rng.normal(size=(7, 7))
    basis, _ = np.linalg.qr(raw)
    matrix = (basis * np.linspace(0.0, 1.0, 7)) @ basis.T
    rhs = rng.normal(size=(7, 3))
    counts = {"neumann": 0, "bernstein": 0}

    def counted(name):
        def apply_y(value):
            counts[name] += 1
            return matrix @ value
        return apply_y

    rational = apply_sqrt_u_fixed_neumann(
        counted("neumann"), rhs, iterations=4,
    )
    bernstein = apply_sqrt_u_bernstein_clenshaw(
        counted("bernstein"), rhs, degree=4,
    )
    assert counts == {"neumann": 8, "bernstein": 8}
    assert np.isfinite(rational).all() and np.isfinite(bernstein).all()
    assert rational.shape == bernstein.shape == rhs.shape


@pytest.mark.parametrize("iterations", [0, -1, 1.5, True, np.bool_(False)])
def test_fixed_neumann_rejects_invalid_iteration_count(iterations):
    with pytest.raises(ValueError, match="iterations"):
        apply_sqrt_u_fixed_neumann(lambda value: value, np.ones(3),
                                   iterations=iterations)


def test_fixed_neumann_rejects_bad_apply_y_shape():
    with pytest.raises(ValueError, match="apply_y"):
        apply_sqrt_u_fixed_neumann(lambda value: value[:-1], np.ones(3),
                                   iterations=1)


def test_fixed_neumann_factorized_local_smear_is_positive_and_contractive():
    rng = np.random.default_rng(20261204)
    raw = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8))
    basis, _ = np.linalg.qr(raw)
    y_values = np.array([0.0, 0.08, 0.19, 0.36, 0.55, 0.72, 0.91, 1.0])
    y_matrix = (basis * y_values) @ basis.conj().T
    controls = rng.integers(0, 5, size=(5, 8, 1, 1)).astype(np.float64) / 4.0
    controls[4] = 1.0
    d1 = np.diag(controls[1].reshape(-1))
    assert np.linalg.norm(y_matrix @ d1 - d1 @ y_matrix, ord=2) > 1e-3

    calls = 0

    def apply_y(value):
        nonlocal calls
        calls += 1
        return y_matrix @ value

    observed = apply_local_fixed_neumann_smear_factorized(
        apply_y, np.eye(8, dtype=np.complex128), controls,
        iterations=4, ncolor=1,
    )
    assert calls == 32
    assert np.isfinite(observed).all()
    np.testing.assert_allclose(observed, observed.conj().T, rtol=0.0, atol=2e-13)
    eigenvalues_observed = np.linalg.eigvalsh(0.5 * (observed + observed.conj().T))
    assert eigenvalues_observed[0] >= -2e-12
    assert eigenvalues_observed[-1] <= 1.0 + 2e-12

    u_matrix = 4.0 * y_matrix @ (np.eye(8) - y_matrix)
    u_values, u_vectors = np.linalg.eigh(0.5 * (u_matrix + u_matrix.conj().T))
    root = (u_vectors * np.sqrt(np.clip(u_values, 0.0, 1.0))) @ u_vectors.conj().T
    identity = np.eye(8)
    d = [np.diag(controls[index].reshape(-1)) for index in range(5)]
    one_minus_y = identity - y_matrix
    r0 = one_minus_y @ one_minus_y
    r2 = np.sqrt(6.0) * y_matrix @ one_minus_y
    r4 = y_matrix @ y_matrix
    k = one_minus_y @ d[1] @ one_minus_y + y_matrix @ d[3] @ y_matrix
    target = r0 @ d[0] @ r0 + root @ k @ root + r2 @ d[2] @ r2 + r4 @ d[4] @ r4
    observed_error = np.linalg.norm(observed - target, ord=2)
    proven_root_error = float(fixed_neumann_root_error_upper(4))
    assert observed_error <= 2.0 * proven_root_error + 2e-12


def test_fixed_neumann_uniform_residual_weights_are_exact_and_scope_checked():
    result = combine_fixed_neumann_uniform_residuals(
        4, [Fraction(1, 100), Fraction(1, 200), Fraction(1, 400)],
        output_residual=Fraction(1, 1000), input_error=Fraction(1, 500),
        uniform_bound_scope="uniform_operator_norm",
    )
    assert result["stage_weights_exact"] == [Fraction(1, 4), Fraction(1, 2), Fraction(1)]
    assert result["stage_contributions_exact"] == [
        Fraction(1, 400), Fraction(1, 400), Fraction(1, 400),
    ]
    assert result["total_uniform_root_error_exact"] == Fraction(1, 1000) + Fraction(3, 400) + Fraction(1, 500)


@pytest.mark.parametrize("kwargs,match", [
    ({"stage_residuals": [Fraction(0)], "uniform_bound_scope": "uniform_operator_norm"},
     "iterations-1"),
    ({"stage_residuals": [Fraction(0), Fraction(0), Fraction(0)],
      "uniform_bound_scope": "single_rhs"}, "uniform_operator_norm"),
    ({"stage_residuals": [0.0, Fraction(0), Fraction(0)],
      "uniform_bound_scope": "uniform_operator_norm"}, "exact nonnegative"),
    ({"stage_residuals": [Fraction(0), Fraction(0), Fraction(0)],
      "uniform_bound_scope": "uniform_operator_norm", "e_norm_upper": Fraction(3, 4)},
     "contraction contract"),
])
def test_fixed_neumann_residual_reader_rejects_incomplete_or_invalid_receipts(kwargs, match):
    arguments = {"iterations": 4, "output_residual": Fraction(0),
                 "uniform_bound_scope": "uniform_operator_norm", **kwargs}
    with pytest.raises(ValueError, match=match):
        combine_fixed_neumann_uniform_residuals(**arguments)
