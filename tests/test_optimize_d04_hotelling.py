import numpy as np
import pytest
from scipy.stats import f

from tasks.optimize_gaussian.d04_matrix_normal_hotelling import (
    hotelling_candidate_decision_interval,
    hotelling_cutoff_interval,
    hotelling_statistic_interval,
    fit_known_row_covariance,
    profile_candidate_grid,
)
from tasks.optimize_gaussian.d04_hotelling_known_r_diagnostic import (
    _profile_mass_diagnostic,
)


def test_known_r_hotelling_uses_gls_center_scatter_and_f_cutoff():
    rng = np.random.default_rng(441)
    n, d, rho = 36, 3, 0.45
    r = rho ** np.abs(np.subtract.outer(np.arange(n), np.arange(n)))
    sigma = np.array([[1.0, 0.2, -0.1], [0.2, 0.8, 0.15], [-0.1, 0.15, 1.2]])
    lr = np.linalg.cholesky(r)
    ls = np.linalg.cholesky(sigma)
    truth = np.array([0.2, -0.3, 0.7])
    x = truth + lr @ rng.normal(size=(n, d)) @ ls.T

    result = fit_known_row_covariance(x, r, alpha=0.05)
    precision = np.linalg.inv(r)
    ones = np.ones(n)
    expected_k = ones @ precision @ ones
    expected_mean = ones @ precision @ x / expected_k
    residual = x - expected_mean
    expected_scatter = residual.T @ precision @ residual / (n - 1)
    expected_cutoff = d * (n - 1) / (n - d) * f.ppf(0.95, d, n - d)

    np.testing.assert_allclose(result.mean, expected_mean, rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(result.feature_scatter, expected_scatter,
                               rtol=1e-12, atol=1e-12)
    assert result.gls_information == pytest.approx(expected_k)
    assert result.quadratic_cutoff == pytest.approx(expected_cutoff)
    assert result.statistic(truth) >= 0.0


def test_profile_candidate_grid_reports_discrete_hull_only():
    rng = np.random.default_rng(442)
    x = rng.normal(size=(30, 2))
    region = fit_known_row_covariance(x, np.eye(30))
    masses = np.linspace(0.1, 1.0, 10)
    means = np.zeros((len(masses), 1, 2))
    means[:, 0, 0] = masses
    means[:, 0, 1] = 0.0
    result = profile_candidate_grid(region, masses, means)

    assert result["profile_quadratic"].shape == masses.shape
    assert result["accepted"].dtype == np.bool_
    assert result["grid_interval"].shape in {(0,), (2,)}


def test_hotelling_quadratic_interval_proves_stored_cutoff_margin_and_restores_precision():
    from mpmath import iv

    rng = np.random.default_rng(443)
    observations = rng.normal(size=(18, 3))
    region = fit_known_row_covariance(observations, np.eye(18), alpha=0.05)
    candidate = region.mean + np.array([0.01, -0.02, 0.015])
    old_dps = iv.dps
    iv.dps = 40
    candidate_interval = []
    for value in candidate:
        numerator, denominator = float(value).as_integer_ratio()
        candidate_interval.append(iv.mpf(numerator) / denominator)
    certificate = hotelling_statistic_interval(
        region, candidate_interval, precision_dps=80,
    )
    assert iv.dps == 40
    iv.dps = old_dps

    reference = region.statistic(candidate)
    assert certificate["inside_stored_cutoff"] is True
    assert certificate["quadratic_lower"] == pytest.approx(reference, abs=1e-12)
    assert certificate["quadratic_upper"] == pytest.approx(reference, abs=1e-12)
    assert certificate["cutoff_minus_quadratic_lower"] > 0.0

    far_candidate = candidate + np.array([100.0, -80.0, 50.0])
    far_intervals = []
    for value in far_candidate:
        numerator, denominator = float(value).as_integer_ratio()
        far_intervals.append(iv.mpf(numerator) / denominator)
    rejected = hotelling_statistic_interval(region, far_intervals, precision_dps=60)
    assert rejected["inside_stored_cutoff"] is False


def test_hotelling_cutoff_is_interval_certified_and_candidate_uses_exact_threshold():
    from mpmath import iv

    rng = np.random.default_rng(444)
    observations = rng.normal(size=(64, 27))
    region = fit_known_row_covariance(observations, np.eye(64), alpha=0.05)
    certificate = hotelling_cutoff_interval(region, precision_dps=80)

    assert certificate["status"] == "INTERVAL_ROOT_ENCLOSED"
    assert certificate["degrees_of_freedom"] == [27, 37]
    assert certificate["cutoff_width_upper"] < 1e-45
    assert certificate["correctly_rounded_binary64"] == region.quadratic_cutoff
    assert certificate["matches_stored_binary64_cutoff"] is True
    assert certificate["f_quantile_correctly_rounded_binary64"] is not None
    assert certificate["f_quantile_correctly_rounded_binary64"] == region.f_quantile

    candidate = []
    for value in region.mean:
        numerator, denominator = float(value).as_integer_ratio()
        candidate.append(iv.mpf(numerator) / denominator)
    accepted = hotelling_candidate_decision_interval(region, candidate)
    assert accepted["decision"] == "CERTIFIED_COMPATIBLE_WITH_EXACT_CUTOFF"
    assert accepted["exact_cutoff_minus_quadratic_lower"] > 0.0

    rejected_candidate = list(candidate)
    rejected_candidate[0] = rejected_candidate[0] + 1_000_000
    rejected = hotelling_candidate_decision_interval(region, rejected_candidate)
    assert rejected["decision"] == "CERTIFIED_REJECTED_BY_EXACT_CUTOFF"


def test_hotelling_exact_cutoff_rejects_unimplemented_even_degrees():
    region = fit_known_row_covariance(np.random.default_rng(445).normal(size=(30, 2)),
                                     np.eye(30))
    with pytest.raises(ValueError, match="odd feature and residual"):
        hotelling_cutoff_interval(region)


@pytest.mark.parametrize("alpha", [0.0, 1.0, np.nan, True])
def test_hotelling_rejects_invalid_alpha(alpha):
    with pytest.raises(ValueError):
        fit_known_row_covariance(np.arange(20, dtype=float).reshape(10, 2),
                                 np.eye(10), alpha=alpha)


def test_hotelling_rejects_wrong_rank_singular_or_regularized_inputs():
    with pytest.raises(ValueError, match="n_rows > n_features"):
        fit_known_row_covariance(np.ones((3, 3)), np.eye(3))
    with pytest.raises(ValueError, match="positive definite"):
        fit_known_row_covariance(np.random.default_rng(1).normal(size=(8, 2)),
                                 np.ones((8, 8)))
    with pytest.raises(ValueError, match="scatter"):
        fit_known_row_covariance(np.column_stack([np.arange(12), np.arange(12)]),
                                 np.eye(12))


def test_hotelling_rejects_nonreal_and_nonsymmetric_inputs():
    with pytest.raises(ValueError, match="finite real"):
        fit_known_row_covariance(np.ones((8, 2), dtype=complex) * (1 + 1j), np.eye(8))
    nonsymmetric = np.eye(8)
    nonsymmetric[0, 1] = 0.1
    with pytest.raises(ValueError, match="symmetric"):
        fit_known_row_covariance(np.random.default_rng(2).normal(size=(8, 2)),
                                 nonsymmetric)


def test_profile_grid_rejects_invalid_mass_order_and_shape():
    region = fit_known_row_covariance(np.random.default_rng(3).normal(size=(12, 2)),
                                      np.eye(12))
    means = np.zeros((2, 1, 2))
    with pytest.raises(ValueError, match="strictly increasing"):
        profile_candidate_grid(region, [0.2, 0.1], means)
    with pytest.raises(ValueError, match="candidate mean grid"):
        profile_candidate_grid(region, [0.1, 0.2], np.zeros((2, 1, 3)))


def test_d04_synthetic_zero_mass_witness_is_explicit_and_replayed():
    summary, _, _ = _profile_mass_diagnostic()
    witness = summary["zero_mass_feasible_witness"]

    assert witness["ground_mass"] == 0.0
    assert witness["inside_ellipsoid"] is True
    assert witness["quadratic_form"] == pytest.approx(
        summary["zero_mass_feasible_grid_witness_q"], rel=1e-12, abs=1e-10,
    )
    assert witness["quadratic_form"] < witness["quadratic_cutoff"]
    assert len(witness["linear_amplitudes"]) == 8
    assert np.isfinite(witness["linear_amplitudes"]).all()
    assert witness["interval_q_certificate"]["inside_stored_cutoff"] is True
    assert witness["interval_q_certificate"]["quadratic_width_upper"] < 1e-30
    assert witness["interval_q_certificate"]["cutoff_minus_quadratic_lower"] > 50.0
    assert witness["interval_q_certificate"]["exact_cutoff_minus_q_lower"] > 50.0
    assert "relative to the exact Hotelling cutoff" in summary["lower_mass_projection_from_witness"]
    assert "matrix-normal assumptions are not certified" in witness["arithmetic_scope"]
