"""Finite-sample Hotelling region for a matrix-normal mean with known row R.

This helper is deliberately conditional: it is exact only when the complete
row-covariance matrix R is known in advance, the feature rows are matrix-normal
with a common positive-definite feature covariance, and no data-selected rank
or covariance regularization is used. It does not certify those assumptions
for any physical E-chain.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
from scipy.stats import f as f_distribution


@dataclass(frozen=True)
class HotellingRegion:
    """Observed GLS center and exact conditional ellipsoid threshold."""

    mean: np.ndarray
    feature_scatter: np.ndarray
    row_precision: np.ndarray
    n_rows: int
    n_features: int
    gls_information: float
    alpha: float
    f_quantile: float
    quadratic_cutoff: float

    def statistic(self, candidate_mean: object) -> float:
        candidate = np.asarray(candidate_mean)
        if (candidate.shape != (self.n_features,) or candidate.dtype.kind not in "fiu"
                or not np.all(np.isfinite(candidate))):
            raise ValueError("candidate mean must be a finite real feature vector")
        delta = self.mean - candidate.astype(float, copy=False)
        value = self.gls_information * float(
            delta @ np.linalg.solve(self.feature_scatter, delta)
        )
        if not np.isfinite(value) or value < -1e-10:
            raise ValueError("Hotelling quadratic form is invalid")
        return max(0.0, value)


def fit_known_row_covariance(
    observations: object, row_covariance: object, *, alpha: float = 0.05,
) -> HotellingRegion:
    """Build the exact matrix-normal GLS mean ellipsoid without regularization.

    ``observations`` has shape ``(n, d)`` and row covariance R is known and
    positive definite. Requires n>d so the feature scatter is nonsingular.
    The cutoff is ``d (n-1)/(n-d) * F_{d,n-d}(1-alpha)`` for
    ``k (mu_hat-mu)' S^-1 (mu_hat-mu)``.
    """
    x = np.asarray(observations)
    r = np.asarray(row_covariance)
    if (x.ndim != 2 or x.dtype.kind not in "fiu" or x.dtype.kind == "b"
            or not np.all(np.isfinite(x))):
        raise ValueError("observations must be a finite real n-by-d matrix")
    if (r.shape != (x.shape[0], x.shape[0]) or r.dtype.kind not in "fiu"
            or not np.all(np.isfinite(r))):
        raise ValueError("known row covariance must be a finite real n-by-n matrix")
    if isinstance(alpha, (bool, np.bool_)) or not np.isscalar(alpha):
        raise ValueError("alpha must be a scalar in (0, 1)")
    alpha = float(alpha)
    if not np.isfinite(alpha) or not 0.0 < alpha < 1.0:
        raise ValueError("alpha must be a scalar in (0, 1)")

    x = x.astype(np.float64, copy=False)
    r = r.astype(np.float64, copy=False)
    if not np.all(np.isfinite(x)) or not np.all(np.isfinite(r)):
        raise ValueError("float64 conversion of observations or R became non-finite")
    n_rows, n_features = x.shape
    if n_features < 1 or n_rows <= n_features:
        raise ValueError("Hotelling region requires n_rows > n_features >= 1")
    if not np.allclose(r, r.T, rtol=1e-12, atol=1e-12):
        raise ValueError("known row covariance must be symmetric")
    r = 0.5 * (r + r.T)
    try:
        np.linalg.cholesky(r)
    except np.linalg.LinAlgError as exc:
        raise ValueError("known row covariance must be positive definite") from exc

    ones = np.ones(n_rows, dtype=np.float64)
    precision_one = np.linalg.solve(r, ones)
    precision_x = np.linalg.solve(r, x)
    information = float(ones @ precision_one)
    if not np.isfinite(information) or information <= 0.0:
        raise ValueError("known row covariance gives invalid GLS information")
    mean = (ones @ precision_x) / information
    residual = x - mean[None, :]
    precision_residual = np.linalg.solve(r, residual)
    scatter = residual.T @ precision_residual / (n_rows - 1)
    scatter = 0.5 * (scatter + scatter.T)
    try:
        np.linalg.cholesky(scatter)
    except np.linalg.LinAlgError as exc:
        raise ValueError("unregularized feature scatter must be positive definite") from exc

    f_quantile = float(f_distribution.ppf(1.0 - alpha, n_features,
                                         n_rows - n_features))
    cutoff = (n_features * (n_rows - 1) / (n_rows - n_features)) * f_quantile
    if not np.isfinite(cutoff):
        raise ValueError("Hotelling-F cutoff is non-finite")
    return HotellingRegion(
        mean=mean, feature_scatter=scatter, row_precision=np.linalg.inv(r),
        n_rows=n_rows, n_features=n_features, gls_information=information,
        alpha=alpha, f_quantile=f_quantile, quadratic_cutoff=float(cutoff),
    )


def profile_candidate_grid(
    region: HotellingRegion, masses: object, candidate_means: object,
) -> dict[str, np.ndarray]:
    """Profile a finite mass/nuisance grid through the Hotelling ellipsoid.

    ``candidate_means`` has shape ``(n_mass, n_nuisance, d)``. A returned
    accepted interval is only the hull of accepted grid points; it is not a
    continuous-domain global certificate.
    """
    mass_grid = np.asarray(masses)
    candidates = np.asarray(candidate_means)
    if (mass_grid.ndim != 1 or mass_grid.dtype.kind not in "fiu"
            or not np.all(np.isfinite(mass_grid)) or len(mass_grid) < 1
            or np.any(np.diff(mass_grid) <= 0.0)):
        raise ValueError("mass grid must be finite, strictly increasing, and non-empty")
    if (candidates.ndim != 3 or candidates.shape[0] != len(mass_grid)
            or candidates.shape[1] < 1 or candidates.shape[2] != region.n_features
            or candidates.dtype.kind not in "fiu" or not np.all(np.isfinite(candidates))):
        raise ValueError("candidate mean grid must have shape (n_mass, n_nuisance, d)")
    precision = np.linalg.inv(region.feature_scatter)
    delta = region.mean[None, None, :] - candidates.astype(np.float64, copy=False)
    values = region.gls_information * np.einsum(
        "mni,ij,mnj->mn", delta, precision, delta, optimize=True,
    )
    profile = np.min(values, axis=1)
    accepted = profile <= region.quadratic_cutoff
    return {
        "mass_grid": mass_grid.astype(np.float64, copy=False),
        "profile_quadratic": profile,
        "accepted": accepted,
        "grid_interval": (np.array([mass_grid[accepted][0], mass_grid[accepted][-1]],
                                    dtype=np.float64)
                          if np.any(accepted) else np.empty(0, dtype=np.float64)),
    }


def hotelling_statistic_interval(
    region: HotellingRegion,
    candidate_mean_interval: object,
    *,
    precision_dps: int = 80,
) -> dict[str, Any]:
    """Enclose one candidate's Hotelling quadratic form with interval arithmetic.

    Stored binary64 entries in ``region`` are interpreted as exact dyadic
    rationals. ``candidate_mean_interval`` must be a length-d vector of mpmath
    ``iv`` intervals that encloses the model mean. This encloses the arithmetic
    for ``K (y-mu)' S^-1 (y-mu)`` and its margin to the *stored binary64 cutoff*;
    it does not certify the cutoff's F-quantile rounding or the statistical
    assumptions behind the region.
    """
    from mpmath.ctx_iv import MPIntervalContext

    if not isinstance(region, HotellingRegion):
        raise TypeError("region must be a HotellingRegion")
    if (isinstance(precision_dps, bool) or not isinstance(precision_dps, int)
            or precision_dps < 30):
        raise ValueError("precision_dps must be an integer of at least 30")
    candidates = np.asarray(candidate_mean_interval, dtype=object)
    if candidates.shape != (region.n_features,):
        raise ValueError("candidate_mean_interval must be a length-d interval vector")
    for index, value in enumerate(candidates):
        if not hasattr(value, "a") or not hasattr(value, "b"):
            raise ValueError(f"candidate mean component {index} must be an mpmath interval")
        try:
            lower, upper = float(value.a), float(value.b)
        except (OverflowError, TypeError, ValueError) as exc:
            raise ValueError(f"candidate mean component {index} must be finite") from exc
        if not np.isfinite(lower) or not np.isfinite(upper) or lower > upper:
            raise ValueError(f"candidate mean component {index} must be finite and ordered")

    interval_context = MPIntervalContext()
    interval_context.dps = precision_dps

    def exact_binary64(value: float):
        numeric = float(value)
        if not np.isfinite(numeric):
            raise ValueError("stored Hotelling region contains a non-finite value")
        numerator, denominator = numeric.as_integer_ratio()
        return interval_context.mpf(numerator) / denominator

    try:
        scatter = interval_context.matrix([
            [exact_binary64(region.feature_scatter[row, col])
             for col in range(region.n_features)]
            for row in range(region.n_features)
        ])
        precision = scatter ** -1
        delta = interval_context.matrix([
            exact_binary64(region.mean[index]) - candidates[index]
            for index in range(region.n_features)
        ])
        quadratic = exact_binary64(region.gls_information) * (delta.T * precision * delta)[0]
        cutoff = exact_binary64(region.quadratic_cutoff)
        margin = cutoff - quadratic
        try:
            below_cutoff = bool(margin.a >= 0)
        except (TypeError, ValueError):
            below_cutoff = False
        result = {
            "status": ("INTERVAL_Q_BELOW_STORED_CUTOFF" if below_cutoff
                       else "INTERVAL_Q_NOT_PROVEN_BELOW_STORED_CUTOFF"),
            "quadratic_interval": str(quadratic),
            "quadratic_lower": float(quadratic.a),
            "quadratic_upper": float(quadratic.b),
            "quadratic_width_upper": float(quadratic.b - quadratic.a),
            "stored_cutoff_interval": str(cutoff),
            "stored_cutoff": float(region.quadratic_cutoff),
            "cutoff_minus_quadratic_interval": str(margin),
            "cutoff_minus_quadratic_lower": float(margin.a),
            "inside_stored_cutoff": below_cutoff,
            "precision_dps": precision_dps,
            "input_interpretation": "region binary64 values are exact dyadic rationals; candidate mean is interval-valued",
            "scope": "Q arithmetic and comparison with stored binary64 cutoff only; no F-quantile or model-assumption certificate",
        }
    except (ArithmeticError, ValueError, ZeroDivisionError) as exc:
        raise ValueError("could not enclose the Hotelling quadratic form") from exc
    if not np.isfinite(result["quadratic_lower"]) or not np.isfinite(result["quadratic_upper"]):
        raise ValueError("Hotelling quadratic interval is non-finite")
    if result["quadratic_lower"] > result["quadratic_upper"]:
        raise ValueError("Hotelling quadratic interval endpoints are reversed")
    return result
