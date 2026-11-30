"""Finite-sample Hotelling region for a matrix-normal mean with known row R.

This helper is deliberately conditional: it is exact only when the complete
row-covariance matrix R is known in advance, the feature rows are matrix-normal
with a common positive-definite feature covariance, and no data-selected rank
or covariance regularization is used. It does not certify those assumptions
for any physical E-chain.
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from math import comb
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

    f_quantile = float(f_distribution.isf(alpha, n_features, n_rows - n_features))
    cutoff = (n_features * (n_rows - 1) / (n_rows - n_features)) * f_quantile
    if not np.isfinite(cutoff):
        raise ValueError("Hotelling-F cutoff is non-finite")
    region = HotellingRegion(
        mean=mean, feature_scatter=scatter, row_precision=np.linalg.inv(r),
        n_rows=n_rows, n_features=n_features, gls_information=information,
        alpha=alpha, f_quantile=f_quantile, quadratic_cutoff=float(cutoff),
    )
    residual_degrees = n_rows - n_features
    if n_features % 2 == 1 and residual_degrees % 2 == 1:
        cutoff_certificate = hotelling_cutoff_interval(region)
        certified_cutoff = cutoff_certificate["correctly_rounded_binary64"]
        certified_f_quantile = cutoff_certificate["f_quantile_correctly_rounded_binary64"]
        if certified_cutoff is None or certified_f_quantile is None:
            raise ArithmeticError("interval F quantile did not determine a unique binary64 cutoff")
        region = HotellingRegion(
            mean=region.mean, feature_scatter=region.feature_scatter,
            row_precision=region.row_precision, n_rows=region.n_rows,
            n_features=region.n_features, gls_information=region.gls_information,
            alpha=region.alpha, f_quantile=float(certified_f_quantile),
            quadratic_cutoff=float(certified_cutoff),
        )
    return region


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
            "quadratic_lower": _lower_binary64_bound(quadratic.a, interval_context),
            "quadratic_upper": _upper_binary64_bound(quadratic.b, interval_context),
            "quadratic_width_upper": _upper_binary64_bound(
                quadratic.b - quadratic.a, interval_context,
            ),
            "stored_cutoff_interval": str(cutoff),
            "stored_cutoff": float(region.quadratic_cutoff),
            "cutoff_minus_quadratic_interval": str(margin),
            "cutoff_minus_quadratic_lower": _lower_binary64_bound(
                margin.a, interval_context,
            ),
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


def _exact_binary64(value: float, interval_context: Any) -> Any:
    numeric = float(value)
    if not np.isfinite(numeric):
        raise ValueError("stored Hotelling region contains a non-finite value")
    numerator, denominator = numeric.as_integer_ratio()
    return interval_context.mpf(numerator) / denominator


def _lower_binary64_bound(value: Any, interval_context: Any) -> float:
    nearest = float(value)
    exact = _exact_binary64(nearest, interval_context)
    if exact.a > value.b:
        return float(np.nextafter(nearest, -np.inf))
    return nearest


def _upper_binary64_bound(value: Any, interval_context: Any) -> float:
    nearest = float(value)
    exact = _exact_binary64(nearest, interval_context)
    if exact.b < value.a:
        return float(np.nextafter(nearest, np.inf))
    return nearest


def _correctly_rounded_binary64(lower: Any, upper: Any,
                                interval_context: Any) -> float | None:
    approximate = float((lower + upper) / 2)
    candidates = {
        approximate,
        float(np.nextafter(approximate, -np.inf)),
        float(np.nextafter(approximate, np.inf)),
    }
    for candidate in candidates:
        previous = float(np.nextafter(candidate, -np.inf))
        following = float(np.nextafter(candidate, np.inf))
        lower_boundary = (
            Fraction.from_float(previous) + Fraction.from_float(candidate)
        ) / 2
        upper_boundary = (
            Fraction.from_float(candidate) + Fraction.from_float(following)
        ) / 2
        # Midpoints between adjacent binary64 numbers are dyadic and are
        # represented exactly by these interval-context rational quotients.
        lower_edge = interval_context.mpf(lower_boundary.numerator) / lower_boundary.denominator
        upper_edge = interval_context.mpf(upper_boundary.numerator) / upper_boundary.denominator
        if lower > lower_edge.b and upper < upper_edge.a:
            return candidate
    return None


def _hotelling_quadratic_interval(
    region: HotellingRegion, candidates: np.ndarray, interval_context: Any,
) -> Any:
    scatter = interval_context.matrix([
        [_exact_binary64(region.feature_scatter[row, col], interval_context)
         for col in range(region.n_features)]
        for row in range(region.n_features)
    ])
    precision = scatter ** -1
    delta = interval_context.matrix([
        _exact_binary64(region.mean[index], interval_context) - candidates[index]
        for index in range(region.n_features)
    ])
    return (_exact_binary64(region.gls_information, interval_context)
            * (delta.T * precision * delta)[0])


@lru_cache(maxsize=32)
def _half_integer_beta_fourier_coefficients(
    first_half_power: int, second_half_power: int,
) -> tuple[Fraction, ...]:
    """Exact Fourier coefficients of sin(x)^(2m) cos(x)^(2n)."""
    def even_cosine_power_coefficients(half_power: int) -> dict[int, Fraction]:
        coefficients = {
            0: Fraction(comb(2 * half_power, half_power), 2 ** (2 * half_power)),
        }
        for harmonic in range(1, half_power + 1):
            coefficients[harmonic] = Fraction(
                comb(2 * half_power, half_power - harmonic),
                2 ** (2 * half_power - 1),
            )
        return coefficients

    sine = {
        harmonic: coefficient * (-1) ** harmonic
        for harmonic, coefficient in even_cosine_power_coefficients(
            first_half_power
        ).items()
    }
    cosine = even_cosine_power_coefficients(second_half_power)
    product: dict[int, Fraction] = {}
    for left_harmonic, left_coefficient in sine.items():
        for right_harmonic, right_coefficient in cosine.items():
            contribution = left_coefficient * right_coefficient / 2
            sum_harmonic = left_harmonic + right_harmonic
            difference_harmonic = abs(left_harmonic - right_harmonic)
            product[sum_harmonic] = product.get(sum_harmonic, Fraction()) + contribution
            product[difference_harmonic] = (
                product.get(difference_harmonic, Fraction()) + contribution
            )
    return tuple(product.get(harmonic, Fraction())
                 for harmonic in range(first_half_power + second_half_power + 1))


def _regularized_beta_half_integer_interval(
    x: Fraction, *, d: int, nu: int, interval_context: Any,
) -> Any:
    """Enclose I_x(d/2,nu/2) using a finite trigonometric polynomial.

    For odd d and nu, x=sin(theta)^2 turns the beta integrand into
    2 sin(theta)^(d-1) cos(theta)^(nu-1). Both powers are even, so the
    integrand has an exact finite Fourier expansion with rational
    coefficients. Interval atan2, square root, sine and pi enclose its
    normalized integral.
    """
    if not 0 < x < 1:
        raise ValueError("beta CDF input must lie strictly between zero and one")
    x_interval = interval_context.mpf(x.numerator) / x.denominator
    theta = interval_context.atan2(
        interval_context.sqrt(x_interval),
        interval_context.sqrt(1 - x_interval),
    )
    coefficients = _half_integer_beta_fourier_coefficients(
        (d - 1) // 2, (nu - 1) // 2,
    )

    def interval_fraction(value: Fraction) -> Any:
        return interval_context.mpf(value.numerator) / value.denominator

    zero_coefficient = interval_fraction(coefficients[0])
    incomplete = 2 * zero_coefficient * theta
    for harmonic, coefficient in enumerate(coefficients[1:], start=1):
        if coefficient:
            incomplete += (
                interval_fraction(coefficient)
                * interval_context.sin(2 * harmonic * theta) / harmonic
            )
    return incomplete / (interval_context.pi * zero_coefficient)


@lru_cache(maxsize=32)
def _hotelling_quantile_x_bracket(
    d: int, nu: int, alpha_binary64: float, precision_dps: int,
    max_bisections: int,
) -> tuple[Fraction, Fraction, int]:
    from mpmath.ctx_iv import MPIntervalContext

    ctx = MPIntervalContext()
    ctx.dps = precision_dps
    alpha = _exact_binary64(alpha_binary64, ctx)
    target_cdf = 1 - alpha
    lo, hi = Fraction(0), Fraction(1)
    iterations = 0
    for iterations in range(1, max_bisections + 1):
        midpoint = (lo + hi) / 2
        cdf = _regularized_beta_half_integer_interval(
            midpoint, d=d, nu=nu, interval_context=ctx,
        )
        if cdf.b < target_cdf.a:
            lo = midpoint
        elif cdf.a > target_cdf.b:
            hi = midpoint
        else:
            break
    return lo, hi, iterations


def _hotelling_cutoff_interval(
    region: HotellingRegion, *, precision_dps: int, max_bisections: int,
) -> tuple[dict[str, Any], Any, Any, Any]:
    from mpmath.ctx_iv import MPIntervalContext

    if not isinstance(region, HotellingRegion):
        raise TypeError("region must be a HotellingRegion")
    if (isinstance(precision_dps, bool) or not isinstance(precision_dps, int)
            or precision_dps < 50):
        raise ValueError("precision_dps must be an integer of at least 50")
    if (isinstance(max_bisections, bool) or not isinstance(max_bisections, int)
            or max_bisections < 32):
        raise ValueError("max_bisections must be an integer of at least 32")
    d, n = region.n_features, region.n_rows
    nu = n - d
    if d < 1 or nu < 1 or d % 2 != 1 or nu % 2 != 1:
        raise ValueError(
            "certified cutoff currently requires odd feature and residual degrees of freedom"
        )
    if not np.isfinite(region.alpha) or not 0.0 < region.alpha < 1.0:
        raise ValueError("stored Hotelling alpha must be finite and in (0, 1)")

    ctx = MPIntervalContext()
    ctx.dps = precision_dps
    lo, hi, iterations = _hotelling_quantile_x_bracket(
        d, nu, float(region.alpha), precision_dps, max_bisections,
    )

    lo_i = ctx.mpf(lo.numerator) / lo.denominator
    hi_i = ctx.mpf(hi.numerator) / hi.denominator
    f_lower_interval = nu * lo_i / (d * (1 - lo_i))
    f_upper_interval = nu * hi_i / (d * (1 - hi_i))
    cutoff_lower_interval = (n - 1) * lo_i / (1 - lo_i)
    cutoff_upper_interval = (n - 1) * hi_i / (1 - hi_i)
    cutoff_lower = cutoff_lower_interval.a
    cutoff_upper = cutoff_upper_interval.b
    f_lower, f_upper = f_lower_interval.a, f_upper_interval.b
    lower_float = _lower_binary64_bound(cutoff_lower, ctx)
    upper_float = _upper_binary64_bound(cutoff_upper, ctx)
    rounded = _correctly_rounded_binary64(cutoff_lower, cutoff_upper, ctx)
    f_rounded = _correctly_rounded_binary64(f_lower, f_upper, ctx)
    result = {
        "status": "INTERVAL_ROOT_ENCLOSED",
        "degrees_of_freedom": [d, nu],
        "alpha_exact_binary64": repr(float(region.alpha)),
        "quantile_probability": "1-alpha, with alpha interpreted as its exact binary64 value",
        "quantile_x_interval": f"[{lo_i}, {hi_i}]",
        "f_quantile_interval": f"[{f_lower}, {f_upper}]",
        "f_quantile_correctly_rounded_binary64": f_rounded,
        "cutoff_interval": f"[{cutoff_lower}, {cutoff_upper}]",
        "cutoff_lower": lower_float,
        "cutoff_upper": upper_float,
        "cutoff_width_upper": _upper_binary64_bound(cutoff_upper - cutoff_lower, ctx),
        "correctly_rounded_binary64": rounded,
        "matches_stored_binary64_cutoff": (
            rounded == float(region.quadratic_cutoff) if rounded is not None else None
        ),
        "stored_binary64_cutoff": float(region.quadratic_cutoff),
        "bisections": iterations,
        "precision_dps": precision_dps,
        "method": (
            "exact-rational finite Fourier expansion of I_x(d/2,nu/2) for odd d,nu; "
            "monotone interval bisection in x; cutoff=(n-1)*x/(1-x)"
        ),
        "scope": (
            "rounding enclosure of the mathematical Hotelling-F cutoff for stored alpha; "
            "does not validate matrix-normal assumptions or physical reference data"
        ),
    }
    return result, ctx, cutoff_lower_interval, cutoff_upper_interval


def hotelling_cutoff_interval(
    region: HotellingRegion, *, precision_dps: int = 80,
    max_bisections: int = 180,
) -> dict[str, Any]:
    """Enclose the exact F-based Hotelling cutoff for odd (d,n-d).

    The F-to-beta identity is x=dF/(dF+n-d); the Hotelling threshold then
    simplifies to (n-1)x/(1-x). The exact stored binary64 alpha is used.
    """
    result, _, _, _ = _hotelling_cutoff_interval(
        region, precision_dps=precision_dps, max_bisections=max_bisections,
    )
    return result


def hotelling_candidate_decision_interval(
    region: HotellingRegion, candidate_mean_interval: object, *,
    precision_dps: int = 80, max_bisections: int = 180,
) -> dict[str, Any]:
    """Classify a candidate against interval enclosures of Q and the cutoff."""
    from mpmath.ctx_iv import MPIntervalContext

    q_report = hotelling_statistic_interval(
        region, candidate_mean_interval, precision_dps=precision_dps,
    )
    candidates = np.asarray(candidate_mean_interval, dtype=object)
    ctx = MPIntervalContext()
    ctx.dps = precision_dps
    quadratic = _hotelling_quadratic_interval(region, candidates, ctx)
    cutoff_report, _, cutoff_lower, cutoff_upper = _hotelling_cutoff_interval(
        region, precision_dps=precision_dps, max_bisections=max_bisections,
    )
    if quadratic.b <= cutoff_lower.a:
        decision = "CERTIFIED_COMPATIBLE_WITH_EXACT_CUTOFF"
    elif quadratic.a > cutoff_upper.b:
        decision = "CERTIFIED_REJECTED_BY_EXACT_CUTOFF"
    else:
        decision = "UNRESOLVED_Q_CUTOFF_INTERVALS_OVERLAP"
    exact_margin = cutoff_lower - quadratic
    return {
        "decision": decision,
        "quadratic_interval": q_report["quadratic_interval"],
        "quadratic_lower": q_report["quadratic_lower"],
        "quadratic_upper": q_report["quadratic_upper"],
        "cutoff": cutoff_report,
        "exact_cutoff_minus_quadratic_interval": str(exact_margin),
        "exact_cutoff_minus_quadratic_lower": _lower_binary64_bound(
            exact_margin.a, ctx,
        ),
        "rule": (
            "compatible iff Q_upper <= cutoff_lower; rejected iff Q_lower > cutoff_upper; "
            "otherwise unresolved"
        ),
    }
