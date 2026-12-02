"""Finite-state Markov calibration for the separate bounded-risk estimand.

For a stationary two-state chain X_t in {-1,+1}, the mean theta is the
bounded paired-risk contrast E[L_local-L_candidate]. The second eigenvalue
rho is assumed known and in [0,1). Inverting equal-tail exact-law tests gives
conservative intervals under this model. This is a method-study helper; it
does not calibrate the existing unbounded v1 risk or authenticate a physical
dependence receipt.
"""
from __future__ import annotations

from functools import lru_cache
from typing import Any

import numpy as np
from scipy.optimize import brentq


def _parameters(n: object, theta: object, rho: object) -> tuple[int, float, float]:
    if isinstance(n, (bool, np.bool_)) or not isinstance(n, (int, np.integer)) or int(n) < 2:
        raise ValueError("n must be an integer >= 2")
    if isinstance(theta, (bool, np.bool_)) or not isinstance(theta, (int, float, np.number)):
        raise ValueError("theta must be a finite real number in [-1, 1]")
    if isinstance(rho, (bool, np.bool_)) or not isinstance(rho, (int, float, np.number)):
        raise ValueError("rho must be a finite real number in [0, 1)")
    theta_value, rho_value = float(theta), float(rho)
    if not np.isfinite(theta_value) or not -1.0 <= theta_value <= 1.0:
        raise ValueError("theta must be a finite real number in [-1, 1]")
    if not np.isfinite(rho_value) or not 0.0 <= rho_value < 1.0:
        raise ValueError("rho must be a finite real number in [0, 1)")
    return int(n), theta_value, rho_value


def markov_positive_count_distribution(n: int, theta: float, rho: float) -> np.ndarray:
    """Return P(K=k), K=# {t: X_t=+1}, for the stated stationary chain.

    The transitions are
      P(- -> +)=(1-rho)(1+theta)/2,
      P(+ -> -)=(1-rho)(1-theta)/2.
    Thus the stationary mean is theta and the nontrivial eigenvalue is rho.
    The dynamic program evaluates the exact finite-state law in float64.
    """
    n_value, mean, persistence = _parameters(n, theta, rho)
    p_plus = (1.0 + mean) / 2.0
    minus_to_plus = (1.0 - persistence) * p_plus
    plus_to_minus = (1.0 - persistence) * (1.0 - p_plus)
    # Axis 0 is the number of + states observed so far; state axis is [-1,+1].
    joint = np.zeros((n_value + 1, 2), dtype=np.float64)
    joint[0, 0] = 1.0 - p_plus
    joint[1, 1] = p_plus
    active = 1
    for _ in range(1, n_value):
        nxt = np.zeros_like(joint)
        nxt[: active + 1, 0] += joint[: active + 1, 0] * (1.0 - minus_to_plus)
        nxt[1 : active + 2, 1] += joint[: active + 1, 0] * minus_to_plus
        nxt[: active + 1, 0] += joint[: active + 1, 1] * plus_to_minus
        nxt[1 : active + 2, 1] += joint[: active + 1, 1] * (1.0 - plus_to_minus)
        joint = nxt
        active += 1
    distribution = joint.sum(axis=1)
    total = float(distribution.sum())
    if not np.isfinite(total) or abs(total - 1.0) > 2e-12:
        raise FloatingPointError("Markov count distribution failed normalization")
    return distribution / total


def markov_mean_interval(
    positive_count: int,
    n: int,
    rho: float,
    *,
    alpha: float,
) -> tuple[float, float]:
    """Invert inclusive equal-tail tests for theta under known persistence.

    For an observation K=k, the lower endpoint solves P_theta(K>=k)=alpha/2;
    the upper endpoint solves P_theta(K<=k)=alpha/2. Boundary endpoints are
    clipped to [-1,1]. Monotonicity follows from the ordered two-state
    transition kernel for rho>=0. Floating point evaluation is not outward
    rounded, so returned endpoints are diagnostic numerical values.
    """
    n_value, _, persistence = _parameters(n, 0.0, rho)
    if isinstance(positive_count, (bool, np.bool_)) or not isinstance(
        positive_count, (int, np.integer)
    ) or not 0 <= int(positive_count) <= n_value:
        raise ValueError("positive_count must be an integer in [0, n]")
    if isinstance(alpha, (bool, np.bool_)) or not isinstance(alpha, (int, float, np.number)):
        raise ValueError("alpha must be a finite probability in (0, 1)")
    alpha_value = float(alpha)
    if not np.isfinite(alpha_value) or not 0.0 < alpha_value < 1.0:
        raise ValueError("alpha must be a finite probability in (0, 1)")
    k = int(positive_count)
    target = alpha_value / 2.0

    def tails(theta: float) -> tuple[float, float]:
        dist = markov_positive_count_distribution(n_value, theta, persistence)
        lower = float(dist[: k + 1].sum())
        upper = float(dist[k:].sum())
        return lower, upper

    _, upper_at_left = tails(-1.0)
    lower_at_right, _ = tails(1.0)
    if upper_at_left >= target:
        lower_endpoint = -1.0
    else:
        lower_endpoint = float(brentq(
            lambda theta: tails(theta)[1] - target, -1.0, 1.0,
            xtol=2e-12, rtol=1e-14, maxiter=160,
        ))
    if lower_at_right >= target:
        upper_endpoint = 1.0
    else:
        upper_endpoint = float(brentq(
            lambda theta: tails(theta)[0] - target, -1.0, 1.0,
            xtol=2e-12, rtol=1e-14, maxiter=160,
        ))
    if lower_endpoint > upper_endpoint + 1e-10:
        raise FloatingPointError("inverted Markov confidence set is empty")
    return lower_endpoint, upper_endpoint


@lru_cache(maxsize=64)
def _interval_table(n: int, rho: float, alpha: float) -> tuple[tuple[float, float], ...]:
    return tuple(
        markov_mean_interval(k, n, rho, alpha=alpha) for k in range(n + 1)
    )


def _validated_rho_family(rho_family: object) -> tuple[float, ...]:
    if isinstance(rho_family, (str, bytes)):
        raise ValueError("rho_family must be a nonempty finite sequence")
    try:
        raw = tuple(rho_family)  # type: ignore[arg-type]
    except TypeError as exc:
        raise ValueError("rho_family must be a nonempty finite sequence") from exc
    if not raw:
        raise ValueError("rho_family must be a nonempty finite sequence")
    values = []
    for value in raw:
        _, _, rho_value = _parameters(2, 0.0, value)
        values.append(rho_value)
    if len(set(values)) != len(values):
        raise ValueError("rho_family values must be unique")
    return tuple(sorted(values))


@lru_cache(maxsize=32)
def _rho_family_interval_table(
    n: int, rho_family: tuple[float, ...], alpha: float,
) -> tuple[tuple[float, float], ...]:
    tables = [_interval_table(n, rho, alpha) for rho in rho_family]
    return tuple(
        (min(table[k][0] for table in tables), max(table[k][1] for table in tables))
        for k in range(n + 1)
    )


def markov_mean_interval_over_rho_family(
    positive_count: int,
    n: int,
    rho_family: object,
    *,
    alpha: float,
) -> tuple[float, float]:
    """Return the hull of exact-law intervals over a frozen finite rho family.

    If the true persistence belongs to ``rho_family``, the hull contains the
    interval constructed with that true rho for every observed count. Its
    coverage is therefore at least the known-rho procedure's coverage without
    dividing alpha by the number of rho values. This is not a guarantee for a
    continuous interval or a true rho outside the declared finite family.
    """
    n_value, _, _ = _parameters(n, 0.0, 0.0)
    if isinstance(positive_count, (bool, np.bool_)) or not isinstance(
        positive_count, (int, np.integer)
    ) or not 0 <= int(positive_count) <= n_value:
        raise ValueError("positive_count must be an integer in [0, n]")
    rhos = _validated_rho_family(rho_family)
    if isinstance(alpha, (bool, np.bool_)) or not isinstance(alpha, (int, float, np.number)):
        raise ValueError("alpha must be a finite probability in (0, 1)")
    alpha_value = float(alpha)
    if not np.isfinite(alpha_value) or not 0.0 < alpha_value < 1.0:
        raise ValueError("alpha must be a finite probability in (0, 1)")
    return _rho_family_interval_table(n_value, rhos, alpha_value)[int(positive_count)]


def markov_mean_interval_over_continuous_rho_tv_grid(
    positive_count: int,
    n: int,
    rho_lower: float,
    rho_upper: float,
    *,
    alpha: float,
    target_tv_fraction: float = 0.5,
    theta_abs_bound: float = 1.0,
    max_rho_knots: int = 512,
) -> dict[str, Any]:
    """Invert a TV-adjusted grid hull for a continuous persistence interval.

    For fixed ``theta``, each transition row changes by at most
    ``c*|rho-rho0|`` in total variation, where
    ``c=(1+|theta|)/2``. The common stationary initial law is unchanged, so a
    sequential maximal coupling gives path TV at most
    ``1-(1-c*h)**(n-1)`` when every true rho is within ``h`` of a grid knot.
    At every knot, construct the usual exact-law interval using
    ``alpha_grid=alpha-TV``; the hull then has noncoverage at most alpha for
    every rho in the covered continuous interval.

    This helper uses float64 endpoint inversion without outward rounding, so
    the theorem is conditional theory and not a certified production reader.
    If the required mesh exceeds ``max_rho_knots`` or leaves no alpha for the
    grid tests, it returns the full theta range with an explicit abstention.
    """
    n_value, _, _ = _parameters(n, 0.0, rho_lower)
    lo, hi = float(rho_lower), float(rho_upper)
    if not np.isfinite(lo) or not np.isfinite(hi) or not 0.0 <= lo < hi < 1.0:
        raise ValueError("rho interval must satisfy 0 <= lower < upper < 1")
    if isinstance(positive_count, (bool, np.bool_)) or not isinstance(
        positive_count, (int, np.integer)
    ) or not 0 <= int(positive_count) <= n_value:
        raise ValueError("positive_count must be an integer in [0, n]")
    if isinstance(alpha, (bool, np.bool_)) or not isinstance(alpha, (int, float, np.number)):
        raise ValueError("alpha must be a finite probability in (0, 1)")
    alpha_value = float(alpha)
    if not np.isfinite(alpha_value) or not 0.0 < alpha_value < 1.0:
        raise ValueError("alpha must be a finite probability in (0, 1)")
    if isinstance(target_tv_fraction, (bool, np.bool_)) or not isinstance(
        target_tv_fraction, (int, float, np.number)
    ):
        raise ValueError("target_tv_fraction must be a finite value in (0, 1)")
    tv_fraction = float(target_tv_fraction)
    if not np.isfinite(tv_fraction) or not 0.0 < tv_fraction < 1.0:
        raise ValueError("target_tv_fraction must be a finite value in (0, 1)")
    if isinstance(theta_abs_bound, (bool, np.bool_)) or not isinstance(
        theta_abs_bound, (int, float, np.number)
    ):
        raise ValueError("theta_abs_bound must be a finite value in [0, 1]")
    theta_bound = float(theta_abs_bound)
    if not np.isfinite(theta_bound) or not 0.0 <= theta_bound <= 1.0:
        raise ValueError("theta_abs_bound must be a finite value in [0, 1]")
    if isinstance(max_rho_knots, (bool, np.bool_)) or not isinstance(
        max_rho_knots, (int, np.integer)
    ) or int(max_rho_knots) < 2:
        raise ValueError("max_rho_knots must be an integer >= 2")
    if theta_bound < -1.0 or theta_bound > 1.0:
        raise ValueError("theta_abs_bound must lie in [0,1]")

    row_tv_slope = (1.0 + theta_bound) / 2.0
    target_tv = alpha_value * tv_fraction
    radius = (1.0 - (1.0 - target_tv) ** (1.0 / (n_value - 1))) / row_tv_slope
    required_knots = int(np.ceil((hi - lo) / (2.0 * radius))) + 1
    if required_knots > int(max_rho_knots):
        return {
            "interval": [-1.0, 1.0],
            "status": "ABSTAIN_GRID_BUDGET",
            "rho_interval": [lo, hi],
            "required_rho_knots": required_knots,
            "max_rho_knots": int(max_rho_knots),
            "tv_bound": None,
            "alpha_grid": None,
            "theoretical_coverage_lower_bound": None,
            "numerical_status": "NO_ENDPOINTS_COMPUTED",
        }
    grid = np.linspace(lo, hi, required_knots, dtype=np.float64)
    max_gap = float(np.max(np.diff(grid)))
    actual_radius = max_gap / 2.0
    tv_bound = 1.0 - (1.0 - row_tv_slope * actual_radius) ** (n_value - 1)
    alpha_grid = alpha_value - tv_bound
    if alpha_grid <= 0.0:
        return {
            "interval": [-1.0, 1.0],
            "status": "ABSTAIN_TV_BUDGET_EXHAUSTED",
            "rho_interval": [lo, hi],
            "required_rho_knots": required_knots,
            "max_rho_knots": int(max_rho_knots),
            "tv_bound": tv_bound,
            "alpha_grid": alpha_grid,
            "theoretical_coverage_lower_bound": None,
            "numerical_status": "NO_ENDPOINTS_COMPUTED",
        }
    rhos = tuple(float(value) for value in grid)
    interval = _rho_family_interval_table(n_value, rhos, alpha_grid)[int(positive_count)]
    return {
        "interval": list(interval),
        "status": "CONDITIONAL_CONTINUOUS_RHO_TV_GRID",
        "rho_interval": [lo, hi],
        "rho_grid": list(rhos),
        "rho_knot_count": len(rhos),
        "max_rho_knots": int(max_rho_knots),
        "maximum_grid_gap": max_gap,
        "maximum_nearest_knot_distance": actual_radius,
        "row_tv_slope_bound": row_tv_slope,
        "tv_bound": tv_bound,
        "alpha": alpha_value,
        "alpha_grid": alpha_grid,
        "theoretical_coverage_lower_bound": 1.0 - alpha_value,
        "coverage_conditions": [
            "true rho lies in the declared closed interval",
            "the true theta satisfies |theta| <= theta_abs_bound",
            "the two-state stationary Markov model is correct",
            "the fixed-theta path TV bound and equal-tail test are applied",
        ],
        "numerical_status": "FLOAT64_ENDPOINTS_NOT_OUTWARD_ROUNDED",
    }


def exact_family_coverage(
    n: int,
    theta: float,
    rho_true: float,
    rho_family: object,
    *,
    alpha: float,
) -> dict[str, Any]:
    """Compute exact count-law coverage and state whether membership holds."""
    n_value, mean, true_rho = _parameters(n, theta, rho_true)
    family = _validated_rho_family(rho_family)
    truth = markov_positive_count_distribution(n_value, mean, true_rho)
    intervals = _rho_family_interval_table(n_value, family, float(alpha))
    covered = np.asarray([
        lo - 2e-10 <= mean <= hi + 2e-10 for lo, hi in intervals
    ])
    member = true_rho in family
    return {
        "coverage": float(truth[covered].sum()),
        "covered_count_values": int(covered.sum()),
        "possible_count_values": n_value + 1,
        "probability_mass": float(truth.sum()),
        "rho_true_in_declared_family": member,
        "guaranteed_lower_bound": 1.0 - float(alpha) if member else None,
        "intervals": [list(pair) for pair in intervals],
    }


def exact_coverage(
    n: int, theta: float, rho_true: float, rho_assumed: float, *, alpha: float,
) -> dict[str, Any]:
    """Compute model-exact marginal coverage under true and assumed rho."""
    n_value, mean, true_rho = _parameters(n, theta, rho_true)
    _, _, assumed_rho = _parameters(n_value, mean, rho_assumed)
    truth = markov_positive_count_distribution(n_value, mean, true_rho)
    intervals = _interval_table(n_value, assumed_rho, float(alpha))
    covered = np.asarray([lo - 2e-10 <= mean <= hi + 2e-10 for lo, hi in intervals])
    return {
        "coverage": float(truth[covered].sum()),
        "covered_count_values": int(covered.sum()),
        "possible_count_values": n_value + 1,
        "probability_mass": float(truth.sum()),
        "intervals": [list(pair) for pair in intervals],
    }


def _wilson_interval(successes: int, trials: int, *, confidence: float = 0.95) -> list[float]:
    if trials <= 0 or not 0 <= successes <= trials:
        raise ValueError("invalid binomial counts")
    # 95% Wilson interval, with fixed z to avoid a dependency on a quantile API.
    if abs(confidence - 0.95) > 1e-12:
        raise ValueError("only the predeclared 95% Wilson interval is supported")
    z = 1.959963984540054
    p = successes / trials
    denom = 1.0 + z * z / trials
    center = (p + z * z / (2.0 * trials)) / denom
    half = z * np.sqrt(p * (1.0 - p) / trials + z * z / (4.0 * trials * trials)) / denom
    return [max(0.0, float(center - half)), min(1.0, float(center + half))]


def simulate_stationary_panels(
    *, n: int, theta: float, rho: float, replicates: int, seed: int,
) -> np.ndarray:
    """Generate independent stationary panels with Markov dependence within rows."""
    n_value, mean, persistence = _parameters(n, theta, rho)
    if isinstance(replicates, (bool, np.bool_)) or not isinstance(
        replicates, (int, np.integer)
    ) or int(replicates) < 1:
        raise ValueError("replicates must be a positive integer")
    if isinstance(seed, (bool, np.bool_)) or not isinstance(seed, (int, np.integer)) or int(seed) < 0:
        raise ValueError("seed must be a nonnegative integer")
    rng = np.random.default_rng(int(seed))
    panels = np.empty((int(replicates), n_value), dtype=np.int8)
    panels[:, 0] = np.where(rng.random(int(replicates)) < (1.0 + mean) / 2.0, 1, -1)
    minus_to_plus = (1.0 - persistence) * (1.0 + mean) / 2.0
    plus_to_minus = (1.0 - persistence) * (1.0 - mean) / 2.0
    for time in range(1, n_value):
        previous = panels[:, time - 1]
        draw = rng.random(int(replicates))
        current = previous.copy()
        current[(previous < 0) & (draw < minus_to_plus)] = 1
        current[(previous > 0) & (draw < plus_to_minus)] = -1
        panels[:, time] = current
    return panels


def holdout_coverage(
    *, panels: np.ndarray, theta: float, rho_assumed: float, alpha: float,
) -> dict[str, Any]:
    """Measure coverage on independent panels; these rows do not choose limits."""
    values = np.asarray(panels)
    if values.ndim != 2 or values.shape[1] < 2 or values.dtype.kind not in "iu":
        raise ValueError("panels must be a 2D integer array of -1/+1 states")
    if not np.all((values == -1) | (values == 1)):
        raise ValueError("panels must contain only -1 and +1")
    if not np.isfinite(theta) or not -1.0 <= float(theta) <= 1.0:
        raise ValueError("theta must be in [-1, 1]")
    counts = np.sum(values > 0, axis=1)
    intervals = _interval_table(values.shape[1], float(rho_assumed), float(alpha))
    covered = np.asarray([
        intervals[int(k)][0] - 2e-10 <= float(theta) <= intervals[int(k)][1] + 2e-10
        for k in counts
    ])
    successes = int(covered.sum())
    return {
        "planned": int(values.shape[0]), "valid": int(values.shape[0]),
        "failed": 0, "abstained": 0, "covered": successes,
        "coverage": successes / int(values.shape[0]),
        "wilson_95": _wilson_interval(successes, int(values.shape[0])),
        "unit": "independent synthetic panel; states within each panel are Markov-dependent",
    }


def holdout_family_coverage(
    *, panels: np.ndarray, theta: float, rho_family: object, alpha: float,
) -> dict[str, Any]:
    """Check a frozen finite-rho-family interval on independent panels."""
    values = np.asarray(panels)
    if values.ndim != 2 or values.shape[1] < 2 or values.dtype.kind not in "iu":
        raise ValueError("panels must be a 2D integer array of -1/+1 states")
    if not np.all((values == -1) | (values == 1)):
        raise ValueError("panels must contain only -1 and +1")
    if not np.isfinite(theta) or not -1.0 <= float(theta) <= 1.0:
        raise ValueError("theta must be in [-1, 1]")
    family = _validated_rho_family(rho_family)
    counts = np.sum(values > 0, axis=1)
    intervals = _rho_family_interval_table(values.shape[1], family, float(alpha))
    covered = np.asarray([
        intervals[int(k)][0] - 2e-10 <= float(theta) <= intervals[int(k)][1] + 2e-10
        for k in counts
    ])
    successes = int(covered.sum())
    return {
        "planned": int(values.shape[0]), "valid": int(values.shape[0]),
        "failed": 0, "abstained": 0, "covered": successes,
        "coverage": successes / int(values.shape[0]),
        "wilson_95": _wilson_interval(successes, int(values.shape[0])),
        "rho_family": list(family),
        "unit": "independent synthetic panel; states within each panel are Markov-dependent",
    }
