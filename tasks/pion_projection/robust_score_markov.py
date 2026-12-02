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
