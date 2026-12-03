"""Exact active-face extrema for a four-mean Creutz box and linear slab.

This shadow reducer optimizes the signed Creutz log directly over positive
loop-mean boxes intersected with a simultaneous linear-projection interval.
It does not construct either statistical event or replace the frozen MBB
primary interval.
"""
from __future__ import annotations

from fractions import Fraction
from itertools import product
import math
from typing import Any

import numpy as np

from .c_lane_projection_taylor import CORNER_ORDER, SIGNS


def _fraction(value: float) -> Fraction:
    return Fraction.from_float(float(value))


def _fraction_iv(ctx: Any, value: Fraction) -> Any:
    return ctx.mpf(value.numerator) / value.denominator


def _outward_lower(value: Any) -> float:
    return float(np.nextafter(float(value.a), -math.inf))


def _outward_upper(value: Any) -> float:
    return float(np.nextafter(float(value.b), math.inf))


def creutz_log_extrema_over_box_projection(
    *,
    loop_mean_bounds: object,
    g_projection: object,
    projected_mean_interval: object,
    precision_dps: int = 100,
) -> dict[str, Any]:
    """Return an outward interval for ``sum signs[i]*log(mu[i])``.

    Inputs are interpreted as their exact stored binary64 values. Candidate
    extrema comprise feasible box vertices and KKT points on each active slab
    face. For a face with free coordinates, stationarity gives
    ``mu_i=(sign_i/g_i) z``. Thus the remaining multiplier is rational and
    can be checked exactly; the logarithms alone need interval arithmetic.
    """
    raw_boxes = np.asarray(loop_mean_bounds)
    raw_g = np.asarray(g_projection)
    raw_projection = np.asarray(projected_mean_interval)
    if (raw_boxes.dtype.kind not in "iuf" or np.iscomplexobj(raw_boxes)
            or raw_boxes.shape != (4, 2) or not np.isfinite(raw_boxes).all()):
        raise ValueError("loop_mean_bounds must be finite real shape (4,2)")
    if (raw_g.dtype.kind not in "iuf" or np.iscomplexobj(raw_g)
            or raw_g.shape != (4,) or not np.isfinite(raw_g).all()):
        raise ValueError("g_projection must be finite real shape (4,)")
    if (raw_projection.dtype.kind not in "iuf" or np.iscomplexobj(raw_projection)
            or raw_projection.shape != (2,) or not np.isfinite(raw_projection).all()):
        raise ValueError("projected_mean_interval must be finite real shape (2,)")
    if isinstance(precision_dps, bool) or not isinstance(precision_dps, int) or precision_dps < 50:
        raise ValueError("precision_dps must be an integer >= 50")

    boxes = raw_boxes.astype(np.float64, copy=False)
    g_float = raw_g.astype(np.float64, copy=False)
    projection = raw_projection.astype(np.float64, copy=False)
    if np.any(boxes[:, 1] < boxes[:, 0]):
        raise ValueError("each loop mean upper bound must be >= its lower bound")
    if projection[1] < projection[0]:
        raise ValueError("projected interval upper must be >= lower")
    if not np.all(g_float * SIGNS > 0.0):
        raise ValueError("each projection coefficient must have the Creutz sign")
    if np.any(boxes[:, 0] <= 0.0):
        return {
            "status": "ABSTAIN_NONPOSITIVE_MEAN_LCB",
            "interval": None,
            "candidate_count": 0,
            "corner_order": list(CORNER_ORDER),
        }

    lower = [_fraction(value) for value in boxes[:, 0]]
    upper = [_fraction(value) for value in boxes[:, 1]]
    g = [_fraction(value) for value in g_float]
    slab_lower, slab_upper = map(_fraction, projection)
    signs = [int(value) for value in SIGNS]
    ratio = [Fraction(signs[i], 1) / g[i] for i in range(4)]
    candidates: dict[tuple[Fraction, ...], dict[str, Any]] = {}

    def add_candidate(mu: tuple[Fraction, ...], pattern: str) -> None:
        if any(mu[i] < lower[i] or mu[i] > upper[i] for i in range(4)):
            return
        projected = sum(g[i] * mu[i] for i in range(4))
        if not slab_lower <= projected <= slab_upper:
            return
        candidates.setdefault(mu, {
            "mu": mu,
            "pattern": pattern,
            "projected_mean": projected,
        })

    # If the slab is inactive at an extremum, nonzero coordinate derivatives
    # force the point to a box vertex.
    for choices in product((0, 1), repeat=4):
        mu = tuple(upper[i] if choices[i] else lower[i] for i in range(4))
        add_candidate(mu, "box_vertex")

    # On an active slab face, enumerate each coordinate as lower, upper, free.
    for target in dict.fromkeys((slab_lower, slab_upper)):
        for states in product((0, 1, 2), repeat=4):
            free = [i for i, state in enumerate(states) if state == 2]
            fixed = [i for i, state in enumerate(states) if state != 2]
            mu_fixed: list[Fraction | None] = [None] * 4
            for i in fixed:
                mu_fixed[i] = upper[i] if states[i] == 1 else lower[i]
            remainder = target - sum(g[i] * mu_fixed[i] for i in fixed)
            sign_sum = sum(signs[i] for i in free)
            if not free:
                mu = tuple(value for value in mu_fixed if value is not None)
                if remainder == 0:
                    add_candidate(mu, "active_slab_vertex")
                continue
            if sign_sum != 0:
                z = remainder / sign_sum
                if z <= 0:
                    continue
                mu_values = list(mu_fixed)
                for i in free:
                    mu_values[i] = ratio[i] * z
                mu = tuple(value for value in mu_values if value is not None)
                add_candidate(mu, "active_slab_kkt")
                continue
            if remainder != 0:
                continue
            z_lower = max(lower[i] / ratio[i] for i in free)
            z_upper = min(upper[i] / ratio[i] for i in free)
            if z_lower > z_upper:
                continue
            # sum(sign_i)=0 makes chi constant along this free-coordinate ray.
            z = (z_lower + z_upper) / 2
            mu_values = list(mu_fixed)
            for i in free:
                mu_values[i] = ratio[i] * z
            mu = tuple(value for value in mu_values if value is not None)
            add_candidate(mu, "active_slab_degenerate_ray")

    if not candidates:
        return {
            "status": "ABSTAIN_EMPTY_BOX_PROJECTION_INTERSECTION",
            "interval": None,
            "candidate_count": 0,
            "corner_order": list(CORNER_ORDER),
        }

    from mpmath.ctx_iv import MPIntervalContext

    ctx = MPIntervalContext()
    ctx.dps = precision_dps
    evaluated = []
    lower_endpoint = math.inf
    upper_endpoint = -math.inf
    for candidate in candidates.values():
        mu = candidate["mu"]
        objective = ctx.mpf(0)
        for sign, value in zip(signs, mu):
            objective += sign * ctx.ln(_fraction_iv(ctx, value))
        lo, hi = _outward_lower(objective), _outward_upper(objective)
        lower_endpoint = min(lower_endpoint, lo)
        upper_endpoint = max(upper_endpoint, hi)
        evaluated.append({
            "pattern": candidate["pattern"],
            "mu": [float(value) for value in mu],
            "mu_fraction": [[str(value.numerator), str(value.denominator)]
                            for value in mu],
            "projected_mean": float(candidate["projected_mean"]),
            "objective_interval": [lo, hi],
        })
    return {
        "status": "CONDITIONAL_EXACT_BOX_PROJECTION_EXTREMA",
        "interval": [lower_endpoint, upper_endpoint],
        "candidate_count": len(candidates),
        "candidate_patterns": {
            pattern: sum(row["pattern"] == pattern for row in evaluated)
            for pattern in sorted({row["pattern"] for row in evaluated})
        },
        "extremizer_candidates": evaluated,
        "input_interpretation": "exact stored binary64 dyadics; Fraction feasibility and mpmath.iv log evaluation",
        "corner_order": list(CORNER_ORDER),
        "coverage_verified": False,
    }
