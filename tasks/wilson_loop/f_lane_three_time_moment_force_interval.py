"""Closed-interval arithmetic version of the Wilson F moment cross-check."""
from __future__ import annotations

import math
from typing import Any

import numpy as np

from tasks.wilson_loop.f_lane_three_time_moment_force import (
    RADII,
    TIME_EXTENTS,
    _interval_matrix,
)


def _exact_binary64(ctx: Any, value: float) -> Any:
    number = float(value)
    if not math.isfinite(number):
        raise ValueError("interval input must be finite")
    numerator, denominator = number.as_integer_ratio()
    return ctx.mpf(numerator) / denominator


def _lower(value: Any) -> float:
    return float(np.nextafter(float(value.a), -math.inf))


def _upper(value: Any) -> float:
    return float(np.nextafter(float(value.b), math.inf))


def ground_force_interval_from_three_time_moments_iv(
    r_ratio_interval: object,
    v_ratio_interval: object,
    q_upper: object,
    *,
    radii: object = RADII,
    time_extents: object = TIME_EXTENTS,
    precision_dps: int = 80,
) -> dict[str, Any]:
    """Enclose the conditional ``U0(3)-U0(2)`` moment bound using ``mpmath.iv``.

    The exact binary64 endpoints supplied by the caller are treated as exact
    rationals. This encloses arithmetic in the positive-moment inequalities
    and logarithms; it does not prove that input endpoints cover measurements,
    validate a positive spectrum, or establish finite-Nt corrections.
    """
    from mpmath.ctx_iv import MPIntervalContext

    r_box = _interval_matrix(r_ratio_interval, name="r_ratio_interval")
    v_box = _interval_matrix(v_ratio_interval, name="v_ratio_interval")
    q = np.asarray(q_upper)
    if q.shape != (2,) or q.dtype.kind not in "fiu" or q.dtype.kind == "b":
        raise ValueError("q_upper must be a real vector for R=2,3")
    q = np.asarray(q, dtype=np.float64)
    if not np.isfinite(q).all() or np.any(q < 0.0):
        raise ValueError("q_upper entries must be finite and nonnegative")
    if tuple(radii) != RADII:
        raise ValueError("radii must be the ordered stencil pair (2,3)")
    if tuple(time_extents) != TIME_EXTENTS:
        raise ValueError("time_extents must be (5,6,7)")
    if (isinstance(precision_dps, bool) or not isinstance(precision_dps, int)
            or precision_dps < 40):
        raise ValueError("precision_dps must be an integer of at least 40")

    common = {
        "schema": "wilson-f-three-time-positive-moment-force-iv-v1",
        "estimand": "absolute positive-spectrum ground-state discrete force U0(3)-U0(2)",
        "radii": list(RADII),
        "midpoint_R": 2.5,
        "time_extents": list(TIME_EXTENTS),
        "r_ratio_intervals": r_box.tolist(),
        "v_ratio_intervals": v_box.tolist(),
        "q_upper": q.tolist(),
        "precision_dps": precision_dps,
        "certified": False,
        "arithmetic_enclosure": "mpmath.iv outward interval evaluation conditional on stored binary64 input endpoints",
        "physical_score": None,
        "data_access": "caller-supplied moment boxes only; no Wilson files read",
        "physical_evidence_denominator": {
            "planned": 1, "valid": 0, "failed": 0, "abstained": 1,
        },
    }
    if (np.any(r_box[:, 0] <= 0.0) or np.any(r_box[:, 1] > 1.0)
            or np.any(v_box[:, 0] < 0.0) or np.any(v_box[:, 1] > 1.0)):
        return {
            **common,
            "status": "ABSTAIN_NONPOSITIVE_OR_OUT_OF_SUPPORT_MOMENT",
            "ground_energy_intervals": None,
            "ground_force_interval": None,
        }

    ctx = MPIntervalContext()
    ctx.dps = precision_dps
    energies: list[list[float]] = []
    nodes: list[list[float]] = []
    for index in range(2):
        r_interval = ctx.mpf([float(r_box[index, 0]), float(r_box[index, 1])])
        v_interval = ctx.mpf([float(v_box[index, 0]), float(v_box[index, 1])])
        q_interval = _exact_binary64(ctx, q[index])
        variance_upper = v_interval.b - r_interval.a**2
        if bool(variance_upper.b < 0):
            return {
                **common,
                "status": "ABSTAIN_INCONSISTENT_FIRST_SECOND_MOMENT_BOX",
                "ground_energy_intervals": None,
                "ground_force_interval": None,
                "radius_index": index,
                "variance_upper_before_clip": _upper(variance_upper),
            }
        if bool(variance_upper.a < 0):
            variance_upper = ctx.mpf([0, variance_upper.b])

        # x0 >= r and x0 >= v/r; use monotone interval endpoints for a
        # conservative lower node bound over the complete input rectangle.
        ratio_lower = v_interval.a / r_interval.b
        lower_node = max(_lower(r_interval.a), _lower(ratio_lower))

        # (1-eta)/eta <= q_U and v-r^2 <= v_U-r_L^2.
        spread_upper = ctx.sqrt(q_interval * variance_upper.b).b
        upper_node_raw = r_interval.b + spread_upper
        upper_node = min(1.0, _upper(upper_node_raw))
        if not 0.0 < lower_node <= upper_node <= 1.0:
            return {
                **common,
                "status": "ABSTAIN_INCONSISTENT_GROUND_NODE_INTERVAL",
                "ground_energy_intervals": None,
                "ground_force_interval": None,
                "radius_index": index,
                "ground_node_interval": [lower_node, upper_node],
            }

        energy_lower_iv = -ctx.ln(ctx.mpf(upper_node))
        energy_upper_iv = -ctx.ln(ctx.mpf(lower_node))
        energy_lower = max(0.0, _lower(energy_lower_iv))
        energy_upper = _upper(energy_upper_iv)
        nodes.append([lower_node, upper_node])
        energies.append([energy_lower, energy_upper])

    force_lower_iv = ctx.mpf(energies[1][0]) - ctx.mpf(energies[0][1])
    force_upper_iv = ctx.mpf(energies[1][1]) - ctx.mpf(energies[0][0])
    force = [_lower(force_lower_iv), _upper(force_upper_iv)]
    return {
        **common,
        "status": "CONDITIONAL_POSITIVE_SPECTRUM_FORCE_INTERVAL",
        "ground_weight_lower": (1.0 / (1.0 + q)).tolist(),
        "ground_node_intervals": nodes,
        "ground_node_lower_bound": "max(r_lower, v_lower/r_upper), from r<=x0 and v<=x0*r",
        "ground_energy_intervals": energies,
        "ground_force_interval": force,
        "interval_width": force[1] - force[0],
        "required_premises": [
            "one jointly covered positive forward trace after estimator-matched finite-Nt correction",
            "common bare kernel, operator normalization, path, and T=5,6,7 estimator",
            "simultaneous r/v intervals at both radii and a valid q_upper at T=5",
            "nonnegative spectral energies and positive ground overlap",
        ],
        "warning": (
            "Arithmetic is interval-enclosed for the stored inputs only. This is a conditional cross-check, "
            "not the primary joint-fit estimator, not a coverage result, and not a production gate pass."
        ),
    }
