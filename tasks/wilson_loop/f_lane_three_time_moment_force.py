"""Conditional positive-spectrum ground-force bound from T=5,6,7 moments."""
from __future__ import annotations

import math
from typing import Any

import numpy as np


RADII = (2, 3)
TIME_EXTENTS = (5, 6, 7)


def _down(value: float) -> float:
    return float(np.nextafter(float(value), -np.inf))


def _up(value: float) -> float:
    return float(np.nextafter(float(value), np.inf))


def _interval_matrix(value: object, *, name: str) -> np.ndarray:
    raw = np.asarray(value)
    if raw.shape != (2, 2) or raw.dtype.kind not in "fiu" or raw.dtype.kind == "b":
        raise ValueError(f"{name} must be a real 2-by-2 interval matrix")
    result = np.asarray(raw, dtype=np.float64)
    if not np.isfinite(result).all() or np.any(result[:, 1] < result[:, 0]):
        raise ValueError(f"{name} must contain finite ordered intervals")
    return result


def ground_force_interval_from_three_time_moments(
    r_ratio_interval: object,
    v_ratio_interval: object,
    q_upper: object,
    *,
    radii: object = RADII,
    time_extents: object = TIME_EXTENTS,
) -> dict[str, Any]:
    """Bound ``U0(3)-U0(2)`` from positive forward moments at T=5,6,7.

    Inputs are simultaneous intervals for ``r=C^f_6/C^f_5`` and
    ``v=C^f_7/C^f_5`` at each radius, after any separately certified finite-Nt
    correction. ``q_upper`` bounds the excited-to-ground forward overlap
    ratio at T=5, implying ground weight ``eta >= 1/(1+q_upper)``. Positivity
    and nonnegative energy give ``max(r,v/r) <= x0 <=
    r+sqrt((1-eta)/eta*(v-r^2))`` for ``x0=exp(-U0)``. This helper checks only interval arithmetic and
    metadata equality; it does not establish those premises or coverage.
    """
    r_box = _interval_matrix(r_ratio_interval, name="r_ratio_interval")
    v_box = _interval_matrix(v_ratio_interval, name="v_ratio_interval")
    q = np.asarray(q_upper)
    if q.shape != (2,) or q.dtype.kind not in "fiu" or q.dtype.kind == "b":
        raise ValueError("q_upper must be a real vector for R=2,3")
    q = np.asarray(q, dtype=np.float64)
    if not np.isfinite(q).all() or np.any(q < 0.0):
        raise ValueError("q_upper entries must be finite and nonnegative")
    radii_tuple = tuple(radii)
    times_tuple = tuple(time_extents)
    if radii_tuple != RADII:
        raise ValueError("radii must be the ordered stencil pair (2,3)")
    if times_tuple != TIME_EXTENTS:
        raise ValueError("time_extents must be (5,6,7)")

    common = {
        "schema": "wilson-f-three-time-positive-moment-force-v1",
        "estimand": "absolute positive-spectrum ground-state discrete force U0(3)-U0(2)",
        "radii": list(RADII),
        "midpoint_R": 2.5,
        "time_extents": list(TIME_EXTENTS),
        "moment_definition": "r=C6f/C5f=E_w[x], v=C7f/C5f=E_w[x^2], x=exp(-U_n)",
        "ground_weight_lower": (1.0 / (1.0 + q)).tolist(),
        "certified": False,
        "physical_score": None,
        "data_access": "caller-supplied simultaneous moment and q boxes only; no Wilson files read",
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

    energy_intervals: list[list[float]] = []
    node_intervals: list[list[float]] = []
    for index in range(2):
        r_lower, r_upper = map(float, r_box[index])
        v_lower = float(v_box[index, 0])
        v_upper = float(v_box[index, 1])
        r_square_lower = _down(r_lower * r_lower)
        variance_upper = _up(v_upper - r_square_lower)
        if variance_upper < 0.0:
            return {
                **common,
                "status": "ABSTAIN_INCONSISTENT_FIRST_SECOND_MOMENT_BOX",
                "ground_energy_intervals": None,
                "ground_force_interval": None,
                "radius_index": index,
                "variance_upper_before_roundoff_clip": variance_upper,
            }
        variance_upper = max(0.0, variance_upper)
        eta_lower = _down(1.0 / _up(1.0 + float(q[index])))
        variance_factor_upper = _up(_up(1.0 - eta_lower) / eta_lower)
        radicand_upper = _up(variance_factor_upper * variance_upper)
        spread_upper = _up(math.sqrt(max(0.0, radicand_upper)))
        upper_node = min(1.0, _up(r_upper + spread_upper))
        second_moment_lower_node = max(0.0, _down(v_lower / r_upper))
        lower_node = max(r_lower, second_moment_lower_node)
        if not 0.0 < lower_node <= upper_node <= 1.0:
            return {
                **common,
                "status": "ABSTAIN_INCONSISTENT_GROUND_NODE_INTERVAL",
                "ground_energy_intervals": None,
                "ground_force_interval": None,
                "radius_index": index,
                "ground_node_interval": [lower_node, upper_node],
            }
        node_intervals.append([lower_node, upper_node])
        energy_lower = max(0.0, _down(-_up(math.log(upper_node))))
        energy_upper = -_down(math.log(lower_node))
        energy_intervals.append([energy_lower, _up(energy_upper)])

    energy_2 = energy_intervals[0]
    energy_3 = energy_intervals[1]
    force_interval = [
        _down(energy_3[0] - energy_2[1]),
        _up(energy_3[1] - energy_2[0]),
    ]
    return {
        **common,
        "status": "CONDITIONAL_POSITIVE_SPECTRUM_FORCE_INTERVAL",
        "r_ratio_intervals": r_box.tolist(),
        "v_ratio_intervals": v_box.tolist(),
        "q_upper": q.tolist(),
        "ground_node_intervals": node_intervals,
        "ground_node_lower_bound": "max(r_lower, v_lower/r_upper), from r<=x0 and v<=x0*r",
        "ground_energy_intervals": energy_intervals,
        "ground_force_interval": force_interval,
        "interval_width": force_interval[1] - force_interval[0],
        "floating_point_enclosure": "outward binary64 nextafter applied to each monotone arithmetic stage; assumes input endpoints already enclose their real quantities",
        "required_premises": [
            "one jointly covered positive forward trace after estimator-matched finite-Nt correction",
            "common bare kernel, operator normalization, path, and T=5,6,7 estimator",
            "simultaneous r/v intervals at both radii and valid q_upper at T=5",
            "nonnegative spectral energies and positive ground overlap",
        ],
        "warning": (
            "This is a cross-check envelope, not the primary joint-fit force estimator, "
            "not a coverage result, and not a production gate pass."
        ),
    }
