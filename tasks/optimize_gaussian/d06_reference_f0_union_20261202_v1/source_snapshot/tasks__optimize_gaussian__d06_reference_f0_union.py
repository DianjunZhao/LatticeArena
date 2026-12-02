"""Diagnostic outer reducer for a union of positive D06 reference boxes.

The boxes may be built from mass subintervals of a periodic PP reference shape.
This module reuses the exact shared-reference reducer on each box and takes
the worst lower bound over their union. It does not create or validate a
statistical confidence set and is not wired into the production source reader.
"""
from __future__ import annotations

import math
from collections.abc import Iterable
from typing import Any

import numpy as np

from .bounded_block_risk import ARMS
from .d06_reference_f0_robust import (
    reference_box_block_lower_envelopes,
    reference_box_shared_mean_envelopes,
)


def _positive_vector(value, *, name: str, size: int | None = None) -> np.ndarray:
    raw = np.asarray(value)
    if raw.dtype.kind not in "iuf" or raw.ndim != 1 or not np.isfinite(raw).all():
        raise ValueError(f"{name} must be a finite real vector")
    vector = raw.astype(np.float64, copy=False)
    if (size is not None and vector.size != size) or np.any(vector <= 0.0):
        raise ValueError(f"{name} must have the required length and be strictly positive")
    return vector


def periodic_pp_mass_subinterval_scale_box(
    mass_interval: object,
    *,
    nt: int,
    times: object,
    f0_hat: object,
    discrepancy_multipliers: object,
) -> np.ndarray:
    """Outer-bound ``f0_true(t)/f0_hat(t)`` for a periodic PP mass interval.

    For positive mass and ``0<t<nt``,
    ``f0(t;m)=exp(-m*t)+exp(-m*(nt-t))`` is monotonically decreasing in m.
    ``discrepancy_multipliers[t]`` is a positive multiplicative interval. The
    result is expanded by one binary64 step; this is a diagnostic enclosure
    proposal only, since platform ``exp`` is not accompanied by a rigorous
    directed-rounding receipt here.
    """
    interval = np.asarray(mass_interval)
    if (interval.shape != (2,) or interval.dtype.kind not in "iuf"
            or not np.isfinite(interval).all()):
        raise ValueError("mass_interval must contain two finite real endpoints")
    lower, upper = (float(interval[0]), float(interval[1]))
    if lower <= 0.0 or upper < lower:
        raise ValueError("mass_interval must satisfy 0 < lower <= upper")
    if isinstance(nt, (bool, np.bool_)) or not isinstance(nt, (int, np.integer)) or nt < 2:
        raise ValueError("nt must be an integer >= 2")
    time_values = np.asarray(times)
    if (time_values.ndim != 1 or time_values.dtype.kind not in "iu"
            or time_values.size == 0 or np.any(time_values <= 0)
            or np.any(time_values >= nt) or np.unique(time_values).size != time_values.size):
        raise ValueError("times must be unique integer points strictly between 0 and nt")
    reference = _positive_vector(f0_hat, name="f0_hat", size=time_values.size)
    discrepancy = np.asarray(discrepancy_multipliers)
    if (discrepancy.shape != (time_values.size, 2)
            or discrepancy.dtype.kind not in "iuf" or not np.isfinite(discrepancy).all()
            or np.any(discrepancy <= 0.0)
            or np.any(discrepancy[:, 1] < discrepancy[:, 0])):
        raise ValueError("discrepancy_multipliers must be positive ordered intervals by time")

    def shape(mass: float, time: int) -> float:
        return math.exp(-mass * time) + math.exp(-mass * (int(nt) - time))

    bounds = np.empty((time_values.size, 2), dtype=np.float64)
    for index, time in enumerate(time_values):
        f_min = shape(upper, int(time))
        f_max = shape(lower, int(time))
        lower_scale = (f_min / reference[index]) * float(discrepancy[index, 0])
        upper_scale = (f_max / reference[index]) * float(discrepancy[index, 1])
        bounds[index, 0] = math.nextafter(lower_scale, -math.inf)
        bounds[index, 1] = math.nextafter(upper_scale, math.inf)
    if not np.isfinite(bounds).all() or np.any(bounds <= 0.0):
        raise ValueError("mass-derived scale interval is non-finite or nonpositive")
    return bounds


def union_box_reference_envelopes(
    q_snapshot: object,
    *,
    f0_scale_boxes: Iterable[object],
    arm_failure_mask: object | None = None,
) -> dict[str, Any]:
    """Take the conservative minimum of exact shared-reference bounds per box.

    The union of outer boxes must contain the accepted joint reference set.
    Since ``inf`` over a covering superset cannot exceed ``inf`` over the set,
    the minimum of boxwise lower envelopes is valid (possibly conservative).
    """
    boxes = [np.asarray(box) for box in f0_scale_boxes]
    if not boxes:
        raise ValueError("at least one positive f0 scale box is required")
    shared_rows = []
    block_rows = []
    for box in boxes:
        shared_rows.append(reference_box_shared_mean_envelopes(
            q_snapshot, f0_scale_bounds=box, arm_failure_mask=arm_failure_mask,
        ))
        block_rows.append(reference_box_block_lower_envelopes(
            q_snapshot, f0_scale_bounds=box, arm_failure_mask=arm_failure_mask,
        ))
    arms = ARMS[1:]
    n_blocks = len(block_rows[0]["blockwise_trainable_risk_lower"])
    block_trainable = [
        min(row["blockwise_trainable_risk_lower"][block] for row in block_rows)
        for block in range(n_blocks)
    ]
    block_contrasts = {
        arm: [
            min(row["blockwise_contrast_lower"][arm][block] for row in block_rows)
            for block in range(n_blocks)
        ] for arm in arms
    }
    shared_trainable = min(
        row["shared_reference_trainable_risk_lower"] for row in shared_rows
    )
    shared_contrasts = {
        arm: min(row["shared_reference_contrast_lower"][arm] for row in shared_rows)
        for arm in arms
    }
    return {
        "schema": "optimize-d06-reference-f0-union-box-envelope-v1",
        "envelope_scope": "minimum over a finite union of positive outer product boxes",
        "box_count": len(boxes),
        "boxwise_shared_reference_envelopes": shared_rows,
        "shared_reference_trainable_risk_lower": shared_trainable,
        "shared_reference_contrast_lower": shared_contrasts,
        "union_blockwise_trainable_risk_lower": block_trainable,
        "union_blockwise_contrast_lower": block_contrasts,
        "positive_denominator_witness_candidates": [
            index for index, value in enumerate(block_trainable) if value > 0.0
        ],
        "box_cover_is_caller_assertion": True,
        "certified": False,
        "physical_score": None,
    }
