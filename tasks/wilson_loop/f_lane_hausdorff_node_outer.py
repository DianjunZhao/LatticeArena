"""Conservative ground-node outer projection from four positive moments.

This helper uses the degree-three Hausdorff PSD pencils and a T=5
excited-to-ground ratio upper bound. It prunes an (x, w) box only when outward
interval arithmetic proves infeasibility. For an exact point with x>0, the
theorem's range condition follows from 0 <= B <= xA: ker(A) is contained in
ker(B), so Range(B) is contained in Range(A), including the required final
column [nu2, nu3]. The interval box screen still does not prove that the
coupled constraints have a common feasible point; its x projection is only an
outer set, not a production force interval.
"""
from __future__ import annotations

import math
from typing import Any

import numpy as np

from core.numerics import as_real_float_array, as_finite_real
from tasks.wilson_loop.f_lane_three_time_moment_force_interval import (
    _lower,
    _upper,
)


def _moment_box(value: object) -> np.ndarray:
    raw = as_real_float_array(value, name="moment_box")
    if raw.shape != (3, 2):
        raise ValueError("moment_box must have shape (m1,m2,m3) by [lower,upper]")
    if not np.isfinite(raw).all() or np.any(raw[:, 1] < raw[:, 0]):
        raise ValueError("moment_box endpoints must be finite and ordered")
    if raw[0, 0] <= 0.0 or raw[0, 1] > 1.0:
        raise ValueError("m1 must have a strictly positive lower bound and lie in [0,1]")
    if (raw[1, 0] < 0.0 or raw[1, 1] > 1.0
            or raw[2, 0] < 0.0 or raw[2, 1] > 1.0):
        raise ValueError("m2 and m3 boxes must lie in [0,1]")
    return raw


def _strictly_negative(interval: object) -> bool:
    return bool(interval.b < 0)


def _strictly_positive(interval: object) -> bool:
    return bool(interval.a > 0)


def _proved_infeasible(
    *,
    ctx: Any,
    moment_intervals: list[Any],
    x_lower: float,
    x_upper: float,
    w_lower: float,
    w_upper: float,
    q_upper: float,
) -> tuple[bool, list[str]]:
    x = ctx.mpf([x_lower, x_upper])
    w = ctx.mpf([w_lower, w_upper])
    q = ctx.mpf(q_upper)
    moments = [ctx.mpf([float(lo), float(hi)]) for lo, hi in moment_intervals]
    m1 = moments[0]
    nu = [ctx.mpf(1) - w]
    nu.extend(moments[j - 1] - w * x**j for j in range(1, 4))

    # A is the degree-one Hankel matrix; B is its one-step shifted matrix.
    a00, a01, a11 = nu[0], nu[1], nu[2]
    b00, b01, b11 = nu[1], nu[2], nu[3]
    c00, c01, c11 = x * a00 - b00, x * a01 - b01, x * a11 - b11
    conditions = {
        "A00": a00,
        "A11": a11,
        "det_A": a00 * a11 - a01 * a01,
        "B00": b00,
        "B11": b11,
        "det_B": b00 * b11 - b01 * b01,
        "xA_minus_B_00": c00,
        "xA_minus_B_11": c11,
        "det_xA_minus_B": c00 * c11 - c01 * c01,
    }
    failed = [name for name, value in conditions.items()
              if _strictly_negative(value)]

    # q_U bounds the excited/ground ratio at T=5:
    # m1 <= (1+q_U) * w * x.
    q_margin = m1 - (1 + q) * w * x
    if _strictly_positive(q_margin):
        failed.append("T5_q_upper")
    return bool(failed), failed


def _merge_intervals(intervals: list[tuple[float, float]]) -> list[list[float]]:
    if not intervals:
        return []
    ordered = sorted(intervals)
    merged: list[list[float]] = [[ordered[0][0], ordered[0][1]]]
    for lower, upper in ordered[1:]:
        if lower <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], upper)
        else:
            merged.append([lower, upper])
    return merged


def ground_node_outer_projection(
    moment_box: object,
    *,
    q_upper_at_t5: float,
    x_tolerance: float = 2e-3,
    w_tolerance: float = 1e-2,
    max_boxes: int = 20_000,
    precision_dps: int = 80,
) -> dict[str, Any]:
    """Return an outward x-set compatible with necessary moment conditions.

    ``moment_box[j-1]`` encloses ``m_j=C(T=4+j)/C(T=4)`` for j=1,2,3.
    The unknown T=4-normalized ground weight ``w`` lies in (0,1]. For each
    candidate box in ``(x,w)``, the routine retains it unless interval
    arithmetic proves a diagonal, determinant, or q_U constraint strictly
    negative/positive in the wrong direction. Budget-exhausted boxes remain
    in the returned outer projection.

    For an exact point with x>0, 0 <= B <= x*A implies
    ``range([nu2, nu3]) subset range(A)``: if z is in ker(A), then
    ``z.T B z`` and ``z.T (x*A-B) z`` are nonnegative and sum to zero, so
    ``B z=0``. This is the singular range condition in the odd truncated
    Hausdorff theorem. However, passing interval tests means only that no
    individual necessary condition has been proved to fail over the complete
    box. It does not provide a joint feasible witness or a sufficient test for
    every box point, so unresolved boxes remain in the returned outer set.
    """
    from mpmath.ctx_iv import MPIntervalContext

    moments = _moment_box(moment_box)
    q_upper = as_finite_real(q_upper_at_t5, name="q_upper_at_t5")
    if q_upper < 0.0:
        raise ValueError("q_upper_at_t5 must be nonnegative")
    x_tolerance = as_finite_real(x_tolerance, name="x_tolerance")
    w_tolerance = as_finite_real(w_tolerance, name="w_tolerance")
    if x_tolerance <= 0.0 or w_tolerance <= 0.0:
        raise ValueError("box tolerances must be positive")
    if (isinstance(max_boxes, bool) or not isinstance(max_boxes, int)
            or max_boxes < 1):
        raise ValueError("max_boxes must be a positive integer")
    if (isinstance(precision_dps, bool) or not isinstance(precision_dps, int)
            or precision_dps < 40):
        raise ValueError("precision_dps must be an integer of at least 40")

    ctx = MPIntervalContext()
    ctx.dps = precision_dps
    m1_lower = ctx.mpf(float(moments[0, 0]))
    one_plus_q = 1 + ctx.mpf(float(q_upper))
    x_floor_interval = m1_lower / one_plus_q
    x_floor = max(0.0, _lower(x_floor_interval))
    if x_floor > 1.0:
        return {
            "schema": "wilson-f-hausdorff-ground-node-outer-v1",
            "status": "ABSTAIN_EMPTY_COMPATIBILITY_SET",
            "outer_x_intervals": [],
            "outer_x_hull": None,
            "terminal_box_denominator": {
                "unit": "terminal (x,w) interval box",
                "planned": 1, "valid": 1, "failed": 0, "abstained": 0,
            },
            "certified": False,
            "physical_score": None,
        }

    # (x lower, x upper, w lower, w upper, depth)
    pending = [(x_floor, 1.0, 0.0, 1.0, 0)]
    excluded: list[tuple[float, float, float, float]] = []
    retained: list[tuple[float, float, float, float]] = []
    reasons: dict[str, int] = {}
    evaluated = 0
    created = 1

    while pending and evaluated < max_boxes:
        x_lo, x_hi, w_lo, w_hi, depth = pending.pop()
        evaluated += 1

        # Every feasible point in this box obeys the T=5 q_U inequality.
        local_w_floor = _lower(
            m1_lower / (one_plus_q * ctx.mpf(float(x_hi)))
        )
        w_lo = max(w_lo, local_w_floor)
        if w_lo > w_hi:
            excluded.append((x_lo, x_hi, w_lo, w_hi))
            reasons["q_interval_empty"] = reasons.get("q_interval_empty", 0) + 1
            continue

        impossible, failed = _proved_infeasible(
            ctx=ctx,
            moment_intervals=[tuple(row) for row in moments],
            x_lower=x_lo, x_upper=x_hi,
            w_lower=w_lo, w_upper=w_hi,
            q_upper=float(q_upper),
        )
        if impossible:
            excluded.append((x_lo, x_hi, w_lo, w_hi))
            for name in failed:
                reasons[name] = reasons.get(name, 0) + 1
            continue

        if ((x_hi - x_lo) <= x_tolerance
                and (w_hi - w_lo) <= w_tolerance):
            retained.append((x_lo, x_hi, w_lo, w_hi))
            continue

        x_score = (x_hi - x_lo) / x_tolerance
        w_score = (w_hi - w_lo) / w_tolerance
        if x_score >= w_score:
            midpoint = x_lo + (x_hi - x_lo) / 2.0
            if midpoint == x_lo or midpoint == x_hi:
                retained.append((x_lo, x_hi, w_lo, w_hi))
                continue
            pending.extend(((midpoint, x_hi, w_lo, w_hi, depth + 1),
                            (x_lo, midpoint, w_lo, w_hi, depth + 1)))
        else:
            midpoint = w_lo + (w_hi - w_lo) / 2.0
            if midpoint == w_lo or midpoint == w_hi:
                retained.append((x_lo, x_hi, w_lo, w_hi))
                continue
            pending.extend(((x_lo, x_hi, midpoint, w_hi, depth + 1),
                            (x_lo, x_hi, w_lo, midpoint, depth + 1)))
        created += 2

    # If the box budget ends, preserve every unexamined region in the outer
    # projection; an unresolved interval can make the set wider, never narrow.
    for x_lo, x_hi, w_lo, w_hi, _depth in pending:
        retained.append((x_lo, x_hi, w_lo, w_hi))

    x_intervals = _merge_intervals([(row[0], row[1]) for row in retained])
    planned_leaves = len(excluded) + len(retained)
    hull = None if not x_intervals else [
        x_intervals[0][0], x_intervals[-1][1],
    ]
    return {
        "schema": "wilson-f-hausdorff-ground-node-outer-v1",
        "status": "CONDITIONAL_OUTER_NODE_SET" if x_intervals
        else "ABSTAIN_EMPTY_COMPATIBILITY_SET",
        "estimand": "outer set for x=exp(-U0) from C4..C7 positive-spectrum moments",
        "moment_box_C5_C6_C7_over_C4": moments.tolist(),
        "q_upper_at_t5": float(q_upper),
        "x_floor_from_m1_and_q_upper": x_floor,
        "x_tolerance": float(x_tolerance),
        "w_tolerance": float(w_tolerance),
        "max_boxes": max_boxes,
        "evaluated_boxes": evaluated,
        "created_boxes": created,
        "budget_exhausted": bool(pending),
        "outer_x_intervals": x_intervals,
        "outer_x_hull": hull,
        "proved_infeasible_terminal_boxes": len(excluded),
        "retained_or_budget_unresolved_terminal_boxes": len(retained),
        "terminal_box_denominator": {
            "unit": "terminal (x,w) interval box",
            "planned": planned_leaves,
            "valid": len(excluded),
            "failed": 0,
            "abstained": len(retained),
        },
        "negative_certificate_counts": reasons,
        "hausdorff_conditions_checked": [
            "A(nu) positive semidefinite principal minors",
            "B(nu) positive semidefinite principal minors",
            "x*A(nu)-B(nu) positive semidefinite principal minors",
            "m1 <= (1+q_U(T=5))*w*x",
        ],
        "hausdorff_range_condition": (
            "for exact x>0 points, implied by 0<=B<=x*A; interval boxes still "
            "need a joint feasibility certificate and remain outer when unresolved"
        ),
        "arithmetic": "mpmath.iv outward interval tests over stored binary64 input endpoints",
        "interpretation": "only proven-infeasible boxes are removed; all possible and unresolved boxes remain in the outer set",
        "certified": False,
        "physical_score": None,
    }
