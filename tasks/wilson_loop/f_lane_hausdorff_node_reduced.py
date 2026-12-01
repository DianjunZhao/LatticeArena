"""One-dimensional outer projection of the Wilson F four-time moment set."""
from __future__ import annotations

from typing import Any

from core.numerics import as_finite_real
from tasks.wilson_loop.f_lane_hausdorff_node_outer import (
    _merge_intervals,
    _moment_box,
    _strictly_negative,
    _strictly_positive,
)
from tasks.wilson_loop.f_lane_three_time_moment_force_interval import _lower, _upper


def _excluded_by(x: Any, m1: Any, m2: Any, m3: Any, q: Any) -> str | None:
    # C = x*A(m) - B(m) is independent of the removed ground atom.
    c00 = x - m1
    c01 = x * m1 - m2
    c11 = x * m2 - m3
    if _strictly_negative(c00):
        return "C00"
    if _strictly_negative(c11):
        return "C11"
    if _strictly_negative(c00 * c11 - c01**2):
        return "det_C"

    # Evaluate B at the smallest permitted T=4 ground weight. Its 00 entry
    # is m1*q/(1+q), so its off-diagonal must vanish when q=0.
    b11 = m3 - (m1 / (1 + q)) * x**2
    if _strictly_negative(b11):
        return "B11"
    if q == 0:
        if _strictly_negative(c01) or _strictly_positive(c01):
            return "q_zero_off_diagonal"
    elif _strictly_negative(q * (m1 * m3 - m2**2) - c01**2):
        return "det_B"
    return None


def ground_node_outer_projection_reduced(
    moment_box: object,
    *,
    q_upper_at_t5: float,
    x_tolerance: float = 2e-3,
    max_boxes: int = 20_000,
    precision_dps: int = 80,
) -> dict[str, Any]:
    """Enclose ground nodes compatible with three normalized forward moments.

    For a fixed moment vector m=(1,m1,m2,m3) and x>0, write the
    T=4-normalized ground weight as w and v=(1,x). On removing the atom,
    the residual pencils satisfy B = B(m) - wx vv^T and
    x*A - B = x*A(m) - B(m). The T=5 excited/ground cap q means
    w >= m1/((1+q)*x). Since B decreases in w in the Loewner order,
    it suffices to evaluate B at this smallest weight. The 00 entry of
    x*A(m)-B(m) enforces x>=m1, so this weight lies in (0,1].
    The resulting two PSD conditions characterize compatibility at exact
    points for a positive residual measure on the closed interval [0,x].
    In a moment/ground-node box, passing the interval conditions leaves
    the box unresolved. Failure of a condition throughout the box excludes
    it. The measure on [0,x] is an outer relaxation that allows zero nodes
    or additional mass at x. Inputs are caller-supplied and conditional.
    """
    from mpmath.ctx_iv import MPIntervalContext

    moments = _moment_box(moment_box)
    q_upper = as_finite_real(q_upper_at_t5, name="q_upper_at_t5")
    tolerance = as_finite_real(x_tolerance, name="x_tolerance")
    if q_upper < 0.0 or tolerance <= 0.0:
        raise ValueError("q_upper_at_t5 must be nonnegative and x_tolerance positive")
    if isinstance(max_boxes, bool) or not isinstance(max_boxes, int) or max_boxes < 1:
        raise ValueError("max_boxes must be a positive integer")
    if (isinstance(precision_dps, bool) or not isinstance(precision_dps, int)
            or precision_dps < 40):
        raise ValueError("precision_dps must be an integer of at least 40")

    ctx = MPIntervalContext()
    ctx.dps = precision_dps
    m1, m2, m3 = [ctx.mpf(row.tolist()) for row in moments]
    q = ctx.mpf(q_upper)

    # Support on [0,x] implies m_{k+1} <= x*m_k. For the
    # upper endpoint use the determinant of the reduced residual B.
    x_floor = max(0.0, _lower(m1), _lower(m2 / m1))
    if m2.b > 0:
        x_floor = max(x_floor, _lower(m3.a / m2.b))
    tilt_variance_upper = ((m1 * m3 - m2**2) / m1**2).b
    x_ceiling = 1.0
    initial_exclusion = None
    if _strictly_negative(tilt_variance_upper):
        initial_exclusion = "negative_tilt_variance"
    else:
        x_ceiling = min(1.0, _upper((m2 / m1).b + ctx.sqrt(q * tilt_variance_upper)))
        if x_floor > x_ceiling:
            initial_exclusion = "support_and_determinant_ranges_disjoint"

    pending = [] if initial_exclusion else [(x_floor, x_ceiling)]
    unresolved: list[tuple[float, float]] = []
    reasons: dict[str, int] = {initial_exclusion: 1} if initial_exclusion else {}
    evaluated = 0
    while pending and evaluated < max_boxes:
        lo, hi = pending.pop()
        evaluated += 1
        reason = _excluded_by(ctx.mpf([lo, hi]), m1, m2, m3, q)
        if reason:
            reasons[reason] = reasons.get(reason, 0) + 1
            continue
        midpoint = lo + (hi - lo) / 2
        if hi - lo <= tolerance or not lo < midpoint < hi:
            unresolved.append((lo, hi))
            continue
        pending.extend(((midpoint, hi), (lo, midpoint)))

    exhausted = bool(pending)
    unresolved.extend(pending)
    outer = _merge_intervals(unresolved)
    excluded = sum(reasons.values())
    return {
        "schema": "wilson-f-hausdorff-ground-node-reduced-v1",
        "status": "CONDITIONAL_OUTER_NODE_SET" if outer
        else "ABSTAIN_EMPTY_COMPATIBILITY_SET",
        "moment_box_C5_C6_C7_over_C4": moments.tolist(),
        "q_upper_at_t5": q_upper,
        "initial_x_interval": [x_floor, x_ceiling] if not initial_exclusion else None,
        "x_tolerance": tolerance,
        "max_boxes": max_boxes,
        "precision_dps": precision_dps,
        "evaluated_boxes": evaluated,
        "budget_exhausted": exhausted,
        "outer_x_intervals": outer,
        "outer_x_hull": [outer[0][0], outer[-1][1]] if outer else None,
        "terminal_box_denominator": {
            "unit": "terminal x interval box after ground-weight elimination",
            "planned": excluded + len(unresolved),
            "valid": excluded,
            "failed": 0,
            "abstained": len(unresolved),
        },
        "negative_certificate_counts": reasons,
        "certified": False,
        "physical_score": None,
    }
