"""Conditional positive-spectrum force bound using four consecutive times."""
from __future__ import annotations

from typing import Any

import numpy as np

from core.numerics import as_real_float_array
from tasks.wilson_loop.f_lane_three_time_moment_force_interval import (
    _exact_binary64,
    _lower,
    _upper,
)


RADII = (2, 3)
TIME_EXTENTS = (4, 5, 6, 7)


def _moment_box(value: object) -> np.ndarray:
    result = as_real_float_array(value, name="moment_intervals")
    if result.shape != (2, 3, 2):
        raise ValueError("moment_intervals must have shape (2, 3, 2): R=2,3 by m1,m2,m3")
    if not np.isfinite(result).all() or np.any(result[:, :, 1] < result[:, :, 0]):
        raise ValueError("moment_intervals must be finite ordered intervals")
    return result


def _rayleigh_vector(centre: np.ndarray) -> np.ndarray | None:
    """Choose a fixed vector near the largest generalized eigenvector.

    The returned vector is only a numerical proposal. The validity of its
    Rayleigh lower bound is established independently by interval arithmetic
    over the complete supplied moment box.
    """
    m1, m2, m3 = map(float, centre)
    m0 = np.asarray([[1.0, m1], [m1, m2]], dtype=np.float64)
    m1_matrix = np.asarray([[m1, m2], [m2, m3]], dtype=np.float64)
    try:
        chol = np.linalg.cholesky(m0)
        inverse = np.linalg.solve(chol, np.eye(2))
        symmetric = inverse @ m1_matrix @ inverse.T
        _, eigenvectors = np.linalg.eigh((symmetric + symmetric.T) * 0.5)
        vector = inverse.T @ eigenvectors[:, -1]
    except np.linalg.LinAlgError:
        return None
    if not np.isfinite(vector).all() or not np.any(vector):
        return None
    scale = float(np.max(np.abs(vector)))
    if scale == 0.0 or not np.isfinite(scale):
        return None
    return np.asarray(vector / scale, dtype=np.float64)


def _hausdorff_degree3_box_check(moment_box: np.ndarray, precision_dps: int) -> dict[str, Any]:
    """Disprove infeasible cubic Hausdorff moment boxes on support [0,1].

    For y0=1 and y1..y3=m1..m3, a representing positive measure on [0,1]
    requires M1=[[m1,m2],[m2,m3]] >= 0 and
    M0-M1=[[1-m1,m1-m2],[m1-m2,m2-m3]] >= 0. Interval arithmetic only
    rejects when a necessary principal minor is provably negative; boxes that
    overlap the feasible set are retained as not disproved.
    """
    from mpmath.ctx_iv import MPIntervalContext

    ctx = MPIntervalContext()
    ctx.dps = precision_dps
    m1, m2, m3 = [ctx.mpf([float(lo), float(hi)]) for lo, hi in moment_box]
    checks = {
        "M1_00_m1": m1,
        "M1_11_m3": m3,
        "M1_determinant": m1 * m3 - m2 * m2,
        "M0_minus_M1_00_1_minus_m1": 1 - m1,
        "M0_minus_M1_11_m2_minus_m3": m2 - m3,
        "M0_minus_M1_determinant": (1 - m1) * (m2 - m3) - (m1 - m2) ** 2,
    }
    upper_bounds = {name: _upper(value) for name, value in checks.items()}
    violated = [name for name, value in checks.items() if bool(value.b < 0)]
    return {
        "status": "PROVABLY_INFEASIBLE" if violated else "NOT_DISPROVED_BY_HAUSDORFF_TEST",
        "necessary_psd_checks": upper_bounds,
        "negative_minor_witnesses": violated,
        "arithmetic": "mpmath.iv interval bounds over exact stored binary64 input endpoints",
    }


def ground_force_interval_from_four_time_moments_iv(
    moment_intervals: object,
    q_upper_at_t5: object,
    *,
    radii: object = RADII,
    time_extents: object = TIME_EXTENTS,
    precision_dps: int = 80,
) -> dict[str, Any]:
    """Tighten the lower ground-node bound using a 2x2 Hausdorff pencil.

    For each radius, let ``m_j=C(4+j)/C(4)=E[X**j]`` with
    ``X=exp(-U_n)`` under positive T=4 spectral weights. If ``x0`` is the
    ground node, then ``0 <= E[(x0-X)(a+bX)^2]`` for every fixed vector
    ``(a,b)``. Thus ``x0 >= v.T M1 v / (v.T M0 v)`` where

    ``M0=[[1,m1],[m1,m2]]`` and ``M1=[[m1,m2],[m2,m3]]``.

    A centre estimate selects the vector only; ``mpmath.iv`` then encloses
    its numerator and denominator across the full supplied input box. If that
    lower bound is uninformative or the box is near rank deficient, the helper
    safely retains the existing three-time lower bound. The existing T=5
    ``q_upper`` still provides the upper ground-node bound. Stored binary64
    endpoints are treated as exact dyadic values; the helper does not establish
    that they cover data or that the physical positive-spectrum premises hold.
    """
    from mpmath.ctx_iv import MPIntervalContext
    from tasks.wilson_loop.f_lane_three_time_moment_force_interval import (
        ground_force_interval_from_three_time_moments_iv,
    )

    moments = _moment_box(moment_intervals)
    q = as_real_float_array(q_upper_at_t5, name="q_upper_at_t5")
    if q.shape != (2,) or not np.isfinite(q).all() or np.any(q < 0.0):
        raise ValueError("q_upper_at_t5 must be a finite nonnegative real vector for R=2,3")
    if tuple(radii) != RADII:
        raise ValueError("radii must be the ordered stencil pair (2,3)")
    if tuple(time_extents) != TIME_EXTENTS:
        raise ValueError("time_extents must be (4,5,6,7)")
    if (isinstance(precision_dps, bool) or not isinstance(precision_dps, int)
            or precision_dps < 40):
        raise ValueError("precision_dps must be an integer of at least 40")

    common = {
        "schema": "wilson-f-four-time-positive-moment-force-iv-v1",
        "estimand": "absolute positive-spectrum ground-state discrete force U0(3)-U0(2)",
        "radii": list(RADII),
        "midpoint_R": 2.5,
        "time_extents": list(TIME_EXTENTS),
        "moment_intervals_C5_C6_C7_over_C4": moments.tolist(),
        "q_upper_at_t5": q.tolist(),
        "precision_dps": precision_dps,
        "certified": False,
        "arithmetic_enclosure": "mpmath.iv outward interval evaluation conditional on stored binary64 input endpoints",
        "physical_score": None,
        "data_access": "caller-supplied moment boxes only; no Wilson files read",
        "physical_evidence_denominator": {"planned": 1, "valid": 0, "failed": 0, "abstained": 1},
    }
    # Marginal support checks are cheap, but do not imply joint cubic
    # Hausdorff feasibility. Test the two PSD pencils before the three-time
    # fallback so a provably empty moment set can never become a force interval.
    for index in range(2):
        m1, m2, m3 = moments[index]
        if (m1[0] <= 0.0 or m1[1] > 1.0 or m2[0] < 0.0 or m2[0] > m1[1]
                or m3[0] < 0.0 or m3[0] > m2[1]):
            return {
                **common,
                "status": "ABSTAIN_NONPOSITIVE_OR_OUT_OF_SUPPORT_MOMENT",
                "ground_node_intervals": None,
                "ground_energy_intervals": None,
                "ground_force_interval": None,
            }

    hausdorff_checks = [
        _hausdorff_degree3_box_check(moments[index], precision_dps)
        for index in range(2)
    ]
    if any(row["status"] == "PROVABLY_INFEASIBLE" for row in hausdorff_checks):
        return {
            **common,
            "status": "ABSTAIN_HAUSDORFF_INFEASIBLE_MOMENT_BOX",
            "hausdorff_degree3_feasibility": hausdorff_checks,
            "ground_node_intervals": None,
            "ground_energy_intervals": None,
            "ground_force_interval": None,
        }

    ctx = MPIntervalContext()
    ctx.dps = precision_dps
    ratio_intervals = np.empty((2, 2, 2), dtype=np.float64)
    for index in range(2):
        m1 = ctx.mpf([float(x) for x in moments[index, 0]])
        m2 = ctx.mpf([float(x) for x in moments[index, 1]])
        m3 = ctx.mpf([float(x) for x in moments[index, 2]])
        ratio_intervals[index, 0] = [_lower(m2 / m1), _upper(m2 / m1)]
        ratio_intervals[index, 1] = [_lower(m3 / m1), _upper(m3 / m1)]

    baseline = ground_force_interval_from_three_time_moments_iv(
        ratio_intervals[:, 0, :], ratio_intervals[:, 1, :], q,
        radii=RADII, time_extents=(5, 6, 7), precision_dps=precision_dps,
    )
    if baseline.get("ground_force_interval") is None:
        return {
            **common,
            "status": "ABSTAIN_THREE_TIME_BASELINE_" + str(baseline["status"]),
            "baseline_status": baseline["status"],
            "ground_node_intervals": None,
            "ground_energy_intervals": None,
            "ground_force_interval": None,
        }

    nodes = np.asarray(baseline["ground_node_intervals"], dtype=np.float64).copy()
    rayleigh_records: list[dict[str, Any]] = []
    for index in range(2):
        centre = np.mean(moments[index], axis=1)
        vector = _rayleigh_vector(centre)
        record: dict[str, Any] = {
            "radius": RADII[index],
            "vector": None if vector is None else vector.tolist(),
            "status": "ABSTAIN_RANK_DEFICIENT_OR_NONFINITE_CENTRE",
            "rayleigh_lower": None,
            "baseline_lower": float(nodes[index, 0]),
        }
        if vector is not None:
            z0 = _exact_binary64(ctx, float(vector[0]))
            z1 = _exact_binary64(ctx, float(vector[1]))
            m1 = ctx.mpf([float(x) for x in moments[index, 0]])
            m2 = ctx.mpf([float(x) for x in moments[index, 1]])
            m3 = ctx.mpf([float(x) for x in moments[index, 2]])
            numerator = z0*z0*m1 + 2*z0*z1*m2 + z1*z1*m3
            denominator = z0*z0 + 2*z0*z1*m1 + z1*z1*m2
            if bool(denominator.a > 0) and bool(numerator.a > 0):
                rayleigh = _lower(numerator / denominator)
                if rayleigh > nodes[index, 0]:
                    nodes[index, 0] = rayleigh
                    status = "APPLIED_INTERVAL_RAYLEIGH_LOWER_BOUND"
                else:
                    status = "RETAINED_BASELINE_LOWER_BOUND_RAYLEIGH_WEAKER"
                record.update({
                    "status": status,
                    "rayleigh_lower": rayleigh,
                    "numerator_interval": [_lower(numerator), _upper(numerator)],
                    "denominator_interval": [_lower(denominator), _upper(denominator)],
                })
            else:
                record["status"] = "RETAINED_BASELINE_LOWER_BOUND_INTERVAL_UNINFORMATIVE"
        rayleigh_records.append(record)

    energies: list[list[float]] = []
    for index in range(2):
        lower_node, upper_node = map(float, nodes[index])
        if not 0.0 < lower_node <= upper_node <= 1.0:
            return {
                **common,
                "status": "ABSTAIN_FOUR_TIME_BOUND_CONFLICTS_WITH_T5_OVERLAP_BOUND",
                "baseline_status": baseline["status"],
                "ground_node_intervals": nodes.tolist(),
                "ground_energy_intervals": None,
                "ground_force_interval": None,
                "rayleigh_bounds": rayleigh_records,
            }
        e_low = max(0.0, _lower(-ctx.ln(ctx.mpf(upper_node))))
        e_high = _upper(-ctx.ln(ctx.mpf(lower_node)))
        energies.append([e_low, e_high])

    force = [
        _lower(ctx.mpf(energies[1][0]) - ctx.mpf(energies[0][1])),
        _upper(ctx.mpf(energies[1][1]) - ctx.mpf(energies[0][0])),
    ]
    return {
        **common,
        "status": "CONDITIONAL_POSITIVE_SPECTRUM_FORCE_INTERVAL",
        "three_time_baseline_status": baseline["status"],
        "three_time_force_interval": baseline["ground_force_interval"],
        "three_time_ground_node_intervals": baseline["ground_node_intervals"],
        "three_time_ratio_intervals": ratio_intervals.tolist(),
        "hausdorff_degree3_feasibility": hausdorff_checks,
        "ground_weight_lower_at_t5": (1.0 / (1.0 + q)).tolist(),
        "ground_node_intervals": nodes.tolist(),
        "ground_node_lower_bound": "max(existing T5 three-time lower, fixed-vector Rayleigh lower from T4 M1/M0 pencil)",
        "rayleigh_bounds": rayleigh_records,
        "ground_energy_intervals": energies,
        "ground_force_interval": force,
        "interval_width": force[1] - force[0],
        "required_premises": [
            "one jointly covered positive forward trace C4..C7 after estimator-matched finite-Nt correction",
            "common bare kernel, operator normalization, path, and same estimator at each radius",
            "simultaneous moment-box coverage at R=2,3 plus valid q_upper at T=5 under the F alpha ledger",
            "nonnegative spectral energies and positive ground overlap",
        ],
        "warning": "Conditional cross-check only; it is neither the primary joint-fit estimator nor a coverage or production-gate result.",
    }
