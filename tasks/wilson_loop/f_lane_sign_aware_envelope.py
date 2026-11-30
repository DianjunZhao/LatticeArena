"""Conditional sign-aware bounds for the four-corner F-lane log correction.

This is a method-comparison helper. It does not replace the production force
budget reducer and it never reads Wilson data.
"""
from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from typing import Any

import numpy as np

from core.numerics import as_finite_real, as_real_float_array


CORNER_ORDER = ("W36", "W35", "W26", "W25")
CORNER_SIGNS = (-1, 1, 1, -1)
COMPONENTS = ("q", "h", "x")
COMPONENT_FRACTIONS = {"q": 0.015, "h": 0.015, "x": 0.01}


def _four_nonnegative(values: object, name: str) -> np.ndarray:
    array = as_real_float_array(values, name=name)
    if array.ndim != 1 or array.shape != (4,):
        raise ValueError(f"{name} must contain four corners in {CORNER_ORDER}")
    if not np.isfinite(array).all() or np.any(array < 0.0):
        raise ValueError(f"{name} must contain finite nonnegative bounds")
    return array


def signed_interval(upper_bounds: object) -> dict[str, float]:
    """Bound ``sum_j sign_j*d_j`` for independent ``d_j in [0, b_j]``.

    The corner order and signs are fixed by the F-lane mixed R/time stencil:
    ``(-,+,+,-)`` for ``(W36,W35,W26,W25)``. The global opposite sign gives
    the same absolute envelope.
    """
    bounds = _four_nonnegative(upper_bounds, "upper_bounds")
    lower = math.fsum(sign * float(bound)
                      for sign, bound in zip(CORNER_SIGNS, bounds)
                      if sign < 0)
    upper = math.fsum(sign * float(bound)
                      for sign, bound in zip(CORNER_SIGNS, bounds)
                      if sign > 0)
    half_width = (upper - lower) / 2.0
    center = (upper + lower) / 2.0
    return {
        "lower": lower,
        "upper": upper,
        "center": center,
        "interval_half_width": half_width,
        "absolute_radius": max(-lower, upper),
        "legacy_triangle_radius": math.fsum(float(value) for value in bounds),
    }


def uniform_sign_aware_loop_cap(
    force_fraction: float,
    positive_force_scale_lower: float,
) -> float:
    """Equal raw loop cap for a balanced four-corner sign stencil.

    For two positive and two negative corners with equal cap ``c``, the
    zero-centred absolute envelope is ``2*log1p(c)``. This planning function
    solves that inequality; it is not a data-derived cap.
    """
    fraction = as_finite_real(force_fraction, name="force_fraction")
    reference = as_finite_real(
        positive_force_scale_lower, name="positive_force_scale_lower"
    )
    if fraction < 0.0:
        raise ValueError("force_fraction must be nonnegative")
    if reference <= 0.0:
        raise ValueError("positive_force_scale_lower must be positive")
    return math.expm1(fraction * reference / 2.0)


def propagate_sign_aware_absolute_force_budget(
    qhx_bounds: Mapping[str, Sequence[float]],
    positive_force_scale_lower: float,
    *,
    model_truncation_bound: float = 0.0,
    statistical_halfwidth: float = 0.0,
    component_fractions: Mapping[str, float] | None = None,
    model_fraction: float = 0.01,
    statistical_fraction: float = 0.05,
    total_fraction: float = 0.10,
) -> dict[str, Any]:
    """Calculate a sign-aware *candidate* envelope under nonnegative bounds.

    Each q/h/x input is an upper bound for that component at the four stout
    corners. Component log bounds use ``log1p(component)`` and add through
    their shared sign stencil. A separate direct bound uses
    ``log1p(q+h+x)`` at each corner. Existing production gates are unchanged.
    """
    if not isinstance(qhx_bounds, Mapping) or set(qhx_bounds) != set(COMPONENTS):
        raise ValueError("qhx_bounds must contain exactly q, h, and x")
    reference = as_finite_real(
        positive_force_scale_lower, name="positive_force_scale_lower"
    )
    if reference <= 0.0:
        raise ValueError("positive_force_scale_lower must be positive")
    raw = {name: _four_nonnegative(qhx_bounds[name], name) for name in COMPONENTS}

    limits = dict(COMPONENT_FRACTIONS if component_fractions is None
                  else component_fractions)
    if set(limits) != set(COMPONENTS):
        raise ValueError("component_fractions must specify exactly q, h, and x")
    limits = {
        name: as_finite_real(value, name=f"{name}_fraction")
        for name, value in limits.items()
    }
    if any(value < 0.0 for value in limits.values()):
        raise ValueError("component fractions must be nonnegative")

    model = as_finite_real(model_truncation_bound,
                           name="model_truncation_bound")
    statistical = as_finite_real(statistical_halfwidth,
                                  name="statistical_halfwidth")
    model_limit = as_finite_real(model_fraction, name="model_fraction")
    statistical_limit = as_finite_real(statistical_fraction,
                                       name="statistical_fraction")
    total_limit = as_finite_real(total_fraction, name="total_fraction")
    if min(model, statistical, model_limit, statistical_limit, total_limit) < 0.0:
        raise ValueError("budget bounds and fractions must be nonnegative")

    component_intervals: dict[str, dict[str, float]] = {}
    for name in COMPONENTS:
        component_intervals[name] = signed_interval(np.log1p(raw[name]))

    factorized_lower = math.fsum(item["lower"]
                                 for item in component_intervals.values())
    factorized_upper = math.fsum(item["upper"]
                                 for item in component_intervals.values())
    factorized_radius = max(-factorized_lower, factorized_upper)
    combined_raw = raw["q"] + raw["h"] + raw["x"]
    direct_interval = signed_interval(np.log1p(combined_raw))

    component_relative = {
        name: item["absolute_radius"] / reference
        for name, item in component_intervals.items()
    }
    component_pass = all(component_relative[name] <= limits[name] + 1e-14
                         for name in COMPONENTS)
    model_relative = model / reference
    statistical_relative = statistical / reference
    total_relative = (direct_interval["absolute_radius"] + model + statistical) / reference
    model_pass = model_relative <= model_limit + 1e-14
    statistical_pass = statistical_relative <= statistical_limit + 1e-14
    total_pass = total_relative <= total_limit + 1e-14

    return {
        "schema": "wilson-f-lane-sign-aware-log-envelope-candidate-v1",
        "force_estimand": "absolute_stout_ground_state discrete static force",
        "corner_order": list(CORNER_ORDER),
        "corner_signs": list(CORNER_SIGNS),
        "component_intervals": component_intervals,
        "component_relative_absolute_radii": component_relative,
        "component_limits": limits,
        "component_gates_pass": component_pass,
        "factorized_interval": {
            "lower": factorized_lower,
            "upper": factorized_upper,
            "absolute_radius": factorized_radius,
            "legacy_triangle_radius": math.fsum(
                item["legacy_triangle_radius"]
                for item in component_intervals.values()
            ),
        },
        "direct_qhx_interval": direct_interval,
        "positive_force_scale_lower": reference,
        "model_truncation_relative_bound": model_relative,
        "statistical_relative_halfwidth": statistical_relative,
        "total_relative_bound": total_relative,
        "limits": {
            "model_fraction": model_limit,
            "statistical_fraction": statistical_limit,
            "total_fraction": total_limit,
        },
        "model_gate_pass": model_pass,
        "statistical_gate_pass": statistical_pass,
        "total_gate_pass": total_pass,
        "assumption_only_numeric_gate_pass": (
            component_pass and model_pass and statistical_pass and total_pass
        ),
        "physical_score": None,
        "certified": False,
        "status": "METHOD_CANDIDATE_REQUIRES_FORCE_STENCIL_REVIEW_AND_CALIBRATION",
        "assumptions": [
            "all q/h/x corner bounds are finite and nonnegative",
            "the signed stencil is fixed as (-,+,+,-) in W36,W35,W26,W25 order",
            "the correction is the stated log(1+q+h+x) term at each matched corner",
            "the positive force scale lower bound and all component bounds are simultaneous and source-audited",
            "finite-Nt correction bounds apply to the absolute stout ground-state estimator",
        ],
    }
