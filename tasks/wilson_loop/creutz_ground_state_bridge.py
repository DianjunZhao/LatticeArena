"""Conditional log-residual envelope linking finite-T Creutz to ground-state force."""
from __future__ import annotations

import math
from collections.abc import Sequence
from typing import Any

from core.numerics import as_finite_real


def creutz_ground_state_log_residual_bound(
    relative_error_bounds: Sequence[float],
    *,
    reference_force_lower: float | None = None,
) -> dict[str, Any]:
    """Bound four-cell Creutz bias given |W/W_ground - 1| <= epsilon.

    This is a deterministic algebra helper. It does not establish the four
    relative-error bounds, their simultaneous coverage, or a production force.
    """
    if isinstance(relative_error_bounds, (str, bytes)) or len(relative_error_bounds) != 4:
        raise ValueError("relative_error_bounds must contain the four signed-log cells")
    epsilon: list[float] = []
    for index, value in enumerate(relative_error_bounds):
        bound = as_finite_real(value, name=f"relative_error_bounds[{index}]")
        if bound < 0 or bound >= 1:
            raise ValueError("each relative-error bound must lie in [0, 1)")
        epsilon.append(bound)

    # Preserve the sign asymmetry of log(1+r): for |r|<=eps,
    # delta=log(1+r) lies in [log(1-eps), log(1+eps)]. The signed Creutz
    # stencil can therefore be enclosed more tightly than a symmetric sum of
    # four identical per-cell absolute bounds.
    from mpmath.ctx_iv import MPIntervalContext

    ctx = MPIntervalContext()
    ctx.dps = 80
    signs = (1, -1, -1, 1)
    delta_intervals = []
    signed_stencil = ctx.mpf(0)
    symmetric_stencil_bound = ctx.mpf(0)
    for bound, sign in zip(epsilon, signs):
        numerator, denominator = bound.as_integer_ratio()
        bound_iv = ctx.mpf(numerator) / denominator
        lower_iv = ctx.ln(1 - bound_iv)
        upper_iv = ctx.ln(1 + bound_iv)
        delta_iv = ctx.mpf([lower_iv.a, upper_iv.b])
        delta_intervals.append(delta_iv)
        signed_stencil += sign * delta_iv
        symmetric_stencil_bound += -lower_iv

    def outward_float(endpoint: Any, direction: float) -> float:
        if endpoint == 0:
            return 0.0
        value = float(endpoint)
        if not math.isfinite(value):
            raise ArithmeticError("finite log-residual endpoint did not convert to binary64")
        return math.nextafter(value, direction)

    signed_interval = [
        outward_float(signed_stencil.a, -math.inf),
        outward_float(signed_stencil.b, math.inf),
    ]
    signed_absolute = max(abs(signed_interval[0]), abs(signed_interval[1]))
    if signed_absolute > 0.0:
        signed_absolute = math.nextafter(signed_absolute, math.inf)
    symmetric_outward = outward_float(symmetric_stencil_bound.b, math.inf)
    if symmetric_outward > 0.0:
        symmetric_outward = math.nextafter(symmetric_outward, math.inf)
    per_corner_intervals = [
        [outward_float(delta.a, -math.inf), outward_float(delta.b, math.inf)]
        for delta in delta_intervals
    ]
    per_corner_bounds = []
    for lower, upper in per_corner_intervals:
        bound = max(abs(lower), abs(upper))
        per_corner_bounds.append(math.nextafter(bound, math.inf) if bound > 0.0 else 0.0)
    absolute = symmetric_outward
    if reference_force_lower is None:
        reference = None
        relative = None
        signed_relative_interval = None
        signed_relative_absolute = None
        symmetric_relative_outward = None
    else:
        reference = as_finite_real(reference_force_lower, name="reference_force_lower")
        if reference <= 0:
            raise ValueError("reference_force_lower must be finite and positive")
        relative = math.nextafter(absolute / reference, math.inf) if absolute > 0.0 else 0.0
        ref_num, ref_den = reference.as_integer_ratio()
        reference_iv = ctx.mpf(ref_num) / ref_den
        relative_iv = signed_stencil / reference_iv
        signed_relative_interval = [
            outward_float(relative_iv.a, -math.inf),
            outward_float(relative_iv.b, math.inf),
        ]
        signed_relative_absolute = max(abs(signed_relative_interval[0]),
                                       abs(signed_relative_interval[1]))
        if signed_relative_absolute > 0.0:
            signed_relative_absolute = math.nextafter(signed_relative_absolute, math.inf)
        symmetric_relative_outward = outward_float(
            (symmetric_stencil_bound / reference_iv).b, math.inf,
        )
        if symmetric_relative_outward > 0.0:
            symmetric_relative_outward = math.nextafter(symmetric_relative_outward, math.inf)
    return {
        "schema": "wilson-creutz-ground-state-log-residual-bound-v1",
        "status": "CONDITIONAL_NOT_CERTIFIED",
        "corner_order": ["Rplus_T", "Rplus_Tplus1", "R_T", "R_Tplus1"],
        "relative_error_bounds": epsilon,
        "per_corner_log_residual_bounds": per_corner_bounds,
        "absolute_force_bias_bound": absolute,
        "symmetric_force_bias_bound_outward": symmetric_outward,
        "per_corner_signed_log_residual_intervals": per_corner_intervals,
        "signed_stencil_coefficients": list(signs),
        "signed_force_bias_interval": signed_interval,
        "signed_force_absolute_bias_bound": signed_absolute,
        "reference_force_lower": reference,
        "relative_force_bias_bound": relative,
        "signed_relative_force_bias_interval": signed_relative_interval,
        "signed_relative_force_absolute_bias_bound": signed_relative_absolute,
        "symmetric_relative_force_bias_bound_outward": symmetric_relative_outward,
        "physical_score": None,
        "assumptions": [
            "all four loop means and ground-state correlators are positive",
            "the supplied four relative-error bounds hold simultaneously",
            "ground-state amplitude is time independent across each adjacent T pair",
            "the source/sink, boundary, and force conventions match the signed Creutz stencil",
        ],
        "text_flow": (
            "four paired loop means -> positive ground-state normalization -> "
            "four relative residual bounds -> asymmetric log intervals [log(1-epsilon),log(1+epsilon)] -> "
            "signed Creutz stencil (+,-,-,+) -> outward bias interval and symmetric fallback bound -> "
            "optional positive-reference normalization"
        ),
    }
