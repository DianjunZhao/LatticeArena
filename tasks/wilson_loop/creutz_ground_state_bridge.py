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
    log_bounds = [-math.log1p(-bound) for bound in epsilon]
    absolute = math.fsum(log_bounds)
    if reference_force_lower is None:
        reference = None
        relative = None
    else:
        reference = as_finite_real(reference_force_lower, name="reference_force_lower")
        if reference <= 0:
            raise ValueError("reference_force_lower must be finite and positive")
        relative = absolute / reference
    return {
        "schema": "wilson-creutz-ground-state-log-residual-bound-v1",
        "status": "CONDITIONAL_NOT_CERTIFIED",
        "corner_order": ["Rplus_T", "Rplus_Tplus1", "R_T", "R_Tplus1"],
        "relative_error_bounds": epsilon,
        "per_corner_log_residual_bounds": log_bounds,
        "absolute_force_bias_bound": absolute,
        "reference_force_lower": reference,
        "relative_force_bias_bound": relative,
        "physical_score": None,
        "assumptions": [
            "all four loop means and ground-state correlators are positive",
            "the supplied four relative-error bounds hold simultaneously",
            "ground-state amplitude is time independent across each adjacent T pair",
            "the source/sink, boundary, and force conventions match the signed Creutz stencil",
        ],
        "text_flow": (
            "four paired loop means -> positive ground-state normalization -> "
            "four relative residual bounds -> log residual bounds -log(1-epsilon) -> "
            "signed Creutz stencil -> absolute force-bias envelope -> optional positive-reference normalization"
        ),
    }
