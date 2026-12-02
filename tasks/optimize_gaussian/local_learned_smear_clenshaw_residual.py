"""A posteriori exact-rational residual bound for Chebyshev-Clenshaw actions."""
from __future__ import annotations

from fractions import Fraction
from typing import Iterable


def _nonnegative_rational(value: object, name: str) -> Fraction:
    if isinstance(value, bool) or not isinstance(value, (int, Fraction)):
        raise ValueError(f"{name} must be an exact integer or Fraction upper bound")
    result = Fraction(value)
    if result < 0:
        raise ValueError(f"{name} must be nonnegative")
    return result


def clenshaw_residual_error_bound(
    residual_norm_upper_bounds: Iterable[int | Fraction],
    *,
    degree: int,
    output_residual_norm_upper_bound: int | Fraction = 0,
) -> dict:
    """Sum exact rational upper bounds on Clenshaw stage residuals.

    For exact Chebyshev coefficients and a Hermitian contraction Z, let
    ``b_k = 2 Z b_{k+1} - b_{k+2} + c_k v``.  If a computed recurrence obeys
    ``bhat_k = 2 Z bhat_{k+1} - bhat_{k+2} + c_k v + r_k``, then the final
    polynomial-action error is ``sum_{k=1}^d T_k(Z) r_k + r_out``.  Since
    ``||T_k(Z)||_2 <= 1``, its norm is bounded by the sum of the supplied
    outward residual-norm bounds.  The exact sum does not add rounding error.

    This helper validates arithmetic only.  It cannot establish that a caller's
    residual bounds cover a binary64/GPU stencil, that Z is a Hermitian
    contraction, or that coefficient and input-vector errors were included in
    the residual ledger.
    """
    if isinstance(degree, bool) or not isinstance(degree, int) or degree < 1:
        raise ValueError("degree must be a positive integer")
    if isinstance(residual_norm_upper_bounds, (str, bytes)):
        raise ValueError("residual bounds must be an iterable of exact rationals")
    try:
        raw = tuple(residual_norm_upper_bounds)
    except TypeError as exc:
        raise ValueError("residual bounds must be an iterable of exact rationals") from exc
    if len(raw) != degree:
        raise ValueError("one residual norm upper bound is required per recurrence stage")
    residuals = tuple(
        _nonnegative_rational(value, f"residual_norm_upper_bounds[{index}]")
        for index, value in enumerate(raw)
    )
    output_residual = _nonnegative_rational(
        output_residual_norm_upper_bound, "output_residual_norm_upper_bound",
    )
    total = sum(residuals, Fraction(0)) + output_residual
    return {
        "degree": degree,
        "recurrence_stage_count": len(residuals),
        "recurrence_residual_norm_upper_bounds_exact": [str(value) for value in residuals],
        "output_residual_norm_upper_bound_exact": str(output_residual),
        "total_residual_norm_upper_bound_exact": str(total),
        "total_residual_norm_upper_bound_float_for_display": float(total),
        "bound_semantics": "sum of supplied outward 2-norm residual bounds; exact rational accumulation",
        "required_operator_assumption": "Z is Hermitian and ||Z||_2 <= 1",
        "receipt_status": "ARITHMETIC_ONLY_CALLER_MUST_PROVE_RESIDUAL_AND_OPERATOR_BOUNDS",
    }
