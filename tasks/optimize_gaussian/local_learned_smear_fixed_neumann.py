"""Fixed-workspace Neumann polynomial action for the D11 shared root.

For a Hermitian contraction ``0 <= Y <= I``, ``U=4Y(I-Y)`` is also a
contraction and

    Q_m(U) = U sum_{j=0}^{m-1} ((I-U)/2)^j

is a fixed linear polynomial below ``sqrt(U)``.  This module implements that
polynomial using only a caller-supplied matrix-free Y action.  It does not
certify the callback's spectrum or floating-point residuals.
"""
from __future__ import annotations

from fractions import Fraction
from typing import Callable
import math

import numpy as np

from .local_learned_smear import DEGREE


ApplyY = Callable[[np.ndarray], np.ndarray]


def _apply_y_checked(apply_y: ApplyY, value: np.ndarray) -> np.ndarray:
    result = np.asarray(apply_y(value))
    if result.shape != value.shape or not np.isfinite(result).all():
        raise ValueError("apply_y must return a finite array matching the input shape")
    return result


def apply_sqrt_u_fixed_neumann(
    apply_y: ApplyY,
    vector: object,
    *,
    iterations: int,
) -> np.ndarray:
    """Apply the fixed ``Q_m(4Y(I-Y))`` polynomial to one or many RHS.

    Each U action uses two ordered Y actions.  There are ``m-1`` U actions in
    the Neumann recurrence and one final U action, for exactly ``2*m`` calls
    to ``apply_y`` per vector batch.  The iteration count is fixed, so the
    exact-arithmetic map is linear and its scalar spectral error bound applies
    uniformly to every right-hand side when the caller has established
    ``Y=Y†`` and ``spectrum(Y) subset [0,1]``.

    Binary64 arithmetic and the supplied callback remain uncertified here.
    """
    if (isinstance(iterations, (bool, np.bool_))
            or not isinstance(iterations, (int, np.integer)) or int(iterations) < 1):
        raise ValueError("iterations must be a positive integer")
    iterations = int(iterations)
    value = np.asarray(vector)
    if (value.ndim < 1 or value.shape[0] == 0
            or not np.isfinite(value).all()):
        raise ValueError("vector must be a finite nonempty array with a leading site axis")

    dtype = np.result_type(value.dtype, np.float64)
    exact_input = value.astype(dtype, copy=False)
    partial_sum = exact_input.copy()

    def apply_u(argument: np.ndarray) -> np.ndarray:
        y_argument = _apply_y_checked(apply_y, argument)
        y2_argument = _apply_y_checked(apply_y, y_argument)
        return 4.0 * (y_argument - y2_argument)

    for _ in range(1, iterations):
        partial_sum = exact_input + 0.5 * (partial_sum - apply_u(partial_sum))
    return apply_u(partial_sum)


def _exact_nonnegative(value: object, name: str) -> Fraction:
    if isinstance(value, bool) or not isinstance(value, (int, Fraction)):
        raise ValueError(f"{name} must be an exact nonnegative integer or Fraction")
    result = Fraction(value)
    if result < 0:
        raise ValueError(f"{name} must be nonnegative")
    return result


def combine_fixed_neumann_uniform_residuals(
    iterations: int,
    stage_residuals: object,
    *,
    output_residual: int | Fraction,
    input_error: int | Fraction = 0,
    u_norm_upper: int | Fraction = 1,
    e_norm_upper: int | Fraction = Fraction(1, 2),
    polynomial_norm_upper: int | Fraction = 1,
    uniform_bound_scope: str,
) -> dict[str, object]:
    """Combine recurrence residuals into an all-RHS fixed-root error bound.

    For ``s0=v`` and ``s_j=v+E s_(j-1)``, with ``E=(I-U)/2``, let
    ``r_j = s_hat_j-v-E s_hat_(j-1)`` and
    ``r_out = y_hat-U s_hat_(m-1)``.  Then

      ``y_hat-Q_m(U)v = r_out + U Σ_(j=1)^(m-1) E^(m-1-j) r_j``.

    Exact Fraction arithmetic combines caller-supplied **uniform operator
    norm** residuals.  This helper does not measure or authenticate them;
    vector-only residuals cannot be passed as a production certificate.
    """
    if (isinstance(iterations, (bool, np.bool_))
            or not isinstance(iterations, (int, np.integer)) or int(iterations) < 1):
        raise ValueError("iterations must be a positive integer")
    iterations = int(iterations)
    if uniform_bound_scope != "uniform_operator_norm":
        raise ValueError("residual scope must be uniform_operator_norm")
    try:
        residuals_raw = list(stage_residuals)
    except TypeError as exc:
        raise ValueError("stage_residuals must contain one residual for each recurrence stage") from exc
    if len(residuals_raw) != iterations - 1:
        raise ValueError("stage_residuals must contain exactly iterations-1 entries")
    residuals = [
        _exact_nonnegative(value, f"stage_residuals[{index}]")
        for index, value in enumerate(residuals_raw, start=1)
    ]
    output_bound = _exact_nonnegative(output_residual, "output_residual")
    input_bound = _exact_nonnegative(input_error, "input_error")
    u_bound = _exact_nonnegative(u_norm_upper, "u_norm_upper")
    e_bound = _exact_nonnegative(e_norm_upper, "e_norm_upper")
    q_bound = _exact_nonnegative(polynomial_norm_upper, "polynomial_norm_upper")
    if u_bound > 1 or e_bound > Fraction(1, 2) or q_bound > 1:
        raise ValueError("operator norm caps exceed the proven U/E/Q_m contraction contract")

    weights = [u_bound * e_bound ** (iterations - 1 - stage)
               for stage in range(1, iterations)]
    stage_contributions = [weight * residual
                           for weight, residual in zip(weights, residuals)]
    total = output_bound + sum(stage_contributions, Fraction(0)) + q_bound * input_bound
    return {
        "iterations": iterations,
        "stage_weights_exact": weights,
        "stage_residuals_exact": residuals,
        "stage_contributions_exact": stage_contributions,
        "output_residual_exact": output_bound,
        "input_error_exact": input_bound,
        "total_uniform_root_error_exact": total,
        "uniform_bound_scope": uniform_bound_scope,
        "identity": "r_out + U*sum_j E^(m-1-j)*r_j + Q_m*delta_v",
        "assumptions": "||U||<=1; ||E||<=1/2; ||Q_m||<=1; all residuals uniform operator-norm bounds",
    }


def apply_local_fixed_neumann_smear_factorized(
    apply_y: ApplyY,
    vector: object,
    site_controls: object,
    *,
    iterations: int,
    ncolor: int = 3,
) -> np.ndarray:
    """Apply the local ``Σ R_i D_i R_i`` smear with the fixed Neumann root.

    The three even factors are exact low-degree polynomials in Y.  The two odd
    terms share ``Q_m(U)`` through ``Q_m K Q_m`` while preserving the order of
    the local noncommuting controls:

      ``K=(I-Y)D1(I-Y)+Y D3 Y``.

    Under the exact assumptions ``0<=Y<=I`` and ``0<=D_i<=I``, this operator
    is positive and contractive.  This function only implements binary64
    actions; it does not certify those assumptions or runtime residuals.
    """
    if (isinstance(iterations, (bool, np.bool_))
            or not isinstance(iterations, (int, np.integer)) or int(iterations) < 1):
        raise ValueError("iterations must be a positive integer")
    iterations = int(iterations)
    value = np.asarray(vector)
    raw_controls = np.asarray(site_controls)
    if raw_controls.dtype.kind not in "iuf" or np.iscomplexobj(raw_controls):
        raise ValueError("site_controls must be real integer or floating values")
    controls = raw_controls.astype(np.float64, copy=False)
    if (value.ndim not in (1, 2) or value.shape[0] == 0
            or not np.isfinite(value).all()):
        raise ValueError("vector must be a finite vector or multiple-RHS matrix")
    if (isinstance(ncolor, (bool, np.bool_))
            or not isinstance(ncolor, (int, np.integer)) or int(ncolor) < 1):
        raise ValueError("ncolor must be a positive integer")
    ncolor = int(ncolor)
    if (controls.ndim != 4 or controls.shape[0] != DEGREE + 1
            or int(np.prod(controls.shape[1:])) * ncolor != value.shape[0]
            or not np.isfinite(controls).all() or np.any(controls < 0.0)
            or np.any(controls > 1.0) or not np.all(controls[DEGREE] == 1.0)):
        raise ValueError("site_controls must be finite in [0,1], dimension-matched, with D4=I")

    def apply_y_checked(argument: np.ndarray) -> np.ndarray:
        return _apply_y_checked(apply_y, argument)

    diagonal = [np.repeat(controls[index].reshape(-1), ncolor)
                for index in range(DEGREE + 1)]
    if value.ndim == 2:
        diagonal = [entry[:, None] for entry in diagonal]

    def apply_one_minus_y(argument: np.ndarray) -> np.ndarray:
        return argument - apply_y_checked(argument)

    def apply_r0(argument: np.ndarray) -> np.ndarray:
        return apply_one_minus_y(apply_one_minus_y(argument))

    def apply_r2(argument: np.ndarray) -> np.ndarray:
        return math.sqrt(6.0) * apply_y_checked(apply_one_minus_y(argument))

    def apply_r4(argument: np.ndarray) -> np.ndarray:
        return apply_y_checked(apply_y_checked(argument))

    dtype = np.result_type(value.dtype, np.complex128)
    result = np.zeros_like(value, dtype=dtype)
    for index, apply_r in ((0, apply_r0), (2, apply_r2), (4, apply_r4)):
        right = apply_r(value)
        result += apply_r(diagonal[index] * right)

    root_right = apply_sqrt_u_fixed_neumann(
        apply_y_checked, value, iterations=iterations,
    )
    k_right = apply_one_minus_y(
        diagonal[1] * apply_one_minus_y(root_right)
    )
    y_root = apply_y_checked(root_right)
    k_right += apply_y_checked(diagonal[3] * y_root)
    result += apply_sqrt_u_fixed_neumann(
        apply_y_checked, k_right, iterations=iterations,
    )
    return result
