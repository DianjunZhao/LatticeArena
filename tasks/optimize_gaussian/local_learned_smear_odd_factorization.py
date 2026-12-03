"""D11 degree-four Bernstein root factorization and matrix-free candidate.

The odd Bernstein square-root terms share sqrt(U), U=4Y(I-Y). This module
evaluates those two appearances with a scalar lower Bernstein polynomial and
keeps the even terms as exact low-degree polynomials in Y. Runtime arithmetic
is binary64 and is diagnostic; the exact-arithmetic positivity/contraction
statement is recorded separately from runtime certification.
"""
from __future__ import annotations

import math
from typing import Callable

import numpy as np

from .local_learned_smear import DEGREE
from .local_learned_smear_clenshaw import (
    _positive_degree,
    bernstein_sqrt_chebyshev_coefficients,
    bernstein_sqrt_clenshaw_parameters,
)


ApplyY = Callable[[np.ndarray], np.ndarray]


def _apply_y_checked(apply_y: ApplyY, value: np.ndarray) -> np.ndarray:
    result = np.asarray(apply_y(value))
    if result.shape != value.shape or not np.isfinite(result).all():
        raise ValueError("apply_y must return a finite array matching the input shape")
    return result


def apply_sqrt_u_bernstein_clenshaw(
    apply_y: ApplyY,
    vector: object,
    *,
    degree: int,
) -> np.ndarray:
    """Apply the degree-d Bernstein lower polynomial to ``sqrt(U)``, U=4Y(I-Y).

    The exact polynomial uses the same rational Bernstein controls as the
    existing D11 Clenshaw helper. Each recurrence stage applies U through two
    Y calls. Float64 recurrence and Y-action rounding are not certified.
    """
    degree = _positive_degree(degree)
    value = np.asarray(vector)
    if value.ndim not in (1, 2) or value.shape[0] == 0 or not np.isfinite(value).all():
        raise ValueError("vector must be a finite nonempty vector or multiple-RHS matrix")
    coefficients = np.asarray(
        [float(item) for item in bernstein_sqrt_chebyshev_coefficients(degree)],
        dtype=np.float64,
    )

    def apply_z(argument: np.ndarray) -> np.ndarray:
        y_argument = _apply_y_checked(apply_y, argument)
        y2_argument = _apply_y_checked(apply_y, y_argument)
        u_argument = 4.0 * (y_argument - y2_argument)
        return 2.0 * u_argument - argument

    dtype = np.result_type(value.dtype, np.float64)
    b_next = np.zeros_like(value, dtype=dtype)
    b_next2 = np.zeros_like(value, dtype=dtype)
    for k in range(degree, 0, -1):
        if k == degree:
            current = coefficients[k] * value
        else:
            current = 2.0 * apply_z(b_next) - b_next2 + coefficients[k] * value
        b_next2, b_next = b_next, current
    return apply_z(b_next) - b_next2 + coefficients[0] * value


def apply_local_bernstein_smear_factorized_clenshaw(
    apply_y: ApplyY,
    vector: object,
    site_controls: object,
    *,
    degree: int,
    ncolor: int = 3,
) -> np.ndarray:
    """Apply the factorized degree-four local positive-smear candidate.

    For ``D_i`` diagonal local controls and Hermitian contraction ``Y``, write

      R0=(I-Y)^2, R1=(I-Y)sqrt(U), R2=sqrt(6)Y(I-Y),
      R3=Y sqrt(U), R4=Y^2, U=4Y(I-Y).

    Then ``R1 D1 R1 + R3 D3 R3 = sqrt(U) K sqrt(U)`` with
    ``K=(I-Y)D1(I-Y)+Y D3 Y``. This saves eight square-root operator actions.
    In exact arithmetic, the scalar Bernstein lower polynomial ``p_d`` obeys
    ``0<=p_d(U)<=sqrt(U)``.  For each term, ``A D_i A <= A^2`` when
    ``0<=D_i<=I``; since ``p_d(U)`` commutes with the polynomial factors in Y,
    each approximate term is bounded by its corresponding ``R_i^2`` and
    ``sum_i R_i^2=I``.  This proves positivity and contraction, but does not
    imply Loewner ordering against the original weighted smear when ``D_i``
    does not commute with the root approximation.
    """
    degree = _positive_degree(degree)
    value = np.asarray(vector)
    raw_controls = np.asarray(site_controls)
    if raw_controls.dtype.kind not in "iuf" or np.iscomplexobj(raw_controls):
        raise ValueError("site_controls must be real integer or floating values")
    controls = raw_controls.astype(np.float64, copy=False)
    if (value.ndim not in (1, 2) or value.shape[0] == 0
            or not np.isfinite(value).all()):
        raise ValueError("vector must be a finite vector or multiple-RHS matrix")
    if (isinstance(ncolor, (bool, np.bool_)) or not isinstance(ncolor, (int, np.integer))
            or int(ncolor) < 1):
        raise ValueError("ncolor must be a positive integer")
    ncolor = int(ncolor)
    if (controls.ndim != 4 or controls.shape[0] != DEGREE + 1
            or int(np.prod(controls.shape[1:])) * ncolor != value.shape[0]
            or not np.isfinite(controls).all() or np.any(controls < 0.0)
            or np.any(controls > 1.0) or not np.all(controls[DEGREE] == 1.0)):
        raise ValueError("site_controls must be finite in [0,1], dimension-matched, with D4=I")

    apply_y_raw = apply_y

    def apply_y_checked(argument: np.ndarray) -> np.ndarray:
        return _apply_y_checked(apply_y_raw, argument)

    diagonal = [np.repeat(controls[i].reshape(-1), ncolor) for i in range(DEGREE + 1)]
    if value.ndim == 2:
        diagonal = [item[:, None] for item in diagonal]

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

    root_right = apply_sqrt_u_bernstein_clenshaw(
        apply_y_checked, value, degree=degree,
    )
    k_right = apply_one_minus_y(
        diagonal[1] * apply_one_minus_y(root_right)
    )
    y_root = apply_y_checked(root_right)
    k_right += apply_y_checked(diagonal[3] * y_root)
    result += apply_sqrt_u_bernstein_clenshaw(
        apply_y_checked, k_right, degree=degree,
    )
    return result


def factorized_clenshaw_parameters(degree: int) -> dict[str, float | int | str | bool]:
    """Return conditional scalar-error and Y-application accounting.

    The analytic operator error is ``2 epsilon`` when ``p_d`` is evaluated as
    the exact lower Bernstein polynomial. The returned scalar epsilon is the
    existing bound including control/coefficient conversion error, so the
    coefficient-converted polynomial bound is ``2 epsilon + epsilon**2``.
    Runtime Clenshaw/Y rounding remains outside this scalar bound.
    """
    parameters = bernstein_sqrt_clenshaw_parameters(degree)
    epsilon = float(parameters["sqrt_sup_error_upper_exact_polynomial"])
    return {
        "degree": int(degree),
        "sqrt_sup_error_upper": epsilon,
        "exact_rational_polynomial_smear_error_upper": 2.0 * epsilon,
        "coefficient_converted_polynomial_smear_error_upper": 2.0 * epsilon + epsilon * epsilon,
        "y_applications_per_smear_vector": 4 * int(degree) + 16,
        "y_applications_per_gaussian_sandwich_vector": 4 * int(degree) + 20,
        "baseline_clenshaw_y_applications_per_smear_vector": 40 * int(degree),
        "runtime_rounding_certified": False,
        "exact_arithmetic_contraction_claim": True,
    }
