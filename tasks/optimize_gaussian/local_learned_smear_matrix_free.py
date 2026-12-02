"""Matrix-free Bernstein-polynomial square-root action for the D11 toy.

For a positive contraction ``B``, the degree-d Bernstein polynomial of
``sqrt(x)`` obeys ``0 <= b_d(B) <= sqrt(B)`` and is exact at 0 and 1. The
de Casteljau recurrence evaluates it using only matrix-vector applications of
``B``. Thus every symmetric sandwich ``b_d(B_i) D_i b_d(B_i)`` is positive and
bounded above by ``B_i`` in exact arithmetic, preserving both the total
contraction and the ``D4=I`` endpoint. Floating-point execution still needs
an outward error receipt before production use.
"""
from __future__ import annotations

from fractions import Fraction
import math
from math import isqrt
from typing import Callable

import numpy as np

from .local_learned_smear import DEGREE


ApplyY = Callable[[np.ndarray], np.ndarray]
_BOUND_SCALE = 10**24


def _positive_degree(degree: int) -> int:
    if isinstance(degree, (bool, np.bool_)) or not isinstance(degree, (int, np.integer)):
        raise ValueError("polynomial degree must be a positive integer")
    degree = int(degree)
    if degree < 1:
        raise ValueError("polynomial degree must be a positive integer")
    return degree


def _fraction_to_float_up(value: Fraction) -> float:
    rounded = float(value)
    if Fraction.from_float(rounded) < value:
        rounded = math.nextafter(rounded, math.inf)
    return rounded


def bernstein_sqrt_parameters(degree: int) -> dict[str, float | int]:
    """Return a rational upper bound on sqrt approximation error and cost.

    For ``Z ~ Binomial(d,x)/d``, ``b_d(x)=E[sqrt(Z)] <= sqrt(x)`` by Jensen.
    A split at ``x=1/(2d)`` plus the tangent-line remainder for sqrt gives
    ``0 <= sqrt(x)-b_d(x) <= 1/sqrt(2d)`` uniformly on [0,1]. The integer-root
    rational below rounds this bound upward before conversion to binary64.
    """
    degree = _positive_degree(degree)
    scale = _BOUND_SCALE
    denominator = isqrt(2 * degree * scale * scale)
    delta = Fraction(scale, denominator)
    operator_error = 10 * delta
    sandwich_error = Fraction(16, 1) ** 4 * operator_error
    return {
        "degree": degree,
        "sqrt_sup_error_upper": _fraction_to_float_up(delta),
        "smear_operator_error_upper": _fraction_to_float_up(operator_error),
        "gaussian_sandwich_error_upper": _fraction_to_float_up(sandwich_error),
        "y_matvecs_per_smear_vector": 20 * degree * (degree + 1),
        "y_matvecs_per_gaussian_sandwich_vector": 20 * degree * (degree + 1) + 4,
    }


def _apply_bernstein_block(apply_y: ApplyY, vector: np.ndarray, index: int) -> np.ndarray:
    """Apply ``B_i(Y)=C(4,i)Y^i(I-Y)^(4-i)`` using four Y calls."""
    work = np.asarray(vector)
    for _ in range(DEGREE - index):
        image = np.asarray(apply_y(work))
        if image.shape != work.shape or not np.isfinite(image).all():
            raise ValueError("apply_y must return a finite array matching the input shape")
        work = work - image
    for _ in range(index):
        work = np.asarray(apply_y(work))
        if work.shape != np.asarray(vector).shape or not np.isfinite(work).all():
            raise ValueError("apply_y must return a finite array matching the input shape")
    return math.comb(DEGREE, index) * work


def apply_sqrt_bernstein_polynomial(
    apply_y: ApplyY,
    vector: object,
    *,
    index: int,
    degree: int,
) -> np.ndarray:
    """Apply the degree-d Bernstein approximation to ``sqrt(B_i(Y))``.

    The de Casteljau recurrence uses the Bernstein control points
    ``sqrt(k/d)``. It is stable for this toy and costs ``2*d*(d+1)`` Y actions
    per root-vector application because each ``B_i(Y)`` action uses four Y
    actions.
    """
    degree = _positive_degree(degree)
    if isinstance(index, (bool, np.bool_)) or not isinstance(index, (int, np.integer)):
        raise ValueError("Bernstein index must be an integer in [0,4]")
    index = int(index)
    if not 0 <= index <= DEGREE:
        raise ValueError("Bernstein index must be an integer in [0,4]")
    value = np.asarray(vector)
    if value.ndim < 1 or not np.isfinite(value).all():
        raise ValueError("vector must be a finite array with at least one dimension")

    control_values = [math.sqrt(k / degree) * value for k in range(degree + 1)]
    for remaining in range(degree, 0, -1):
        for k in range(remaining):
            lower = control_values[k]
            upper = control_values[k + 1]
            control_values[k] = lower + _apply_bernstein_block(
                apply_y, upper - lower, index,
            )
    return control_values[0]


def apply_local_bernstein_smear(
    apply_y: ApplyY,
    vector: object,
    site_controls: object,
    *,
    degree: int,
    ncolor: int = 3,
) -> np.ndarray:
    """Apply the matrix-free local positive contraction to one or more vectors.

    ``vector`` may have shape ``(dimension,)`` or ``(dimension, nrhs)``. Each
    site control is repeated over ``ncolor`` adjacent color components, matching
    the dense toy's site-major/color-minor basis convention.
    """
    degree = _positive_degree(degree)
    value = np.asarray(vector)
    raw_controls = np.asarray(site_controls)
    if (raw_controls.dtype.kind not in "iuf" or np.iscomplexobj(raw_controls)):
        raise ValueError("site_controls must be real integer or floating values")
    controls = raw_controls.astype(np.float64, copy=False)
    if (value.ndim not in (1, 2) or value.shape[0] == 0
            or not np.isfinite(value).all()):
        raise ValueError("vector must be a finite vector or a finite multiple-RHS matrix")
    if (isinstance(ncolor, (bool, np.bool_)) or not isinstance(ncolor, (int, np.integer))
            or int(ncolor) < 1):
        raise ValueError("ncolor must be a positive integer")
    ncolor = int(ncolor)
    if (controls.ndim != 4 or controls.shape[0] != DEGREE + 1
            or int(np.prod(controls.shape[1:])) * ncolor != value.shape[0]
            or not np.isfinite(controls).all() or np.any(controls < 0.0)
            or np.any(controls > 1.0) or not np.all(controls[DEGREE] == 1.0)):
        raise ValueError("site_controls must be finite in [0,1], dimension-matched, with D4=I")

    out = np.zeros_like(value, dtype=np.result_type(value.dtype, np.complex128))
    for index in range(DEGREE + 1):
        right = apply_sqrt_bernstein_polynomial(
            apply_y, value, index=index, degree=degree,
        )
        diagonal = np.repeat(controls[index].reshape(-1), ncolor)
        if right.ndim == 2:
            diagonal = diagonal[:, None]
        weighted = diagonal * right
        out += apply_sqrt_bernstein_polynomial(
            apply_y, weighted, index=index, degree=degree,
        )
    return out


def apply_gaussian_sandwich(
    apply_y: ApplyY,
    vector: object,
    site_controls: object,
    *,
    degree: int,
    ncolor: int = 3,
) -> np.ndarray:
    """Apply ``G^2 P_d G^2`` with ``G=0.4I+1.2Y`` using four extra Y calls."""
    value = np.asarray(vector)

    def apply_g(argument):
        return 0.4 * argument + 1.2 * apply_y(argument)

    right = apply_g(apply_g(value))
    middle = apply_local_bernstein_smear(
        apply_y, right, site_controls, degree=degree, ncolor=ncolor,
    )
    return apply_g(apply_g(middle))
