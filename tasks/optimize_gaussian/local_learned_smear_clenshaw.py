"""O(d) Chebyshev-Clenshaw evaluation of the D11 Bernstein sqrt polynomial.

The scalar polynomial is still a Bernstein lower approximation to sqrt(x),
with rational controls rounded downward.  Its exact rational power/Chebyshev
coefficients are constructed here; only the recurrence coefficients are
converted to binary64 for execution.  This preserves the exact-arithmetic
polynomial contract, but does not by itself certify floating-point execution.
"""
from __future__ import annotations

from fractions import Fraction
from functools import lru_cache
from math import comb, isqrt
from typing import Callable

import numpy as np

from .local_learned_smear import DEGREE
from .local_learned_smear_matrix_free import _apply_bernstein_block, _positive_degree


ApplyY = Callable[[np.ndarray], np.ndarray]
_CONTROL_SCALE = 10**24


def _lower_sqrt_control(k: int, degree: int) -> Fraction:
    """Return floor(scale*sqrt(k/degree))/scale exactly as a Fraction."""
    if k == 0:
        return Fraction(0)
    if k == degree:
        return Fraction(1)
    radicand_floor = (k * _CONTROL_SCALE * _CONTROL_SCALE) // degree
    return Fraction(isqrt(radicand_floor), _CONTROL_SCALE)


@lru_cache(maxsize=None)
def bernstein_sqrt_chebyshev_coefficients(degree: int) -> tuple[Fraction, ...]:
    """Exact coefficients in ``sum_k c[k] T_k(2x-1)`` for the lower polynomial.

    The controls are rational downward roundings of ``sqrt(k/d)``.  Exact
    Fraction conversion keeps the generated polynomial identical to its
    Bernstein form, whose nonnegative controls establish ``0 <= p(x) <=
    sqrt(x)`` on [0,1].
    """
    degree = _positive_degree(degree)
    controls = tuple(_lower_sqrt_control(k, degree) for k in range(degree + 1))

    # Bernstein basis -> power basis in x, using finite differences.
    power_x = [
        Fraction(comb(degree, j)) * sum(
            (-1) ** (j - k) * comb(j, k) * controls[k]
            for k in range(j + 1)
        )
        for j in range(degree + 1)
    ]

    # Substitute x=(z+1)/2 to get power coefficients in z=2x-1.
    power_z = [
        sum(power_x[j] * comb(j, m) / (2**j) for j in range(m, degree + 1))
        for m in range(degree + 1)
    ]

    # Build T_k(z) in the monomial basis, then triangularly convert power_z.
    chebyshev_power: list[list[Fraction]] = [[Fraction(1)]]
    if degree >= 1:
        chebyshev_power.append([Fraction(0), Fraction(1)])
    for k in range(2, degree + 1):
        previous = chebyshev_power[-1]
        previous2 = chebyshev_power[-2]
        polynomial = [Fraction(0)] * (k + 1)
        for j, coefficient in enumerate(previous):
            polynomial[j + 1] += 2 * coefficient
        for j, coefficient in enumerate(previous2):
            polynomial[j] -= coefficient
        chebyshev_power.append(polynomial)

    remainder = power_z[:]
    coefficients = [Fraction(0)] * (degree + 1)
    for k in range(degree, -1, -1):
        leading = chebyshev_power[k][k] if k else Fraction(1)
        coefficient = remainder[k] / leading
        coefficients[k] = coefficient
        for j, monomial_coefficient in enumerate(chebyshev_power[k]):
            remainder[j] -= coefficient * monomial_coefficient
    if any(remainder):
        raise ArithmeticError("exact power-to-Chebyshev conversion left a remainder")
    return tuple(coefficients)


def bernstein_sqrt_clenshaw_parameters(degree: int) -> dict[str, float | int | str | bool]:
    """Return exact-polynomial bounds and O(d) operator-action accounting.

    The scalar lower controls add at most 1/scale to the usual Bernstein
    approximation error.  The float coefficient conversion error is bounded
    by the L1 sum of exact coefficient conversion errors since |T_k|<=1.
    Runtime Clenshaw and Y-action rounding are deliberately not certified here.
    """
    degree = _positive_degree(degree)
    coefficients = bernstein_sqrt_chebyshev_coefficients(degree)
    float_coefficients = tuple(float(value) for value in coefficients)
    coefficient_error = sum(
        abs(Fraction.from_float(value) - exact)
        for value, exact in zip(float_coefficients, coefficients)
    )
    denominator = isqrt(2 * degree * _CONTROL_SCALE * _CONTROL_SCALE)
    bernstein_error = Fraction(_CONTROL_SCALE, denominator)
    scalar_error = bernstein_error + Fraction(1, _CONTROL_SCALE) + coefficient_error
    # For a coefficient-rounded root R with ||R-sqrt(B)||<=eps, use
    # ||R||<=1+eps and ||RDR-SDS||<=eps + (1+eps)eps. Sum over five terms.
    smear_error = 5 * (2 * scalar_error + scalar_error * scalar_error)
    sandwich_error = Fraction(16, 1) ** 4 * smear_error

    def outward_float(value: Fraction) -> float:
        result = float(value)
        if Fraction.from_float(result) < value:
            result = np.nextafter(result, np.inf).item()
        return result

    return {
        "degree": degree,
        "control_quantization_scale": _CONTROL_SCALE,
        "sqrt_sup_error_upper_exact_polynomial": outward_float(scalar_error),
        "smear_operator_error_upper_exact_polynomial": outward_float(smear_error),
        "gaussian_sandwich_error_upper_exact_polynomial": outward_float(sandwich_error),
        "chebyshev_coefficient_l1": float(sum(abs(value) for value in float_coefficients)),
        "chebyshev_coefficient_rounding_l1_upper": outward_float(coefficient_error),
        "y_operator_applications_per_sqrt_vector": 4 * degree,
        "y_operator_applications_per_smear_vector": 40 * degree,
        "y_operator_applications_per_gaussian_sandwich_vector": 40 * degree + 4,
        "runtime_rounding_certified": False,
        "evaluation": "Chebyshev Clenshaw; d B_i applications per root action",
    }


def apply_sqrt_bernstein_clenshaw(
    apply_y: ApplyY,
    vector: object,
    *,
    index: int,
    degree: int,
) -> np.ndarray:
    """Apply the binary64 Clenshaw recurrence for ``sqrt(B_i(Y))`` lower poly."""
    degree = _positive_degree(degree)
    if isinstance(index, (bool, np.bool_)) or not isinstance(index, (int, np.integer)):
        raise ValueError("Bernstein index must be an integer in [0,4]")
    index = int(index)
    if not 0 <= index <= DEGREE:
        raise ValueError("Bernstein index must be an integer in [0,4]")
    value = np.asarray(vector)
    if value.ndim < 1 or not np.isfinite(value).all():
        raise ValueError("vector must be finite and have at least one dimension")
    coefficients = np.asarray(
        [float(item) for item in bernstein_sqrt_chebyshev_coefficients(degree)],
        dtype=np.float64,
    )

    def apply_z(argument: np.ndarray) -> np.ndarray:
        block = _apply_bernstein_block(apply_y, argument, index)
        return 2.0 * block - argument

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


def apply_local_bernstein_smear_clenshaw(
    apply_y: ApplyY,
    vector: object,
    site_controls: object,
    *,
    degree: int,
    ncolor: int = 3,
) -> np.ndarray:
    """Apply the local positive smear using O(d) Clenshaw root actions."""
    degree = _positive_degree(degree)
    value = np.asarray(vector)
    raw_controls = np.asarray(site_controls)
    if raw_controls.dtype.kind not in "iuf" or np.iscomplexobj(raw_controls):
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

    result = np.zeros_like(value, dtype=np.result_type(value.dtype, np.complex128))
    for index in range(DEGREE + 1):
        root = apply_sqrt_bernstein_clenshaw(
            apply_y, value, index=index, degree=degree,
        )
        diagonal = np.repeat(controls[index].reshape(-1), ncolor)
        if root.ndim == 2:
            diagonal = diagonal[:, None]
        result += apply_sqrt_bernstein_clenshaw(
            apply_y, diagonal * root, index=index, degree=degree,
        )
    return result


def apply_gaussian_sandwich_clenshaw(
    apply_y: ApplyY,
    vector: object,
    site_controls: object,
    *,
    degree: int,
    ncolor: int = 3,
) -> np.ndarray:
    """Apply ``G^2 P_d G^2``; the four outer G actions add four Y calls."""
    value = np.asarray(vector)

    def apply_g(argument: np.ndarray) -> np.ndarray:
        return 0.4 * argument + 1.2 * apply_y(argument)

    right = apply_g(apply_g(value))
    middle = apply_local_bernstein_smear_clenshaw(
        apply_y, right, site_controls, degree=degree, ncolor=ncolor,
    )
    return apply_g(apply_g(middle))
