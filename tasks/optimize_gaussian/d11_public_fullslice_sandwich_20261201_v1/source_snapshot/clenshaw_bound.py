"""Exact local-residual audit for the degree-four Clenshaw recurrence.

This helper accepts only a small dense real-symmetric CPU operator. It treats
stored float64 inputs as exact dyadic rationals, measures each actual NumPy
update's local residual against exact arithmetic, and propagates those residuals
through the Chebyshev response. It is a method/implementation screen, not a
production sparse-operator or GPU rounding certificate.
"""
from __future__ import annotations

import math
from fractions import Fraction
from typing import Any

import numpy as np

from tasks.optimize_gaussian.chebyshev_baseline import (
    DEGREE,
    _clenshaw_apply,
    bernstein_to_chebyshev,
    validate_control_points,
)


def _qfloat(value: float) -> Fraction:
    return Fraction.from_float(float(value))


def _sqrt_upper(value: Fraction, digits: int = 48) -> Fraction:
    if value < 0:
        raise ValueError("squared norm cannot be negative")
    if value == 0:
        return Fraction(0)
    scale = 10**digits
    q_floor = value.numerator * scale * scale // value.denominator
    root = math.isqrt(q_floor)
    upper = Fraction(root + 1, scale)
    if upper * upper <= value:
        raise ArithmeticError("rational norm upper endpoint failed")
    return upper


def _fraction_matrix(values: np.ndarray) -> list[list[Fraction]]:
    return [[_qfloat(values[i, j]) for j in range(values.shape[1])]
            for i in range(values.shape[0])]


def _fraction_vector(values: np.ndarray) -> list[Fraction]:
    return [_qfloat(value) for value in values]


def _matvec(matrix: list[list[Fraction]], vector: list[Fraction]) -> list[Fraction]:
    return [sum((entry * value for entry, value in zip(row, vector)), Fraction(0))
            for row in matrix]


def _matmul(left: list[list[Fraction]], right: list[list[Fraction]]) -> list[list[Fraction]]:
    rows, inner, cols = len(left), len(right), len(right[0])
    if len(left[0]) != inner:
        raise ValueError("exact matrix dimensions do not align")
    return [[sum((left[i][k] * right[k][j] for k in range(inner)), Fraction(0))
             for j in range(cols)] for i in range(rows)]


def _identity(n: int) -> list[list[Fraction]]:
    return [[Fraction(int(i == j)) for j in range(n)] for i in range(n)]


def _chebyshev_matrices(matrix: list[list[Fraction]], degree: int) -> list[list[list[Fraction]]]:
    values = [_identity(len(matrix))]
    if degree == 0:
        return values
    values.append(matrix)
    for _ in range(2, degree + 1):
        product = _matmul(matrix, values[-1])
        values.append([
            [2 * product[i][j] - values[-2][i][j] for j in range(len(matrix))]
            for i in range(len(matrix))
        ])
    return values


def _chebyshev_scalar_bounds(spectral_norm_upper: Fraction, degree: int) -> list[Fraction]:
    if spectral_norm_upper < 1:
        raise ValueError("spectral_norm_upper must be at least one")
    values = [Fraction(1)]
    if degree >= 1:
        values.append(spectral_norm_upper)
    for _ in range(2, degree + 1):
        values.append(2 * spectral_norm_upper * values[-1] - values[-2])
    return values


def _transform_controls_exact(controls: list[Fraction]) -> list[Fraction]:
    numerators = (
        (35, 20, 18, 20, 35),
        (-56, -16, 0, 16, 56),
        (28, -16, -24, -16, 28),
        (-8, 16, 0, -16, 8),
        (1, -4, 6, -4, 1),
    )
    return [sum((Fraction(value, 128) * controls[j]
                 for j, value in enumerate(row)), Fraction(0))
            for row in numerators]


def audit_clenshaw_rounding(
    controls: Any,
    operator: Any,
    field: Any,
) -> dict[str, Any]:
    """Compare stored float64 Clenshaw output with an exact Fraction target."""
    b = validate_control_points(controls)
    x = np.asarray(operator)
    psi = np.asarray(field)
    if (x.ndim != 2 or x.shape[0] != x.shape[1] or x.shape[0] < 1
            or not np.issubdtype(x.dtype, np.floating)
            or not np.isfinite(x).all()):
        raise ValueError("operator must be a finite real floating-point square matrix")
    if psi.shape != (x.shape[0],) or not np.issubdtype(psi.dtype, np.floating) or not np.isfinite(psi).all():
        raise ValueError("field must be a finite real floating-point vector matching the operator")
    x = x.astype(np.float64, copy=False)
    psi = psi.astype(np.float64, copy=False)
    if not np.array_equal(x, x.T):
        raise ValueError("operator must be exactly symmetric in its stored float64 values")

    row_sums = [sum((_qfloat(abs(value)) for value in row), Fraction(0)) for row in x]
    spectral_norm_upper = max(Fraction(1), *row_sums)
    x_exact = _fraction_matrix(x)
    psi_exact = _fraction_vector(psi)
    coefficients = bernstein_to_chebyshev(b)
    coefficient_exact = [_qfloat(value) for value in coefficients]
    coefficient_target = _transform_controls_exact([_qfloat(value) for value in b])
    coefficient_delta = [actual - target for actual, target in zip(coefficient_exact, coefficient_target)]

    x_apply = lambda vector: x @ vector
    b_plus_1 = np.zeros_like(psi)
    b_plus_2 = np.zeros_like(psi)
    local_residuals: dict[int, list[Fraction]] = {}
    for k in range(DEGREE, 0, -1):
        computed = 2.0 * x_apply(b_plus_1) - b_plus_2 + coefficients[k] * psi
        exact_operands_1 = _fraction_vector(b_plus_1)
        exact_operands_2 = _fraction_vector(b_plus_2)
        exact_update = [
            2 * value_x - old + coefficient * value_psi
            for value_x, old, coefficient, value_psi in zip(
                _matvec(x_exact, exact_operands_1), exact_operands_2,
                [coefficient_exact[k]] * len(psi_exact), psi_exact,
            )
        ]
        local_residuals[k] = [value - exact for value, exact in
                              zip(_fraction_vector(computed), exact_update)]
        b_plus_2, b_plus_1 = b_plus_1, computed

    computed_output = x_apply(b_plus_1) - b_plus_2 + coefficients[0] * psi
    baseline_output = _clenshaw_apply(coefficients, x_apply, psi)
    if not np.array_equal(computed_output, baseline_output):
        raise ArithmeticError("instrumented recurrence differs from production CPU Clenshaw helper")
    exact_final = [
        value_x - old + coefficient_exact[0] * value_psi
        for value_x, old, value_psi in zip(
            _matvec(x_exact, _fraction_vector(b_plus_1)),
            _fraction_vector(b_plus_2), psi_exact,
        )
    ]
    local_residuals[0] = [value - exact for value, exact in
                          zip(_fraction_vector(computed_output), exact_final)]

    t_matrices = _chebyshev_matrices(x_exact, DEGREE)
    stored_polynomial = [Fraction(0)] * len(psi_exact)
    target_polynomial = [Fraction(0)] * len(psi_exact)
    propagated_local = [Fraction(0)] * len(psi_exact)
    for k in range(DEGREE + 1):
        stored_response = _matvec(t_matrices[k], psi_exact)
        for i in range(len(psi_exact)):
            stored_polynomial[i] += coefficient_exact[k] * stored_response[i]
            target_polynomial[i] += coefficient_target[k] * stored_response[i]
        error_response = _matvec(t_matrices[k], local_residuals[k])
        propagated_local = [a + c for a, c in zip(propagated_local, error_response)]

    actual_error = [value - target for value, target in
                    zip(_fraction_vector(computed_output), target_polynomial)]
    coefficient_response = [
        sum((coefficient_delta[k] * _matvec(t_matrices[k], psi_exact)[i]
             for k in range(DEGREE + 1)), Fraction(0))
        for i in range(len(psi_exact))
    ]
    if actual_error != [a + c for a, c in zip(propagated_local, coefficient_response)]:
        raise ArithmeticError("Clenshaw local-error identity failed exact replay")

    scalar_bounds = _chebyshev_scalar_bounds(spectral_norm_upper, DEGREE)
    residual_norm_upper = {
        k: _sqrt_upper(sum((component * component for component in local_residuals[k]), Fraction(0)))
        for k in range(DEGREE + 1)
    }
    step_contributions = [scalar_bounds[k] * residual_norm_upper[k]
                          for k in range(DEGREE + 1)]
    local_error_bound = sum(step_contributions, Fraction(0))
    psi_norm_upper = _sqrt_upper(sum((component * component for component in psi_exact), Fraction(0)))
    coefficient_bound = sum((abs(coefficient_delta[k]) * scalar_bounds[k] * psi_norm_upper
                             for k in range(DEGREE + 1)), Fraction(0))
    total_bound = local_error_bound + coefficient_bound
    actual_error_squared = sum((component * component for component in actual_error), Fraction(0))
    actual_error_norm_upper = _sqrt_upper(actual_error_squared)
    if actual_error_squared > total_bound * total_bound:
        raise ArithmeticError("exact output error exceeds the propagated Clenshaw bound")

    return {
        "status": "CONDITIONAL_EXACT_DYADIC_CLENSHAW_BOUND",
        "operator_norm_upper": spectral_norm_upper,
        "chebyshev_scalar_bounds": scalar_bounds,
        "local_residual_vectors": local_residuals,
        "local_residual_norm_upper": residual_norm_upper,
        "step_error_contributions": step_contributions,
        "local_error_bound": local_error_bound,
        "coefficient_rounding_delta": coefficient_delta,
        "coefficient_error_bound": coefficient_bound,
        "total_error_bound": total_bound,
        "actual_error_squared": actual_error_squared,
        "actual_error_norm_upper": actual_error_norm_upper,
        "actual_output": computed_output,
        "exact_target_output": target_polynomial,
        "error_identity_verified": True,
        "bound_contains_exact_output": True,
        "assumptions": [
            "operator is the exact real-symmetric matrix of its stored float64 entries",
            "operator_norm_upper is certified by the symmetric infinity-norm row-sum bound",
            "field and controls are their stored float64 dyadic values",
            "each actual NumPy Clenshaw update is compared with exact Fraction arithmetic",
            "external link/H construction error and GPU/MPI kernel differences are excluded",
        ],
    }


def to_jsonable(value: Any) -> Any:
    if isinstance(value, Fraction):
        return f"{value.numerator}/{value.denominator}"
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, dict):
        return {str(key): to_jsonable(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [to_jsonable(item) for item in value]
    if isinstance(value, np.generic):
        return value.item()
    return value
