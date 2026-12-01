"""Exact-dyadic end-to-end CPU error audit for G^m P4(H) G^m."""
from __future__ import annotations

from fractions import Fraction
from typing import Any

import numpy as np

from tasks.optimize_gaussian.chebyshev_baseline import (
    _prepare_hopping_cpu,
    apply_gaussian_sandwich_cpu,
    apply_hopping_filter_cpu,
    validate_control_points,
)
from tasks.optimize_gaussian.d11_clenshaw_rounding_bound import (
    _qfloat,
    _sqrt_upper,
    _transform_controls_exact,
)
from tasks.optimize_gaussian.d11_matrix_free_clenshaw_rounding import (
    QComplex,
    _c_identity,
    _c_matmul,
    _c_matvec,
    _cadd,
    _cconj,
    _cscale,
    _csub,
    _chebyshev_complex_matrices,
    _qcomplex,
    _qvector_from_array,
    exact_periodic_hopping_x,
)
from tasks.optimize_gaussian.kernels import apply_kernel


def _cvector_sub(left: list[QComplex], right: list[QComplex]) -> list[QComplex]:
    return [_csub(a, b) for a, b in zip(left, right)]


def _cvector_add(left: list[QComplex], right: list[QComplex]) -> list[QComplex]:
    return [(a[0] + b[0], a[1] + b[1]) for a, b in zip(left, right)]


def _exact_unitary(link: np.ndarray) -> bool:
    q = [[_qcomplex(link[i, j]) for j in range(3)] for i in range(3)]
    for i in range(3):
        for j in range(3):
            value = (Fraction(0), Fraction(0))
            for k in range(3):
                value = _cvector_add([value], [_cmul_local(_cconj(q[k][i]), q[k][j])])[0]
            expected = (Fraction(int(i == j)), Fraction(0))
            if value != expected:
                return False
    return True


def _cmul_local(a: QComplex, b: QComplex) -> QComplex:
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def _poly_apply(
    chebyshev: list[list[list[QComplex]]],
    coefficients: list[Fraction],
    vector: list[QComplex],
) -> list[QComplex]:
    result = [(Fraction(0), Fraction(0)) for _ in vector]
    for k, coefficient in enumerate(coefficients):
        response = _c_matvec(chebyshev[k], vector)
        result = [_cvector_add([value], [_cscale(term, coefficient)])[0]
                  for value, term in zip(result, response)]
    return result


def _matrix_power_apply(
    matrix: list[list[QComplex]], vector: list[QComplex], power: int,
) -> list[QComplex]:
    result = vector
    for _ in range(power):
        result = _c_matvec(matrix, result)
    return result


def _vector_norm_upper(vector: list[QComplex]) -> Fraction:
    squared = sum((value[0]**2 + value[1]**2 for value in vector), Fraction(0))
    return _sqrt_upper(squared)


def audit_gaussian_sandwich_rounding(
    controls: Any,
    links: Any,
    field: Any,
    *,
    alpha: float,
    steps: int,
) -> dict[str, Any]:
    """Measure and bound full stored-input CPU error against exact G^m P4 G^m."""
    b = validate_control_points(controls)
    raw_links = np.asarray(links)
    raw_field = np.asarray(field)
    if (raw_links.dtype not in (np.dtype(np.complex64), np.dtype(np.complex128))
            or not np.isfinite(raw_links).all()):
        raise ValueError("links must be finite complex64/complex128")
    if (raw_field.dtype not in (np.dtype(np.complex64), np.dtype(np.complex128))
            or not np.isfinite(raw_field).all()):
        raise ValueError("field must be finite complex64/complex128")
    if (isinstance(steps, (bool, np.bool_)) or not isinstance(steps, (int, np.integer))
            or steps < 0):
        raise ValueError("steps must be a nonnegative integer")
    alpha_float = float(alpha)
    if not np.isfinite(alpha_float):
        raise ValueError("alpha must be finite")
    alpha_q = _qfloat(alpha_float)
    exact = exact_periodic_hopping_x(raw_links)
    stored_links = exact["stored_links"]
    if not all(_exact_unitary(link) for link in stored_links.reshape(-1, 3, 3)):
        raise ValueError("exact G-sandwich audit requires exactly unitary stored links")
    u, psi = _prepare_hopping_cpu(raw_links, raw_field, 1e-10)
    if psi.shape[:3] != exact["spatial_shape"] or psi.shape[-1] != 1:
        raise ValueError("field and link shapes must agree and use one right-hand side")

    x_matrix = exact["matrix"]
    n = exact["dimension"]
    six_alpha = 6 * alpha_q
    identity = _c_identity(n)
    g_matrix = [[
        _cadd(identity[i][j], _cscale(x_matrix[i][j], six_alpha))
        for j in range(n)
    ] for i in range(n)]
    chebyshev = _chebyshev_complex_matrices(x_matrix, 4)
    control_exact = [_qfloat(float(value)) for value in b]
    coefficient_exact = _transform_controls_exact(control_exact)
    psi_q = _qvector_from_array(psi)

    alpha_field = np.full((3, *psi.shape[:3]), alpha_float, dtype=np.float64)
    pre = psi
    pre_residuals: list[list[QComplex]] = []
    for _ in range(int(steps)):
        next_pre = apply_kernel(pre, u, alpha_field)
        residual = _cvector_sub(
            _qvector_from_array(next_pre),
            _c_matvec(g_matrix, _qvector_from_array(pre)),
        )
        pre_residuals.append(residual)
        pre = next_pre

    pre_exact = _matrix_power_apply(g_matrix, psi_q, int(steps))
    pre_difference = _cvector_sub(_qvector_from_array(pre), pre_exact)
    pre_replayed = [(Fraction(0), Fraction(0)) for _ in range(n)]
    for index, residual in enumerate(pre_residuals):
        propagated = _matrix_power_apply(g_matrix, residual, int(steps) - 1 - index)
        pre_replayed = _cvector_add(pre_replayed, propagated)
    if pre_difference != pre_replayed:
        raise ArithmeticError("pre-G local residual propagation identity failed")

    filtered = apply_hopping_filter_cpu(b, raw_links, pre)
    filter_target = _poly_apply(chebyshev, coefficient_exact, _qvector_from_array(pre))
    filter_difference = _cvector_sub(_qvector_from_array(filtered), filter_target)

    post = filtered
    post_residuals: list[list[QComplex]] = []
    for _ in range(int(steps)):
        next_post = apply_kernel(post, u, alpha_field)
        residual = _cvector_sub(
            _qvector_from_array(next_post),
            _c_matvec(g_matrix, _qvector_from_array(post)),
        )
        post_residuals.append(residual)
        post = next_post

    post_difference = [(Fraction(0), Fraction(0)) for _ in range(n)]
    for index, residual in enumerate(post_residuals):
        propagated = _matrix_power_apply(g_matrix, residual, int(steps) - 1 - index)
        post_difference = _cvector_add(post_difference, propagated)

    public_output = apply_gaussian_sandwich_cpu(
        b, raw_links, raw_field, alpha=alpha_float, steps=int(steps),
    )
    if not np.array_equal(post, public_output):
        raise ArithmeticError("staged sandwich output differs from public CPU helper")

    exact_pre_then_poly = _poly_apply(chebyshev, coefficient_exact, pre_exact)
    exact_target = _matrix_power_apply(g_matrix, exact_pre_then_poly, int(steps))
    actual_output = _qvector_from_array(public_output)
    actual_error = _cvector_sub(actual_output, exact_target)
    propagated_filter = _matrix_power_apply(
        g_matrix,
        _cvector_add(_poly_apply(chebyshev, coefficient_exact, pre_difference),
                     filter_difference),
        int(steps),
    )
    identity_rhs = _cvector_add(propagated_filter, post_difference)
    if actual_error != identity_rhs:
        raise ArithmeticError("full G^m P4 G^m exact error decomposition failed")

    x_norm_upper = exact["row_sum_norm_upper"]
    # Exact unitarity makes X the average of six unitary translations, so ||X||₂<=1.
    g_norm_upper = Fraction(1) + abs(six_alpha)
    pre_norm = _vector_norm_upper(pre_difference)
    filter_norm = _vector_norm_upper(filter_difference)
    post_residual_norms = [_vector_norm_upper(value) for value in post_residuals]
    post_bound = sum((g_norm_upper ** (int(steps) - 1 - index) * norm
                      for index, norm in enumerate(post_residual_norms)), Fraction(0))
    total_bound = (g_norm_upper ** int(steps)) * (pre_norm + filter_norm) + post_bound
    actual_error_norm_upper = _vector_norm_upper(actual_error)
    actual_error_squared = sum((value[0]**2 + value[1]**2 for value in actual_error), Fraction(0))
    if actual_error_squared > total_bound**2:
        raise ArithmeticError("end-to-end sandwich error exceeds stage-propagated bound")

    return {
        "status": "CONDITIONAL_EXACT_DYADIC_GAUSSIAN_SANDWICH_BOUND",
        "operator_dimension": n,
        "spatial_shape_zyx": list(exact["spatial_shape"]),
        "steps_each_side": int(steps),
        "alpha_binary64": alpha_float,
        "exact_link_unitarity_verified": True,
        "x_operator_row_sum_upper": x_norm_upper,
        "x_operator_norm_bound_from_unitary_stencil": Fraction(1),
        "g_operator_norm_upper": g_norm_upper,
        "pre_local_residual_norm_upper": [_vector_norm_upper(value) for value in pre_residuals],
        "pre_difference_norm_upper": pre_norm,
        "filter_difference_norm_upper": filter_norm,
        "post_local_residual_norm_upper": post_residual_norms,
        "post_difference_norm_upper": _vector_norm_upper(post_difference),
        "post_propagation_bound": post_bound,
        "actual_error_norm_upper": actual_error_norm_upper,
        "total_error_bound": total_bound,
        "actual_error_squared": actual_error_squared,
        "error_decomposition_verified": True,
        "bound_contains_exact_output": True,
        "assumptions": [
            "captured complex128 synthetic links and field are exact dyadic values",
            "links pass exact U-dagger-U=I checks; SU(3) determinant is checked in the fixture tests",
            "periodic (z,y,x) CPU kernel, one RHS, and the requested finite G-step count are used",
            "P4 is a positive contraction on y=(X+I)/2 in [0,1] under the exact-unitary stencil",
            "no production source authentication, GPU/MPI arithmetic, or physical score is implied",
        ],
    }
