"""Exact-dyadic rounding audit of the periodic matrix-free CPU hopping path."""
from __future__ import annotations

from fractions import Fraction
from typing import Any

import numpy as np

from tasks.optimize_gaussian.chebyshev_baseline import (
    DEGREE,
    _clenshaw_apply,
    _prepare_hopping_cpu,
    apply_hopping_filter_cpu,
    bernstein_to_chebyshev,
    validate_control_points,
)
from tasks.optimize_gaussian.d11_clenshaw_rounding_bound import (
    _chebyshev_scalar_bounds,
    _sqrt_upper,
    _transform_controls_exact,
    _qfloat,
    to_jsonable,
)
from tasks.optimize_gaussian.features import shift
from tasks.optimize_gaussian.kernels import _divide_complex_by_real, apply_kernel


QComplex = tuple[Fraction, Fraction]


def _qcomplex(value: Any) -> QComplex:
    scalar = complex(value)
    return (_qfloat(float(scalar.real)), _qfloat(float(scalar.imag)))


def _cadd(a: QComplex, b: QComplex) -> QComplex:
    return a[0] + b[0], a[1] + b[1]


def _csub(a: QComplex, b: QComplex) -> QComplex:
    return a[0] - b[0], a[1] - b[1]


def _cmul(a: QComplex, b: QComplex) -> QComplex:
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def _cscale(a: QComplex, scalar: Fraction) -> QComplex:
    return a[0] * scalar, a[1] * scalar


def _cconj(a: QComplex) -> QComplex:
    return a[0], -a[1]


def _cabs_upper(a: QComplex) -> Fraction:
    return _sqrt_upper(a[0] * a[0] + a[1] * a[1])


def _qmatrix_from_array(values: np.ndarray) -> list[list[QComplex]]:
    return [[_qcomplex(values[i, j]) for j in range(values.shape[1])]
            for i in range(values.shape[0])]


def _qvector_from_array(values: np.ndarray) -> list[QComplex]:
    return [_qcomplex(value) for value in values.reshape(-1)]


def _c_matvec(matrix: list[list[QComplex]], vector: list[QComplex]) -> list[QComplex]:
    return [
        (sum(((_cmul(a, b))[0] for a, b in zip(row, vector)), Fraction(0)),
         sum(((_cmul(a, b))[1] for a, b in zip(row, vector)), Fraction(0)))
        for row in matrix
    ]


def _c_matmul(left: list[list[QComplex]], right: list[list[QComplex]]) -> list[list[QComplex]]:
    rows, inner, cols = len(left), len(right), len(right[0])
    if len(left[0]) != inner:
        raise ValueError("exact complex matrix dimensions do not align")
    out = []
    for i in range(rows):
        row = []
        for j in range(cols):
            value = (Fraction(0), Fraction(0))
            for k in range(inner):
                value = _cadd(value, _cmul(left[i][k], right[k][j]))
            row.append(value)
        out.append(row)
    return out


def _c_identity(n: int) -> list[list[QComplex]]:
    zero, one = (Fraction(0), Fraction(0)), (Fraction(1), Fraction(0))
    return [[one if i == j else zero for j in range(n)] for i in range(n)]


def _chebyshev_complex_matrices(
    matrix: list[list[QComplex]], degree: int,
) -> list[list[list[QComplex]]]:
    values = [_c_identity(len(matrix))]
    if degree == 0:
        return values
    values.append(matrix)
    two = Fraction(2)
    for _ in range(2, degree + 1):
        product = _c_matmul(matrix, values[-1])
        values.append([
            [_csub(_cscale(product[i][j], two), values[-2][i][j])
             for j in range(len(matrix))]
            for i in range(len(matrix))
        ])
    return values


def _site_index(z: int, y: int, x: int, shape: tuple[int, int, int]) -> int:
    _, ny, nx = shape
    return (z * ny + y) * nx + x


def exact_periodic_hopping_x(links: Any) -> dict[str, Any]:
    """Build exact X=S/6 from stored complex links and periodic (z,y,x) shifts."""
    raw = np.asarray(links)
    if (raw.ndim != 6 or raw.shape[0] != 3 or raw.shape[-2:] != (3, 3)
            or not np.issubdtype(raw.dtype, np.complexfloating)
            or raw.dtype not in (np.dtype(np.complex64), np.dtype(np.complex128))
            or not np.isfinite(raw).all()
            or any(size < 1 for size in raw.shape[1:4])):
        raise ValueError("links must be finite complex64/complex128 with shape (3,z,y,x,3,3)")
    links64 = raw.astype(np.complex128, copy=False)
    _, nz, ny, nx, _, _ = links64.shape
    spatial = (nz, ny, nx)
    volume = nz * ny * nx
    dimension = volume * 3
    zero = (Fraction(0), Fraction(0))
    matrix = [[zero for _ in range(dimension)] for _ in range(dimension)]
    stored = [[[[[[_qcomplex(links64[d, z, y, x, c, cp])
                  for cp in range(3)] for c in range(3)]
                for x in range(nx)] for y in range(ny)] for z in range(nz)]
              for d in range(3)]
    sixth = Fraction(1, 6)

    def shifted(site: tuple[int, int, int], direction: int, amount: int) -> tuple[int, int, int]:
        coord = list(site)
        axis = 2 - direction
        coord[axis] = (coord[axis] + amount) % spatial[axis]
        return tuple(coord)

    for z in range(nz):
        for y in range(ny):
            for x in range(nx):
                site = (z, y, x)
                out_site = _site_index(z, y, x, spatial)
                for direction in range(3):
                    plus = shifted(site, direction, 1)
                    minus = shifted(site, direction, -1)
                    plus_link = stored[direction][z][y][x]
                    minus_link = stored[direction][minus[0]][minus[1]][minus[2]]
                    plus_site_index = _site_index(*plus, spatial)
                    minus_site_index = _site_index(*minus, spatial)
                    for color in range(3):
                        out_index = out_site * 3 + color
                        for source_color in range(3):
                            forward = _cscale(plus_link[color][source_color], sixth)
                            back = _cscale(_cconj(minus_link[source_color][color]), sixth)
                            forward_index = plus_site_index * 3 + source_color
                            back_index = minus_site_index * 3 + source_color
                            matrix[out_index][forward_index] = _cadd(
                                matrix[out_index][forward_index], forward,
                            )
                            matrix[out_index][back_index] = _cadd(
                                matrix[out_index][back_index], back,
                            )

    for i in range(dimension):
        for j in range(dimension):
            if matrix[i][j] != _cconj(matrix[j][i]):
                raise ArithmeticError("exact periodic hopping X is not Hermitian")
    row_sums = [sum((_cabs_upper(value) for value in row), Fraction(0))
                for row in matrix]
    return {
        "matrix": matrix,
        "dimension": dimension,
        "row_sum_norm_upper": max(row_sums),
        "stored_links": links64,
        "spatial_shape": spatial,
    }


def exact_encoded_hopping_clenshaw_reference(
    controls: Any,
    links: Any,
    field: Any,
) -> dict[str, Any]:
    """Evaluate the encoded degree-four operator exactly for finite RHS inputs.

    This small-lattice CPU oracle returns exact rational real/imaginary parts,
    so its result representation has no binary64 overflow, underflow, or
    rounding. It is an oracle for the stored links, field, and Bernstein
    control-point values; it does not certify their physics or any GPU path.
    """
    b = validate_control_points(controls)
    raw_field = np.asarray(field)
    if (raw_field.ndim != 5 or raw_field.shape[-2] != 3 or raw_field.shape[-1] < 1
            or not np.issubdtype(raw_field.dtype, np.complexfloating)
            or raw_field.dtype not in (np.dtype(np.complex64), np.dtype(np.complex128))
            or not np.isfinite(raw_field).all()):
        raise ValueError("field must be finite complex64/complex128 with layout (z,y,x,3,nrhs)")

    operator = exact_periodic_hopping_x(links)
    if raw_field.shape[:3] != operator["spatial_shape"]:
        raise ValueError("field and link lattice shapes do not agree")
    matrix = operator["matrix"]
    exact_coefficients = _transform_controls_exact([_qfloat(float(value)) for value in b])
    outputs: list[list[dict[str, list[str]]]] = []
    zero = (Fraction(0), Fraction(0))

    for rhs_index in range(raw_field.shape[-1]):
        psi = _qvector_from_array(raw_field[..., rhs_index])
        if len(psi) != operator["dimension"]:
            raise ValueError("flattened field does not match the exact hopping operator")
        b_plus_1 = [zero for _ in psi]
        b_plus_2 = [zero for _ in psi]
        for degree in range(DEGREE, 0, -1):
            x_b_plus_1 = _c_matvec(matrix, b_plus_1)
            current = [
                _cadd(
                    _csub(_cscale(value, Fraction(2)), old),
                    _cscale(value_psi, exact_coefficients[degree]),
                )
                for value, old, value_psi in zip(x_b_plus_1, b_plus_2, psi)
            ]
            b_plus_2, b_plus_1 = b_plus_1, current
        x_b_plus_1 = _c_matvec(matrix, b_plus_1)
        exact_output = [
            _cadd(
                _csub(value, old),
                _cscale(value_psi, exact_coefficients[0]),
            )
            for value, old, value_psi in zip(x_b_plus_1, b_plus_2, psi)
        ]
        outputs.append([
            {
                "real": [str(value[0].numerator), str(value[0].denominator)],
                "imag": [str(value[1].numerator), str(value[1].denominator)],
            }
            for value in exact_output
        ])

    return {
        "schema": "optimize-d11-exact-rational-reference-v1",
        "status": "EXACT_ENCODED_OPERATOR_REFERENCE_NOT_PRODUCTION_PROOF",
        "operator_dimension": operator["dimension"],
        "spatial_shape_zyx": list(operator["spatial_shape"]),
        "rhs_count": raw_field.shape[-1],
        "outputs_real_imag_rational": outputs,
        "arithmetic_error_exact": "0/1",
        "scope": (
            "exact rational evaluation of the encoded links, field, and control points; "
            "no claim about source authenticity, canonical-operator enclosure, or GPU arithmetic"
        ),
    }


def exact_encoded_dense_sandwich_reference(
    gaussian: Any,
    smear: Any,
    field: Any,
) -> dict[str, Any]:
    """Evaluate the encoded dense ``G^2 P G^2`` action with exact rationals.

    The oracle is intended for small matrices. Each finite complex64/complex128
    matrix and RHS entry is interpreted as its exact binary rational value;
    only the matrix products are in scope, not how ``G`` or ``P`` was produced.
    """
    g = np.asarray(gaussian)
    p = np.asarray(smear)
    psi = np.asarray(field)
    if (g.ndim != 2 or g.shape[0] == 0 or g.shape[0] != g.shape[1]
            or p.shape != g.shape
            or not all(np.issubdtype(value.dtype, np.complexfloating)
                       and value.dtype in (np.dtype(np.complex64), np.dtype(np.complex128))
                       and np.isfinite(value).all() for value in (g, p))):
        raise ValueError("gaussian and smear must be finite complex64/complex128 square matrices")
    if (psi.ndim not in (1, 2) or psi.shape[0] != g.shape[0]
            or (psi.ndim == 2 and psi.shape[1] == 0)
            or not np.issubdtype(psi.dtype, np.complexfloating)
            or psi.dtype not in (np.dtype(np.complex64), np.dtype(np.complex128))
            or not np.isfinite(psi).all()):
        raise ValueError("field must be a finite complex64/complex128 vector or (dimension, rhs) matrix")

    psi_columns = psi.reshape(psi.shape[0], 1) if psi.ndim == 1 else psi
    exact_g = _qmatrix_from_array(g)
    exact_p = _qmatrix_from_array(p)
    g_squared = _c_matmul(exact_g, exact_g)
    exact_sandwich = _c_matmul(_c_matmul(g_squared, exact_p), g_squared)
    outputs: list[list[dict[str, list[str]]]] = []
    for rhs_index in range(psi_columns.shape[1]):
        exact_rhs = _qvector_from_array(psi_columns[:, rhs_index])
        outputs.append([
            {
                "real": [str(value[0].numerator), str(value[0].denominator)],
                "imag": [str(value[1].numerator), str(value[1].denominator)],
            }
            for value in _c_matvec(exact_sandwich, exact_rhs)
        ])

    return {
        "schema": "optimize-d11-exact-rational-dense-sandwich-v1",
        "status": "EXACT_ENCODED_OPERATOR_REFERENCE_NOT_PRODUCTION_PROOF",
        "dimension": g.shape[0],
        "rhs_count": psi_columns.shape[1],
        "outputs_real_imag_rational": outputs,
        "arithmetic_error_exact": "0/1",
        "scope": (
            "exact rational G^2 P G^2 action for encoded matrices and RHS; "
            "no claim about matrix construction, source authenticity, or GPU dispatch"
        ),
    }


def audit_matrix_free_hopping_clenshaw(
    controls: Any,
    links: Any,
    field: Any,
    *,
    unitarity_residual_bound: float | None = None,
) -> dict[str, Any]:
    """Audit complex periodic CPU stencil Clenshaw against exact dyadics.

    ``unitarity_residual_bound`` is forwarded to the CPU consumer when the
    caller has a separate link-residual receipt. The exact arithmetic audit
    still treats the stored links as operator inputs; it does not authenticate
    their source or turn a local check into a production whole-lattice proof.
    """
    b = validate_control_points(controls)
    raw_field = np.asarray(field)
    if (raw_field.ndim != 5 or raw_field.shape[-2] != 3 or raw_field.shape[-1] < 1
            or not np.issubdtype(raw_field.dtype, np.complexfloating)
            or raw_field.dtype not in (np.dtype(np.complex64), np.dtype(np.complex128))
            or not np.isfinite(raw_field).all()):
        raise ValueError("field must be finite complex64/complex128 with layout (z,y,x,3,nrhs)")
    operator = exact_periodic_hopping_x(links)
    u, psi = _prepare_hopping_cpu(
        links, raw_field, 1e-10,
        unitarity_residual_bound=unitarity_residual_bound,
    )
    if psi.shape[:3] != operator["spatial_shape"]:
        raise ValueError("field and link lattice shapes do not agree")
    if psi.shape[-1] != 1:
        raise ValueError("this exact audit currently supports one right-hand side")
    x_exact = operator["matrix"]
    psi_exact = _qvector_from_array(psi)
    if len(psi_exact) != operator["dimension"]:
        raise ValueError("flattened field does not match the exact hopping matrix")

    coefficients = bernstein_to_chebyshev(b)
    coefficient_exact = [_qfloat(value) for value in coefficients]
    coefficient_target = _transform_controls_exact([_qfloat(value) for value in b])
    coefficient_delta = [a - target for a, target in zip(coefficient_exact, coefficient_target)]
    unit_coefficients = np.ones((3, *psi.shape[:3]), dtype=np.float64)

    def x_apply(vector: np.ndarray) -> np.ndarray:
        return _divide_complex_by_real(
            apply_kernel(vector, u, unit_coefficients) - vector, 6.0,
        )

    b_plus_1 = np.zeros_like(psi)
    b_plus_2 = np.zeros_like(psi)
    local_residuals: dict[int, list[QComplex]] = {}
    for k in range(DEGREE, 0, -1):
        computed = 2.0 * x_apply(b_plus_1) - b_plus_2 + coefficients[k] * psi
        exact_update = [
            _cadd(_csub(_cscale(value_x, Fraction(2)), old),
                  _cscale(value_psi, coefficient_exact[k]))
            for value_x, old, value_psi in zip(
                _c_matvec(x_exact, _qvector_from_array(b_plus_1)),
                _qvector_from_array(b_plus_2), psi_exact,
            )
        ]
        local_residuals[k] = [
            _csub(actual, exact) for actual, exact in
            zip(_qvector_from_array(computed), exact_update)
        ]
        b_plus_2, b_plus_1 = b_plus_1, computed

    computed_output = x_apply(b_plus_1) - b_plus_2 + coefficients[0] * psi
    baseline_output = apply_hopping_filter_cpu(
        b, links, raw_field,
        unitarity_residual_bound=unitarity_residual_bound,
    )
    helper_output = _clenshaw_apply(coefficients, x_apply, psi)
    if not np.array_equal(computed_output, baseline_output) or not np.array_equal(
        computed_output, helper_output,
    ):
        raise ArithmeticError("instrumented matrix-free loop differs from the CPU filter path")
    exact_final = [
        _cadd(_csub(value_x, old), _cscale(value_psi, coefficient_exact[0]))
        for value_x, old, value_psi in zip(
            _c_matvec(x_exact, _qvector_from_array(b_plus_1)),
            _qvector_from_array(b_plus_2), psi_exact,
        )
    ]
    local_residuals[0] = [
        _csub(actual, exact) for actual, exact in
        zip(_qvector_from_array(computed_output), exact_final)
    ]

    t_matrices = _chebyshev_complex_matrices(x_exact, DEGREE)
    target_output = [(Fraction(0), Fraction(0)) for _ in psi_exact]
    propagated_local = [(Fraction(0), Fraction(0)) for _ in psi_exact]
    response_vectors = []
    for k in range(DEGREE + 1):
        response = _c_matvec(t_matrices[k], psi_exact)
        response_vectors.append(response)
        target_output = [
            _cadd(value, _cscale(resp, coefficient_target[k]))
            for value, resp in zip(target_output, response)
        ]
        propagated = _c_matvec(t_matrices[k], local_residuals[k])
        propagated_local = [_cadd(a, c) for a, c in zip(propagated_local, propagated)]

    actual_error = [
        _csub(actual, target) for actual, target in
        zip(_qvector_from_array(computed_output), target_output)
    ]
    coefficient_response = [
        tuple(sum((coefficient_delta[k] * response_vectors[k][i][part]
                   for k in range(DEGREE + 1)), Fraction(0)) for part in range(2))
        for i in range(len(psi_exact))
    ]
    identity_rhs = [_cadd(a, c) for a, c in zip(propagated_local, coefficient_response)]
    if actual_error != identity_rhs:
        raise ArithmeticError("exact matrix-free Clenshaw error identity failed")

    norm_upper = max(Fraction(1), operator["row_sum_norm_upper"])
    scalar_bounds = _chebyshev_scalar_bounds(norm_upper, DEGREE)
    residual_norms = {
        k: _sqrt_upper(sum((value[0]**2 + value[1]**2 for value in local_residuals[k]), Fraction(0)))
        for k in range(DEGREE + 1)
    }
    contributions = [scalar_bounds[k] * residual_norms[k] for k in range(DEGREE + 1)]
    local_bound = sum(contributions, Fraction(0))
    field_norm = _sqrt_upper(sum((value[0]**2 + value[1]**2 for value in psi_exact), Fraction(0)))
    coefficient_bound = sum((abs(coefficient_delta[k]) * scalar_bounds[k] * field_norm
                             for k in range(DEGREE + 1)), Fraction(0))
    total_bound = local_bound + coefficient_bound
    error_squared = sum((value[0]**2 + value[1]**2 for value in actual_error), Fraction(0))
    error_norm_upper = _sqrt_upper(error_squared)
    if error_squared > total_bound**2:
        raise ArithmeticError("matrix-free output error exceeds propagated upper bound")

    return {
        "status": "CONDITIONAL_EXACT_DYADIC_MATRIX_FREE_CLENSHAW_BOUND",
        "operator_dimension": operator["dimension"],
        "spatial_shape_zyx": list(operator["spatial_shape"]),
        "operator_norm_upper": norm_upper,
        "chebyshev_scalar_bounds": scalar_bounds,
        "local_residual_norm_upper": residual_norms,
        "step_error_contributions": contributions,
        "local_error_bound": local_bound,
        "coefficient_error_bound": coefficient_bound,
        "total_error_bound": total_bound,
        "actual_error_norm_upper": error_norm_upper,
        "actual_error_squared": error_squared,
        "error_identity_verified": True,
        "bound_contains_exact_output": True,
        "cpu_link_residual_cap": unitarity_residual_bound,
        "assumptions": [
            "all stored complex128 links and field components are interpreted as exact dyadic real/imaginary parts",
            "periodic (z,y,x) shifts and one right-hand side follow the current CPU apply_kernel path",
            "the exact hopping X=S/6 is assembled from the same link values and periodic stencil",
            "the supplied CPU link residual cap is a consumer threshold; source identity remains outside this arithmetic helper",
            "GPU/MPI kernels and the outer G sandwich are excluded",
        ],
    }


def to_jsonable_complex_audit(value: Any) -> Any:
    return to_jsonable(value)
