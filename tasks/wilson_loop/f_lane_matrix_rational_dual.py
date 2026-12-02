"""Exact real-rational dual checker and finite proposer for 3x3 F-lane moments.

This module works on rational outer boxes and exact real-symmetric witnesses.
It is a synthetic method prototype: it does not certify Wilson data coverage,
complex-Hermitian production matrices, or a physical force.
"""
from __future__ import annotations

from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb
from typing import Any


SCHEMA = "wilson-f-matrix-rational-dual-v1"
_N = 3
_BLOCK = 6


def _fraction(value: object, name: str) -> Fraction:
    if isinstance(value, bool):
        raise ValueError(f"{name} must be an exact rational, not bool")
    if isinstance(value, Fraction):
        return value
    if isinstance(value, int):
        return Fraction(value)
    if isinstance(value, str):
        try:
            return Fraction(value)
        except (ValueError, ZeroDivisionError) as exc:
            raise ValueError(f"{name} must be a finite rational string") from exc
    raise ValueError(f"{name} must be an integer or rational string; floats are not accepted")


def _interval(value: object, name: str) -> tuple[Fraction, Fraction]:
    if isinstance(value, (list, tuple)):
        if len(value) != 2:
            raise ValueError(f"{name} interval must have two exact endpoints")
        lo = _fraction(value[0], f"{name}.lower")
        hi = _fraction(value[1], f"{name}.upper")
    else:
        lo = hi = _fraction(value, name)
    if lo > hi:
        raise ValueError(f"{name} interval is reversed")
    return lo, hi


def _determinant(matrix: list[list[Fraction]]) -> Fraction:
    n = len(matrix)
    if n == 0:
        return Fraction(1)
    work = [row[:] for row in matrix]
    determinant = Fraction(1)
    sign = 1
    for column in range(n):
        pivot = next((row for row in range(column, n) if work[row][column] != 0), None)
        if pivot is None:
            return Fraction(0)
        if pivot != column:
            work[column], work[pivot] = work[pivot], work[column]
            sign = -sign
        pivot_value = work[column][column]
        determinant *= pivot_value
        for row in range(column + 1, n):
            if work[row][column] == 0:
                continue
            factor = work[row][column] / pivot_value
            for col in range(column + 1, n):
                work[row][col] -= factor * work[column][col]
            work[row][column] = Fraction(0)
    return sign * determinant


def _symmetric_matrix(value: object, size: int, name: str) -> list[list[Fraction]]:
    if not isinstance(value, (list, tuple)) or len(value) != size:
        raise ValueError(f"{name} must be a {size}x{size} matrix")
    matrix = []
    for row_index, row in enumerate(value):
        if not isinstance(row, (list, tuple)) or len(row) != size:
            raise ValueError(f"{name} must be a {size}x{size} matrix")
        matrix.append([_fraction(item, f"{name}[{row_index}]") for item in row])
    for i in range(size):
        for j in range(i + 1, size):
            if matrix[i][j] != matrix[j][i]:
                raise ValueError(f"{name} must be real symmetric")
    return matrix


def _is_psd_exact(matrix: list[list[Fraction]]) -> bool:
    size = len(matrix)
    # Principal-minor enumeration is transparent for the small original
    # witnesses, but realification doubles the dimension.  Exact symmetric
    # Schur elimination is equivalent and keeps the 12x12 complex-witness
    # check tractable.  A zero pivot is accepted only when its whole residual
    # row vanishes, as required for a PSD matrix.
    if size > 7:
        work = [row[:] for row in matrix]
        for pivot_index in range(size):
            if any(work[i][i] < 0 for i in range(pivot_index, size)):
                return False
            pivot = next((i for i in range(pivot_index, size) if work[i][i] > 0), None)
            if pivot is None:
                return all(work[i][j] == 0
                           for i in range(pivot_index, size)
                           for j in range(pivot_index, size))
            if pivot != pivot_index:
                work[pivot_index], work[pivot] = work[pivot], work[pivot_index]
                for row in work:
                    row[pivot_index], row[pivot] = row[pivot], row[pivot_index]
            diagonal = work[pivot_index][pivot_index]
            for i in range(pivot_index + 1, size):
                for j in range(i, size):
                    updated = (work[i][j]
                               - work[i][pivot_index] * work[pivot_index][j] / diagonal)
                    work[i][j] = updated
                    work[j][i] = updated
            for i in range(pivot_index + 1, size):
                work[i][pivot_index] = work[pivot_index][i] = Fraction(0)
        return True
    for order in range(1, size + 1):
        for indices in combinations(range(size), order):
            principal = [[matrix[i][j] for j in indices] for i in indices]
            if _determinant(principal) < 0:
                return False
    return True


def _parse_moment_box(
    value: object, size: int = _N,
) -> list[list[list[tuple[Fraction, Fraction]]]]:
    if not isinstance(value, (list, tuple)) or len(value) != 4:
        raise ValueError("moment_box must contain M0, M1, M2, M3")
    parsed = []
    for time_index, matrix in enumerate(value):
        if not isinstance(matrix, (list, tuple)) or len(matrix) != size:
            raise ValueError(f"each moment must be a {size}x{size} real-symmetric matrix box")
        rows = []
        for row_index, row in enumerate(matrix):
            if not isinstance(row, (list, tuple)) or len(row) != size:
                raise ValueError(f"each moment must be a {size}x{size} real-symmetric matrix box")
            rows.append([
                _interval(item, f"M{time_index}[{row_index},{col_index}]")
                for col_index, item in enumerate(row)
            ])
        for i in range(size):
            for j in range(i + 1, size):
                if rows[i][j] != rows[j][i]:
                    raise ValueError(f"M{time_index} interval box must be symmetric")
        parsed.append(rows)
    return parsed


def _poly_trim(poly: list[Fraction]) -> list[Fraction]:
    while len(poly) > 1 and poly[-1] == 0:
        poly.pop()
    return poly


def _poly_add(left: list[Fraction], right: list[Fraction]) -> list[Fraction]:
    result = [Fraction(0)] * max(len(left), len(right))
    for index, value in enumerate(left):
        result[index] += value
    for index, value in enumerate(right):
        result[index] += value
    return _poly_trim(result)


def _poly_mul(left: list[Fraction], right: list[Fraction]) -> list[Fraction]:
    result = [Fraction(0)] * (len(left) + len(right) - 1)
    for i, left_value in enumerate(left):
        for j, right_value in enumerate(right):
            result[i + j] += left_value * right_value
    return _poly_trim(result)


def _poly_scale(poly: list[Fraction], scale: Fraction) -> list[Fraction]:
    return _poly_trim([scale * value for value in poly])


def _poly_determinant(matrix: list[list[list[Fraction]]]) -> list[Fraction]:
    size = len(matrix)
    total = [Fraction(0)]
    for permutation in permutations(range(size)):
        inversions = sum(
            permutation[i] > permutation[j]
            for i in range(size) for j in range(i + 1, size)
        )
        term = [Fraction(1)]
        for row, column in enumerate(permutation):
            term = _poly_mul(term, matrix[row][column])
        total = _poly_add(total, _poly_scale(term, Fraction(-1 if inversions % 2 else 1)))
    return _poly_trim(total)


def _bernstein_coefficients(poly: list[Fraction], lo: Fraction, hi: Fraction) -> tuple[Fraction, ...]:
    """Return exact degree-n Bernstein coefficients after mapping x in [lo,hi]."""
    degree = len(poly) - 1
    width = hi - lo
    power_t = [Fraction(0)] * (degree + 1)
    for x_power, coefficient in enumerate(poly):
        for t_power in range(x_power + 1):
            power_t[t_power] += (
                coefficient * comb(x_power, t_power)
                * lo ** (x_power - t_power) * width ** t_power
            )
    bernstein = []
    for index in range(degree + 1):
        bernstein.append(sum(
            power_t[t_power] * Fraction(comb(index, t_power), comb(degree, t_power))
            for t_power in range(index + 1)
        ))
    return tuple(bernstein)


def _q_matrix_bernstein(
    z_b: list[list[Fraction]],
    lambdas: list[Fraction],
    q_upper: list[Fraction],
    x_lo: Fraction,
    x_hi: Fraction,
    size: int = _N,
) -> dict[str, Any]:
    w_polys: list[list[list[Fraction]]] = []
    for i in range(size):
        row = []
        for j in range(size):
            row.append([
                z_b[i][j],
                z_b[i][j + size] + z_b[i + size][j],
                z_b[i + size][j + size],
            ])
        w_polys.append(row)
    for i in range(size):
        w_polys[i][i][0] -= lambdas[i] * (1 + q_upper[i])

    all_coefficients: list[Fraction] = []
    minors = []
    for order in range(1, size + 1):
        for indices in combinations(range(size), order):
            submatrix = [[w_polys[i][j] for j in indices] for i in indices]
            polynomial = _poly_determinant(submatrix)
            coefficients = _bernstein_coefficients(polynomial, x_lo, x_hi)
            all_coefficients.extend(coefficients)
            minors.append({
                "indices": list(indices),
                "power_coefficients": [f"{x.numerator}/{x.denominator}" for x in polynomial],
                "bernstein_coefficients": [f"{x.numerator}/{x.denominator}" for x in coefficients],
                "nonnegative_proved": all(item >= 0 for item in coefficients),
            })
    return {
        "psd_proved_on_interval": all(value >= 0 for value in all_coefficients),
        "minimum_bernstein_coefficient_exact": (
            f"{min(all_coefficients).numerator}/{min(all_coefficients).denominator}"
        ),
        "principal_minors": minors,
    }


def _coefficient_matrices(
    z_b: list[list[Fraction]], z_c: list[list[Fraction]], lambdas: list[Fraction], x: Fraction,
    size: int = _N,
) -> list[list[list[Fraction]]]:
    def block(matrix, row_block: int, column_block: int):
        return [[matrix[row_block * size + i][column_block * size + j]
                 for j in range(size)] for i in range(size)]

    zb00, zb01, zb10, zb11 = (block(z_b, r, c) for r, c in ((0, 0), (0, 1), (1, 0), (1, 1)))
    zc00, zc01, zc10, zc11 = (block(z_c, r, c) for r, c in ((0, 0), (0, 1), (1, 0), (1, 1)))
    coeff_m0 = [[x * zc00[i][j] for j in range(size)] for i in range(size)]
    coeff_m1 = [[
        -zc00[i][j] + x * (zc01[i][j] + zc10[i][j]) + zb00[i][j]
        for j in range(size)
    ] for i in range(size)]
    coeff_m2 = [[
        -(zc01[i][j] + zc10[i][j]) + x * zc11[i][j] + zb01[i][j] + zb10[i][j]
        for j in range(size)
    ] for i in range(size)]
    coeff_m3 = [[-zc11[i][j] + zb11[i][j] for j in range(size)] for i in range(size)]
    for index in range(size):
        coeff_m1[index][index] -= lambdas[index]
    return [coeff_m0, coeff_m1, coeff_m2, coeff_m3]


def _pairing_sup_at_x(
    moment_box: list[list[list[tuple[Fraction, Fraction]]]],
    z_b: list[list[Fraction]], z_c: list[list[Fraction]],
    lambdas: list[Fraction], x: Fraction, size: int = _N,
) -> Fraction:
    matrices = _coefficient_matrices(z_b, z_c, lambdas, x, size)
    total = Fraction(0)
    for moment_index, coefficient in enumerate(matrices):
        for i in range(size):
            for j in range(i, size):
                factor = coefficient[i][i] if i == j else 2 * coefficient[i][j]
                lo, hi = moment_box[moment_index][i][j]
                total += factor * (hi if factor >= 0 else lo)
    return total


def verify_matrix_rational_dual(
    moment_box: object,
    *,
    x_interval: object,
    q_upper_by_kernel: object,
    z_b: object,
    z_c: object,
    lambdas: object,
    matrix_size: int = _N,
) -> dict[str, Any]:
    """Prove a 3x3 real-symmetric moment-cell exclusion, or retain the cell.

    Moment entries may be rational points or rational ``[lo, hi]`` intervals.
    For q-constraint PSD, every principal-minor polynomial is mapped to exact
    Bernstein coefficients; nonnegative coefficients prove PSD on the full
    x-cell. Failure of that sufficient check never excludes the cell.
    """
    try:
        if not isinstance(x_interval, (list, tuple)) or len(x_interval) != 2:
            raise ValueError("x_interval must contain two exact endpoints")
        x_lo = _fraction(x_interval[0], "x_interval.lower")
        x_hi = _fraction(x_interval[1], "x_interval.upper")
        if x_lo <= 0 or x_hi > 1 or x_lo > x_hi:
            raise ValueError("x interval must satisfy 0 < lower <= upper <= 1")
        if (isinstance(matrix_size, bool) or not isinstance(matrix_size, int)
                or matrix_size < 1):
            raise ValueError("matrix_size must be a positive integer")
        size = matrix_size
        moments = _parse_moment_box(moment_box, size)
        if not isinstance(q_upper_by_kernel, (list, tuple)) or len(q_upper_by_kernel) != size:
            raise ValueError(f"q_upper_by_kernel must contain {size} nonnegative exact rationals")
        q = [_fraction(v, f"q_upper_by_kernel[{i}]") for i, v in enumerate(q_upper_by_kernel)]
        if any(value < 0 for value in q):
            raise ValueError("q_upper_by_kernel must contain nonnegative exact rationals")
        if not isinstance(lambdas, (list, tuple)) or len(lambdas) != size:
            raise ValueError(f"lambdas must contain {size} nonnegative exact rationals")
        lam = [_fraction(v, f"lambda[{i}]") for i, v in enumerate(lambdas)]
        if any(value < 0 for value in lam):
            raise ValueError("dual multipliers must be nonnegative")
        zb = _symmetric_matrix(z_b, 2 * size, "Z_B")
        zc = _symmetric_matrix(z_c, 2 * size, "Z_C")
        if not _is_psd_exact(zb) or not _is_psd_exact(zc):
            raise ValueError("Z_B and Z_C must be positive semidefinite")
    except (ValueError, TypeError) as exc:
        return {
            "schema": SCHEMA,
            "status": "ABSTAIN_MATRIX_DUAL_INPUT",
            "certificate_admissible": False,
            "certified_exclusion": False,
            "reasons": [str(exc)],
            "certified": False,
            "physical_score": None,
        }

    q_check = _q_matrix_bernstein(zb, lam, q, x_lo, x_hi, size)
    phi_lo = _pairing_sup_at_x(moments, zb, zc, lam, x_lo, size)
    phi_hi = _pairing_sup_at_x(moments, zb, zc, lam, x_hi, size)
    phi_sup = max(phi_lo, phi_hi)
    admissible = q_check["psd_proved_on_interval"]
    excluded = admissible and phi_sup < 0
    if excluded:
        status = "CERTIFIED_EXCLUSION"
    elif not admissible:
        status = "UNRESOLVED_Q_PSD_NOT_PROVED"
    else:
        status = "UNRESOLVED_REGION_RETAINED"
    return {
        "schema": SCHEMA,
        "status": status,
        "certificate_admissible": admissible,
        "certified_exclusion": excluded,
        "q_matrix_bernstein_check": q_check,
        "phi_at_x_lower_exact": f"{phi_lo.numerator}/{phi_lo.denominator}",
        "phi_at_x_upper_exact": f"{phi_hi.numerator}/{phi_hi.denominator}",
        "max_phi_upper_exact": f"{phi_sup.numerator}/{phi_sup.denominator}",
        "moment_box_corners_checked_by_sign": "independent coefficient-sign endpoint selection at x endpoints",
        "text_flow": (
            "exact rational moment outer box -> exact PSD Z_B,Z_C -> Bernstein principal-minor proof for "
            "V^T Z_B V-D over the whole x-cell -> exact multi-affine sup Phi -> strict negative excludes; "
            "otherwise retain the cell"
        ),
        "certified": False,
        "physical_score": None,
    }


COMPLEX_SCHEMA = "wilson-f-complex-matrix-rational-dual-v1"


def complex_entry_outer_box_from_vertices(vertices: object) -> dict[str, list[str]]:
    """Return the exact axis-aligned box containing a supplied rational hull.

    The caller must establish that the full joint Re/Im uncertainty set lies
    inside the convex hull of ``vertices``.  This helper computes only the
    coordinate hull; it cannot certify that premise or any statistical
    coverage.  Correlation between Re and Im is discarded, so the result can
    widen a later dual bound but must never narrow the supplied outer set.
    """
    if not isinstance(vertices, (list, tuple)) or not vertices:
        raise ValueError("vertices must be a nonempty sequence of exact complex points")
    real_values = []
    imaginary_values = []
    for index, vertex in enumerate(vertices):
        if not isinstance(vertex, dict) or set(vertex) != {"re", "im"}:
            raise ValueError(f"vertices[{index}] must provide exact 're' and 'im'")
        real_values.append(_fraction(vertex["re"], f"vertices[{index}].re"))
        imaginary_values.append(_fraction(vertex["im"], f"vertices[{index}].im"))

    def interval(values: list[Fraction]) -> list[str]:
        lower, upper = min(values), max(values)
        return [f"{lower.numerator}/{lower.denominator}",
                f"{upper.numerator}/{upper.denominator}"]

    return {"re": interval(real_values), "im": interval(imaginary_values)}


def _complex_interval_entry(value: object, name: str):
    if not isinstance(value, dict) or set(value) != {"re", "im"}:
        raise ValueError(f"{name} must be {{'re': rational-or-interval, 'im': rational-or-interval}}")
    return (
        _interval(value["re"], f"{name}.re"),
        _interval(value["im"], f"{name}.im"),
    )


def _negative_interval(interval: tuple[Fraction, Fraction]):
    return -interval[1], -interval[0]


def _parse_complex_moment_box(value: object, size: int = _N):
    if not isinstance(value, (list, tuple)) or len(value) != 4:
        raise ValueError("moment_box must contain M0, M1, M2, M3")
    parsed = []
    for time_index, matrix in enumerate(value):
        if not isinstance(matrix, (list, tuple)) or len(matrix) != size:
            raise ValueError(f"each complex moment must be a {size}x{size} Hermitian box")
        rows = []
        for row_index, row in enumerate(matrix):
            if not isinstance(row, (list, tuple)) or len(row) != size:
                raise ValueError(f"each complex moment must be a {size}x{size} Hermitian box")
            rows.append([
                _complex_interval_entry(item, f"M{time_index}[{row_index},{column_index}]")
                for column_index, item in enumerate(row)
            ])
        for i in range(size):
            if rows[i][i][1] != (Fraction(0), Fraction(0)):
                raise ValueError(f"M{time_index}[{i},{i}] imaginary interval must be exactly zero")
            for j in range(i + 1, size):
                if rows[i][j][0] != rows[j][i][0]:
                    raise ValueError(f"M{time_index} real-part intervals must be symmetric")
                if rows[i][j][1] != _negative_interval(rows[j][i][1]):
                    raise ValueError(f"M{time_index} imaginary-part intervals must be conjugate")
        parsed.append(rows)
    return parsed


def _realify_interval_box(complex_box, size: int = _N):
    output = []
    zero = (Fraction(0), Fraction(0))
    for matrix in complex_box:
        realified = [[zero for _ in range(2 * size)] for _ in range(2 * size)]
        for i in range(size):
            for j in range(size):
                real_part, imaginary_part = matrix[i][j]
                realified[i][j] = real_part
                realified[i][j + size] = _negative_interval(imaginary_part)
                realified[i + size][j] = imaginary_part
                realified[i + size][j + size] = real_part
        output.append(realified)
    return output


def _parse_complex_hermitian_point(value: object, size: int, name: str):
    if not isinstance(value, (list, tuple)) or len(value) != size:
        raise ValueError(f"{name} must be a {size}x{size} complex-Hermitian matrix")
    parsed = []
    for row_index, row in enumerate(value):
        if not isinstance(row, (list, tuple)) or len(row) != size:
            raise ValueError(f"{name} must be a {size}x{size} complex-Hermitian matrix")
        parsed.append([])
        for column_index, item in enumerate(row):
            if not isinstance(item, dict) or set(item) != {"re", "im"}:
                raise ValueError(f"{name}[{row_index},{column_index}] must provide exact 're' and 'im'")
            parsed[-1].append((
                _fraction(item["re"], f"{name}[{row_index},{column_index}].re"),
                _fraction(item["im"], f"{name}[{row_index},{column_index}].im"),
            ))
    for i in range(size):
        if parsed[i][i][1] != 0:
            raise ValueError(f"{name}[{i},{i}] must have zero imaginary part")
        for j in range(i + 1, size):
            if parsed[i][j][0] != parsed[j][i][0]:
                raise ValueError(f"{name} must be Hermitian (real parts symmetric)")
            if parsed[i][j][1] != -parsed[j][i][1]:
                raise ValueError(f"{name} must be Hermitian (imaginary parts antisymmetric)")
    return parsed


def _realify_exact(complex_matrix):
    size = len(complex_matrix)
    realified = [[Fraction(0) for _ in range(2 * size)] for _ in range(2 * size)]
    for i in range(size):
        for j in range(size):
            real_part, imaginary_part = complex_matrix[i][j]
            realified[i][j] = real_part
            realified[i][j + size] = -imaginary_part
            realified[i + size][j] = imaginary_part
            realified[i + size][j + size] = real_part
    return realified


def _realify_block_dual(complex_matrix, block_size: int):
    """Realify a 2-block complex witness in the block layout used by the checker."""
    size = len(complex_matrix)
    if size != 2 * block_size:
        raise ValueError("complex block dual must have two equal matrix blocks")
    standard = _realify_exact(complex_matrix)  # [Re(block0,block1), Im(block0,block1)]
    permutation = (
        list(range(block_size))
        + list(range(size, size + block_size))
        + list(range(block_size, size))
        + list(range(size + block_size, 2 * size))
    )
    return [[standard[i][j] for j in permutation] for i in permutation]


def _fraction_text(value: Fraction) -> str:
    return f"{value.numerator}/{value.denominator}"


def verify_complex_matrix_rational_dual(
    moment_box: object,
    *,
    x_interval: object,
    q_upper_by_kernel: object,
    z_b: object,
    z_c: object,
    lambdas: object,
) -> dict[str, Any]:
    """Verify one exact complex-Hermitian witness through realification.

    Each matrix entry is encoded as ``{"re": value_or_interval,
    "im": value_or_interval}``.  The complex dual trace pairing is reported
    after dividing the realified pairing by two; q and lambda diagonal entries
    are copied into both realified sectors but remain one bound per physical
    kernel.  The interval box is a safe entrywise outer box and can lose
    correlations between repeated realified entries.
    """
    try:
        complex_box = _parse_complex_moment_box(moment_box)
        real_box = _realify_interval_box(complex_box)
        zb_complex = _parse_complex_hermitian_point(z_b, 2 * _N, "Z_B")
        zc_complex = _parse_complex_hermitian_point(z_c, 2 * _N, "Z_C")
        if not isinstance(q_upper_by_kernel, (list, tuple)) or len(q_upper_by_kernel) != _N:
            raise ValueError("q_upper_by_kernel must contain three nonnegative exact rationals")
        if not isinstance(lambdas, (list, tuple)) or len(lambdas) != _N:
            raise ValueError("lambdas must contain three nonnegative exact rationals")
        zb_real = _realify_block_dual(zb_complex, _N)
        zc_real = _realify_block_dual(zc_complex, _N)
        real_q = list(q_upper_by_kernel) + list(q_upper_by_kernel)
        real_lambdas = list(lambdas) + list(lambdas)
        result = verify_matrix_rational_dual(
            real_box,
            x_interval=x_interval,
            q_upper_by_kernel=real_q,
            z_b=zb_real,
            z_c=zc_real,
            lambdas=real_lambdas,
            matrix_size=2 * _N,
        )
    except (ValueError, TypeError) as exc:
        return {
            "schema": COMPLEX_SCHEMA,
            "status": "ABSTAIN_COMPLEX_HERMITIAN_INPUT",
            "certificate_admissible": False,
            "certified_exclusion": False,
            "reasons": [str(exc)],
            "certified": False,
            "physical_score": None,
        }

    if result["status"] == "ABSTAIN_MATRIX_DUAL_INPUT":
        result["status"] = "ABSTAIN_COMPLEX_HERMITIAN_INPUT"
    result["schema"] = COMPLEX_SCHEMA
    if result["status"] == "ABSTAIN_COMPLEX_HERMITIAN_INPUT":
        return result
    for key in ("phi_at_x_lower_exact", "phi_at_x_upper_exact", "max_phi_upper_exact"):
        realified_value = Fraction(result[key])
        result[f"{key}_realified"] = _fraction_text(realified_value)
        result[key] = _fraction_text(realified_value / 2)
    result["pairing_normalization"] = {
        "complex_definition": "Re Tr(Z^dagger M)",
        "realification_identity": "Tr(R(Z) R(M)) = 2 Re Tr(Z^dagger M)",
        "reported_phi_is": "complex pairing; realified exact pairing divided by two",
        "q_and_lambda_embedding": "each physical kernel diagonal bound is duplicated in the two realified sectors",
    }
    result["text_flow"] = (
        "exact complex-Hermitian Re/Im box -> realification R(H) -> duplicated physical q/lambda diagonals "
        "-> exact realified PSD/Bernstein checks -> divide trace pairing by two -> strict complex-pairing "
        "negative excludes; otherwise retain"
    )
    return result


def verify_complex_matrix_rational_dual_subdivided(
    moment_box: object,
    *,
    x_interval: object,
    q_upper_by_kernel: object,
    z_b: object,
    z_c: object,
    lambdas: object,
    max_cells: int = 64,
    max_depth: int = 12,
) -> dict[str, Any]:
    """Use exact dyadic de Casteljau subdivision when the parent q proof fails.

    Every child interval is either excluded by the same exact dual witness or
    explicitly retained.  A cell the visit budget cannot reach remains a
    retained budget-stop cell; no unvisited interval disappears from the
    partition.
    """
    try:
        if not isinstance(x_interval, (list, tuple)) or len(x_interval) != 2:
            raise ValueError("x_interval must contain two exact endpoints")
        x_lo = _fraction(x_interval[0], "x_interval.lower")
        x_hi = _fraction(x_interval[1], "x_interval.upper")
        if x_lo <= 0 or x_hi > 1 or x_lo > x_hi:
            raise ValueError("x interval must satisfy 0 < lower <= upper <= 1")
        if isinstance(max_cells, bool) or not isinstance(max_cells, int) or max_cells < 1:
            raise ValueError("max_cells must be a positive integer")
        if isinstance(max_depth, bool) or not isinstance(max_depth, int) or max_depth < 0:
            raise ValueError("max_depth must be a nonnegative integer")
    except (ValueError, TypeError) as exc:
        return {
            "schema": COMPLEX_SCHEMA,
            "status": "ABSTAIN_COMPLEX_SUBDIVISION_INPUT",
            "certified_exclusion": False,
            "reasons": [str(exc)],
            "subdivision_denominator": {
                "planned_parent_cells": 1, "evaluated_cells": 0,
                "excluded_leaves": 0, "retained_leaves": 1, "budget_stop": 0,
            },
            "certified": False,
            "physical_score": None,
        }

    pending = [(x_lo, x_hi, 0)]
    evaluated = 0
    excluded_cells = []
    retained_cells = []
    subdivision_trace = []
    while pending:
        if evaluated >= max_cells:
            for lo, hi, depth in pending:
                retained_cells.append({
                    "x_interval_exact": [_fraction_text(lo), _fraction_text(hi)],
                    "depth": depth,
                    "reason": "BUDGET_STOP_UNVISITED",
                    "q_minimum_bernstein_coefficient_exact": None,
                    "phi_upper_exact": None,
                })
            break
        lo, hi, depth = pending.pop(0)
        result = verify_complex_matrix_rational_dual(
            moment_box,
            x_interval=[lo, hi],
            q_upper_by_kernel=q_upper_by_kernel,
            z_b=z_b, z_c=z_c, lambdas=lambdas,
        )
        evaluated += 1
        if result["status"] == "ABSTAIN_COMPLEX_HERMITIAN_INPUT":
            return {
                "schema": COMPLEX_SCHEMA,
                "status": "ABSTAIN_COMPLEX_SUBDIVISION_INPUT",
                "certified_exclusion": False,
                "reasons": result.get("reasons", ["complex verifier abstained"]),
                "subdivision_denominator": {
                    "planned_parent_cells": 1, "evaluated_cells": evaluated,
                    "excluded_leaves": 0, "retained_leaves": 1, "budget_stop": 0,
                },
                "certified": False,
                "physical_score": None,
            }
        q_check = result["q_matrix_bernstein_check"]
        q_minimum = q_check["minimum_bernstein_coefficient_exact"]
        cell = {
            "x_interval_exact": [_fraction_text(lo), _fraction_text(hi)],
            "depth": depth,
            "q_minimum_bernstein_coefficient_exact": q_minimum,
            "phi_upper_exact": result["max_phi_upper_exact"],
            "status": result["status"],
        }
        if result["certified_exclusion"]:
            excluded_cells.append(cell)
            continue
        if not q_check["psd_proved_on_interval"] and depth < max_depth and lo < hi:
            midpoint = (lo + hi) / 2
            left = (lo, midpoint, depth + 1)
            right = (midpoint, hi, depth + 1)
            subdivision_trace.append({
                "parent_interval_exact": [_fraction_text(lo), _fraction_text(hi)],
                "children_exact": [
                    [_fraction_text(left[0]), _fraction_text(left[1])],
                    [_fraction_text(right[0]), _fraction_text(right[1])],
                ],
                "depth": depth,
                "parent_q_minimum_bernstein_coefficient_exact": q_minimum,
            })
            pending.extend((left, right))
            continue
        cell["reason"] = (
            "MAX_DEPTH_Q_PSD_UNPROVED"
            if not q_check["psd_proved_on_interval"]
            else "NONNEGATIVE_OR_ZERO_DUAL_MARGIN"
        )
        retained_cells.append(cell)

    denominator = {
        "planned_parent_cells": 1,
        "evaluated_cells": evaluated,
        "excluded_leaves": len(excluded_cells),
        "retained_leaves": len(retained_cells),
        "budget_stop": sum(cell["reason"] == "BUDGET_STOP_UNVISITED" for cell in retained_cells),
    }
    excluded = not retained_cells and bool(excluded_cells)
    return {
        "schema": COMPLEX_SCHEMA,
        "status": "CERTIFIED_EXCLUSION" if excluded else "UNRESOLVED_REGION_RETAINED",
        "certified_exclusion": excluded,
        "excluded_cells": excluded_cells,
        "retained_cells": retained_cells,
        "subdivision_trace": subdivision_trace,
        "subdivision_denominator": denominator,
        "partition_covers_parent": True,
        "strict_negative_required": True,
        "text_flow": (
            "parent x cell -> exact Bernstein check -> split only an unproved q-PSD cell at its rational midpoint "
            "-> exclude a leaf only with q PSD proved and phi upper < 0 -> retain every zero, unresolved, or unvisited leaf"
        ),
        "certified": False,
        "physical_score": None,
    }


def _rank_one(vector: tuple[int, ...]) -> list[list[str]]:
    return [[str(a * b) for b in vector] for a in vector]


def _zero_matrix(size: int) -> list[list[str]]:
    return [["0" for _ in range(size)] for _ in range(size)]


def _gram_signature(candidate: dict[str, Any]) -> tuple[Any, ...]:
    return (
        tuple(tuple(row) for row in candidate["z_b"]),
        tuple(tuple(row) for row in candidate["z_c"]),
        tuple(candidate["lambdas"]),
    )


def _integer_directions(size: int = _BLOCK, *, max_support: int = 3) -> tuple[tuple[int, ...], ...]:
    """Enumerate primitive {-1,0,1} integer directions up to fixed support."""
    directions = []
    for support in range(1, max_support + 1):
        for indices in combinations(range(size), support):
            # Fix the first nonzero component to +1 so v and -v are identical
            # Gram directions only once.
            for signs in product((-1, 1), repeat=support - 1):
                vector = [0] * size
                vector[indices[0]] = 1
                for index, sign in zip(indices[1:], signs):
                    vector[index] = sign
                directions.append(tuple(vector))
    return tuple(directions)


def finite_matrix_dual_dictionary(profile: str = "compact") -> tuple[dict[str, Any], ...]:
    """Return compact fixtures or a bounded six-dimensional integer Gram grid.

    The expanded profile uses rank-one PSD directions with support <= 3 and
    sparse q-multipliers on one of the three original kernel indices. This is
    a deterministic proposer search space, not a complete SDP solver.
    """
    zero = [["0" for _ in range(_BLOCK)] for _ in range(_BLOCK)]
    # First block e1, second block e2: this couples distinct bare kernels.
    cross = _rank_one((1, 0, 0, 0, 1, 0))
    q_weight = _rank_one((0, 0, 0, 1, 0, 0))
    compact = (
        {
            "candidate_id": "cross_channel_rank1",
            "z_b": zero,
            "z_c": cross,
            "lambdas": ["0", "0", "0"],
        },
        {
            "candidate_id": "kernel1_q_multiplier",
            "z_b": q_weight,
            "z_c": zero,
            "lambdas": ["49/100", "0", "0"],
        },
    )
    if profile == "compact":
        return compact
    if profile != "expanded":
        raise ValueError("profile must be 'compact' or 'expanded'")

    candidates = list(compact)
    seen = {_gram_signature(candidate) for candidate in candidates}
    zero_lambda = ["0", "0", "0"]
    lambda_grid = ["1/4", "49/100", "4/5"]
    sparse_lambdas = [zero_lambda]
    sparse_lambdas.extend([
        [value if index == kernel else "0" for index in range(_N)]
        for kernel in range(_N) for value in lambda_grid
    ])
    directions = _integer_directions(max_support=3)
    for vector_index, vector in enumerate(directions):
        z = _rank_one(vector)
        candidate = {
            "candidate_id": f"expanded_zc_{vector_index:03d}",
            "z_b": zero,
            "z_c": z,
            "lambdas": zero_lambda,
            "gram_vector": list(vector),
            "support_size": sum(value != 0 for value in vector),
        }
        signature = _gram_signature(candidate)
        if signature not in seen:
            candidates.append(candidate)
            seen.add(signature)
        for lambda_index, lambdas in enumerate(sparse_lambdas):
            candidate = {
                "candidate_id": f"expanded_zb_{vector_index:03d}_lambda_{lambda_index:02d}",
                "z_b": z,
                "z_c": zero,
                "lambdas": list(lambdas),
                "gram_vector": list(vector),
                "support_size": sum(value != 0 for value in vector),
                "lambda_grid_index": lambda_index,
            }
            signature = _gram_signature(candidate)
            if signature not in seen:
                candidates.append(candidate)
                seen.add(signature)
    return tuple(candidates)


def _pair_text(real: Fraction, imaginary: Fraction) -> dict[str, str]:
    return {"re": _fraction_text(real), "im": _fraction_text(imaginary)}


def _phase_rotate_real_witness(matrix, phases):
    """Embed a real-rational witness and apply exact diagonal U^dagger Z U."""
    size = len(matrix)
    doubled_phases = list(phases) + list(phases)
    result = []
    for i in range(size):
        row = []
        for j in range(size):
            value = Fraction(matrix[i][j])
            left_real, left_imaginary = doubled_phases[i]
            right_real, right_imaginary = doubled_phases[j]
            # conj(left) * real(value) * right, with Gaussian-rational phases.
            real = value * (left_real * right_real + left_imaginary * right_imaginary)
            imaginary = value * (left_real * right_imaginary - left_imaginary * right_real)
            row.append(_pair_text(real, imaginary))
        result.append(row)
    return result


def _complex_witness_signature(candidate: dict[str, Any]) -> tuple[Any, ...]:
    return tuple(
        tuple((item["re"], item["im"]) for item in row)
        for key in ("z_b", "z_c")
        for row in candidate[key]
    ) + (tuple(candidate["lambdas"]),)


def _complex_integer_directions(size: int = 2 * _N, *, max_support: int = 2):
    """Enumerate Gaussian-integer directions with first nonzero entry fixed to 1."""
    phases = (
        (Fraction(1), Fraction(0)), (Fraction(-1), Fraction(0)),
        (Fraction(0), Fraction(1)), (Fraction(0), Fraction(-1)),
    )
    directions = []
    for support in range(1, max_support + 1):
        for indices in combinations(range(size), support):
            for remaining_phases in product(phases, repeat=support - 1):
                vector = [(Fraction(0), Fraction(0)) for _ in range(size)]
                vector[indices[0]] = (Fraction(1), Fraction(0))
                for index, phase in zip(indices[1:], remaining_phases):
                    vector[index] = phase
                directions.append(tuple(vector))
    return tuple(directions)


def _complex_rational_directions(size: int = 2 * _N, *, max_support: int = 2,
                                 denominator: int = 2):
    """Enumerate a finite Gaussian-rational grid with first entry normalized."""
    coordinates = tuple(
        (Fraction(real, denominator), Fraction(imaginary, denominator))
        for real in range(-denominator, denominator + 1)
        for imaginary in range(-denominator, denominator + 1)
        if real != 0 or imaginary != 0
    )
    directions = []
    for support in range(1, max_support + 1):
        for indices in combinations(range(size), support):
            for remaining in product(coordinates, repeat=support - 1):
                vector = [(Fraction(0), Fraction(0)) for _ in range(size)]
                vector[indices[0]] = (Fraction(1), Fraction(0))
                for index, coordinate in zip(indices[1:], remaining):
                    vector[index] = coordinate
                directions.append(tuple(vector))
    return tuple(directions)


def _complex_rank_one(vector):
    result = []
    for left_real, left_imaginary in vector:
        row = []
        for right_real, right_imaginary in vector:
            real = left_real * right_real + left_imaginary * right_imaginary
            imaginary = left_imaginary * right_real - left_real * right_imaginary
            row.append(_pair_text(real, imaginary))
        result.append(row)
    return result


def finite_complex_matrix_dual_dictionary(profile: str = "compact") -> tuple[dict[str, Any], ...]:
    """Return compact fixtures or finite Gaussian-rational Gram grids.

    Integer support-2/3 profiles have 726/4246 candidates. The rational
    support-2 profile uses numerator components in {-2,-1,0,1,2} over two and
    has 4026 candidates after exact deduplication. All are finite and
    incomplete; no SDP completeness is claimed.
    """
    phases = (
        ((Fraction(1), Fraction(0)), (Fraction(1), Fraction(0)), (Fraction(1), Fraction(0))),
        ((Fraction(1), Fraction(0)), (Fraction(0), Fraction(1)), (Fraction(1), Fraction(0))),
    )
    phase_names = ("real", "kernel2_i")
    candidates = []
    seen = set()
    for base in finite_matrix_dual_dictionary("compact"):
        for phase_name, phase in zip(phase_names, phases):
            candidate = {
                "candidate_id": f"{base['candidate_id']}_{phase_name}",
                "z_b": _phase_rotate_real_witness(base["z_b"], phase),
                "z_c": _phase_rotate_real_witness(base["z_c"], phase),
                "lambdas": list(base["lambdas"]),
            }
            signature = _complex_witness_signature(candidate)
            if signature not in seen:
                candidates.append(candidate)
                seen.add(signature)
    if profile == "compact":
        return tuple(candidates)
    if profile not in {
        "expanded_support2", "expanded_support3", "expanded_rational_support2",
    }:
        raise ValueError(
            "profile must be 'compact', 'expanded_support2', 'expanded_support3', "
            "or 'expanded_rational_support2'"
        )
    max_support = 2 if profile in {"expanded_support2", "expanded_rational_support2"} else 3
    directions = (
        _complex_rational_directions(max_support=max_support, denominator=2)
        if profile == "expanded_rational_support2"
        else _complex_integer_directions(max_support=max_support)
    )

    zero = [[{"re": "0/1", "im": "0/1"} for _ in range(2 * _N)] for _ in range(2 * _N)]
    lambda_values = ("1/4", "49/100", "4/5")
    lambda_grid = [["0", "0", "0"]]
    lambda_grid.extend([
        [value if index == kernel else "0" for index in range(_N)]
        for kernel in range(_N) for value in lambda_values
    ])
    for vector_index, vector in enumerate(directions):
        gram = _complex_rank_one(vector)
        candidate = {
            "candidate_id": f"expanded_complex_zc_{vector_index:03d}",
            "z_b": zero,
            "z_c": gram,
            "lambdas": ["0", "0", "0"],
            "gram_support": sum(value != (Fraction(0), Fraction(0)) for value in vector),
        }
        signature = _complex_witness_signature(candidate)
        if signature not in seen:
            candidates.append(candidate)
            seen.add(signature)
        for lambda_index, lambdas in enumerate(lambda_grid):
            candidate = {
                "candidate_id": f"expanded_complex_zb_{vector_index:03d}_lambda_{lambda_index:02d}",
                "z_b": gram,
                "z_c": zero,
                "lambdas": list(lambdas),
                "gram_support": sum(value != (Fraction(0), Fraction(0)) for value in vector),
            }
            signature = _complex_witness_signature(candidate)
            if signature not in seen:
                candidates.append(candidate)
                seen.add(signature)
    return tuple(candidates)


def propose_complex_matrix_rational_dual_exclusion(
    moment_box: object,
    *,
    x_interval: object,
    q_upper_by_kernel: object,
    max_candidates: int | None = None,
    dictionary_profile: str = "compact",
) -> dict[str, Any]:
    """Search a bounded complex witness dictionary and fail closed."""
    try:
        dictionary = finite_complex_matrix_dual_dictionary(dictionary_profile)
    except ValueError as exc:
        return {
            "schema": COMPLEX_SCHEMA,
            "status": "ABSTAIN_COMPLEX_PROPOSER_PROFILE",
            "candidate_profile": dictionary_profile,
            "candidate_denominator": {
                "planned": 0, "valid": 0, "failed": 0, "abstained": 0,
                "evaluated": 0, "early_certificate_stop": 0, "budget_stop": 0,
            },
            "reasons": [str(exc)],
            "certified_exclusion": False,
            "certified": False,
            "physical_score": None,
        }
    planned = len(dictionary)
    if (max_candidates is not None
            and (isinstance(max_candidates, bool) or not isinstance(max_candidates, int)
                 or max_candidates < 1)):
        return {
            "schema": COMPLEX_SCHEMA,
            "status": "ABSTAIN_COMPLEX_PROPOSER_BUDGET",
            "candidate_denominator": {
                "planned": planned, "valid": 0, "failed": 0, "abstained": planned,
                "evaluated": 0, "early_certificate_stop": 0, "budget_stop": 0,
                "unvisited_due_to_invalid_request": planned,
            },
            "certified_exclusion": False,
            "certified": False,
            "physical_score": None,
        }
    budget = planned if max_candidates is None else min(planned, max_candidates)
    valid = failed = evaluated = 0
    best = None
    for candidate in dictionary[:budget]:
        result = verify_complex_matrix_rational_dual(
            moment_box,
            x_interval=x_interval,
            q_upper_by_kernel=q_upper_by_kernel,
            z_b=candidate["z_b"], z_c=candidate["z_c"],
            lambdas=candidate["lambdas"],
        )
        evaluated += 1
        if result["status"] == "ABSTAIN_COMPLEX_HERMITIAN_INPUT":
            failed += 1
            continue
        if not result["certificate_admissible"]:
            failed += 1
            continue
        valid += 1
        phi = Fraction(result["max_phi_upper_exact"])
        if best is None or phi < Fraction(best["result"]["max_phi_upper_exact"]):
            best = {"candidate": candidate, "result": result}
        if result["certified_exclusion"]:
            return {
                "schema": COMPLEX_SCHEMA,
                "status": "CERTIFIED_EXCLUSION",
                "candidate_profile": dictionary_profile,
                "certified_exclusion": True,
                "certificate": candidate,
                "certificate_check": result,
                "candidate_denominator": {
                    "planned": planned, "valid": valid, "failed": failed,
                    "abstained": planned - evaluated, "evaluated": evaluated,
                    "early_certificate_stop": budget - evaluated,
                    "budget_stop": planned - budget,
                },
                "mathematical_exclusion_verified": True,
                "physical_evidence_certified": False,
                "certified": False,
                "physical_score": None,
            }
    if best is None:
        status = "ABSTAIN_COMPLEX_PROPOSER_INPUT"
        best_upper = None
        best_candidate = None
    else:
        status = "UNRESOLVED_REGION_RETAINED"
        best_upper = best["result"]["max_phi_upper_exact"]
        best_candidate = best["candidate"]
    return {
        "schema": COMPLEX_SCHEMA,
        "status": status,
        "candidate_profile": dictionary_profile,
        "certified_exclusion": False,
        "best_admissible_candidate": best_candidate,
        "best_admissible_phi_upper_exact": best_upper,
        "candidate_denominator": {
            "planned": planned, "valid": valid, "failed": failed,
            "abstained": planned - evaluated, "evaluated": evaluated,
            "early_certificate_stop": 0,
            "budget_stop": planned - budget if budget < planned else 0,
        },
        "mathematical_exclusion_verified": False,
        "interpretation": "no strict-negative admissible witness found; retain the entire x-cell",
        "certified": False,
        "physical_score": None,
    }


def propose_matrix_rational_dual_exclusion(
    moment_box: object,
    *,
    x_interval: object,
    q_upper_by_kernel: object,
    max_candidates: int | None = None,
    dictionary_profile: str = "compact",
) -> dict[str, Any]:
    """Search a finite rank-one witness dictionary with exact checking."""
    try:
        dictionary = finite_matrix_dual_dictionary(dictionary_profile)
    except ValueError as exc:
        return {
            "schema": SCHEMA,
            "status": "ABSTAIN_MATRIX_PROPOSER_PROFILE",
            "candidate_profile": dictionary_profile,
            "candidate_denominator": {
                "planned": 0, "valid": 0, "failed": 0, "abstained": 0,
                "evaluated": 0, "early_certificate_stop": 0, "budget_stop": 0,
            },
            "reasons": [str(exc)],
            "certified_exclusion": False,
            "certified": False,
            "physical_score": None,
        }
    planned = len(dictionary)
    if (max_candidates is not None
            and (isinstance(max_candidates, bool) or not isinstance(max_candidates, int)
                 or max_candidates < 1)):
        return {
            "schema": SCHEMA,
            "status": "ABSTAIN_MATRIX_PROPOSER_BUDGET",
                "candidate_profile": dictionary_profile,
            "candidate_denominator": {
                "planned": planned, "valid": 0, "failed": 0, "abstained": planned,
                "evaluated": 0, "early_certificate_stop": 0, "budget_stop": 0,
                "unvisited_due_to_invalid_request": planned,
            },
            "certified_exclusion": False,
            "certified": False,
            "physical_score": None,
        }
    budget = planned if max_candidates is None else min(planned, max_candidates)
    valid = failed = evaluated = 0
    best = None
    for candidate in dictionary[:budget]:
        result = verify_matrix_rational_dual(
            moment_box,
            x_interval=x_interval,
            q_upper_by_kernel=q_upper_by_kernel,
            z_b=candidate["z_b"], z_c=candidate["z_c"], lambdas=candidate["lambdas"],
        )
        evaluated += 1
        if result["status"] == "ABSTAIN_MATRIX_DUAL_INPUT":
            failed += 1
            continue
        if not result["certificate_admissible"]:
            failed += 1
            continue
        valid += 1
        phi = Fraction(result["max_phi_upper_exact"])
        if best is None or phi < Fraction(best["result"]["max_phi_upper_exact"]):
            best = {"candidate": candidate, "result": result}
        if result["certified_exclusion"]:
            return {
                "schema": SCHEMA,
                "status": "CERTIFIED_EXCLUSION",
                "candidate_profile": dictionary_profile,
                "certified_exclusion": True,
                "certificate": candidate,
                "certificate_check": result,
                "candidate_denominator": {
                    "planned": planned, "valid": valid, "failed": failed,
                    "abstained": planned - evaluated, "evaluated": evaluated,
                    "early_certificate_stop": budget - evaluated,
                    "budget_stop": planned - budget,
                },
                "mathematical_exclusion_verified": True,
                "physical_evidence_certified": False,
                "certified": False,
                "physical_score": None,
            }
    if best is None:
        status = "ABSTAIN_MATRIX_PROPOSER_INPUT"
        best_upper = None
        best_candidate = None
    else:
        status = "UNRESOLVED_REGION_RETAINED"
        best_upper = best["result"]["max_phi_upper_exact"]
        best_candidate = best["candidate"]
    return {
        "schema": SCHEMA,
        "status": status,
        "candidate_profile": dictionary_profile,
        "certified_exclusion": False,
        "best_admissible_candidate": best_candidate,
        "best_admissible_phi_upper_exact": best_upper,
        "candidate_denominator": {
            "planned": planned, "valid": valid, "failed": failed,
            "abstained": planned - evaluated, "evaluated": evaluated,
            "early_certificate_stop": 0,
            "budget_stop": planned - budget if budget < planned else 0,
        },
        "mathematical_exclusion_verified": False,
        "interpretation": "no strict-negative admissible witness found; retain the entire x-cell",
        "certified": False,
        "physical_score": None,
    }
