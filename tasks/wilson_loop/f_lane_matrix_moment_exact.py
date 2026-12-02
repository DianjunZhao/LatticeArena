"""Exact rational checks for real-symmetric fixed-node matrix moment pencils.

All principal minors are evaluated with fractions.Fraction. This proves PSD
or non-PSD for the supplied rational matrices, but only for that fixed
candidate; it does not enclose uncertain measurements or search over x and G.
"""
from __future__ import annotations

from fractions import Fraction
from itertools import combinations
from typing import Any


def _fraction(value: Any, name: str) -> Fraction:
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
            raise ValueError(f"{name} must be an exact rational string") from exc
    raise ValueError(f"{name} must be int, Fraction, or rational string")


def _matrix(value: Any, name: str, dimension: int | None = None):
    if hasattr(value, "tolist"):
        value = value.tolist()
    if not isinstance(value, (list, tuple)) or not value:
        raise ValueError(f"{name} must be a non-empty square matrix")
    rows = []
    for i, row in enumerate(value):
        if not isinstance(row, (list, tuple)):
            raise ValueError(f"{name}[{i}] must be a row")
        rows.append([_fraction(entry, f"{name}[{i}]") for entry in row])
    n = len(rows)
    if any(len(row) != n for row in rows):
        raise ValueError(f"{name} must be square")
    if dimension is not None and n != dimension:
        raise ValueError(f"{name} has the wrong dimension")
    if any(rows[i][j] != rows[j][i] for i in range(n) for j in range(n)):
        raise ValueError(f"{name} must be symmetric")
    return rows


def _determinant(matrix):
    n = len(matrix)
    if n == 0:
        return Fraction(1)
    work = [row[:] for row in matrix]
    sign = 1
    determinant = Fraction(1)
    for column in range(n):
        pivot_row = next(
            (row for row in range(column, n) if work[row][column] != 0),
            None,
        )
        if pivot_row is None:
            return Fraction(0)
        if pivot_row != column:
            work[column], work[pivot_row] = work[pivot_row], work[column]
            sign *= -1
        pivot = work[column][column]
        determinant *= pivot
        for row in range(column + 1, n):
            if work[row][column] == 0:
                continue
            factor = work[row][column] / pivot
            for j in range(column + 1, n):
                work[row][j] -= factor * work[column][j]
            work[row][column] = Fraction(0)
    return sign * determinant


def _psd_report(matrix):
    n = len(matrix)
    minimum = None
    minimum_indices = None
    count = 0
    negative_count = 0
    for size in range(1, n + 1):
        for indices in combinations(range(n), size):
            principal = [
                [matrix[i][j] for j in indices]
                for i in indices
            ]
            minor = _determinant(principal)
            count += 1
            if minimum is None or minor < minimum:
                minimum = minor
                minimum_indices = list(indices)
            if minor < 0:
                negative_count += 1
    return {
        "psd": negative_count == 0,
        "principal_minor_count": count,
        "negative_principal_minor_count": negative_count,
        "minimum_principal_minor": str(minimum),
        "minimum_principal_minor_indices": minimum_indices,
    }


def _block(top_left, top_right, bottom_left, bottom_right):
    return (
        [top_left[i][:] + top_right[i][:] for i in range(len(top_left))]
        + [
            bottom_left[i][:] + bottom_right[i][:]
            for i in range(len(bottom_left))
        ]
    )


def exact_matrix_moment_pencil(moments, *, ground_node, ground_weight) -> dict:
    """Exactly check necessary pencil PSD conditions for rational real inputs.

    The four input matrices are M0..M3. The candidate ground contribution is
    x^j G. For a residual positive matrix measure on [0,x], N0, A, B, and
    xA-B must be PSD. Exact passing is necessary but not sufficient for full
    matrix moment feasibility.
    """
    if hasattr(moments, "tolist"):
        moments = moments.tolist()
    if not isinstance(moments, (list, tuple)) or len(moments) != 4:
        raise ValueError("moments must contain exactly four matrices")
    first = _matrix(moments[0], "moments[0]")
    dimension = len(first)
    parsed = [first] + [
        _matrix(value, f"moments[{j}]", dimension=dimension)
        for j, value in enumerate(moments[1:], start=1)
    ]
    x = _fraction(ground_node, "ground_node")
    if not 0 < x <= 1:
        raise ValueError("ground_node must be in (0,1]")
    ground = _matrix(ground_weight, "ground_weight", dimension=dimension)
    ground_report = _psd_report(ground)
    if not ground_report["psd"]:
        raise ValueError("ground_weight must be positive semidefinite")

    residual = []
    for j, moment in enumerate(parsed):
        factor = x**j
        residual.append(
            [
                [moment[i][k] - factor * ground[i][k] for k in range(dimension)]
                for i in range(dimension)
            ]
        )
    n0, n1, n2, n3 = residual
    a = _block(n0, n1, n1, n2)
    b = _block(n1, n2, n2, n3)
    c = [
        [
            x * a[i][j] - b[i][j]
            for j in range(2 * dimension)
        ]
        for i in range(2 * dimension)
    ]
    checks = {
        "N0": _psd_report(n0),
        "A": _psd_report(a),
        "B": _psd_report(b),
        "xA_minus_B": _psd_report(c),
    }
    passed = all(result["psd"] for result in checks.values())
    return {
        "schema": "wilson-f-lane-matrix-moment-exact-v1",
        "status": (
            "EXACT_NECESSARY_FIXED_GROUND_PENCIL_PASS"
            if passed
            else "EXACT_FIXED_GROUND_PENCIL_FAIL"
        ),
        "ground_node": str(x),
        "dimension": dimension,
        "ground_weight_psd": ground_report["psd"],
        "constraints": checks,
        "arithmetic": "exact Fraction principal minors; real symmetric only",
        "necessary_conditions_only": True,
        "certified": False,
        "physical_score": None,
    }
