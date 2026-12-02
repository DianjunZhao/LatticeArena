"""Necessary matrix-Hausdorff pencil checks for a fixed ground candidate.

This is a dense float64/complex128 CPU diagnostic. It checks necessary PSD
conditions after subtracting a caller-supplied ground node and PSD weight; it
is neither an SDP optimizer nor an outward-rounded certificate.
"""
from __future__ import annotations

import math
from typing import Any

import numpy as np


def matrix_moment_pencil(
    moments,
    *,
    ground_node: float,
    ground_weight,
    tolerance: float = 1e-10,
) -> dict[str, Any]:
    """Check necessary support-[0,x] PSD pencils after subtracting x^j G.

    For Hermitian matrix moments M_j and a fixed candidate ground atom
    x^j G, define N_j=M_j-x^j G. A common positive matrix measure for the
    residual spectrum on [0,x] implies

        A = [[N0,N1],[N1,N2]] >= 0,
        B = [[N1,N2],[N2,N3]] >= 0,
        x A - B >= 0.

    Passing these finite-dimensional necessary conditions does not prove that
    the candidate is feasible for the full moment problem.
    """
    try:
        m = np.asarray(moments)
    except (TypeError, ValueError) as exc:
        raise ValueError("moments must be a numeric array") from exc
    if (
        m.ndim != 3
        or m.shape[0] != 4
        or m.shape[1] != m.shape[2]
        or m.shape[1] == 0
        or m.dtype.kind not in "iufc"
        or not np.isfinite(m).all()
    ):
        raise ValueError("moments must be finite numeric matrices with shape (4,n,n)")

    x = float(ground_node)
    tol = float(tolerance)
    if not math.isfinite(x) or not 0.0 < x <= 1.0:
        raise ValueError("ground_node must be finite and in (0,1]")
    if not math.isfinite(tol) or tol <= 0.0:
        raise ValueError("tolerance must be finite and positive")

    try:
        weight = np.asarray(ground_weight)
    except (TypeError, ValueError) as exc:
        raise ValueError("ground_weight must be a numeric array") from exc
    if (
        weight.shape != m.shape[1:]
        or weight.dtype.kind not in "iufc"
        or not np.isfinite(weight).all()
    ):
        raise ValueError("ground_weight must be a finite numeric n-by-n matrix")
    if not np.allclose(weight, weight.conj().T, rtol=0.0, atol=tol):
        raise ValueError("ground_weight must be Hermitian")
    if not np.allclose(m, m.conj().swapaxes(-1, -2), rtol=0.0, atol=tol):
        raise ValueError("every moment matrix must be Hermitian")

    weight = 0.5 * (weight + weight.conj().T)
    weight_eigenvalues = np.linalg.eigvalsh(weight)
    if float(weight_eigenvalues[0]) < -tol:
        raise ValueError("ground_weight must be positive semidefinite")
    m = 0.5 * (m + m.conj().swapaxes(-1, -2))

    residual = np.asarray([m[j] - (x**j) * weight for j in range(4)])
    residual = 0.5 * (residual + residual.conj().swapaxes(-1, -2))
    n0, n1, n2, n3 = residual
    a = np.block([[n0, n1], [n1, n2]])
    b = np.block([[n1, n2], [n2, n3]])
    c = x * a - b
    a = 0.5 * (a + a.conj().T)
    b = 0.5 * (b + b.conj().T)
    c = 0.5 * (c + c.conj().T)

    moment_eigenvalues = np.asarray([np.linalg.eigvalsh(matrix) for matrix in m])
    residual_eigenvalues = np.asarray(
        [np.linalg.eigvalsh(matrix) for matrix in residual]
    )
    a_eigenvalues = np.linalg.eigvalsh(a)
    b_eigenvalues = np.linalg.eigvalsh(b)
    c_eigenvalues = np.linalg.eigvalsh(c)
    minimums = {
        "N0": float(residual_eigenvalues[0, 0]),
        "A": float(a_eigenvalues[0]),
        "B": float(b_eigenvalues[0]),
        "xA_minus_B": float(c_eigenvalues[0]),
    }
    passes = min(minimums.values()) >= -tol
    return {
        "schema": "wilson-f-lane-matrix-moment-pilot-v2",
        "status": (
            "NECESSARY_FIXED_GROUND_PENCIL_PASS"
            if passes
            else "FIXED_GROUND_PENCIL_FAIL"
        ),
        "ground_node": x,
        "dimension": int(m.shape[1]),
        "moment_min_eigenvalues": moment_eigenvalues[:, 0].tolist(),
        "residual_moment_min_eigenvalues": residual_eigenvalues[:, 0].tolist(),
        "ground_weight_min_eigenvalue": float(weight_eigenvalues[0]),
        "constraint_min_eigenvalues": minimums,
        "A_eigenvalues": a_eigenvalues.tolist(),
        "B_eigenvalues": b_eigenvalues.tolist(),
        "xA_minus_B_eigenvalues": c_eigenvalues.tolist(),
        "tolerance": tol,
        "arithmetic": "float64/complex128 eigensolver; no outward eigenvalue enclosure",
        "ground_weight_fitted": False,
        "necessary_conditions_only": True,
        "certified": False,
        "physical_score": None,
    }
