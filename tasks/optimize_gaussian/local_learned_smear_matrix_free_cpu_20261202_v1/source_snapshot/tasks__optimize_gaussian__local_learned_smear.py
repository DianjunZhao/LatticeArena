"""Dense CPU mechanism candidate for a local gauge-invariant Bernstein smear.

This small-matrix implementation probes the algebraic candidate
    P_U = sum_i B_i(Y)^(1/2) D_i(U) B_i(Y)^(1/2)
with local plaquette-trace controls. It is not a production GPU kernel, an
optimizer, or evidence that spatially varying controls improve the objective.
"""
from __future__ import annotations

import math

import numpy as np

from .features import plaquettes


DEGREE = 4
_BINOMIAL = np.asarray([1.0, 4.0, 6.0, 4.0, 1.0])


def _finite_real_array(value, *, name: str) -> np.ndarray:
    raw = np.asarray(value)
    if (raw.dtype.kind not in "iuf" or raw.dtype.kind == "b"
            or np.iscomplexobj(raw)):
        raise ValueError(f"{name} must contain real integer or floating values")
    try:
        result = raw.astype(np.float64, copy=False)
    except (OverflowError, TypeError, ValueError) as exc:
        raise ValueError(f"{name} must contain finite float64 values") from exc
    if not np.isfinite(result).all():
        raise ValueError(f"{name} must contain finite float64 values")
    return result


def local_control_fields(links, coefficients) -> np.ndarray:
    """Map local normalized plaquette traces to four controls and ``D4=I``.

    ``coefficients[i] = (intercept, slope)`` defines
    ``D_i(x)=sigmoid(intercept+slope*mean_plane(ReTr(P(x))/3))`` for ``i<4``.
    The coefficients are exposed for a later training study, but this function
    does not fit them. Values are bounded to [-32,32] to keep the sigmoid
    evaluation finite in binary64. The returned shape is ``(5,z,y,x)``.
    """
    u = np.asarray(links)
    if (u.ndim != 6 or u.shape[0] != 3 or u.shape[-2:] != (3, 3)
            or any(n < 1 for n in u.shape[1:4]) or not np.isfinite(u).all()):
        raise ValueError("links must be finite with shape (3,z,y,x,3,3)")
    theta = _finite_real_array(coefficients, name="coefficients")
    if theta.shape != (4, 2) or np.any(np.abs(theta) > 32.0):
        raise ValueError("coefficients must have shape (4,2) and lie in [-32,32]")

    local_plaquette = np.mean(plaquettes(u), axis=-1)
    if (not np.isfinite(local_plaquette).all()
            or np.any(local_plaquette < -1.0 - 1e-8)
            or np.any(local_plaquette > 1.0 + 1e-8)):
        raise ValueError("normalized plaquette feature is outside its trace bound")
    logits = theta[:, 0, None, None, None] + theta[:, 1, None, None, None] * local_plaquette
    # Stable sigmoid without clipping the underlying model output.
    controls = np.empty_like(logits, dtype=np.float64)
    positive = logits >= 0.0
    controls[positive] = 1.0 / (1.0 + np.exp(-logits[positive]))
    exp_logits = np.exp(logits[~positive])
    controls[~positive] = exp_logits / (1.0 + exp_logits)
    return np.concatenate((controls, np.ones((1, *u.shape[1:4]))), axis=0)


def bernstein_blocks_dense(y, *, hermitian_tolerance=1e-10,
                           spectrum_tolerance=1e-9):
    """Return ``(B_i, sqrt(B_i))`` for a small Hermitian ``0 <= Y <= I``.

    The eigendecomposition and tolerances are floating-point diagnostics. A
    production implementation needs outward error bounds for the matrix
    functions and its link-derived spectral interval.
    """
    matrix = np.asarray(y)
    if (matrix.ndim != 2 or matrix.shape[0] != matrix.shape[1]
            or matrix.shape[0] == 0 or not np.isfinite(matrix).all()):
        raise ValueError("y must be a nonempty finite square matrix")
    htol = float(hermitian_tolerance)
    stol = float(spectrum_tolerance)
    if not math.isfinite(htol) or htol <= 0 or not math.isfinite(stol) or stol < 0:
        raise ValueError("tolerances must be finite, with hermitian_tolerance > 0")
    if not np.allclose(matrix, matrix.conj().T, rtol=0.0, atol=htol):
        raise ValueError("y must be Hermitian")
    eigenvalues, vectors = np.linalg.eigh(matrix)
    if eigenvalues[0] < -stol or eigenvalues[-1] > 1.0 + stol:
        raise ValueError("spectrum of y must lie in [0,1] within tolerance")
    spectral_values = np.clip(eigenvalues, 0.0, 1.0)
    blocks = []
    roots = []
    for i in range(DEGREE + 1):
        values = (_BINOMIAL[i] * spectral_values**i
                  * (1.0 - spectral_values)**(DEGREE - i))
        root_values = np.sqrt(values)
        blocks.append((vectors * values) @ vectors.conj().T)
        roots.append((vectors * root_values) @ vectors.conj().T)
    return tuple(blocks), tuple(roots)


def local_bernstein_smear(y, site_controls, *, ncolor=3):
    """Build the local positive contraction ``P_U`` for a small dense matrix.

    ``site_controls`` has shape ``(5,z,y,x)`` and the site-major/color-minor
    basis is assumed. The final control must be exactly one, enforcing the
    ``Y=I`` endpoint when that mode exists.
    """
    spectral = np.asarray(y)
    controls = _finite_real_array(site_controls, name="site_controls")
    if (spectral.ndim != 2 or spectral.shape[0] != spectral.shape[1]
            or ncolor < 1 or spectral.shape[0] % ncolor != 0):
        raise ValueError("y dimension must be divisible by positive ncolor")
    if (controls.ndim != 4 or controls.shape[0] != DEGREE + 1
            or int(np.prod(controls.shape[1:])) * ncolor != spectral.shape[0]
            or np.any(controls < 0.0) or np.any(controls > 1.0)):
        raise ValueError("site_controls must have shape (5,z,y,x) and lie in [0,1]")
    if not np.all(controls[DEGREE] == 1.0):
        raise ValueError("the degree-4 endpoint control D4 must be identically one")
    _, roots = bernstein_blocks_dense(spectral)
    flat = controls.reshape(DEGREE + 1, -1)
    out = np.zeros_like(spectral, dtype=np.result_type(spectral.dtype, np.complex128))
    for i, root in enumerate(roots):
        diagonal = np.repeat(flat[i], ncolor)
        out += root @ (diagonal[:, None] * root)
    return 0.5 * (out + out.conj().T)


def gaussian_two_step_sandwich(y, p):
    """Return ``G^2 P G^2`` with ``G=0.4 I + 1.2 Y`` for small matrices."""
    matrix = np.asarray(y)
    smear = np.asarray(p)
    blocks = np.asarray(matrix)
    if (matrix.ndim != 2 or matrix.shape[0] != matrix.shape[1]
            or smear.shape != matrix.shape or not np.isfinite(matrix).all()
            or not np.isfinite(smear).all()):
        raise ValueError("y and p must be finite square matrices of matching shape")
    bernstein_blocks_dense(matrix)
    if not np.allclose(smear, smear.conj().T, rtol=0.0, atol=1e-10):
        raise ValueError("p must be Hermitian")
    gaussian = 0.4 * np.eye(matrix.shape[0]) + 1.2 * matrix
    gaussian2 = gaussian @ gaussian
    result = gaussian2 @ smear @ gaussian2
    return 0.5 * (result + result.conj().T)
