"""CPU reference candidate for three-dimensional Morningstar-Peardon stout links.

The convention is the spatially isotropic choice rho_jk=rho and rho_4mu=0:
only spatial links are updated; each spatial link receives both orientations
of the staple in each of the other two spatial directions.  The caller owns
the boundary-condition and input-provenance receipts.
"""
from __future__ import annotations

import math
from typing import Any

import numpy as np


def _adjoint(matrix: np.ndarray) -> np.ndarray:
    return np.swapaxes(matrix.conj(), -1, -2)


def _validate_links(links: Any) -> np.ndarray:
    array = np.asarray(links)
    if (array.ndim != 7 or array.shape[0] != 4 or array.shape[-2:] != (3, 3)
            or array.dtype.kind != "c" or array.dtype.itemsize > 16
            or not np.isfinite(array).all()
            or any(n < 2 for n in array.shape[1:5])):
        raise ValueError(
            "links must be finite complex64/complex128 with shape "
            "(4,Nx,Ny,Nz,Nt,3,3), each lattice extent >= 2"
        )
    return np.asarray(array, dtype=np.complex128)


def apply_spatial_stout_step(links: Any, rho: float = 0.1) -> np.ndarray:
    """Apply one simultaneous spatial stout step to a 4D SU(3) link field.

    Staple and exponential conventions follow Morningstar and Peardon,
    Phys. Rev. D 69, 054501 (2004), Eqs. (1)-(5).  The input axes are
    ``(direction,x,y,z,t,color,color)`` and use periodic shifts.  Temporal
    links are copied unchanged.
    """
    current = _validate_links(links)
    if isinstance(rho, (bool, np.bool_)) or not isinstance(rho, (int, float, np.integer, np.floating)):
        raise ValueError("rho must be a finite real scalar")
    rho = float(rho)
    if not math.isfinite(rho) or rho < 0.0:
        raise ValueError("rho must be finite and nonnegative")

    updated = current.copy()
    identity = np.eye(3, dtype=np.complex128)
    for mu in range(3):
        u_mu = current[mu]
        staple_sum = np.zeros_like(u_mu)
        for nu in range(3):
            if nu == mu:
                continue
            u_nu = current[nu]
            u_nu_dag = _adjoint(u_nu)
            # ``current[mu]`` removes the direction axis, so x/y/z are 0/1/2.
            axis_mu = mu
            axis_nu = nu

            # U_nu(x) U_mu(x+nu) U_nu^dagger(x+mu)
            forward = (u_nu
                       @ np.roll(u_mu, -1, axis=axis_nu)
                       @ np.roll(u_nu_dag, -1, axis=axis_mu))

            # U_nu^dagger(x-nu) U_mu(x-nu) U_nu(x-nu+mu)
            u_nu_minus = np.roll(u_nu, +1, axis=axis_nu)
            backward = (_adjoint(u_nu_minus)
                        @ np.roll(u_mu, +1, axis=axis_nu)
                        @ np.roll(u_nu_minus, -1, axis=axis_mu))
            staple_sum += rho * (forward + backward)

        omega = staple_sum @ _adjoint(u_mu)
        anti_hermitian = _adjoint(omega) - omega
        trace = np.trace(anti_hermitian, axis1=-2, axis2=-1) / 3.0
        q = 0.5j * (anti_hermitian - trace[..., None, None] * identity)
        # In exact arithmetic q is Hermitian and traceless.  These projections
        # remove only floating-point antisymmetric/trace roundoff before eigh.
        q = 0.5 * (q + _adjoint(q))
        q_trace = np.trace(q, axis1=-2, axis2=-1) / 3.0
        q -= q_trace[..., None, None] * identity

        eigenvalues, eigenvectors = np.linalg.eigh(q)
        phase = np.exp(1j * eigenvalues)
        exp_iq = ((eigenvectors * phase[..., None, :])
                  @ _adjoint(eigenvectors))
        updated[mu] = exp_iq @ u_mu
    return updated


def spatial_stout_smear(links: Any, rho: float = 0.1, steps: int = 5) -> np.ndarray:
    """Apply ``steps`` full-field spatial stout iterations without in-place writes."""
    if isinstance(steps, (bool, np.bool_)) or not isinstance(steps, (int, np.integer)):
        raise ValueError("steps must be a nonnegative integer")
    if steps < 0:
        raise ValueError("steps must be a nonnegative integer")
    result = _validate_links(links).copy()
    for _ in range(int(steps)):
        result = apply_spatial_stout_step(result, rho)
    return result
