"""Exact scalar contract for a positive rational lower approximation to sqrt."""
from __future__ import annotations

from fractions import Fraction


def _fraction(value: object, name: str) -> Fraction:
    if isinstance(value, bool) or not isinstance(value, (int, Fraction)):
        raise ValueError(f"{name} must be an exact integer or Fraction")
    return Fraction(value)


def rational_sqrt_lower(x: int | Fraction) -> Fraction:
    """Return q(x)=2x/(1+x), an endpoint-preserving positive lower bound."""
    xq = _fraction(x, "x")
    if xq < 0 or xq > 1:
        raise ValueError("x must lie in [0,1]")
    return 2 * xq / (1 + xq)


def rational_sqrt_gap_identity(t: int | Fraction) -> Fraction:
    """Return sqrt(x)-q(x) exactly when x=t^2 and t is rational in [0,1]."""
    tq = _fraction(t, "t")
    if tq < 0 or tq > 1:
        raise ValueError("t must lie in [0,1]")
    x = tq * tq
    return tq - rational_sqrt_lower(x)


def rational_sqrt_uniform_gap_upper() -> Fraction:
    """Return the exact uniform bound 4/27 for sqrt(x)-2x/(1+x)."""
    return Fraction(4, 27)


def fixed_neumann_sqrt_lower(x: int | Fraction, iterations: int) -> Fraction:
    """Endpoint-preserving fixed-step approximation to ``sqrt(x)``.

    Let ``q(x)=2x/(1+x)`` and truncate the Neumann expansion for
    ``(I+U)^(-1)`` with ``E=(I-U)/2``:

        q_m(x) = x * sum_{j=0}^{m-1} ((1-x)/2)^j.

    On ``[0,1]``, ``q_m=q*(1-E**m)`` and ``0<=E<=1/2``, so this is a
    positive contraction below both ``q`` and ``sqrt(x)``. Its endpoints are
    exactly zero and one. The fixed polynomial is linear in its vector input,
    unlike a right-hand-side-adaptive stopping rule.
    """
    xq = _fraction(x, "x")
    if xq < 0 or xq > 1:
        raise ValueError("x must lie in [0,1]")
    if isinstance(iterations, bool) or not isinstance(iterations, int) or iterations < 1:
        raise ValueError("iterations must be a positive integer")
    e = (1 - xq) / 2
    return xq * sum((e ** index for index in range(iterations)), Fraction(0))


def fixed_neumann_root_error_upper(iterations: int) -> Fraction:
    """Uniform bound to ``sqrt(x)`` with a sharpened Neumann-tail maximum."""
    if isinstance(iterations, bool) or not isinstance(iterations, int) or iterations < 1:
        raise ValueError("iterations must be a positive integer")
    tail = fixed_neumann_truncation_error_upper(iterations)
    return Fraction(4, 27) + tail


def fixed_neumann_truncation_error_upper(iterations: int) -> Fraction:
    """Exact rational upper bound for ``||Q-Q_m||`` on ``[0,1]``.

    Since ``q(x) E(x)^m <= 2^(1-m) x (1-x)^m`` and the latter has its
    maximum at ``x=1/(m+1)``, the returned bound is
    ``2^(1-m) m^m/(m+1)^(m+1)``.
    """
    if isinstance(iterations, bool) or not isinstance(iterations, int) or iterations < 1:
        raise ValueError("iterations must be a positive integer")
    return Fraction(2, 2**iterations) * Fraction(
        iterations**iterations, (iterations + 1) ** (iterations + 1),
    )


def fixed_neumann_operator_contract(iterations: int) -> dict[str, str | int | None]:
    """Return the fixed-linear-iteration proof and production boundary."""
    if isinstance(iterations, bool) or not isinstance(iterations, int) or iterations < 1:
        raise ValueError("iterations must be a positive integer")
    return {
        "iterations": iterations,
        "inverse_polynomial": "z_m(A)=1/2 sum_{j=0}^{m-1}[(I-U)/2]^j, A=I+U",
        "root_polynomial": "Q_m(U)=U sum_{j=0}^{m-1}[(I-U)/2]^j",
        "inverse_residual_operator_norm_upper_exact": f"1/{2**iterations}",
        "root_truncation_error_operator_norm_upper_exact": str(
            fixed_neumann_truncation_error_upper(iterations)
        ),
        "root_error_upper_exact": str(fixed_neumann_root_error_upper(iterations)),
        "positivity_contraction_and_endpoints": "0<=Q_m(U)<=Q(U)<=sqrt(U)<=I; Q_m(0)=0; Q_m(1)=I",
        "right_hand_side_scope": "fixed polynomial, hence linear and uniform over every RHS; scalar spectral proof supplies the operator-norm bound",
        "physical_score": None,
    }


def rational_sqrt_operator_contract() -> dict[str, str | int | None]:
    """Describe the exact functional-calculus and inner-solve boundary."""
    return {
        "scalar_function": "q(x)=2x/(1+x)",
        "operator_form": "Q(U)=2[I-(I+U)^(-1)]=2U(I+U)^(-1)",
        "domain": "U Hermitian with spectrum in [0,1]",
        "positivity_and_contraction": "0<=Q(U)<=I",
        "lower_root_order": "0<=Q(U)<=sqrt(U)",
        "endpoint_values": "Q(0)=0; Q(1)=I",
        "uniform_root_error_upper_exact": "4/27",
        "odd_sandwich_error_upper_exact": "8/27",
        "inverse_operator": "A=I+U has spectrum [1,2], so ||A^(-1)||<=1 and condition number<=2",
        "inner_solver_residual_scope": "must bound inverse action uniformly over all unit RHS; operator-norm receipts apply to fixed linear iterations, while adaptive CG needs a nonlinear all-RHS bound and composition proof; a single-RHS residual is insufficient",
        "physical_score": None,
    }
