"""Exact coefficient-bound screens for D11 operator perturbations.

For a fixed degree-four Bernstein filter, this module compares a Chebyshev
noncommutative perturbation bound with the power-basis telescoping bound. It
uses exact ``Fraction`` arithmetic on the binary64 control/coefficient values.
The caller must supply a proved common self-adjoint spectral norm bound for
``X = I + H/6``; the helper does not inspect or certify production links.
"""
from __future__ import annotations

import math
import numbers
from fractions import Fraction
from typing import Any

from tasks.optimize_gaussian.chebyshev_baseline import (
    DEGREE,
    bernstein_to_chebyshev,
    validate_control_points,
)
from tasks.optimize_gaussian.d11_clenshaw_rounding_bound import (
    _transform_controls_exact,
)


def _fraction(value: Any, *, name: str) -> Fraction:
    if isinstance(value, Fraction):
        return value
    if isinstance(value, bool) or not isinstance(value, numbers.Real):
        raise ValueError(f"{name} must be a finite real number")
    if isinstance(value, numbers.Integral):
        return Fraction(int(value))
    numeric = float(value)
    if not math.isfinite(numeric):
        raise ValueError(f"{name} must be a finite real number")
    return Fraction.from_float(numeric)


def _chebyshev_bounds(m: Fraction, degree: int) -> tuple[list[Fraction], list[Fraction]]:
    """Return exact T_k(m), U_k(m) for the monotone outer bound m >= 1."""
    if m < 1:
        raise ValueError("spectral_norm_upper must be at least one")
    t = [Fraction(1)]
    u = [Fraction(1)]
    if degree >= 1:
        t.append(m)
        u.append(2 * m)
    for _ in range(2, degree + 1):
        t.append(2 * m * t[-1] - t[-2])
        u.append(2 * m * u[-1] - u[-2])
    return t, u


def _chebyshev_to_y_power(coefficients: list[Fraction]) -> list[Fraction]:
    """Convert sum_k a_k T_k(2y-1) to exact ascending powers of y."""
    basis: list[list[Fraction]] = [[Fraction(1)]]
    if len(coefficients) > 1:
        basis.append([Fraction(-1), Fraction(2)])
    for _k in range(2, len(coefficients)):
        previous = basis[-1]
        older = basis[-2]
        product = [Fraction(0)] * (len(previous) + 1)
        # T_k(2y-1) = 2(2y-1)T_{k-1}(2y-1)-T_{k-2}(2y-1).
        for power, value in enumerate(previous):
            product[power] -= 2 * value
            product[power + 1] += 4 * value
        for power, value in enumerate(older):
            product[power] -= value
        basis.append(product)
    result = [Fraction(0)] * len(coefficients)
    for coefficient, polynomial in zip(coefficients, basis):
        for power, value in enumerate(polynomial):
            result[power] += coefficient * value
    return result


def operator_perturbation_bound(
    control_points: object,
    *,
    delta_h_norm_upper: object,
    x_spectral_norm_upper: object = 1,
) -> dict[str, Any]:
    """Compare Chebyshev and monomial bounds for the applied D11 P4 filter.

    Let ``X=I+H/6`` and ``Y=I+H/12=(X+I)/2``. For exact self-adjoint
    ``X_can`` and ``X_store`` with both norms at most ``M>=1``, the
    noncommutative identity gives

    ``||P4(X_can)-P4(X_store)|| <= ||Delta H||/6 *
       sum_{k=1}^4 |a_k| k U_{k-1}(M)``.

    The independently valid monomial bound is
    ``||Delta H||/12 * sum_{j=1}^4 j |c_j| M_y**(j-1)``, where
    ``M_y=(M+1)/2``. The smaller bound is returned. Coefficients are the
    exact binary64 values actually produced by ``bernstein_to_chebyshev``;
    the difference from the exact rational Bernstein transform is reported
    separately as a one-operator coefficient-conversion bound.
    """
    controls_float = validate_control_points(control_points)
    delta_h = _fraction(delta_h_norm_upper, name="delta_h_norm_upper")
    m_x = _fraction(x_spectral_norm_upper, name="x_spectral_norm_upper")
    if delta_h < 0:
        raise ValueError("delta_h_norm_upper must be nonnegative")
    if m_x < 1:
        raise ValueError("x_spectral_norm_upper must be at least one")

    controls = [Fraction.from_float(float(value)) for value in controls_float]
    exact_coefficients = _transform_controls_exact(controls)
    applied_float = bernstein_to_chebyshev(controls_float)
    applied_coefficients = [Fraction.from_float(float(value)) for value in applied_float]
    t_bounds, u_bounds = _chebyshev_bounds(m_x, DEGREE)

    chebyshev_factor = sum((
        abs(applied_coefficients[k]) * k * u_bounds[k - 1]
        for k in range(1, DEGREE + 1)
    ), Fraction(0))
    chebyshev_bound = delta_h * chebyshev_factor / 6

    power_coefficients = _chebyshev_to_y_power(applied_coefficients)
    m_y = (m_x + 1) / 2
    monomial_factor = sum((
        power * abs(power_coefficients[power]) * m_y ** (power - 1)
        for power in range(1, DEGREE + 1)
    ), Fraction(0))
    monomial_bound = delta_h * monomial_factor / 12

    coefficient_deltas = [actual - exact for actual, exact
                          in zip(applied_coefficients, exact_coefficients)]
    coefficient_rounding_bound = sum((
        abs(delta) * t_bounds[k]
        for k, delta in enumerate(coefficient_deltas)
    ), Fraction(0))
    selected_method = "chebyshev" if chebyshev_bound <= monomial_bound else "monomial"
    return {
        "schema": "optimize-d11-operator-perturbation-bound-v1",
        "status": "CONDITIONAL_EXACT_COEFFICIENT_BOUND",
        "estimand": "operator norm difference of the same D11 P4 filter on canonical and stored H",
        "delta_h_norm_upper": delta_h,
        "x_spectral_norm_upper": m_x,
        "y_spectral_norm_upper": m_y,
        "applied_chebyshev_coefficients": applied_coefficients,
        "exact_transform_coefficients": exact_coefficients,
        "coefficient_transform_deltas": coefficient_deltas,
        "coefficient_conversion_bound_one_operator": coefficient_rounding_bound,
        "chebyshev_lipschitz_factor": chebyshev_factor,
        "chebyshev_operator_bound": chebyshev_bound,
        "monomial_lipschitz_factor": monomial_factor,
        "monomial_operator_bound": monomial_bound,
        "selected_method": selected_method,
        "selected_operator_bound": min(chebyshev_bound, monomial_bound),
        "chebyshev_weights_k_U_kminus1": [
            Fraction(k) * u_bounds[k - 1] for k in range(1, DEGREE + 1)
        ],
        "arithmetic": "exact Fraction arithmetic on binary64 controls, transformed coefficients, and supplied bounds",
        "assumptions": [
            "canonical and stored X=I+H/6 are self-adjoint on the same Hilbert space/layout",
            "x_spectral_norm_upper is an independently proved outward upper bound for both operators",
            "delta_h_norm_upper independently encloses ||H_canonical-H_stored||_2",
        ],
        "coefficient_rounding_in_selected_transfer_bound": False,
        "production_links_or_rounding_certified": False,
        "physical_score": None,
    }
