from __future__ import annotations

from fractions import Fraction

import numpy as np
import pytest

from tasks.optimize_gaussian.d11_operator_perturbation import (
    operator_perturbation_bound,
)
from tasks.optimize_gaussian.chebyshev_baseline import bernstein_to_chebyshev


def test_chebyshev_bound_tightens_monomial_on_flat_low_end_filter():
    result = operator_perturbation_bound(
        [0.0, 1.0, 1.0, 1.0, 1.0],
        delta_h_norm_upper=Fraction(3, 10),
        x_spectral_norm_upper=1,
    )
    assert result["chebyshev_weights_k_U_kminus1"] == [1, 4, 9, 16]
    assert result["chebyshev_operator_bound"] == Fraction(1, 10)
    assert result["monomial_operator_bound"] == Fraction(4, 5)
    assert result["selected_method"] == "chebyshev"
    assert result["selected_operator_bound"] * 8 == result["monomial_operator_bound"]
    assert result["coefficient_conversion_bound_one_operator"] == 0
    assert result["production_links_or_rounding_certified"] is False
    assert result["physical_score"] is None


def test_bounds_agree_for_y_four_and_keep_coefficient_error_separate():
    result = operator_perturbation_bound(
        [0.0, 0.0, 0.0, 0.0, 1.0],
        delta_h_norm_upper=Fraction(6, 100),
    )
    assert result["chebyshev_operator_bound"] == Fraction(1, 50)
    assert result["monomial_operator_bound"] == Fraction(1, 50)
    assert result["selected_operator_bound"] == Fraction(1, 50)
    assert result["coefficient_rounding_in_selected_transfer_bound"] is False


def _matmul(left, right):
    return [[sum((left[i][k] * right[k][j] for k in range(len(right))), Fraction(0))
             for j in range(len(right[0]))] for i in range(len(left))]


def _matsub(left, right):
    return [[left[i][j] - right[i][j] for j in range(len(left[0]))]
            for i in range(len(left))]


def _matadd(left, right):
    return [[left[i][j] + right[i][j] for j in range(len(left[0]))]
            for i in range(len(left))]


def _cheb_matrices(matrix, degree):
    identity = [[Fraction(int(i == j)) for j in range(len(matrix))]
                for i in range(len(matrix))]
    values = [identity]
    if degree:
        values.append(matrix)
    for _ in range(2, degree + 1):
        twice_product = [[2 * value for value in row]
                         for row in _matmul(matrix, values[-1])]
        values.append(_matsub(twice_product, values[-2]))
    return values


def _u_matrices(matrix, degree):
    identity = [[Fraction(int(i == j)) for j in range(len(matrix))]
                for i in range(len(matrix))]
    values = [identity]
    if degree:
        values.append([[2 * value for value in row] for row in matrix])
    for _ in range(2, degree + 1):
        twice_product = [[2 * value for value in row]
                         for row in _matmul(matrix, values[-1])]
        values.append(_matsub(twice_product, values[-2]))
    return values


def test_noncommutative_recurrence_matches_direct_polynomial_difference():
    a = [[Fraction(1, 2), Fraction(0)],
         [Fraction(0), Fraction(-1, 2)]]
    b = [[Fraction(0), Fraction(1, 4)],
         [Fraction(1, 4), Fraction(0)]]
    delta = _matsub(a, b)
    t_a = _cheb_matrices(a, 4)
    t_b = _cheb_matrices(b, 4)
    u_a = _u_matrices(a, 3)

    for degree in range(1, 5):
        rhs = _matmul(u_a[degree - 1], delta)
        for j in range(1, degree):
            term = _matmul(_matmul(u_a[degree - 1 - j], delta), t_b[j])
            rhs = _matadd(rhs, [[2 * value for value in row] for row in term])
        assert rhs == _matsub(t_a[degree], t_b[degree])

    # An invalid commutation of Delta and T_j(B) breaks the degree-two identity.
    wrong = _matmul(u_a[1], delta)
    wrong = _matadd(wrong, [[2 * value for value in row]
                            for row in _matmul(t_b[1], delta)])
    assert wrong != _matsub(t_a[2], t_b[2])


def _scalar_chebyshev_value(coefficients, x):
    t = [Fraction(1), x]
    for _ in range(2, len(coefficients)):
        t.append(2 * x * t[-1] - t[-2])
    return sum((coefficient * value for coefficient, value in zip(coefficients, t)),
               Fraction(0))


def test_expanded_spectrum_uses_u_polynomial_not_k_squared_shortcut():
    m = Fraction(11, 10)
    step = Fraction(1, 10000)
    delta_h = 6 * step
    result = operator_perturbation_bound(
        [0.0, 0.0, 0.0, 0.0, 1.0],
        delta_h_norm_upper=delta_h,
        x_spectral_norm_upper=m,
    )
    coeffs = result["applied_chebyshev_coefficients"]
    actual = abs(_scalar_chebyshev_value(coeffs, m)
                 - _scalar_chebyshev_value(coeffs, m - step))
    incorrect_k_squared = delta_h * sum((
        abs(coeffs[k]) * k * k for k in range(1, 5)
    ), Fraction(0)) / 6
    assert result["selected_operator_bound"] >= actual
    assert incorrect_k_squared < actual
    assert result["x_spectral_norm_upper"] == m


@pytest.mark.parametrize(
    "controls, delta, m",
    [
        ([0.0, 0.2, 0.5, 0.8, 1.0], -1, 1),
        ([0.0, 0.2, 0.5, 0.8, 1.0], 1, 0.99),
        ([0.0, 0.2, 0.5, 0.8, 1.0], float("inf"), 1),
        ([0.0, 0.8, 0.5, 0.8, 1.0], 1, 1),
    ],
)
def test_invalid_bounds_or_controls_are_rejected(controls, delta, m):
    with pytest.raises(ValueError):
        operator_perturbation_bound(
            controls, delta_h_norm_upper=delta, x_spectral_norm_upper=m,
        )
