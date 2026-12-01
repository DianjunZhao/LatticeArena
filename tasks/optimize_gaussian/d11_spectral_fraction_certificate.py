"""Exact-rational outward certificates for D11's assumed link-residual bound.

The input epsilon and Bernstein controls are interpreted as their exact
binary64 dyadic values. This certifies only the mathematical propagation from
that assumed residual cap to spectral, response, and sandwich bounds; it does
not certify the provenance of epsilon or floating-point operator application.
"""
from __future__ import annotations

import math
from fractions import Fraction
from typing import Any

from core.numerics import as_finite_real

from .chebyshev_baseline import validate_control_points


def _fraction_string(value: Fraction) -> str:
    return f"{value.numerator}/{value.denominator}"


def _float_outward(value: Fraction, *, upward: bool) -> float:
    """Round an exact rational to binary64 in a specified outward direction."""
    try:
        rounded = float(value)
    except OverflowError as exc:
        raise ValueError("rational certificate endpoint overflows binary64") from exc
    if not math.isfinite(rounded):
        raise ValueError("rational certificate endpoint overflows binary64")
    represented = Fraction.from_float(rounded)
    if upward and represented < value:
        rounded = math.nextafter(rounded, math.inf)
    elif not upward and represented > value:
        rounded = math.nextafter(rounded, -math.inf)
    if not math.isfinite(rounded):
        raise ValueError("outward binary64 endpoint overflows")
    return rounded


def _sqrt_fraction_bounds(value: Fraction, bits: int) -> tuple[Fraction, Fraction]:
    """Return exact dyadic lower/upper bounds for sqrt(value)."""
    if value < 0:
        raise ValueError("square-root input must be nonnegative")
    if isinstance(bits, bool) or not isinstance(bits, int) or bits < 1:
        raise ValueError("bits must be a positive integer")
    if value == 0:
        return Fraction(0), Fraction(0)
    scaled_numerator = value.numerator << (2 * bits)
    quotient = scaled_numerator // value.denominator
    root_floor = math.isqrt(quotient)
    denominator = 1 << bits
    lower = Fraction(root_floor, denominator)
    if root_floor * root_floor * value.denominator == scaled_numerator:
        return lower, lower
    return lower, Fraction(root_floor + 1, denominator)


def build_d11_fraction_certificate(
    unitarity_residual_bound: Any,
    control_points: Any,
    *,
    gaussian_alpha: Any = 0.1,
    sqrt_bits: int = 192,
) -> dict[str, Any]:
    """Certify D11 response bounds under an exact dyadic epsilon assumption.

    For each spatial link assume the exact inequality
    ``||U^dagger U-I||_2 <= epsilon``, where epsilon is the exact value of the
    supplied binary64 scalar. All subsequent scalar arithmetic is performed
    with :class:`fractions.Fraction`; square roots are enclosed by an integer
    square-root bracket with ``sqrt_bits`` dyadic bits.
    """
    epsilon_float = as_finite_real(
        unitarity_residual_bound, name="unitarity_residual_bound",
    )
    if epsilon_float < 0.0:
        raise ValueError("unitarity_residual_bound must be nonnegative")
    alpha_float = as_finite_real(gaussian_alpha, name="gaussian_alpha")
    epsilon = Fraction.from_float(epsilon_float)
    alpha = Fraction.from_float(alpha_float)
    controls_array = validate_control_points(control_points)
    controls = tuple(Fraction.from_float(float(value)) for value in controls_array)

    scale_lo, scale_hi = _sqrt_fraction_bounds(1 + epsilon, sqrt_bits)
    d_lo = (scale_lo - 1) / 2
    d_hi = (scale_hi - 1) / 2
    c_lo = 4 * d_lo * (1 + 2 * d_lo) ** 3
    c_hi = 4 * d_hi * (1 + 2 * d_hi) ** 3
    required_b0_hi = c_hi / (1 + c_hi)
    minimum_b0 = _float_outward(required_b0_hi, upward=True)
    if controls[0] < Fraction.from_float(minimum_b0):
        raise ValueError("control_points[0] is below the certified minimum_b0")

    b0 = controls[0]
    response_lower = b0 - c_hi * (1 - b0)
    response_upper = 1 + c_hi * (1 - b0)
    if response_lower < 0:
        raise AssertionError("outward Bernstein floor failed to ensure positivity")

    y_lo = -d_hi
    y_hi = 1 + d_hi
    h_lo = -12 * (1 + d_hi)
    h_hi = 12 * d_hi
    g_at_y_lo = 1 - 6 * alpha + 12 * alpha * y_lo
    g_at_y_hi = 1 - 6 * alpha + 12 * alpha * y_hi
    g_interval = (min(g_at_y_lo, g_at_y_hi), max(g_at_y_lo, g_at_y_hi))
    g_norm_upper = max(abs(g_at_y_lo), abs(g_at_y_hi))
    sandwich_upper = g_norm_upper**4 * response_upper

    return {
        "schema": "d11-exact-dyadic-residual-fraction-certificate-v1",
        "assumptions": {
            "epsilon_interpretation": "exact binary64 dyadic value",
            "per_link_residual": "||U^dagger U-I||_2 <= epsilon for every spatial link",
            "spatial_directions": 3,
            "polynomial_degree": 4,
            "bernstein_controls": [float(value) for value in controls_array],
            "gaussian_alpha_interpretation": "exact binary64 dyadic value",
        },
        "sqrt_bits": sqrt_bits,
        "epsilon_fraction": _fraction_string(epsilon),
        "link_norm_upper_fraction": _fraction_string(scale_hi),
        "d_fraction_interval": [_fraction_string(d_lo), _fraction_string(d_hi)],
        "d_float_outward_interval": [
            _float_outward(d_lo, upward=False),
            _float_outward(d_hi, upward=True),
        ],
        "y_fraction_interval": [_fraction_string(y_lo), _fraction_string(y_hi)],
        "y_float_outward_interval": [
            _float_outward(y_lo, upward=False),
            _float_outward(y_hi, upward=True),
        ],
        "h_fraction_interval": [_fraction_string(h_lo), _fraction_string(h_hi)],
        "h_float_outward_interval": [
            _float_outward(h_lo, upward=False),
            _float_outward(h_hi, upward=True),
        ],
        "derivative_excursion_fraction_upper": _fraction_string(c_hi),
        "minimum_b0_fraction_required_upper": _fraction_string(required_b0_hi),
        "minimum_b0_binary64_ceiling": minimum_b0,
        "bernstein_response_fraction_interval": [
            _fraction_string(response_lower), _fraction_string(response_upper),
        ],
        "bernstein_response_float_outward_interval": [
            _float_outward(response_lower, upward=False),
            _float_outward(response_upper, upward=True),
        ],
        "gaussian_step_fraction_interval": [
            _fraction_string(g_interval[0]), _fraction_string(g_interval[1]),
        ],
        "gaussian_step_float_outward_interval": [
            _float_outward(g_interval[0], upward=False),
            _float_outward(g_interval[1], upward=True),
        ],
        "gaussian_step_operator_norm_fraction_upper": _fraction_string(g_norm_upper),
        "gaussian_step_operator_norm_binary64_upper": _float_outward(
            g_norm_upper, upward=True,
        ),
        "sandwich_operator_norm_fraction_upper": _fraction_string(sandwich_upper),
        "sandwich_operator_norm_binary64_upper": _float_outward(
            sandwich_upper, upward=True,
        ),
        "conditional_scalar_enclosure_certified": True,
        "epsilon_source_residual_certified": False,
        "operator_roundoff_certified": False,
        "physical_score": None,
    }
