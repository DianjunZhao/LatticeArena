"""Conditional roundoff envelope for the canonical complex128 Y callback.

The envelope is a source-level model under correctly-rounded binary64 scalar
operations and a conventional three-term complex dot-product contract. It is
not a claim that the active NumPy/BLAS implementation has supplied such a
contract or a producer-owned outward runtime receipt.
"""
from __future__ import annotations

import contextlib
import csv
import hashlib
import io
import json
from dataclasses import dataclass
from decimal import Decimal, ROUND_CEILING, localcontext
from fractions import Fraction
from math import isqrt
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .local_learned_smear_clenshaw import bernstein_sqrt_chebyshev_coefficients
from .local_learned_smear_macro_error_ledger import (
    _exact_vector,
    _qtext,
    _sha256,
    _sqrt_upper,
    _vector_norm_squared,
    _vector_sub,
)
from .local_learned_smear_same_y_full_diagnostic import _matrix_free_y
from .local_learned_smear_y_stencil_primitive_dag import (
    LENGTH,
    NCOLOR,
    _array_sha256,
    _apply_complex_sparse,
    _exact_rational_y,
    _rational_su3_fixture,
    _complex_sparse_sha256,
)


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / "tasks/optimize_gaussian/local_learned_smear_y_roundoff_bound_20261203_v3"
UNIT_ROUNDOFF = Fraction(1, 2**53)
HALF_MIN_SUBNORMAL = Fraction(1, 2**1075)
COEFFICIENT_MAX = Decimal(3) / Decimal(4)
SPECTRAL_Y = (Fraction(1, 8), Fraction(7, 8))
ARTIFACTS = ("README.md", "summary.json", "checks.csv", "roundoff_envelope.png")
SOURCE_PATHS = (
    "tasks/optimize_gaussian/kernels.py",
    "tasks/optimize_gaussian/features.py",
    "tasks/optimize_gaussian/local_learned_smear_same_y_full_diagnostic.py",
    "tasks/optimize_gaussian/local_learned_smear_y_stencil_primitive_dag.py",
    "tasks/optimize_gaussian/local_learned_smear_clenshaw.py",
    "tasks/optimize_gaussian/local_learned_smear_odd_factorization.py",
    "tasks/optimize_gaussian/local_learned_smear.py",
    "tasks/optimize_gaussian/local_learned_smear_y_roundoff_bound.py",
    "tests/test_optimize_local_learned_smear_y_roundoff_bound.py",
)


@dataclass(frozen=True)
class OperatorError:
    """Exact norm cap and affine all-input error cap alpha*||x|| + beta."""

    norm: Decimal
    alpha: Decimal = Decimal(0)
    beta: Decimal = Decimal(0)


def _dec_fraction_upper(value: Fraction) -> Decimal:
    if value < 0:
        raise ValueError("only nonnegative fractions can be converted")
    with localcontext() as ctx:
        ctx.prec = 100
        ctx.rounding = ROUND_CEILING
        return Decimal(value.numerator) / Decimal(value.denominator)


def _sqrt_fraction_upper(value: Fraction) -> Decimal:
    # Decimal.sqrt() is specified to round half-even regardless of the context
    # rounding mode.  Form a scale-relative exact rational bracket instead, so
    # it remains useful for both subnormal-size and near-DBL_MAX magnitudes.
    if value < 0:
        raise ValueError("square-root input must be nonnegative")
    if value == 0:
        return Decimal(0)
    exponent = value.numerator.bit_length() - value.denominator.bit_length()
    if (value.numerator < (value.denominator << exponent) if exponent >= 0
            else (value.numerator << (-exponent)) < value.denominator):
        exponent -= 1
    precision_bits = 256
    scale_exponent = precision_bits - exponent // 2
    if scale_exponent >= 0:
        scaled_numerator = value.numerator << (2 * scale_exponent)
        root = isqrt(scaled_numerator // value.denominator)
        exact = root * root * value.denominator == scaled_numerator
        upper = Fraction(root if exact else root + 1, 1 << scale_exponent)
    else:
        shift = -scale_exponent
        scaled_denominator = value.denominator << (2 * shift)
        root = isqrt(value.numerator // scaled_denominator)
        exact = root * root * scaled_denominator == value.numerator
        upper = Fraction((root if exact else root + 1) << shift, 1)
    return _dec_fraction_upper(upper)


def complex_division_control() -> dict[str, str | bool]:
    """Record a one-component control against a one-rounding /12 assumption."""
    source = float.fromhex("0x1.c230e4c91c231p-4")
    observed = (np.asarray([complex(source, 0.0)], dtype=np.complex128) / 12.0)[0].real
    exact = Fraction.from_float(source) / 12
    observed_exact = Fraction.from_float(float(observed))
    rounded_exact = float(exact)
    error = abs(observed_exact - exact)
    one_u = UNIT_ROUNDOFF * abs(exact)
    return {
        "numpy_version": np.__version__,
        "input_hex": source.hex(),
        "observed_hex": float(observed).hex(),
        "direct_exact_division_round_hex": rounded_exact.hex(),
        "exact_error_over_u_times_exact_result": str(error / one_u),
        "exceeds_one_u": error > one_u,
        "within_two_u": error <= 2 * one_u + HALF_MIN_SUBNORMAL,
    }


def _compose(outer: OperatorError, inner: OperatorError,
             exact_norm: Fraction | Decimal | None = None) -> OperatorError:
    """Bound approximate outer(inner(x)) against its exact composition."""
    with localcontext() as ctx:
        ctx.prec = 100
        ctx.rounding = ROUND_CEILING
        alpha = ((outer.norm + outer.alpha) * inner.alpha
                 + outer.alpha * inner.norm)
        beta = (outer.norm + outer.alpha) * inner.beta + outer.beta
        norm = (Decimal(exact_norm.numerator) / Decimal(exact_norm.denominator)
                if isinstance(exact_norm, Fraction) else
                Decimal(exact_norm) if exact_norm is not None else
                outer.norm * inner.norm)
        return OperatorError(norm, alpha, beta)


def _sum(left: OperatorError, right: OperatorError,
         exact_norm: Fraction | Decimal | None = None) -> OperatorError:
    with localcontext() as ctx:
        ctx.prec = 100
        ctx.rounding = ROUND_CEILING
        norm = (Decimal(exact_norm.numerator) / Decimal(exact_norm.denominator)
                if isinstance(exact_norm, Fraction) else
                Decimal(exact_norm) if exact_norm is not None else
                left.norm + right.norm)
        return OperatorError(norm, left.alpha + right.alpha, left.beta + right.beta)


def _scale(value: OperatorError, factor: Decimal,
           exact_norm: Fraction | Decimal | None = None) -> OperatorError:
    with localcontext() as ctx:
        ctx.prec = 100
        ctx.rounding = ROUND_CEILING
        norm = (Decimal(exact_norm.numerator) / Decimal(exact_norm.denominator)
                if isinstance(exact_norm, Fraction) else
                Decimal(exact_norm) if exact_norm is not None else
                abs(factor) * value.norm)
        return OperatorError(norm, abs(factor) * value.alpha,
                             abs(factor) * value.beta)


def _link_rounding_radius(exact_links: list[list[list[list[tuple[Fraction, Fraction]]]]],
                          float_links: np.ndarray) -> Fraction:
    """Maximum per-site Frobenius distance from rational to stored links."""
    maximum_squared = Fraction(0)
    for direction in range(3):
        for site in range(LENGTH**3):
            z, remainder = divmod(site, LENGTH * LENGTH)
            y, x = divmod(remainder, LENGTH)
            squared = Fraction(0)
            for row in range(NCOLOR):
                for column in range(NCOLOR):
                    exact_real, exact_imag = exact_links[direction][site][row][column]
                    actual = complex(float_links[direction, z, y, x, row, column])
                    dr = Fraction.from_float(actual.real) - exact_real
                    di = Fraction.from_float(actual.imag) - exact_imag
                    squared += dr * dr + di * di
            maximum_squared = max(maximum_squared, squared)
    return _sqrt_upper(maximum_squared, digits=90)


def y_componentwise_envelope(*, volume: int, nrhs: int,
                             link_radius: Fraction) -> dict[str, str | int]:
    """Return conditional ``||fl(Yx)-Yx|| <= alpha||x|| + beta``.

    Each real component of the 3-term complex dot product uses at most 11
    rounded real operations (six products and five additions/subtractions).
    The bound is intentionally independent of the reduction tree within that
    operation count. ``beta`` carries a half-min-subnormal allowance for every
    rounded real scalar operation.
    """
    if volume < 1 or nrhs < 1 or link_radius < 0:
        raise ValueError("positive field volume/RHS count and nonnegative link radius required")
    with localcontext() as ctx:
        ctx.prec = 100
        ctx.rounding = ROUND_CEILING
        u = _dec_fraction_upper(UNIT_ROUNDOFF)
        eta = _dec_fraction_upper(HALF_MIN_SUBNORMAL)
        gamma11 = (Decimal(11) * u) / (Decimal(1) - Decimal(11) * u)
        sqrt6 = _sqrt_fraction_upper(Fraction(6))
        h = _sqrt_fraction_upper(Fraction(6 * volume * nrhs)) * eta
        delta = _dec_fraction_upper(link_radius)
        amax = COEFFICIENT_MAX

        # Link-storage perturbation plus dot-product rounding. A rational SU(3)
        # row has l2 norm one; its stored binary64 row norm is <= 1+delta.
        mat_alpha = delta + sqrt6 * gamma11 * (Decimal(1) + delta)
        # Inflate local absolute underflow allowances through the remaining
        # rounded operations in the dot evaluation.
        mat_beta = Decimal(11) * (Decimal(1) + u) ** 11 * h
        term_alpha = amax * mat_alpha + u * amax * (Decimal(1) + delta + mat_alpha)
        term_beta = amax * mat_beta + u * amax * mat_beta + h

        # Six ordered kernel terms. The exact partial sum after k terms has norm
        # at most (1+k*a_max)||x||. Add-rounding is charged at each update.
        e_alpha = Decimal(0)
        e_beta = Decimal(0)
        for k in range(1, 7):
            e_alpha = (e_alpha + term_alpha
                       + u * (Decimal(1) + Decimal(k) * amax + e_alpha + term_alpha))
            e_beta = (e_beta + term_beta + u * (e_beta + term_beta) + h)

        # K+5x, then division by 12. ||Kx+5x|| <= 10.5||x||.
        five_alpha = Decimal(5) * u
        five_beta = h
        numerator_alpha = (e_alpha + five_alpha
                           + u * (Decimal("10.5") + e_alpha + five_alpha))
        numerator_beta = (e_beta + five_beta
                          + u * (e_beta + five_beta) + h)
        # The active callback divides real and imaginary arrays separately.
        # The bound covers either a correctly-rounded real division (u) or a
        # single rounded multiply by the nearest binary64 reciprocal (<=3u/2).
        # The complex-array control below remains a negative control for the
        # old expression. Other implementations need their own local bound.
        div_u = Decimal(3) * u / Decimal(2)
        alpha = (numerator_alpha / Decimal(12)
                 + div_u * (Decimal(7) / Decimal(8) + numerator_alpha / Decimal(12)))
        beta = (numerator_beta / Decimal(12)
                + div_u * numerator_beta / Decimal(12) + h)
        return {
            "volume": volume,
            "nrhs": nrhs,
            "complex_components": volume * NCOLOR * nrhs,
            "real_ops_per_dot_component_upper": 11,
            "real_division_rounding_multiple_upper": "3/2",
            "real_division_absolute_half_min_subnormal_multiple": 1,
            "unit_roundoff": str(u),
            "half_min_subnormal": str(eta),
            "link_frobenius_radius": str(delta),
            "coefficient_abs_bound": str(amax),
            "alpha_per_input_norm": str(alpha),
            "beta_absolute": str(beta),
            "input_dynamic_range_condition": "all intermediate real/imag magnitudes are finite; sufficient Y-callback input cap ||x||_2 <= DBL_MAX/16 under the stated 3-term dot contract",
        }


def _root_callback_error(z_error: OperatorError, degree: int) -> OperatorError:
    """Propagate Z callback errors through the exact Clenshaw recurrence."""
    coefficients = bernstein_sqrt_chebyshev_coefficients(degree)
    c = [_dec_fraction_upper(abs(item)) for item in coefficients]
    z_norm = Decimal(1)
    b_next = c[degree]
    e_next_alpha = Decimal(0)
    e_next_beta = Decimal(0)
    b_next2 = Decimal(0)
    e_next2_alpha = Decimal(0)
    e_next2_beta = Decimal(0)
    for k in range(degree - 1, 0, -1):
        b_current = Decimal(2) * z_norm * b_next + b_next2 + c[k]
        e_current_alpha = (Decimal(2) * ((z_norm + z_error.alpha) * e_next_alpha
                                         + z_error.alpha * b_next)
                           + e_next2_alpha)
        e_current_beta = (Decimal(2) * ((z_norm + z_error.alpha) * e_next_beta
                                        + z_error.beta)
                          + e_next2_beta)
        b_next2, b_next = b_next, b_current
        e_next2_alpha, e_next_alpha = e_next_alpha, e_current_alpha
        e_next2_beta, e_next_beta = e_next_beta, e_current_beta
    final_alpha = ((z_norm + z_error.alpha) * e_next_alpha
                   + z_error.alpha * b_next + e_next2_alpha)
    final_beta = ((z_norm + z_error.alpha) * e_next_beta
                  + z_error.beta + e_next2_beta)
    # The exact Bernstein polynomial is a contraction on U in [0,1].
    return OperatorError(Decimal(1), final_alpha, final_beta)


def propagate_y_callback_error(y_error: OperatorError, *, degree: int = 4) -> dict[str, str | int]:
    """Propagate only Y-callback residuals through exact Bernstein smear maps.

    Floating-point control multiplication, Clenshaw axpys, P accumulation,
    and the outer G arithmetic are deliberately excluded. The result is thus
    a conditional callback-only contribution, not a total runtime bound.
    """
    if degree != 4:
        raise ValueError("the frozen D11 comparator is degree 4")
    one = OperatorError(Decimal(1))
    zero = OperatorError(Decimal(0))
    y = y_error
    a = OperatorError(Decimal(7) / Decimal(8), y.alpha, y.beta)  # I - Y
    y2 = _compose(y, y, Fraction(49, 64))
    a2 = _compose(a, a, Fraction(49, 64))

    # U=4Y(I-Y) is spectrally in [7/16,1], and Z=2U-I is a contraction.
    # Match apply_sqrt_u_bernstein_clenshaw: first Y(x), then Y of that result,
    # followed by 4 * (Y(x) - Y(Y(x))).  Keep the two callback nodes explicit;
    # the equal coarse coefficient obtained from Y(I-Y) is not the executed DAG.
    y_squared = _compose(y, y, Fraction(49, 64))
    y_minus_y_squared = _sum(y, y_squared, Fraction(1, 4))
    u_map = _scale(y_minus_y_squared, Decimal(4), Fraction(1))
    z_map = OperatorError(Decimal(1), Decimal(2) * u_map.alpha,
                          Decimal(2) * u_map.beta)
    root = _root_callback_error(z_map, degree)

    d0 = d1 = d2 = d3 = d4 = one  # 0 <= D_i <= I; the maps are exact here.
    term0 = _compose(a2, _compose(d0, a2), Fraction(2401, 4096))
    k_left = _compose(a, _compose(d1, a), Fraction(49, 64))
    k_right = _compose(y, _compose(d3, y), Fraction(49, 64))
    # On Y in [1/8,7/8], A^2+Y^2 has norm at most 25/32, and
    # 0<=K<=A^2+Y^2.  The shared root is a contraction.
    k_map = _sum(k_left, k_right, Fraction(25, 32))
    odd = _compose(root, _compose(k_map, root, Fraction(25, 32)), Fraction(25, 32))
    ya = _compose(y, a, Fraction(1, 4))
    term2 = _scale(_compose(ya, _compose(d2, ya), Fraction(1, 16)),
                   Decimal(6), Fraction(3, 8))
    term4 = _compose(y2, _compose(d4, y2), Fraction(2401, 4096))
    # Positive factorization plus the degree-4 Bernstein partition and D4=I
    # give ||P||<=1; summing branch norms separately would lose this identity.
    p_norm = Fraction(1)
    p_map = _sum(_sum(_sum(term0, odd), term2), term4, p_norm)

    g_map = OperatorError(Decimal(29) / Decimal(20),
                          Decimal(6) / Decimal(5) * y.alpha,
                          Decimal(6) / Decimal(5) * y.beta)
    g2 = _compose(g_map, g_map, Fraction(841, 400))
    h_norm = Fraction(841, 400) ** 2 * p_norm
    full = _compose(g2, _compose(p_map, g2), h_norm)
    return {
        "degree": degree,
        "Y_action_count_full_sandwich": 36,
        "spectral_Y_lower": "1/8",
        "spectral_Y_upper": "7/8",
        "spectral_U_lower": "7/16",
        "spectral_U_upper": "1",
        "norm_A_I_minus_Y_upper": "7/8",
        "norm_Q4_upper": "1",
        "norm_K_upper": "25/32",
        "norm_P_upper": _qtext(p_norm),
        "norm_G_upper": "29/20",
        "norm_G2_upper": "841/400",
        "norm_G2PG2_upper": _qtext(h_norm),
        "callback_only_alpha": str(full.alpha),
        "callback_only_beta": str(full.beta),
        "scope": "uniform affine error contribution from Y callbacks only; all outside Y arithmetic is treated as exact",
    }


def _exact_norm_upper(value: np.ndarray) -> Decimal:
    return _sqrt_fraction_upper(_vector_norm_squared(_exact_vector(value)))


def _observed_residual_upper(actual: np.ndarray, exact_y: Any, vector: np.ndarray) -> Decimal:
    residual = _vector_sub(_exact_vector(actual), _apply_complex_sparse(exact_y, _exact_vector(vector)))
    return _sqrt_fraction_upper(_vector_norm_squared(residual))


def _phase_rhs(kind: str) -> np.ndarray:
    sites = np.arange(LENGTH**3)
    checker = np.where((sites % 2) == 0, 1.0, -1.0)[:, None]
    if kind == "checkerboard_phase_a":
        colors = np.asarray([1 + 1j, -1 + 1j, -1 - 1j], dtype=np.complex128)
    elif kind == "checkerboard_phase_b":
        colors = np.asarray([1.0, -1j, 1j], dtype=np.complex128)
    else:
        raise ValueError("unknown phase fixture")
    vector = (checker * colors[None, :]).reshape(-1, 1)
    return (vector / np.linalg.norm(vector)).astype(np.complex128)


def _make_rhs_cases(exponents: tuple[int, ...], random_seeds: tuple[int, ...]) -> list[tuple[str, int, np.ndarray]]:
    cases = []
    for seed in random_seeds:
        rng = np.random.default_rng(seed)
        vector = rng.standard_normal((LENGTH**3 * NCOLOR, 1))
        vector = vector + 1j * rng.standard_normal((LENGTH**3 * NCOLOR, 1))
        vector = (vector / np.linalg.norm(vector)).astype(np.complex128)
        for exponent in exponents:
            cases.append((f"random_{seed}", exponent, np.ldexp(vector.real, exponent)
                          + 1j * np.ldexp(vector.imag, exponent)))
    for kind in ("checkerboard_phase_a", "checkerboard_phase_b"):
        vector = _phase_rhs(kind)
        for exponent in exponents:
            cases.append((kind, exponent, np.ldexp(vector.real, exponent)
                          + 1j * np.ldexp(vector.imag, exponent)))
    return cases


def _plot(path: Path, rows: list[dict[str, Any]], alpha: Decimal, beta: Decimal) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8))
    colors = {-500: "#4b8f65", -200: "#4778a8", 0: "#805ad5", 200: "#c56c45", 500: "#b83280"}
    for exponent in sorted({row["scale_exponent"] for row in rows}):
        group = [row for row in rows if row["scale_exponent"] == exponent]
        axes[0].scatter([row["case_index"] for row in group],
                        [float(row["observed_over_bound"]) for row in group],
                        color=colors.get(exponent, "#2d3748"), label=f"2^{exponent}", s=26)
    axes[0].axhline(1.0, color="#9b2c2c", linestyle="--", label="conditional envelope")
    axes[0].set_yscale("log")
    axes[0].set_xlabel("RHS case index (random and phase-aligned fixtures)")
    axes[0].set_ylabel("exact observed Y residual / conditional bound")
    axes[0].set_title("Falsification checks across scale and phase")
    axes[0].grid(alpha=0.25, which="both")
    axes[0].legend(frameon=False, fontsize=8)

    by_exponent = sorted({row["scale_exponent"] for row in rows})
    norm_by_exp = {}
    for exponent in by_exponent:
        norm_by_exp[exponent] = Decimal(2) ** Decimal(exponent)
    axes[1].plot(by_exponent, [float(alpha * norm_by_exp[e]) for e in by_exponent],
                 "o-", label="relative term α‖v‖")
    axes[1].plot(by_exponent, [float(beta) for _ in by_exponent],
                 "s--", label="absolute subnormal term β")
    axes[1].set_yscale("log")
    axes[1].set_xlabel("power-of-two RHS scale exponent")
    axes[1].set_ylabel("conditional absolute error bound")
    axes[1].set_title("Relative rounding vs absolute underflow allowance")
    axes[1].grid(alpha=0.25, which="both")
    axes[1].legend(frameon=False)
    fig.suptitle("Conditional complex128 Y callback roundoff envelope")
    fig.tight_layout()
    fig.savefig(path, dpi=180)
    plt.close(fig)


def run(output: Path = DEFAULT_OUT, *, exponents: tuple[int, ...] = (-500, -200, 0, 200, 500),
        random_seeds: tuple[int, ...] = (20261203, 20261204, 20261205)) -> dict[str, Any]:
    output = Path(output)
    if output.exists():
        raise FileExistsError(f"refusing to overwrite Y roundoff report: {output}")
    shape, links, coefficients, exact_links, exact_coefficients = _rational_su3_fixture()
    exact_y = _exact_rational_y(shape, NCOLOR, exact_links, exact_coefficients)
    link_radius = _link_rounding_radius(exact_links, links)
    envelope = y_componentwise_envelope(volume=LENGTH**3, nrhs=1,
                                        link_radius=link_radius)
    y_error = OperatorError(
        Decimal(7) / Decimal(8),
        Decimal(envelope["alpha_per_input_norm"]),
        Decimal(envelope["beta_absolute"]),
    )
    propagated = propagate_y_callback_error(y_error)
    alpha = Decimal(envelope["alpha_per_input_norm"])
    beta = Decimal(envelope["beta_absolute"])
    rows = []
    for case_index, (kind, exponent, vector) in enumerate(_make_rhs_cases(exponents, random_seeds)):
        actual = _matrix_free_y(vector, links, coefficients, shape)
        observed = _observed_residual_upper(actual, exact_y, vector)
        input_norm = _exact_norm_upper(vector)
        bound = alpha * input_norm + beta
        rows.append({
            "case_index": case_index,
            "rhs_kind": kind,
            "scale_exponent": exponent,
            "input_norm_upper": str(input_norm),
            "observed_residual_upper": str(observed),
            "conditional_bound_upper": str(bound),
            "observed_over_bound": str(observed / bound),
            "inside_conditional_bound": observed <= bound,
            "finite_output": bool(np.isfinite(actual).all()),
        })
    if not all(row["inside_conditional_bound"] and row["finite_output"] for row in rows):
        violations = [row for row in rows if not row["inside_conditional_bound"] or not row["finite_output"]]
        raise ArithmeticError(
            "a sampled Y callback residual exceeded the conditional envelope: "
            + json.dumps(violations[:4], sort_keys=True)
        )

    config_buffer = io.StringIO()
    with contextlib.redirect_stdout(config_buffer):
        np.show_config()
    output.mkdir(parents=True, exist_ok=False)
    with (output / "checks.csv").open("w", newline="", encoding="utf-8") as handle:
        fields = ("case_index", "rhs_kind", "scale_exponent", "input_norm_upper",
                  "observed_residual_upper", "conditional_bound_upper",
                  "observed_over_bound", "inside_conditional_bound", "finite_output")
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    _plot(output / "roundoff_envelope.png", rows, alpha, beta)
    summary = {
        "schema": "optimize-y-conditional-roundoff-envelope-v1",
        "classification": "CONDITIONAL_CPU_OPERATOR_BOUND_WITH_POINTWISE_FALSIFICATION",
        "runtime_uniform_receipt": False,
        "physical_score": None,
        "source_y_sha256": _complex_sparse_sha256(exact_y),
        "runtime_links_sha256": _array_sha256(links),
        "runtime_coefficients_sha256": _array_sha256(coefficients),
        "native_complex_division_control": complex_division_control(),
        "link_fixture_radius": str(link_radius),
        "componentwise_envelope": envelope,
        "exact_operator_propagation": propagated,
        "falsification": {
            "planned": len(rows),
            "within_bound": sum(row["inside_conditional_bound"] for row in rows),
            "failed": sum(not row["inside_conditional_bound"] for row in rows),
            "abstained": 0,
            "max_observed_over_bound": max(float(row["observed_over_bound"]) for row in rows),
            "unit": "complex128 CPU Y action on a fixed rational SU(3) fixture; exact Fraction residual norm",
        },
        "runtime_contract": {
            "frozen": False,
            "required": [
                "round-to-nearest binary64 scalar operations with unit roundoff 2^-53",
                "3-term complex dot per output component with no more than 11 rounded real operations per real component",
                "explicit real and imaginary division by 12 each has at most 3u/2 relative and one half-min-subnormal absolute error per real component, covering direct RN division or one RN multiply by the nearest reciprocal",
                "no overflow in any primitive; subnormal/underflow error covered by half-min-subnormal per real rounding",
                "exact rational SU(3) links rounded once to stored complex128 and dyadic coefficients in [0,3/4]",
                "periodic shifts and conjugation are exact data rearrangements/sign changes",
            ],
            "observed_numpy_version": np.__version__,
            "observed_numpy_backend_config": config_buffer.getvalue(),
        "why_not_frozen": "NumPy matmul dispatches to the active BLAS/runtime, and the componentwise real-division codegen is not bound to the deployed binary. Repository metadata does not guarantee the reduction/FMA/threading path or producer-owned outward residual receipt.",
        },
        "text_flow": (
            "exact rational SU(3) links and dyadic coefficient cap -> spectral enclosure "
            "Y in [1/8,7/8] -> componentwise 3x3 complex dot gamma_11 plus link-storage and "
            "subnormal absolute terms -> six ordered stencil updates + 5I + /12 -> affine all-input "
            "Y callback envelope -> exact operator-norm propagation through degree-4 Q4, P, G2PG2 "
            "(callback errors only) -> randomized/phase-aligned exact-Fraction residual falsification -> "
            "ABSTAIN for total runtime/GPU certification"
        ),
        "limitations": [
            "the operation-count envelope is conditional on the listed scalar and BLAS dot contract; observed NumPy configuration is descriptive, not a guarantee",
            "Y residual cross-check includes exact rational-to-binary64 link representation error but not all finite-precision operations outside the Y callback",
            "the G2PG2 propagated coefficient isolates callback residuals while treating surrounding Clenshaw, control, accumulation, and G arithmetic as exact",
            "finite randomized and phase-aligned cases can falsify but cannot prove the all-input model",
            "no GPU/MPI producer receipt, risk-unit sensitivity, or physical comparison is present",
        ],
        "case_rows": rows,
        "source_sha256": {name: _sha256(ROOT / name) for name in SOURCE_PATHS},
    }
    readme = [
        "# Conditional complex128 Y callback roundoff envelope", "",
        "![Conditional Y roundoff envelope and falsification checks](roundoff_envelope.png)", "",
        "This report turns the source-level Y action into an explicit operation-count model. For each real component of a 3-term complex 3×3 dot product, six real products and five add/subtract operations give a conservative `gamma_11` relative term plus eleven half-min-subnormal absolute terms. The SU(3) coefficients are bounded by `3/4`; stored link conversion error is included through the maximum per-site Frobenius distance from the exact rational link. Six stencil additions, coefficient products, `5I`, and division by 12 are propagated separately. The returned form is `||fl(Yx)-Yx||₂ <= alpha ||x||₂ + beta` for any input satisfying the finite-intermediate condition in `summary.json`.", "",
        f"For the fixed `{LENGTH}^3` volume and one RHS, `alpha={envelope['alpha_per_input_norm']}` and `beta={envelope['beta_absolute']}`. The exact-source spectral argument is `Y=(6I+Σ_d[A_dT_d+T_d†A_d])/12` with unitary links and `0<=A_d<=3/4`; hence `spec(Y) subset [1/8,7/8]`, `spec(U=4Y(I-Y)) subset [7/16,1]`, and `||G||<=29/20`. The algebraic operator bounds give `||K||<={propagated['norm_K_upper']}`, `||P||<={propagated['norm_P_upper']}`, and `||G²PG²||<={propagated['norm_G2PG2_upper']}`.", "",
        f"The same affine Y-callback error was propagated through the frozen degree-4 Bernstein `Q4`, local `P`, and `G²PG²` exact maps, yielding callback-only `alpha={propagated['callback_only_alpha']}`, `beta={propagated['callback_only_beta']}`. This propagation isolates Y callback errors; the floating-point coefficient multiplies, Clenshaw axpys, P accumulation and G arithmetic are treated as exact. It therefore is not a total runtime error bound and is not compared directly with `r_star`.", "",
        "The left panel plots exact-Fraction observed residual upper bounds divided by the conditional Y envelope for random and phase-aligned RHS vectors across five power-of-two scales. The right panel separates the linear norm term from the absolute underflow allowance. These are falsification checks; passing all cases does not prove the conditional operation model.", "",
        f"Falsification denominator: `{len(rows)}/{sum(row['inside_conditional_bound'] for row in rows)}/{sum(not row['inside_conditional_bound'] for row in rows)}/0` planned/within-bound/failed/abstained; maximum observed/bound ratio `{max(float(row['observed_over_bound']) for row in rows):.6g}`. Full vectors, exponents, exact residual upper and conditional bound are in `checks.csv` and `summary.json`.", "",
        "Text flow: `rational SU(3) source + dyadic coefficient range -> spectral [1/8,7/8] -> explicit gamma_11 complex dot bound -> link-storage perturbation + coefficient/stencil/5I and componentwise-real /12 allowance -> exact outward square-root brackets -> relative alpha and subnormal beta -> exact-map-only propagation through the executed Y(Yx) Q4/P/G²PG² path -> random and worst-phase falsification -> runtime-contract ABSTAIN`.", "",
        "A one-component native NumPy negative control shows that the former `complex128 / 12.` expression can differ from correctly rounded exact real division by about `1.1373 u`. The current callback uses separate real-valued divisions; the `3u/2 + eta` allowance covers direct correctly-rounded division or one rounded multiply by the nearest binary64 reciprocal. This remains conditional on the real-operation codegen and is not a runtime receipt for another NumPy dispatch, BLAS, GPU, or compiler path.", "",
        "The active NumPy/BLAS configuration is recorded but does not freeze a guaranteed dot reduction order, FMA policy, threading behavior, or deployed library. The CPU conditional envelope remains useful as a falsifiable model, while `runtime_uniform_receipt=false`, physical status stays `NOT_READY/UNCERTIFIED`, `physical_score=null`, and GPU/MPI plus risk-sensitivity certification remain open.", "",
    ]
    (output / "README.md").write_text("\n".join(readme), encoding="utf-8")
    summary["artifact_sha256"] = {
        name: _sha256(output / name) for name in ARTIFACTS if name != "summary.json"
    }
    (output / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    sums = {name: _sha256(output / name) for name in ARTIFACTS}
    (output / "SHA256SUMS").write_text(
        "".join(f"{digest}  {name}\n" for name, digest in sums.items()),
        encoding="utf-8",
    )
    return summary


def main() -> int:
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--exponents", nargs="+", type=int, default=(-500, -200, 0, 200, 500))
    parser.add_argument("--random-seeds", nargs="+", type=int, default=(20261203, 20261204, 20261205))
    args = parser.parse_args()
    result = run(args.output, exponents=tuple(args.exponents), random_seeds=tuple(args.random_seeds))
    print(json.dumps({"output": str(args.output), "falsification": result["falsification"],
                      "componentwise_envelope": result["componentwise_envelope"],
                      "exact_operator_propagation": result["exact_operator_propagation"],
                      "runtime_uniform_receipt": False, "physical_score": None}, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
