"""Conditional all-input affine roundoff envelope for factorized D11 G²PG².

This is an explicit binary64 operation-contract model for the source-level
factorized CPU DAG. It is not a receipt that NumPy/BLAS/GPU follows that
contract, and its affine error is not by itself a D06 bounded-risk error.
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
from dataclasses import dataclass
from decimal import Decimal
from fractions import Fraction
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .local_learned_smear_clenshaw import bernstein_sqrt_chebyshev_coefficients
from .local_learned_smear_macro_error_ledger import (
    _exact_vector,
    _sqrt_upper,
    _vector_norm_squared,
)
from .local_learned_smear_same_y_diagnostic import _chebyshev_to_power_u
from .local_learned_smear_same_y_full_diagnostic import (
    DEGREE,
    LENGTH,
    NCOLOR,
    _exact_g2,
    _exact_polynomial_smear,
    _run_matrix_free,
    _sparse_matmul,
)
from .local_learned_smear_y_roundoff_bound import (
    HALF_MIN_SUBNORMAL,
    UNIT_ROUNDOFF,
    OperatorError,
    propagate_y_callback_error,
    y_componentwise_envelope,
)


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / "tasks/optimize_gaussian/local_learned_smear_total_roundoff_20261203_v1"
ARTIFACTS = ("README.md", "summary.json", "checks.csv", "total_roundoff_envelope.png")
SOURCE_PATHS = (
    "tasks/optimize_gaussian/kernels.py",
    "tasks/optimize_gaussian/local_learned_smear_clenshaw.py",
    "tasks/optimize_gaussian/local_learned_smear_odd_factorization.py",
    "tasks/optimize_gaussian/local_learned_smear_same_y_full_diagnostic.py",
    "tasks/optimize_gaussian/local_learned_smear_same_y_diagnostic.py",
    "tasks/optimize_gaussian/local_learned_smear_macro_error_ledger.py",
    "tasks/optimize_gaussian/local_learned_smear_y_roundoff_bound.py",
    "tasks/optimize_gaussian/local_learned_smear_total_roundoff_envelope.py",
    "tasks/optimize_gaussian/d06_numeric_error_bound.py",
    "tests/test_optimize_local_learned_smear_total_roundoff_envelope.py",
)


@dataclass(frozen=True)
class AffineMapBound:
    """Exact-map norm and computed-minus-exact bound α||x||₂+β."""

    name: str
    norm: Fraction
    alpha: Fraction
    beta: Fraction
    # For each actual Y callback, bound its input norm by gamma*||x||+delta.
    y_inputs: tuple[tuple[Fraction, Fraction], ...] = ()


class _Envelope:
    def __init__(self, *, complex_components: int, y_alpha: Fraction,
                 y_beta: Fraction, y_norm: Fraction = Fraction(7, 8)) -> None:
        self.u = UNIT_ROUNDOFF
        self.eta = HALF_MIN_SUBNORMAL
        self.h = _sqrt_upper(Fraction(2 * complex_components), digits=90) * self.eta
        self.y = AffineMapBound("Y", y_norm, y_alpha, y_beta, ((Fraction(1), Fraction(0)),))
        self.nodes: list[AffineMapBound] = [self.y]

    def _save(self, value: AffineMapBound) -> AffineMapBound:
        self.nodes.append(value)
        return value

    def identity(self, name: str = "I") -> AffineMapBound:
        return self._save(AffineMapBound(name, Fraction(1), Fraction(0), Fraction(0)))

    def y_apply(self, argument: AffineMapBound, name: str) -> AffineMapBound:
        return self.compose(self.y, argument, name=name, exact_norm=Fraction(7, 8) * argument.norm)

    def compose(self, outer: AffineMapBound, inner: AffineMapBound, *,
                name: str, exact_norm: Fraction | None = None) -> AffineMapBound:
        norm = outer.norm * inner.norm if exact_norm is None else exact_norm
        if norm < 0:
            raise ValueError(f"{name}: exact-map norm cap must be nonnegative")
        alpha = (outer.norm + outer.alpha) * inner.alpha + outer.alpha * inner.norm
        beta = (outer.norm + outer.alpha) * inner.beta + outer.beta
        transformed_y = tuple(
            (gamma * (inner.norm + inner.alpha), gamma * inner.beta + delta)
            for gamma, delta in outer.y_inputs
        )
        return self._save(AffineMapBound(
            name, norm, alpha, beta, inner.y_inputs + transformed_y,
        ))

    def add(self, left: AffineMapBound, right: AffineMapBound, *,
            name: str, exact_norm: Fraction | None = None) -> AffineMapBound:
        norm = left.norm + right.norm if exact_norm is None else exact_norm
        if norm < 0:
            raise ValueError(f"{name}: exact-map norm cap must be nonnegative")
        alpha = (left.alpha + right.alpha
                 + self.u * (left.norm + right.norm + left.alpha + right.alpha))
        beta = (left.beta + right.beta
                + self.u * (left.beta + right.beta) + self.h)
        return self._save(AffineMapBound(
            name, norm, alpha, beta, left.y_inputs + right.y_inputs,
        ))

    def scale_power_two(self, value: AffineMapBound, factor: int,
                        name: str) -> AffineMapBound:
        if factor not in (2, 4):
            raise ValueError("only the exact 2x/4x binary scalings are supported")
        multiplier = Fraction(factor)
        return self._save(AffineMapBound(
            name, multiplier * value.norm, multiplier * value.alpha,
            multiplier * value.beta, value.y_inputs,
        ))

    def negate(self, value: AffineMapBound, name: str) -> AffineMapBound:
        # Sign-bit changes are exact; the resulting linear map norm is unchanged.
        return self._save(AffineMapBound(name, value.norm, value.alpha,
                                         value.beta, value.y_inputs))

    def scale_float(self, value: AffineMapBound, *, exact_abs_upper: Fraction,
                    stored_float: float, conversion_error_upper: Fraction,
                    name: str, power_of_two_exact: bool = False) -> AffineMapBound:
        if exact_abs_upper < 0 or conversion_error_upper < 0:
            raise ValueError("scalar magnitude and conversion error must be nonnegative")
        stored = abs(Fraction.from_float(float(stored_float)))
        rounding = Fraction(0) if power_of_two_exact else (
            conversion_error_upper + self.u * stored
        )
        alpha = exact_abs_upper * value.alpha + rounding * (value.norm + value.alpha)
        beta = exact_abs_upper * value.beta + rounding * value.beta
        if not power_of_two_exact:
            beta += self.h
        return self._save(AffineMapBound(
            name, exact_abs_upper * value.norm, alpha, beta, value.y_inputs,
        ))

    def diagonal(self, value: AffineMapBound, *, max_abs: Fraction,
                 name: str) -> AffineMapBound:
        if max_abs < 0 or max_abs > 1:
            raise ValueError("the captured D_i target must be a positive contraction")
        alpha = max_abs * value.alpha + self.u * max_abs * (value.norm + value.alpha)
        beta = max_abs * value.beta + self.u * max_abs * value.beta + self.h
        return self._save(AffineMapBound(
            name, max_abs * value.norm, alpha, beta, value.y_inputs,
        ))

    def safe_input_norm_cap(self) -> Fraction:
        max_float = Fraction.from_float(float(np.finfo(np.float64).max))
        cap = max_float / 2
        for node in self.nodes:
            gain = node.norm + node.alpha
            if gain:
                cap = min(cap, (max_float / 2 - node.beta) / gain)
        y_input_cap = max_float / 16
        for node in self.nodes:
            for gain, beta in node.y_inputs:
                if gain:
                    cap = min(cap, (y_input_cap - beta) / gain)
        return max(Fraction(0), cap)

    def y_input_maxima(self) -> tuple[Fraction, Fraction]:
        rows = [row for node in self.nodes for row in node.y_inputs]
        if not rows:
            return Fraction(0), Fraction(0)
        return max(gain for gain, _ in rows), max(beta for _, beta in rows)


def _power_scalar(builder: _Envelope, value: AffineMapBound,
                  coefficient: Fraction, name: str) -> AffineMapBound:
    stored = float(coefficient)
    return builder.scale_float(
        value, exact_abs_upper=abs(coefficient), stored_float=stored,
        conversion_error_upper=abs(Fraction.from_float(stored) - coefficient),
        name=name, power_of_two_exact=False,
    )


def _coefficient_scalar(builder: _Envelope, identity: AffineMapBound,
                        coefficient: Fraction, name: str) -> AffineMapBound:
    return _power_scalar(builder, identity, coefficient, name)


def _factorized_d11_envelope(y_alpha: Fraction, y_beta: Fraction,
                             complex_components: int) -> tuple[_Envelope, AffineMapBound, dict[str, Fraction]]:
    b = _Envelope(complex_components=complex_components,
                  y_alpha=y_alpha, y_beta=y_beta)
    one = b.identity("input I")
    y_on_input = b.y_apply(one, "Y(input)")
    a_map = b.add(one, b.negate(y_on_input, "-Y(input)"),
                  name="A=I-Y", exact_norm=Fraction(7, 8))

    # The implemented Z action is 2 * [4 * (Y(x)-Y(Y(x)))] - x.
    y_first = b.y_apply(one, "Z:Y(x)")
    y_second = b.y_apply(y_first, "Z:Y(Y(x))")
    y_minus_y2 = b.add(y_first, b.negate(y_second, "-Y(Y(x))"),
                       name="Y-Y²", exact_norm=Fraction(1, 4))
    u_map = b.scale_power_two(y_minus_y2, 4, "U=4(Y-Y²)")
    twice_u = b.scale_power_two(u_map, 2, "2U")
    z_map = b.add(twice_u, b.negate(one, "-I for Z"),
                  name="Z=2U-I", exact_norm=Fraction(1))

    coefficients = bernstein_sqrt_chebyshev_coefficients(DEGREE)
    coefficient_maps = [
        _coefficient_scalar(b, one, coefficient, f"c[{index}]*input")
        for index, coefficient in enumerate(coefficients)
    ]
    b_next2 = b.identity("Clenshaw b5=0")
    b_next = coefficient_maps[DEGREE]
    for k in range(DEGREE - 1, 0, -1):
        z_b = b.compose(z_map, b_next, name=f"Z(b{k+1})", exact_norm=b_next.norm)
        twice_z_b = b.scale_power_two(z_b, 2, f"2Z(b{k+1})")
        neg_b2 = b.negate(b_next2, f"-b{k+2}")
        recurrence_linear = b.add(
            twice_z_b, neg_b2, name=f"Clenshaw linear k={k}",
            exact_norm=2 * z_b.norm + b_next2.norm,
        )
        b_current = b.add(
            recurrence_linear, coefficient_maps[k], name=f"Clenshaw b{k}",
            exact_norm=recurrence_linear.norm + abs(coefficients[k]),
        )
        b_next2, b_next = b_next, b_current
    z_last = b.compose(z_map, b_next, name="Z(b1)", exact_norm=b_next.norm)
    final_linear = b.add(z_last, b.negate(b_next2, "-b2 output"),
                          name="Q4 final linear", exact_norm=z_last.norm + b_next2.norm)
    root = b.add(final_linear, coefficient_maps[0], name="Q4 output",
                 exact_norm=final_linear.norm + abs(coefficients[0]))
    # The exact degree-4 Bernstein lower polynomial is a contraction.
    root = AffineMapBound(root.name, Fraction(1), root.alpha, root.beta, root.y_inputs)

    # K=A D1 A + Y D3 Y.  The [1/8,7/8] spectral interval gives
    # ||K|| <= ||A²+Y²|| <= max_{lambda in interval}(lambda²+(1-lambda)²)=25/32.
    d1a = b.diagonal(a_map, max_abs=Fraction(1), name="D1 A")
    left_k = b.compose(a_map, d1a, name="A D1 A", exact_norm=Fraction(49, 64))
    yd = b.diagonal(y_on_input, max_abs=Fraction(1), name="D3 Y")
    right_k = b.compose(b.y, yd, name="Y D3 Y", exact_norm=Fraction(49, 64))
    k_map = b.add(left_k, right_k, name="K", exact_norm=Fraction(25, 32))

    y_a = b.compose(b.y, a_map, name="Y A", exact_norm=Fraction(1, 4))
    sqrt6 = math.sqrt(6.0)
    sqrt6_fraction = Fraction.from_float(sqrt6)
    # sqrt(6)>12/5, hence this rational expression is a strict upper bound.
    sqrt6_error = abs(sqrt6_fraction * sqrt6_fraction - 6) / (
        sqrt6_fraction + Fraction(12, 5)
    )
    sqrt6_upper = _sqrt_upper(Fraction(6), digits=80)
    r0 = b.compose(a_map, a_map, name="R0=A²", exact_norm=Fraction(49, 64))
    r2_unscaled = y_a
    r2 = b.scale_float(r2_unscaled, exact_abs_upper=sqrt6_upper,
                        stored_float=sqrt6, conversion_error_upper=sqrt6_error,
                        name="R2=sqrt(6)YA")
    y2 = b.compose(b.y, b.y, name="R4=Y²", exact_norm=Fraction(49, 64))

    def sandwich(root_map: AffineMapBound, index: int,
                 exact_norm: Fraction) -> AffineMapBound:
        right = b.diagonal(root_map, max_abs=Fraction(1), name=f"D{index} R{index} input")
        return b.compose(root_map, right, name=f"R{index} D{index} R{index}",
                         exact_norm=exact_norm)

    term0 = sandwich(r0, 0, Fraction(2401, 4096))
    term2 = sandwich(r2, 2, Fraction(3, 8))
    term4 = sandwich(y2, 4, Fraction(2401, 4096))
    odd_inner = b.compose(k_map, root, name="K Q4", exact_norm=Fraction(25, 32))
    odd = b.compose(root, odd_inner, name="Q4 K Q4", exact_norm=Fraction(25, 32))
    p01 = b.add(term0, term2, name="P partial R0+R2", exact_norm=Fraction(1))
    p012 = b.add(p01, term4, name="P partial +R4", exact_norm=Fraction(1))
    p_map = b.add(p012, odd, name="P final", exact_norm=Fraction(1))

    # G=2/5 I + 6/5 Y, with binary64 coefficient conversion and multiply/add.
    g0 = _coefficient_scalar(b, one, Fraction(2, 5), "(2/5)I")
    g1 = _coefficient_scalar(b, y_on_input, Fraction(6, 5), "(6/5)Y")
    g_map = b.add(g0, g1, name="G", exact_norm=Fraction(29, 20))
    right_g1 = b.compose(g_map, one, name="right G1", exact_norm=Fraction(29, 20))
    right_g2 = b.compose(g_map, right_g1, name="right G²", exact_norm=Fraction(841, 400))
    p_right = b.compose(p_map, right_g2, name="P G² input", exact_norm=Fraction(841, 400))
    left_g1 = b.compose(g_map, p_right, name="left G1", exact_norm=Fraction(29, 20) * Fraction(841, 400))
    full = b.compose(g_map, left_g1, name="G² P G²", exact_norm=Fraction(707281, 160000))

    components = {
        "Y_callback_only_alpha": y_alpha,
        "Y_callback_only_beta": y_beta,
        "K_exact_norm_upper": Fraction(25, 32),
        "P_exact_norm_upper": Fraction(1),
        "total_alpha": full.alpha,
        "total_beta": full.beta,
        "exact_norm_upper": full.norm,
        "sqrt6_storage_error_upper": sqrt6_error,
        "sqrt6_operator_norm_upper": sqrt6_upper,
        "h_per_elementwise_primitive": b.h,
    }
    if len(full.y_inputs) < 36:
        raise ArithmeticError("the error DAG must cover at least the source's 36 Y actions")
    return b, full, components


def _fraction_vector_apply(matrix: list[dict[int, Fraction]],
                           vector: list[tuple[Fraction, Fraction]]) -> list[tuple[Fraction, Fraction]]:
    output = []
    for row in matrix:
        real = Fraction(0)
        imag = Fraction(0)
        for column, weight in row.items():
            real += weight * vector[column][0]
            imag += weight * vector[column][1]
        output.append((real, imag))
    return output


def _residual_upper(output: np.ndarray,
                    exact: list[tuple[Fraction, Fraction]]) -> Fraction:
    observed = _exact_vector(output)
    if len(observed) != len(exact):
        raise ValueError("exact and floating output dimensions disagree")
    squared = sum(((left[0] - right[0]) ** 2 + (left[1] - right[1]) ** 2
                   for left, right in zip(observed, exact)), Fraction(0))
    return _sqrt_upper(squared, digits=90)


def _exact_identity_y_with_coefficients(
    length: int, ncolor: int, coefficients: np.ndarray,
) -> list[dict[int, Fraction]]:
    """Exact sparse identity-link Y with source-ordered a(x), a(x-mu) weights."""
    volume = length**3
    dimension = volume * ncolor
    rows: list[dict[int, Fraction]] = [dict() for _ in range(dimension)]

    def site_index(z: int, y: int, x: int) -> int:
        return (z * length + y) * length + x

    for z in range(length):
        for y in range(length):
            for x in range(length):
                site = (z, y, x)
                sid = site_index(*site)
                for color in range(ncolor):
                    row = rows[sid * ncolor + color]
                    row[sid * ncolor + color] = Fraction(1, 2)
                    for direction in range(3):
                        axis = 2 - direction
                        plus = list(site)
                        minus = list(site)
                        plus[axis] = (plus[axis] + 1) % length
                        minus[axis] = (minus[axis] - 1) % length
                        a_forward = Fraction.from_float(
                            float(coefficients[(direction, *site)]),
                        )
                        a_backward = Fraction.from_float(
                            float(coefficients[(direction, *minus)]),
                        )
                        forward_column = site_index(*plus) * ncolor + color
                        backward_column = site_index(*minus) * ncolor + color
                        row[forward_column] = row.get(forward_column, Fraction(0)) + a_forward / 12
                        row[backward_column] = row.get(backward_column, Fraction(0)) + a_backward / 12
    return rows


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _plot(path: Path, callback: Fraction, total: Fraction, beta: Fraction,
          actual: Fraction, bound: Fraction) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6))
    values = [float(callback), float(total)]
    axes[0].bar(["Y callback only", "all 36 Y + outer arithmetic"], values,
                color=["#4c78a8", "#e07a35"])
    axes[0].set_yscale("log")
    axes[0].set_ylabel("uniform affine error coefficient α")
    axes[0].set_title("Conditional bound for ||x||₂=1")
    axes[0].tick_params(axis="x", rotation=12)
    axes[0].grid(axis="y", alpha=0.25, which="both")
    axes[0].text(0.5, 0.92, f"total β = {float(beta):.2e}",
                 transform=axes[0].transAxes, ha="center", fontsize=8)

    axes[1].bar(["observed exact residual", "conditional upper bound"],
                [float(actual), float(bound)], color=["#59a14f", "#e07a35"])
    axes[1].set_yscale("log")
    axes[1].set_ylabel("2-norm error on one CPU RHS")
    axes[1].set_title("Pointwise falsification (not a proof)")
    axes[1].tick_params(axis="x", rotation=12)
    axes[1].grid(axis="y", alpha=0.25, which="both")
    fig.suptitle("D11 factorized degree-4 G²PG² roundoff envelope")
    fig.tight_layout()
    fig.savefig(path, dpi=180)
    plt.close(fig)


def build(output: Path = DEFAULT_OUT) -> dict[str, Any]:
    output = Path(output)
    if output.exists():
        raise FileExistsError(f"refusing to overwrite total D11 roundoff report: {output}")

    shape = (LENGTH, LENGTH, LENGTH)
    volume = LENGTH**3
    dimension = volume * NCOLOR
    links = np.broadcast_to(np.eye(NCOLOR, dtype=np.complex128),
                            (3, *shape, NCOLOR, NCOLOR)).copy()
    grid = np.indices(shape)
    coefficients = np.empty((3, *shape), dtype=np.float64)
    for direction in range(3):
        coefficients[direction] = (
            ((grid[0] + 2 * grid[1] + 3 * grid[2] + direction) % 3 + 1) / 4.0
        )
    controls = np.empty((5, *shape), dtype=np.float64)
    for index in range(4):
        controls[index] = ((grid[0] + 2 * grid[1] + 3 * grid[2] + index) % 4) / 4.0
    controls[4] = 1.0

    y_record = y_componentwise_envelope(volume=volume, nrhs=1,
                                        link_radius=Fraction(0))
    y_alpha = Fraction(y_record["alpha_per_input_norm"])
    y_beta = Fraction(y_record["beta_absolute"])
    builder, total, details = _factorized_d11_envelope(
        y_alpha, y_beta, complex_components=dimension,
    )
    callback_only_result = propagate_y_callback_error(OperatorError(
        Decimal(7) / Decimal(8),
        Decimal(y_record["alpha_per_input_norm"]),
        Decimal(y_record["beta_absolute"]),
    ))
    callback_only_alpha = Fraction(callback_only_result["callback_only_alpha"])

    # One fixed, unit-norm RHS checks the full exact-rational target against the
    # actual CPU path. This is a falsification probe, not an all-input proof.
    rng = np.random.default_rng(20261203)
    rhs = (rng.standard_normal((dimension, 1))
           + 1j * rng.standard_normal((dimension, 1))).astype(np.complex128)
    rhs /= np.linalg.norm(rhs)
    input_exact = _exact_vector(rhs)
    input_norm = _sqrt_upper(_vector_norm_squared(input_exact), digits=90)

    exact_y = _exact_identity_y_with_coefficients(LENGTH, NCOLOR, coefficients)
    root_coefficients = _chebyshev_to_power_u(
        bernstein_sqrt_chebyshev_coefficients(DEGREE),
    )
    exact_p = _exact_polynomial_smear(exact_y, controls, root_coefficients)
    exact_g2 = _exact_g2(exact_y)
    exact_full = _sparse_matmul(_sparse_matmul(exact_g2, exact_p), exact_g2)
    exact_output = _fraction_vector_apply(exact_full, input_exact)
    runtime_output, action_count = _run_matrix_free(
        "bernstein_clenshaw", rhs, links, coefficients, shape, controls, full=True,
    )
    residual = _residual_upper(runtime_output, exact_output)
    bound = total.alpha * input_norm + total.beta
    if residual > bound:
        raise ArithmeticError("pointwise full-chain residual exceeded the conditional envelope")
    if action_count != 36:
        raise ArithmeticError(f"full-chain action count changed: {action_count}")

    safe_input = builder.safe_input_norm_cap()
    if safe_input <= 0:
        raise ArithmeticError("conditional dynamic-range domain collapsed to zero")
    y_gain, y_beta_max = builder.y_input_maxima()
    component_envelope = {
        "complex_components": dimension,
        "real_component_count": 2 * dimension,
        "rounding_unit": "u=2^-53",
        "subnormal_allowance_per_real_primitive": "2^-1075",
        "vector_add_error": "u*(M1+M2)+h; Mj=(Nj+alpha_j)||x||+beta_j",
        "real_scalar_multiply_error": "(|stored-exact|+u*|stored|)*M+h, plus exact-map input error",
        "diagonal_multiply_error": "||D||inf*input_error + u*||D||inf*M + h; target is captured float64 D_i",
        "input_norm_cap_for_all_intermediates": str(safe_input),
        "largest_Y_callback_input_gain": str(y_gain),
        "largest_Y_callback_input_beta": str(y_beta_max),
        "Y_callback_input_limit": "DBL_MAX/16",
        "all_array_stage_caps": "DBL_MAX/2",
        "finite_range_contract": "round-to-nearest binary64, gradual underflow, no overflow; each source-bound Y callback obeys the separate 11-operation dot and 2u complex-/12 contracts",
    }

    out = output
    out.mkdir(parents=True, exist_ok=False)
    with (out / "checks.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=("rhs_seed", "rhs_norm_upper", "observed_residual_upper",
                        "conditional_bound_upper", "observed_over_bound", "within_bound",
                        "Y_callbacks", "action_count"),
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerow({
            "rhs_seed": 20261203,
            "rhs_norm_upper": str(input_norm),
            "observed_residual_upper": str(residual),
            "conditional_bound_upper": str(bound),
            "observed_over_bound": str(residual / bound),
            "within_bound": residual <= bound,
            "Y_callbacks": len(total.y_inputs),
            "action_count": action_count,
        })
    _plot(out / "total_roundoff_envelope.png", callback_only_alpha,
          total.alpha, total.beta, residual, bound)

    cap_decimal = math.log10(float(safe_input.numerator / safe_input.denominator))
    summary: dict[str, Any] = {
        "schema": "optimize-d11-total-conditional-roundoff-envelope-v1",
        "classification": "CONDITIONAL_ALL_INPUT_AFFINE_BOUND_WITH_ONE_POINTWISE_FALSIFICATION",
        "production_status": "NOT_READY/UNCERTIFIED",
        "runtime_uniform_receipt": False,
        "physical_score": None,
        "data_access": "synthetic CPU identity-link fixture only; no gauge, propagator, heldout, sealed, GPU, or QUDA data",
        "operator_target": "factorized degree-4 lower Bernstein/Chebyshev root Q4 in G² P Q4 G², with captured float64 D_i targets",
        "source_y_sha256": hashlib.sha256(links.tobytes() + coefficients.tobytes()).hexdigest(),
        "operator_norm_bound_exact": f"{total.norm.numerator}/{total.norm.denominator}",
        "affine_error_exact": {
            "alpha": f"{total.alpha.numerator}/{total.alpha.denominator}",
            "beta": f"{total.beta.numerator}/{total.beta.denominator}",
            "unit_rhs_upper": f"{(total.alpha + total.beta).numerator}/{(total.alpha + total.beta).denominator}",
        },
        "componentwise_envelope": component_envelope,
        "operator_details_exact": {
            key: f"{value.numerator}/{value.denominator}"
            for key, value in details.items()
        },
        "Y_callback_only_full_chain": {
            "alpha": str(callback_only_alpha),
            "beta": callback_only_result["callback_only_beta"],
            "scope": "Y callback errors propagated through exact Q4/P/G²PG² maps; all outer scalar arithmetic treated as exact",
        },
        "full_chain": {
            "DAG": "G -> G -> [R0 D0 R0 + R2 D2 R2 + R4 D4 R4 + Q4 K Q4] -> G -> G",
            "P_branch_order": ["R0D0R0", "R2D2R2", "R4D4R4", "Q4KQ4"],
            "Y_callback_count": action_count,
            "P_Y_callbacks": 32,
            "outer_G_Y_callbacks": 4,
            "dimension": [dimension, 1],
            "vector_norm": "complex Frobenius/L2 norm",
            "root_polynomial_exact_arithmetic_norm_cap": "1",
            "K_exact_norm_cap": "25/32",
            "P_exact_norm_cap": "1 (positive Bernstein partition, controls [0,1], D4=I)",
            "action_count": action_count,
        },
        "falsification": {
            "planned": 1,
            "within_bound": int(residual <= bound),
            "failed": int(residual > bound),
            "abstained": 0,
            "observed_residual_upper": str(residual),
            "conditional_bound_upper": str(bound),
            "observed_over_bound": str(residual / bound),
            "rhs_seed": 20261203,
            "scope": "one identity-link CPU RHS against an exact Fraction G²PG² target; pointwise falsification only",
        },
        "native_contract_limits": [
            "NumPy/BLAS reduction order, FMA, complex matmul primitive count, threading, compiler and GPU path are not attested",
            "complex128 division by 12 uses a conditional 2u per-real-component allowance based on an observed native negative control, not a backend guarantee",
            "D_i generation from links/features/logistic parameters is outside scope; target D_i are captured float64 values",
            "affine all-input error is not an induced linear operator perturbation and does not yet bound the actual q=C/(A f0) or block-risk score",
        ],
        "text_flow": [
            "rational SU(3) Y callback envelope and its range -> actual Y(Yx) Z DAG",
            "exact binary 2x/4x scales + outward coefficient conversion and componentwise add/multiply errors -> degree-4 Clenshaw Q4",
            "A=I-Y, R0/R2/R4 and K branches -> source-order P accumulation with ||P||<=1",
            "four rounded G=0.4I+1.2Y actions -> full affine alpha||x||+beta bound",
            "finite-range cap + exact rational target replay -> one RHS falsification",
            "runtime/backend receipt and score-map sensitivity absent -> remain NOT_READY/UNCERTIFIED, physical_score=null",
        ],
        "source_sha256": {name: _sha256(ROOT / name) for name in SOURCE_PATHS},
    }
    readme = [
        "# D11 full factorized `G²PG²` conditional roundoff envelope", "",
        "**Conditional CPU arithmetic model only.** No production gauge, propagator, holdout/sealed input, GPU, or QUDA data was read. `runtime_uniform_receipt=false`, status remains `NOT_READY/UNCERTIFIED`, and `physical_score=null`.", "",
        "![Full D11 conditional roundoff envelope](total_roundoff_envelope.png)", "",
        "## Bound and operation DAG", "",
        "Each vector stage carries an exact-map norm cap `N` and a uniform affine error `E=alpha*||x||₂+beta`. For a rounded complex-vector add, the added local term is `u*(M1+M2)+h`, where `Mj=(Nj+alpha_j)*||x||₂+beta_j` and `h=2^-1075*sqrt(2*3V*n_rhs)` is rounded outward. A real scalar multiply uses the exact coefficient conversion error plus `u*abs(stored)`; each captured diagonal `D_i` uses its infinity norm. Powers of two in `2*Z` and `4*(Y-Y²)` are exact while finite. All coefficients and error propagation are accumulated with exact `Fraction` arithmetic.", "",
        "The modeled source order is `G -> G -> P -> G -> G`, with P accumulated as `R0 D0 R0`, `R2 D2 R2`, `R4 D4 R4`, then `Q4 K Q4`. Each root computes `Zx=2*[4*(Y(x)-Y(Y(x)))]-x` and runs the degree-4 Clenshaw recurrence. Two root applications, four K callbacks, twelve even-branch callbacks and four outer G callbacks give 36 separate Y actions. `R2` applies the stored `sqrt(6)` multiplier on each side; the conversion error is bounded from `|s_hat²-6|/(s_hat+12/5)`.", "",
        f"For the fixed `4³ x 3` identity-link fixture with one RHS, the total conditional all-input envelope is `alpha≈{float(total.alpha):.6e}` and `beta≈{float(total.beta):.6e}`; hence unit-norm input error is at most `≈{float(total.alpha + total.beta):.6e}`. The domain cap is `||x||₂ <= 10^{cap_decimal:.2f}`; it was derived by requiring every modeled array stage to remain below `DBL_MAX/2` and each Y callback input below `DBL_MAX/16`. Exact rational values remain in `summary.json`.", "",
        "The exact degree-4 root polynomial is contractive on the frozen spectrum. `K` has norm at most `25/32`, using `0<=D_i<=I` and `spec(Y) subset [1/8,7/8]`; the exact positive Bernstein partition with `D4=I` gives `||P||<=1`. The Gaussian cap is `||G||<=29/20`.", "",
        f"A single seeded CPU RHS was compared with an exact Fraction `G²PG²` target: observed residual upper `≈{float(residual):.6e}`, conditional envelope `≈{float(bound):.6e}`, ratio `≈{float(residual / bound):.6e}`. This only attempts to falsify the operation model; it is not proof of the all-input theorem.", "",
        "## Evidence boundary", "",
        "The `Y` callback bound assumes at most 11 correctly rounded real operations per 3-term complex dot component and at most two `u` plus two half-min-subnormal terms for complex-array `/12`. A one-component NumPy control exceeded a one-`u` division assumption, which is why the model uses `2u`. The active NumPy/BLAS configuration still does not attest the actual matmul reduction tree, FMA policy, threading, deployed source, or GPU implementation. Captured float64 `D_i` values are treated as the target; feature/plaquette/sigmoid generation is excluded.", "",
        "This is a bounded-domain affine output-error bound for a nonlinear rounded computation, not an induced linear operator norm. It has not been propagated through the actual measured correlator/normalization to `C`, `A`, `f0`, `q=C/(A f0)`, and clipped block-risk. The existing D06 numeric reader requires positive denominator boxes before it emits q intervals. A producer-owned runtime receipt and score-map sensitivity are still required before this bound can enter D06 risk or compare against `r_star=10/9`.", "",
        "Text flow: `Y callback contract + exact rational source -> actual Y(Yx) Clenshaw DAG -> coefficient/diagonal/axpy arithmetic -> R0/R2/R4 and K -> ordered P sum -> G² outer chain -> finite input cap -> exact target falsification -> missing runtime receipt or score-map sensitivity => ABSTAIN`.", "",
    ]
    (out / "README.md").write_text("\n".join(readme), encoding="utf-8")
    summary["artifact_sha256"] = {
        name: _sha256(out / name) for name in ARTIFACTS if name != "summary.json"
    }
    (out / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    (out / "SHA256SUMS").write_text(
        "".join(f"{_sha256(out / name)}  {name}\n" for name in ARTIFACTS),
        encoding="utf-8",
    )
    return summary


def main() -> int:
    result = build()
    alpha = Fraction(result["affine_error_exact"]["alpha"])
    beta = Fraction(result["affine_error_exact"]["beta"])
    observed = Fraction(result["falsification"]["observed_residual_upper"])
    bound = Fraction(result["falsification"]["conditional_bound_upper"])
    print(json.dumps({
        "output": str(DEFAULT_OUT),
        "alpha_approx": float(alpha),
        "beta_approx": float(beta),
        "observed_residual_approx": float(observed),
        "conditional_bound_approx": float(bound),
        "observed_over_bound": float(observed / bound),
        "Y_callback_count": result["full_chain"]["Y_callback_count"],
        "input_norm_cap_approx": float(Fraction(
            result["componentwise_envelope"]["input_norm_cap_for_all_intermediates"]
        )),
        "runtime_uniform_receipt": result["runtime_uniform_receipt"],
        "physical_score": result["physical_score"],
    }, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
