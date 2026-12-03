"""Pointwise binary64 residual probe for the canonical identity-link Y stencil.

This development diagnostic compares the existing complex128 CPU path against
an exact Fraction reference on one-hot inputs spanning the subnormal range.
It characterizes the input-domain limit of a scale-free residual contract; it
does not certify GPU arithmetic or a production gauge field.
"""
from __future__ import annotations

import hashlib
import json
import math
import platform
import sys
from fractions import Fraction
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .local_learned_smear_same_y_full_diagnostic import (
    LENGTH as BASE_LENGTH,
    NCOLOR as BASE_NCOLOR,
    SEED as CONTROLS_SEED,
    _exact_g2,
    _exact_identity_y,
    _identity_sparse,
    _exact_polynomial_smear,
    _matrix_free_y,
    _sparse_matmul,
)
from .local_learned_smear_same_y_diagnostic import (
    _bernstein_power_coefficients,
    _lower_sqrt_control,
    _neumann_power_coefficients,
)
from .local_learned_smear_fixed_neumann import (
    apply_local_fixed_neumann_smear_factorized,
)
from .local_learned_smear_odd_factorization import (
    apply_local_bernstein_smear_factorized_clenshaw,
)
from .local_learned_smear_pointwise_error_budget import (
    propagate_pointwise_absolute_residuals,
)


ROOT = Path(__file__).resolve().parents[2]
TASK_DIR = Path(__file__).resolve().parent
DEFAULT_OUT = TASK_DIR / "local_learned_smear_subnormal_domain_20261203_v11"
LENGTH = BASE_LENGTH
NCOLOR = BASE_NCOLOR
EXPONENTS = tuple(range(-1074, -1009))
SOURCE_PATHS = (
    "tasks/optimize_gaussian/local_learned_smear_subnormal_domain_diagnostic.py",
    "tasks/optimize_gaussian/local_learned_smear_same_y_full_diagnostic.py",
    "tasks/optimize_gaussian/local_learned_smear_same_y_diagnostic.py",
    "tasks/optimize_gaussian/local_learned_smear_fixed_neumann.py",
    "tasks/optimize_gaussian/local_learned_smear_odd_factorization.py",
    "tasks/optimize_gaussian/local_learned_smear_clenshaw.py",
    "tasks/optimize_gaussian/kernels.py",
    "tasks/optimize_gaussian/local_learned_smear_pointwise_error_budget.py",
    "tests/test_optimize_local_learned_smear_subnormal_domain.py",
    "tests/test_optimize_local_learned_smear_pointwise_error_budget.py",
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _qtext(value: Fraction) -> str:
    return f"{value.numerator}/{value.denominator}"


def _fraction_sqrt(value: Fraction) -> float:
    return math.sqrt(float(value))


def _sqrt_upper(value: Fraction, decimal_digits: int = 18) -> Fraction:
    if value < 0:
        raise ValueError("square root input must be nonnegative")
    scale = 10**decimal_digits
    scaled_numerator = value.numerator * scale * scale
    root = math.isqrt(scaled_numerator // value.denominator)
    if root * root * value.denominator < scaled_numerator:
        root += 1
    return Fraction(root, scale)


def _canonical_sha256(value: object) -> str:
    encoded = json.dumps(value, sort_keys=True, separators=(",", ":")).encode()
    return hashlib.sha256(encoded).hexdigest()


def _identity_fixture() -> tuple[tuple[int, int, int], np.ndarray, np.ndarray, np.ndarray]:
    shape = (LENGTH, LENGTH, LENGTH)
    links = np.broadcast_to(
        np.eye(NCOLOR, dtype=np.complex128),
        (3, *shape, NCOLOR, NCOLOR),
    ).copy()
    coefficients = np.ones((3, *shape), dtype=np.float64)
    rng = np.random.default_rng(CONTROLS_SEED)
    controls = rng.integers(0, 5, size=(5, *shape)).astype(np.float64) / 4.0
    controls[4] = 1.0
    return shape, links, coefficients, controls


def _exact_apply_sparse(
    matrix: list[dict[int, Fraction]], value: np.ndarray,
) -> list[tuple[Fraction, Fraction]]:
    flat = np.asarray(value).reshape(-1)
    real = [Fraction.from_float(float(item.real)) for item in flat]
    imag = [Fraction.from_float(float(item.imag)) for item in flat]
    result = []
    for row in matrix:
        out_real = sum((weight * real[index] for index, weight in row.items()), Fraction(0))
        out_imag = sum((weight * imag[index] for index, weight in row.items()), Fraction(0))
        result.append((out_real, out_imag))
    return result


def _exact_norm_squared(values: list[tuple[Fraction, Fraction]]) -> Fraction:
    return sum((real * real + imag * imag for real, imag in values), Fraction(0))


def _trace_action(
    *,
    action: str,
    stage_index: int,
    value_in: np.ndarray,
    value_out: np.ndarray,
    exact_output: list[tuple[Fraction, Fraction]],
    initial_norm_squared: Fraction,
) -> dict[str, Any]:
    flat_in = np.asarray(value_in).reshape(-1)
    flat_out = np.asarray(value_out).reshape(-1)
    exact_in = [
        (Fraction.from_float(float(item.real)), Fraction.from_float(float(item.imag)))
        for item in flat_in
    ]
    observed_out = [
        (Fraction.from_float(float(item.real)), Fraction.from_float(float(item.imag)))
        for item in flat_out
    ]
    residual2 = sum((
        (observed_real - exact_real) ** 2 + (observed_imag - exact_imag) ** 2
        for (observed_real, observed_imag), (exact_real, exact_imag)
        in zip(observed_out, exact_output)
    ), Fraction(0))
    input_norm2 = _exact_norm_squared(exact_in)
    return {
        "action": action,
        "stage_index": stage_index,
        "input_sha256": hashlib.sha256(np.asarray(value_in).tobytes()).hexdigest(),
        "output_sha256": hashlib.sha256(np.asarray(value_out).tobytes()).hexdigest(),
        "input_norm_squared_exact": _qtext(input_norm2),
        "residual_norm_squared_exact": _qtext(residual2),
        "residual_over_initial_rhs_norm": _fraction_sqrt(
            residual2 / initial_norm_squared,
        ),
        "relative_residual_over_action_input_norm": (
            _fraction_sqrt(residual2 / input_norm2) if input_norm2 else None
        ),
    }


def _exact_column_times_amplitude(
    matrix: list[dict[int, Fraction]], column: int, amplitude: Fraction,
) -> list[Fraction]:
    return [row.get(column, Fraction(0)) * amplitude for row in matrix]


def evaluate_exponent(exponent: int) -> dict[str, Any]:
    """Run one one-hot input and measure its exact pointwise Y residual."""
    if exponent not in EXPONENTS:
        raise ValueError(f"exponent outside frozen scan: {exponent}")
    shape, links, coefficients, _ = _identity_fixture()
    dimension = LENGTH**3 * NCOLOR
    amplitude = math.ldexp(1.0, exponent)
    amplitude_q = Fraction.from_float(amplitude)
    vector = np.zeros((dimension, 1), dtype=np.complex128)
    vector[0, 0] = amplitude

    actual = _matrix_free_y(vector, links, coefficients, shape)[:, 0]
    if not np.isfinite(actual).all():
        raise ArithmeticError("canonical Y output contains a non-finite value")

    exact_matrix = _exact_identity_y(LENGTH, NCOLOR)
    expected = _exact_column_times_amplitude(exact_matrix, 0, amplitude_q)
    actual_exact = [
        (Fraction.from_float(float(value.real)),
         Fraction.from_float(float(value.imag)))
        for value in actual
    ]
    residual2 = Fraction(0)
    expected2 = Fraction(0)
    support = []
    for index, ((observed_real, observed_imag), reference) in enumerate(
        zip(actual_exact, expected)
    ):
        real_error = observed_real - reference
        imag_error = observed_imag
        residual2 += real_error * real_error + imag_error * imag_error
        expected2 += reference * reference
        if reference:
            support.append(index)

    input2 = amplitude_q * amplitude_q
    ratio2 = residual2 / input2
    output_ratio2 = residual2 / expected2
    eta = math.ldexp(1.0, -1074)
    eta_q = Fraction.from_float(eta)
    residual2_in_eta_units = residual2 / (eta_q * eta_q)
    lower_bound2 = Fraction(7, 24)
    return {
        "exponent": exponent,
        "amplitude_hex": amplitude.hex(),
        "amplitude_over_min_subnormal": _qtext(amplitude_q / eta_q),
        "expected_support_size": len(support),
        "actual_nonzero_count": int(np.count_nonzero(actual)),
        "absolute_residual_squared_exact": _qtext(residual2),
        "absolute_residual_l2": _fraction_sqrt(ratio2) * amplitude,
        "absolute_residual_l2_over_min_subnormal": _fraction_sqrt(residual2_in_eta_units),
        "squared_residual_over_input_norm_exact": _qtext(ratio2),
        "relative_residual_over_input_norm": _fraction_sqrt(ratio2),
        "relative_output_error": _fraction_sqrt(output_ratio2),
        "expected_norm_over_input_norm": _fraction_sqrt(expected2 / input2),
        "quantization_floor_over_input_norm": _fraction_sqrt(lower_bound2),
        "at_smallest_subnormal": exponent == -1074,
        "named_input_sha256": hashlib.sha256(
            vector.tobytes() + json.dumps({
                "dtype": str(vector.dtype), "shape": list(vector.shape),
                "layout": "flattened site-major then color; one RHS",
            }, sort_keys=True, separators=(",", ":")).encode()
        ).hexdigest(),
        "actual_output_sha256": hashlib.sha256(actual.tobytes()).hexdigest(),
        "expected_support_coefficients_over_input": [
            _qtext(expected[index] / amplitude_q) for index in support
        ],
        "observed_support_over_min_subnormal": [
            float(actual[index].real / eta) for index in support
        ],
    }


def evaluate_full_smear_subnormal() -> list[dict[str, Any]]:
    """Measure tiny and normal-range RHS residuals for exact polynomial P."""
    shape, links, coefficients, controls = _identity_fixture()
    dimension = LENGTH**3 * NCOLOR
    amplitude = math.ldexp(1.0, -1074)
    tiny_vector = np.zeros((dimension, 1), dtype=np.complex128)
    tiny_vector[0, 0] = amplitude
    normal_seed = 20261203
    rng = np.random.default_rng(normal_seed)
    normal_vector = (rng.standard_normal((dimension, 1))
                     + 1j * rng.standard_normal((dimension, 1)))
    normal_vector = (normal_vector / np.linalg.norm(normal_vector)).astype(np.complex128)
    input_cases = (
        ("minimum_subnormal_onehot", tiny_vector, {"amplitude": "2^-1074"}),
        ("normal_complex_multicomponent", normal_vector, {
            "seed": normal_seed, "normalization": "binary64 Euclidean norm to one",
        }),
    )
    controls_hash = hashlib.sha256(
        controls.tobytes() + json.dumps({
            "dtype": str(controls.dtype), "shape": list(controls.shape),
            "seed": CONTROLS_SEED, "D4": "identity",
        }, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()
    y_exact = _exact_identity_y(LENGTH, NCOLOR)
    g2_exact = _exact_g2(y_exact)
    root_coefficients = {
        "fixed_neumann": _neumann_power_coefficients(iterations=4),
        "bernstein": _bernstein_power_coefficients([
            _lower_sqrt_control(index, 4) for index in range(5)
        ]),
    }
    rows = []
    identity = _identity_sparse(dimension)
    for rhs_name, vector, rhs_contract in input_cases:
        initial_exact = _exact_apply_sparse(identity, vector)
        initial_norm2 = _exact_norm_squared(initial_exact)
        named_input_hash = hashlib.sha256(
            vector.tobytes() + json.dumps({
                "rhs_name": rhs_name,
                "rhs_contract": rhs_contract,
                "dtype": str(vector.dtype), "shape": list(vector.shape),
                "layout": "flattened site-major then color; one RHS",
            }, sort_keys=True, separators=(",", ":")).encode()
        ).hexdigest()
        for method, root in root_coefficients.items():
            p_exact = _exact_polynomial_smear(y_exact, controls, root)
            full_exact = _sparse_matmul(_sparse_matmul(g2_exact, p_exact), g2_exact)
            target = _exact_apply_sparse(full_exact, vector)
            y_trace: list[dict[str, Any]] = []
            g_trace: list[dict[str, Any]] = []
            g_term_trace: list[dict[str, Any]] = []

            def apply_y_traced(value: np.ndarray) -> tuple[
                np.ndarray, list[tuple[Fraction, Fraction]],
            ]:
                actual_y = _matrix_free_y(value, links, coefficients, shape)
                exact_y = _exact_apply_sparse(y_exact, value)
                y_trace.append(_trace_action(
                    action="canonical identity-link Y",
                    stage_index=len(y_trace),
                    value_in=value,
                    value_out=actual_y,
                    exact_output=exact_y,
                    initial_norm_squared=initial_norm2,
                ))
                return actual_y, exact_y

            def counted_y(value: np.ndarray) -> np.ndarray:
                return apply_y_traced(value)[0]

            def apply_g(value: np.ndarray) -> np.ndarray:
                actual_y, exact_y = apply_y_traced(value)
                exact_input = _exact_apply_sparse(identity, value)
                exact_g = [
                    (Fraction(2, 5) * x_real + Fraction(6, 5) * y_real,
                     Fraction(2, 5) * x_imag + Fraction(6, 5) * y_imag)
                    for (x_real, x_imag), (y_real, y_imag) in zip(exact_input, exact_y)
                ]

                actual_identity_term = 0.4 * value
                exact_identity_term = [
                    (Fraction(2, 5) * real, Fraction(2, 5) * imag)
                    for real, imag in exact_input
                ]
                g_term_trace.append(_trace_action(
                    action="G component 2/5*x versus exact rational term",
                    stage_index=len(g_trace),
                    value_in=value,
                    value_out=actual_identity_term,
                    exact_output=exact_identity_term,
                    initial_norm_squared=initial_norm2,
                ))

                actual_y_term = 1.2 * actual_y
                exact_y_term = [
                    (Fraction(6, 5) * real, Fraction(6, 5) * imag)
                    for real, imag in exact_y
                ]
                g_term_trace.append(_trace_action(
                    action="G component 6/5*Y(x) versus exact rational term",
                    stage_index=len(g_trace),
                    value_in=value,
                    value_out=actual_y_term,
                    exact_output=exact_y_term,
                    initial_norm_squared=initial_norm2,
                ))

                actual_y_exact = _exact_apply_sparse(identity, actual_y)
                exact_scaled_actual_y = [
                    (Fraction(6, 5) * real, Fraction(6, 5) * imag)
                    for real, imag in actual_y_exact
                ]
                g_term_trace.append(_trace_action(
                    action="G local scale 6/5 on actual Y output",
                    stage_index=len(g_trace),
                    value_in=actual_y,
                    value_out=actual_y_term,
                    exact_output=exact_scaled_actual_y,
                    initial_norm_squared=initial_norm2,
                ))

                actual_g = actual_identity_term + actual_y_term
                exact_identity_actual = _exact_apply_sparse(identity, actual_identity_term)
                exact_y_term_actual = _exact_apply_sparse(identity, actual_y_term)
                exact_rounded_term_sum = [
                    (left_real + right_real, left_imag + right_imag)
                    for (left_real, left_imag), (right_real, right_imag)
                    in zip(exact_identity_actual, exact_y_term_actual)
                ]
                g_term_trace.append(_trace_action(
                    action="G addition rounding on the two rounded terms",
                    stage_index=len(g_trace),
                    value_in=np.stack((actual_identity_term, actual_y_term), axis=0),
                    value_out=actual_g,
                    exact_output=exact_rounded_term_sum,
                    initial_norm_squared=initial_norm2,
                ))
                g_row = _trace_action(
                    action="canonical G=2/5 I+6/5 Y",
                    stage_index=len(g_trace),
                    value_in=value,
                    value_out=actual_g,
                    exact_output=exact_g,
                    initial_norm_squared=initial_norm2,
                )
                g_row["nested_y_action_index"] = len(y_trace) - 1
                g_trace.append(g_row)
                return actual_g

            def apply_g2(value: np.ndarray) -> np.ndarray:
                return apply_g(apply_g(value))

            smear_input = apply_g2(vector)
            if method == "fixed_neumann":
                smear_output = apply_local_fixed_neumann_smear_factorized(
                    counted_y, smear_input, controls, iterations=4, ncolor=NCOLOR,
                )
            else:
                smear_output = apply_local_bernstein_smear_factorized_clenshaw(
                    counted_y, smear_input, controls, degree=4, ncolor=NCOLOR,
                )
            actual = apply_g2(smear_output)
            residual2 = Fraction(0)
            target2 = _exact_norm_squared(target)
            for (reference_real, reference_imag), observed in zip(target, actual.reshape(-1)):
                observed_real = Fraction.from_float(float(observed.real))
                observed_imag = Fraction.from_float(float(observed.imag))
                residual2 += (observed_real - reference_real) ** 2
                residual2 += (observed_imag - reference_imag) ** 2
            rows.append({
                "rhs_name": rhs_name,
                "rhs_contract": rhs_contract,
                "method": method,
                "root_coefficients_exact": [_qtext(value) for value in root],
                "input_norm_squared_exact": _qtext(initial_norm2),
                "y_action_calls": int(len(y_trace)),
                "actual_nonzero_output_count": int(np.count_nonzero(actual)),
                "absolute_residual_squared_exact": _qtext(residual2),
                "squared_residual_over_input_norm_exact": _qtext(residual2 / initial_norm2),
                "relative_residual_over_input_norm": _fraction_sqrt(residual2 / initial_norm2),
                "relative_output_error": _fraction_sqrt(residual2 / target2),
                "exact_target_norm_over_input_norm": _fraction_sqrt(target2 / initial_norm2),
                "max_y_action_residual_over_initial_rhs_norm": max(
                    item["residual_over_initial_rhs_norm"] for item in y_trace
                ),
                "max_g_action_residual_over_initial_rhs_norm": max(
                    item["residual_over_initial_rhs_norm"] for item in g_trace
                ),
                "y_action_trace": y_trace,
                "g_action_trace": g_trace,
                "g_term_trace": g_term_trace,
                "named_input_sha256": named_input_hash,
                "actual_output_sha256": hashlib.sha256(actual.tobytes()).hexdigest(),
                "controls_sha256": controls_hash,
            })
    return rows


def _plot(path: Path, rows: list[dict[str, Any]]) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.5), constrained_layout=True)
    exponents = [row["exponent"] for row in rows]
    relative = [row["relative_residual_over_input_norm"] for row in rows]
    axes[0].semilogy(exponents, relative, marker="o", ms=3.0, lw=1.2,
                     color="#315a8a", label=r"$\|\widehat{Y}x-Yx\|_2/\|x\|_2$")
    floor = math.sqrt(7.0 / 24.0)
    axes[0].scatter([-1074], [floor], marker="X", s=58, color="#b3443c",
                    zorder=4,
                    label=rf"floor only at $e=-1074$: $\sqrt{{7/24}}={floor:.4f}$")
    axes[0].axvline(-1022, color="#555555", ls=":", lw=1.0,
                    label="smallest normal exponent")
    axes[0].set_xlabel(r"one-hot amplitude $2^e$ (binary64), exponent $e$")
    axes[0].set_ylabel("residual normalized by input norm")
    axes[0].set_title("Pointwise residual across the subnormal boundary")
    axes[0].grid(True, which="both", alpha=0.22)
    axes[0].legend(fontsize=8)

    row = rows[0]
    expected = np.asarray([0.5] + [1.0 / 12.0] * 6)
    observed = np.asarray(row["observed_support_over_min_subnormal"])
    indices = np.arange(7)
    axes[1].bar(indices - 0.18, expected, width=0.36, color="#5b8e7d",
                label=r"exact $Yx/\eta$")
    axes[1].bar(indices + 0.18, observed, width=0.36, color="#d28b48",
                label=r"float64 output $\widehat{Y}x/\eta$")
    axes[1].set_xticks(indices, ["center"] + [f"neighbor {i}" for i in range(1, 7)],
                       rotation=35, ha="right")
    axes[1].set_ylabel(r"component divided by $\eta=2^{-1074}$")
    axes[1].set_title("Smallest-subnormal input: exact vs stored output")
    axes[1].grid(True, axis="y", alpha=0.22)
    axes[1].legend(fontsize=8)
    fig.savefig(path, dpi=180)
    plt.close(fig)


def _plot_full_smear(path: Path, rows: list[dict[str, Any]]) -> None:
    fig, axes = plt.subplots(1, 4, figsize=(16.5, 4.4), constrained_layout=True)
    labels = [
        ("N, eta e0" if row["rhs_name"] == "minimum_subnormal_onehot" else "N, complex RHS")
        if row["method"] == "fixed_neumann" else
        ("B, eta e0" if row["rhs_name"] == "minimum_subnormal_onehot" else "B, complex RHS")
        for row in rows
    ]
    residual = [row["relative_residual_over_input_norm"] for row in rows]
    y_residual = [row["max_y_action_residual_over_initial_rhs_norm"] for row in rows]
    g_residual = [row["max_g_action_residual_over_initial_rhs_norm"] for row in rows]
    output_error = [row["relative_output_error"] for row in rows]
    colors = ["#4f7cac" if row["method"] == "fixed_neumann" else "#d28b48"
              for row in rows]
    hatches = ["" if row["rhs_name"] == "minimum_subnormal_onehot" else "//"
               for row in rows]
    panels = [
        (residual, "end-to-end residual / ||x||", "Full G² P G²"),
        (y_residual, "largest Y residual / ||x||", "One Y callback"),
        (g_residual, "largest G residual / ||x||", "One G action"),
        (output_error, "relative exact-target error", "Full output"),
    ]
    for axis, (values, ylabel, title) in zip(axes, panels):
        baseline = min(value for value in values if value > 0.0) / 2.0
        bars = axis.bar(labels, values, bottom=baseline, color=colors)
        for bar, hatch in zip(bars, hatches):
            bar.set_hatch(hatch)
        axis.set_yscale("log")
        axis.set_ylim(baseline * 0.7, max(values) * 2.2)
        axis.set_ylabel(f"{ylabel} (log scale)")
        axis.set_title(title)
        axis.grid(True, axis="y", alpha=0.22)
        axis.tick_params(axis="x", labelrotation=20)
        for index, value in enumerate(values):
            label = f"{value:.4f}" if value >= 1e-3 else f"{value:.1e}"
            axis.text(index, value * 1.18, label, ha="center", va="bottom", fontsize=8)
    fig.savefig(path, dpi=180)
    plt.close(fig)


def build(output_dir: Path = DEFAULT_OUT) -> dict[str, Any]:
    output_dir = output_dir.resolve()
    if output_dir.exists():
        raise FileExistsError(f"refusing to overwrite subnormal report: {output_dir}")
    output_dir.mkdir(parents=True)

    rows = [evaluate_exponent(exponent) for exponent in EXPONENTS]
    smallest = rows[0]
    full_smear_rows = evaluate_full_smear_subnormal()
    if smallest["expected_support_size"] != 7:
        raise ArithmeticError("exact periodic Y basis column no longer has seven entries")
    if smallest["relative_residual_over_input_norm"] < math.sqrt(7.0 / 24.0) - 1e-14:
        raise ArithmeticError("observed smallest-subnormal residual violated quantization floor")

    source_hashes = {
        relative: _sha256(ROOT / relative)
        for relative in SOURCE_PATHS
    }
    relative_residual_upper = _sqrt_upper(
        Fraction(smallest["squared_residual_over_input_norm_exact"]),
    )
    amplitude_q = Fraction.from_float(math.ldexp(1.0, -1074))
    y_residual_upper = relative_residual_upper * amplitude_q
    pointwise_stage_rows = [{
        "stage_index": 0,
        "stage_name": "canonical identity-link Y action",
        "operator_norm_upper": Fraction(1),
        "absolute_residual_upper": y_residual_upper,
    }]
    operator_chain_hash = _canonical_sha256({
        "operator": "Y=(K+5I)/12",
        "periodic_shape": [LENGTH, LENGTH, LENGTH],
        "links": "identity SU(3)",
        "direction_coefficients": "all one",
        "analytic_spectrum": "[0,1] from periodic Fourier symbol",
        "kernel_sha256": source_hashes["tasks/optimize_gaussian/kernels.py"],
    })
    residual_receipt_hash = _canonical_sha256({
        "scope": "pointwise_named_rhs",
        "named_input_sha256": smallest["named_input_sha256"],
        "actual_output_sha256": smallest["actual_output_sha256"],
        "absolute_residual_squared_exact": smallest["absolute_residual_squared_exact"],
        "operator_chain_sha256": operator_chain_hash,
        "stage_rows": [{
            **row,
            "operator_norm_upper": _qtext(row["operator_norm_upper"]),
            "absolute_residual_upper": _qtext(row["absolute_residual_upper"]),
        } for row in pointwise_stage_rows],
    })
    pointwise_budget = propagate_pointwise_absolute_residuals(
        stage_rows=pointwise_stage_rows,
        initial_input_error=Fraction(0),
        residual_scope="pointwise_named_rhs",
        named_input_sha256=smallest["named_input_sha256"],
        operator_chain_sha256=operator_chain_hash,
        residual_receipt_sha256=residual_receipt_hash,
    )
    full_operator_norm_upper = Fraction(4096, 625)  # (||G||<=8/5)^4 ||P||<=1
    for row in full_smear_rows:
        full_residual_ratio_upper = _sqrt_upper(
            Fraction(row["squared_residual_over_input_norm_exact"]),
        )
        absolute_residual_upper = _sqrt_upper(
            Fraction(row["absolute_residual_squared_exact"]),
        )
        full_chain_hash = _canonical_sha256({
            "ideal_target": "exact rational G^2 P_poly G^2 on identity-link Y",
            "lattice_shape": [LENGTH, LENGTH, LENGTH],
            "ncolor": NCOLOR,
            "direction_coefficients": "all one",
            "method": row["method"],
            "root_coefficients_exact": row["root_coefficients_exact"],
            "controls_sha256": row["controls_sha256"],
            "named_input_sha256": row["named_input_sha256"],
            "source_sha256": source_hashes,
        })
        full_stage_rows = [{
            "stage_index": 0,
            "stage_name": f"end-to-end {row['rhs_name']} {row['method']} G^2 P_poly G^2 action",
            "operator_norm_upper": full_operator_norm_upper,
            "absolute_residual_upper": absolute_residual_upper,
        }]
        full_residual_receipt_hash = _canonical_sha256({
            "scope": "pointwise_named_rhs",
            "named_input_sha256": row["named_input_sha256"],
            "actual_output_sha256": row["actual_output_sha256"],
            "absolute_residual_squared_exact": row["absolute_residual_squared_exact"],
            "operator_chain_sha256": full_chain_hash,
            "stage_rows": [{
                **stage,
                "operator_norm_upper": _qtext(stage["operator_norm_upper"]),
                "absolute_residual_upper": _qtext(stage["absolute_residual_upper"]),
            } for stage in full_stage_rows],
        })
        row["absolute_residual_l2_upper_exact"] = _qtext(absolute_residual_upper)
        row["relative_residual_l2_upper_exact"] = _qtext(full_residual_ratio_upper)
        row["operator_norm_upper_exact"] = _qtext(full_operator_norm_upper)
        row["pointwise_named_rhs_budget"] = propagate_pointwise_absolute_residuals(
            stage_rows=full_stage_rows,
            initial_input_error=Fraction(0),
            residual_scope="pointwise_named_rhs",
            named_input_sha256=row["named_input_sha256"],
            operator_chain_sha256=full_chain_hash,
            residual_receipt_sha256=full_residual_receipt_hash,
        )
    summary = {
        "title": "Canonical CPU Y stencil: pointwise subnormal-domain residual",
        "evidence_class": "deterministic CPU development fixture; not production or GPU evidence",
        "run_contract": {
            "goal": "quantify how the exact pointwise residual changes across the binary64 subnormal range",
            "inputs": "canonical periodic identity-link Y stencil and exact Fraction reference",
            "deliverable": "65-point Y amplitude scan, tiny and normal-complex full-smear probes, two figures, source-bound summary, and regression tests",
            "pass_rule": "smallest-subnormal point has seven exact support entries and residual/input norm >= sqrt(7/24)",
            "lattice_shape": [LENGTH, LENGTH, LENGTH],
            "ncolor": NCOLOR,
            "dtype": "complex128 input/output; binary64 real and imaginary components",
            "operator": "Y=(K+5I)/12, periodic unit identity links and unit direction coefficients",
            "rhs": "Y scan: one-hot real RHS; full smear: minimum-subnormal one-hot plus normalized complex multi-component RHS, seed 20261203",
            "amplitude_exponents_inclusive": [-1074, -1010],
            "output_directory": str(output_dir),
        },
        "analytic_result": {
            "smallest_subnormal": float(math.ldexp(1.0, -1074)),
            "exact_Y_column_over_input": ["1/2"] + ["1/12"] * 6,
            "exact_column_norm_over_input": "sqrt(7/24)",
            "any_binary64_output_component_quantization_lower_bound": "sqrt(7/24)",
            "derivation": "At eta=2^-1074, the center 1/2 eta is midway between 0 and eta; each neighbor eta/12 is nearest to 0. Componentwise nearest binary64 output therefore leaves squared error at least (1/2)^2+6(1/12)^2=7/24 times ||x||^2.",
            "scope_condition": "This lower bound applies to a binary64-valued output and the specified exact stencil/input; it is not a bound for wider output formats or a restricted dynamic-range domain.",
        },
        "runtime": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "platform": platform.platform(),
            "byteorder": sys.byteorder,
            "float64_smallest_normal": float(np.finfo(np.float64).tiny),
            "float64_smallest_subnormal": float(np.nextafter(0.0, 1.0)),
            "smallest_subnormal_observed_nonzero_count": smallest["actual_nonzero_count"],
            "smallest_subnormal_residual_over_input_norm": smallest["relative_residual_over_input_norm"],
            "scan_min_relative_residual": min(row["relative_residual_over_input_norm"] for row in rows),
            "scan_max_relative_residual": max(row["relative_residual_over_input_norm"] for row in rows),
        },
        "source_sha256": source_hashes,
        "pointwise_named_rhs_budget": pointwise_budget,
        "full_smear_pointwise_named_rhs": full_smear_rows,
        "pointwise_stage_coverage": "The report records each Y callback and G action, four term-level views of each G, plus end-to-end exact-polynomial G^2 P G^2 residuals for two methods. Y and G/component rows are intentionally overlapping views; the end-to-end composite is an independent cross-check, and scalar residual norms are not summed.",
        "rows": rows,
        "conclusion": {
            "verified": "The existing complex128 canonical CPU stencil was evaluated against exact rational Yx for all 65 one-hot amplitudes; the minimum-subnormal input reaches the exact quantization floor.",
            "inferred": "A small scale-free residual proportional to ||x|| cannot hold on the full binary64 input domain for this operator with binary64 outputs.",
            "next_contract": "Either declare and validate an input dynamic-range domain and outward absolute underflow term, or issue a pointwise receipt for named RHS/stages and propagate absolute residuals using proved operator-norm envelopes. Neither is a uniform operator-norm certificate.",
            "not_established": "No production SU(3) gauge ensemble, GPU/MPI kernel, full fused-operation audit, physical score, or production residual cap was tested; the minimum-subnormal RHS becomes zero before downstream primitives, and the normal-complex RHS activates those stages but only Y/G/term actions are currently traced.",
        },
    }
    _plot(output_dir / "subnormal_residual_domain.png", rows)
    _plot_full_smear(output_dir / "full_smear_pointwise_residual.png", full_smear_rows)
    (output_dir / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    (output_dir / "README.md").write_text(
        "# Canonical CPU Y stencil: subnormal-domain residual\n\n"
        "**Evidence class:** deterministic identity-link CPU development fixture.\n\n"
        "The run scans a one-hot `complex128` RHS with amplitudes `2^e`, "
        "`e=-1074,...,-1010`, through the existing periodic identity-link stencil "
        "`Y=(K+5I)/12`. Each returned component is compared with an exact `Fraction` "
        "application of the seven-entry periodic Y column. The saved `summary.json` "
        "binds the runner, reference implementation, kernel, and test by SHA-256.\n\n"
        "## What the figure shows\n\n"
        "Left: pointwise Euclidean residual divided by the input norm across the "
        "subnormal-to-normal range. The red X marks the exact quantization floor "
        "for the smallest-subnormal point. Right: for that point the exact output "
        "has center coefficient `1/2` and six neighbor coefficients `1/12`, all "
        "measured in units of the smallest subnormal `eta`; the float64 output is "
        "shown from the actual stencil execution.\n\n"
        "![Pointwise Y residual through the binary64 subnormal range]"
        "(subnormal_residual_domain.png)\n\n"
        "The full-smear probe sends both the minimum-subnormal one-hot RHS and a "
        "seeded, normalized complex multi-component RHS through each actual "
        "matrix-free fixed-Neumann and degree-4 Bernstein `G^2 P G^2` implementation. "
        "Each reference is the corresponding exact rational polynomial matrix, so "
        "implementation residual remains separate from root-approximation bias. "
        "Each case uses 36 Y actions, four G actions and the same nonconstant dyadic "
        "controls. The report records each Y callback, each G action, and four G "
        "term views against exact Fraction references. G residuals include nested "
        "Y effects, and the G component views overlap; these norms must not be "
        "added. The right figure compares full residual, largest single Y/G "
        "residual, and relative exact-target error for both RHS classes on a "
        "logarithmic scale so normal-range rounding remains visible.\n\n"
        "![Pointwise full-smear residual for tiny and normal complex RHS]"
        "(full_smear_pointwise_residual.png)\n\n"
        "## Interpretation\n\n"
        "For `x=eta e_0`, exact rational arithmetic gives `Yx/eta = "
        "(1/2,1/12,...,1/12)` on seven sites. No binary64 output can represent "
        "these components more closely than squared error `7/24 * ||x||_2^2`: "
        "the center is halfway between 0 and eta, and each neighbor is closer to "
        "0 than to eta. The runtime probe attains this floor on the current host. "
        "This excludes a small scale-free residual proportional to `||x||` over "
        "the entire binary64 input domain for this output format. It does not "
        "exclude a restricted dynamic-range contract or an input-specific absolute "
        "residual receipt.\n\n"
        "For the minimum-subnormal RHS, the term trace localizes the first "
        "`G=2/5 I+6/5Y` call. The first Y and G action are the only nonzero action "
        "residuals; later inputs are zero. The first G has `2/5*x` term residual "
        "`0.4000000 ||x||`, `6/5*Y(x)` term residual `0.6480741 ||x||`, zero local "
        "scale residual conditional on the rounded Y output, zero addition residual, "
        "and full residual `1.0295630 ||x||`. These residual vectors interfere, so "
        "their scalar norms must not be added; the full-G row checks their combined "
        "action. For the normal complex RHS, later Y and G actions receive nonzero "
        "inputs and expose ordinary rounding through the outside sandwich; the "
        "recorded local residual maxima are development observations, not outward "
        "certificates. Both are pointwise CPU fixtures, not uniform bounds.\n\n"
        "## Reproduction\n\n"
        "From the repository root run:\n\n"
        "```sh\n"
        "python -m tasks.optimize_gaussian.local_learned_smear_subnormal_domain_diagnostic\n"
        "PYTHONPATH=. pytest -q tests/test_optimize_local_learned_smear_subnormal_domain.py\n"
        "PYTHONPATH=. pytest -q tests/test_optimize_local_learned_smear_pointwise_error_budget.py\n"
        "```\n\n"
        "The diagnostic refuses to overwrite an existing versioned report.\n\n"
        "## Limits and next action\n\n"
        "This does not measure a gauge ensemble or GPU/MPI "
        "rounding, or a physical risk. A full-domain uniform operator residual "
        "reader should therefore remain fail-closed. The measured Y residual "
        "is converted from exact squared error to a rational outward L2 bound, "
        "then passed to a one-stage `pointwise_named_rhs` composer; the two full "
        "smear arms are each measured end-to-end against their own exact "
        "polynomial target and composed under `||G^2 P G^2||<=4096/625`. The "
        "composer applies `e_next <= ||A|| e + rho`, checks ordered stage rows "
        "and SHA-256 syntax, and never emits a uniform certificate. The Y/G/component "
        "traces localize the initial tiny-RHS loss, while the normal complex RHS "
        "activates the full chain. However, internal `D_i`, `K/P`, root recurrence "
        "and final reduction are not individually instrumented. Continue with a "
        "non-overlapping vector error ledger with outward reference arithmetic, "
        "including dependency/DAG handling for shared Y calls, or separately prove "
        "a restricted dynamic-range contract plus absolute underflow terms.\n",
        encoding="utf-8",
    )
    artifact_paths = (
        "README.md", "summary.json", "subnormal_residual_domain.png",
        "full_smear_pointwise_residual.png",
    )
    artifacts = {name: _sha256(output_dir / name) for name in artifact_paths}
    (output_dir / "artifact_hashes.json").write_text(
        json.dumps({"sha256": artifacts}, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return summary


def main() -> None:
    summary = build()
    print(json.dumps({
        "output_directory": str(DEFAULT_OUT),
        "smallest_subnormal_residual_over_input_norm": summary["runtime"][
            "smallest_subnormal_residual_over_input_norm"
        ],
        "scan_range": summary["run_contract"]["amplitude_exponents_inclusive"],
        "scan_min_relative_residual": summary["runtime"]["scan_min_relative_residual"],
        "scan_max_relative_residual": summary["runtime"]["scan_max_relative_residual"],
    }, sort_keys=True))


if __name__ == "__main__":
    main()
