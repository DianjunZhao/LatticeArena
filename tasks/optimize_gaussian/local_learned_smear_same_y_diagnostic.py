"""Same-stencil degree-four Neumann / Bernstein root comparison.

The runtime probe uses the canonical periodic CPU hopping kernel on identity
links.  This gives an exact unitary-link contract and an analytically known
Fourier spectrum, while remaining a development fixture rather than a gauge
ensemble, learned-smear score, or production benchmark.
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import time
from fractions import Fraction
from math import comb
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .kernels import _divide_complex_by_real, apply_kernel
from .local_learned_smear_clenshaw import (
    _lower_sqrt_control,
    bernstein_sqrt_chebyshev_coefficients,
)
from .local_learned_smear_odd_factorization import apply_sqrt_u_bernstein_clenshaw
from .local_learned_smear_rational_sqrt import fixed_neumann_root_error_upper
from .local_learned_smear_fixed_neumann import apply_sqrt_u_fixed_neumann


ROOT = Path(__file__).resolve().parents[2]
TASK_DIR = Path(__file__).resolve().parent
DEFAULT_OUT = TASK_DIR / "local_learned_smear_same_y_20261203_v6"
DEGREE = 4
NEUMANN_STEPS = 4
GRID_INTERVALS = 1000
LATTICE_LENGTH = 12
RHS_COUNT = 2
FIELD_SEED = 20261204
WARMUPS = 2
TIMING_REPETITIONS = 7
SOURCE_PATHS = (
    "tasks/optimize_gaussian/local_learned_smear_same_y_diagnostic.py",
    "tasks/optimize_gaussian/local_learned_smear_fixed_neumann.py",
    "tasks/optimize_gaussian/local_learned_smear_rational_sqrt.py",
    "tasks/optimize_gaussian/local_learned_smear_odd_factorization.py",
    "tasks/optimize_gaussian/local_learned_smear_clenshaw.py",
    "tasks/optimize_gaussian/chebyshev_baseline.py",
    "tasks/optimize_gaussian/kernels.py",
    "tests/test_optimize_local_learned_smear_fixed_neumann.py",
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _fraction_text(value: Fraction) -> str:
    return f"{value.numerator}/{value.denominator}"


def _write_json(path: Path, value: Any) -> None:
    path.write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n",
                    encoding="utf-8")


def _neumann_power_coefficients(iterations: int) -> list[Fraction]:
    """Exact power coefficients of ``x * sum_j ((1-x)/2)^j``."""
    coefficients = [Fraction(0)] * (iterations + 1)
    for outer in range(iterations):
        for power in range(outer + 1):
            coefficients[power + 1] += Fraction(
                (-1) ** power * comb(outer, power), 2**outer,
            )
    return coefficients


def _bernstein_power_coefficients(controls: list[Fraction]) -> list[Fraction]:
    degree = len(controls) - 1
    return [
        Fraction(comb(degree, power)) * sum(
            Fraction((-1) ** (power - index) * comb(power, index)) * controls[index]
            for index in range(power + 1)
        )
        for power in range(degree + 1)
    ]


def _power_to_bernstein_controls(coefficients: list[Fraction], degree: int) -> list[Fraction]:
    return [
        sum((coefficients[power] * Fraction(comb(index, power), comb(degree, power))
             for power in range(index + 1)), Fraction(0))
        for index in range(degree + 1)
    ]


def _chebyshev_to_power_u(coefficients: tuple[Fraction, ...]) -> list[Fraction]:
    """Convert sum c_k T_k(2u-1) to exact ascending powers of u."""
    chebyshev: list[list[Fraction]] = [[Fraction(1)]]
    if len(coefficients) > 1:
        chebyshev.append([Fraction(-1), Fraction(2)])
    for _ in range(2, len(coefficients)):
        previous, previous2 = chebyshev[-1], chebyshev[-2]
        shifted = [Fraction(0)] * (len(previous) + 1)
        for index, value in enumerate(previous):
            shifted[index] -= 2 * value
            shifted[index + 1] += 4 * value
        for index, value in enumerate(previous2):
            shifted[index] -= value
        chebyshev.append(shifted)
    output = [Fraction(0)] * len(coefficients)
    for coefficient, polynomial in zip(coefficients, chebyshev):
        for index, value in enumerate(polynomial):
            output[index] += coefficient * value
    return output


def _polyval_exact(coefficients: list[Fraction], x: Fraction) -> Fraction:
    value = Fraction(0)
    for coefficient in reversed(coefficients):
        value = value * x + coefficient
    return value


def _polyval_float(coefficients: list[Fraction], x: np.ndarray | float) -> np.ndarray:
    return np.polynomial.polynomial.polyval(
        x, np.asarray([float(value) for value in coefficients], dtype=np.float64),
    )


def _certified_gap_envelope(
    name: str, coefficients: list[Fraction], degree: int, intervals: int,
) -> dict[str, Any]:
    """Bound max_t [t-p(t²)] by exact grid values and a curvature remainder."""
    controls = _power_to_bernstein_controls(coefficients, degree)
    if (any(value < 0 or value > 1 for value in controls)
            or any(right < left for left, right in zip(controls, controls[1:]))):
        raise ArithmeticError(f"{name} Bernstein controls do not certify a positive monotone contraction")
    increments = [controls[index + 1] - controls[index]
                  for index in range(degree)]
    second_differences = [
        controls[index + 2] - 2 * controls[index + 1] + controls[index]
        for index in range(degree - 1)
    ]
    first_derivative_abs_upper = degree * max(map(abs, increments), default=Fraction(0))
    second_derivative_abs_upper = degree * (degree - 1) * max(
        map(abs, second_differences), default=Fraction(0),
    )
    # F(t)=t-p(t^2), so |F''| <= 2||p'|| + 4||p''|| on [0,1].
    curvature_upper = 2 * first_derivative_abs_upper + 4 * second_derivative_abs_upper
    if curvature_upper > 28:
        raise ArithmeticError("the declared degree-four curvature bound is invalid")

    grid = [Fraction(index, intervals) for index in range(intervals + 1)]
    gap_values = [t - _polyval_exact(coefficients, t * t) for t in grid]
    max_index = max(range(len(gap_values)), key=gap_values.__getitem__)
    sampled_max = gap_values[max_index]
    # On each interval, a C² function differs from its endpoint chord by at
    # most M*h²/8.  The chord never exceeds its larger endpoint.
    interpolation_remainder = curvature_upper / (8 * intervals * intervals)
    upper = sampled_max + interpolation_remainder
    return {
        "method": name,
        "degree": degree,
        "grid_intervals": intervals,
        "grid_max_t_exact": _fraction_text(grid[max_index]),
        "grid_max_gap_exact": _fraction_text(sampled_max),
        "global_gap_lower_exact": _fraction_text(sampled_max),
        "global_gap_upper_exact": _fraction_text(upper),
        "global_gap_lower_decimal": float(sampled_max),
        "global_gap_upper_decimal": float(upper),
        "first_derivative_abs_upper_exact": _fraction_text(first_derivative_abs_upper),
        "second_derivative_abs_upper_exact": _fraction_text(second_derivative_abs_upper),
        "gap_curvature_abs_upper_exact": _fraction_text(curvature_upper),
        "proof": "exact Fraction grid plus |F''|<=M and the chord interpolation remainder M/(8N^2)",
        "bernstein_controls_exact": [_fraction_text(value) for value in controls],
    }


def _canonical_y(field: np.ndarray, links: np.ndarray,
                 coefficients: np.ndarray) -> np.ndarray:
    """Apply Y=(I+X)/2 through existing K=I+sum(T+T†) CPU stencil."""
    # apply_kernel(field, links, ones)=I+sum_i(T_i+T_i†), hence
    # Y = I/2 + sum_i(T_i+T_i†)/12 = (K+5I)/12.
    kernel = apply_kernel(field, links, coefficients)
    return _divide_complex_by_real(kernel + 5.0 * field, 12.0)


def _fourier_spectrum(length: int) -> tuple[np.ndarray, np.ndarray]:
    frequencies = np.arange(length, dtype=np.float64)
    cosines = np.cos(2.0 * np.pi * frequencies / length)
    cz, cy, cx = np.meshgrid(cosines, cosines, cosines, indexing="ij")
    y_values = 0.5 + (cz + cy + cx) / 6.0
    u_values = 4.0 * y_values * (1.0 - y_values)
    if np.any(y_values < 0.0) or np.any(y_values > 1.0):
        raise ArithmeticError("identity-link Fourier Y spectrum escaped [0,1]")
    if np.any(u_values < -1e-15) or np.any(u_values > 1.0 + 1e-15):
        raise ArithmeticError("identity-link Fourier U spectrum escaped [0,1]")
    return y_values, np.clip(u_values, 0.0, 1.0)


def _fft_polynomial_target(field: np.ndarray, scalar_values: np.ndarray) -> np.ndarray:
    transformed = np.fft.fftn(field, axes=(0, 1, 2))
    target = scalar_values[..., None, None] * transformed
    return np.fft.ifftn(target, axes=(0, 1, 2))


def _run_arm(name: str, apply, field: np.ndarray, links: np.ndarray,
             coefficients: np.ndarray, scalar_polynomial: list[Fraction]) -> dict[str, Any]:
    action_count = 0
    flat_field = field.reshape(-1, field.shape[-1])

    def counted_y(value: np.ndarray) -> np.ndarray:
        nonlocal action_count
        action_count += 1
        lattice_value = value.reshape(*field.shape[:-1], value.shape[-1])
        return _canonical_y(lattice_value, links, coefficients).reshape(value.shape)

    output = apply(counted_y, flat_field)
    actions_one_application = action_count
    if actions_one_application != 2 * DEGREE:
        raise ArithmeticError(f"{name} used {actions_one_application} Y actions, expected 8")

    y_values, u_values = _fourier_spectrum(field.shape[0])
    del y_values
    scalar_values = _polyval_float(scalar_polynomial, u_values)
    reference = _fft_polynomial_target(field, scalar_values)
    error = output.reshape(field.shape) - reference
    absolute_error = float(np.linalg.norm(error.ravel()))
    relative_error = absolute_error / max(float(np.linalg.norm(reference.ravel())), 1e-300)

    timing_samples = []
    for _ in range(WARMUPS):
        apply(counted_y, flat_field)
    for _ in range(TIMING_REPETITIONS):
        start = time.perf_counter()
        apply(counted_y, flat_field)
        timing_samples.append(time.perf_counter() - start)
    expected_total_calls = 2 * DEGREE * (1 + WARMUPS + TIMING_REPETITIONS)
    if action_count != expected_total_calls:
        raise ArithmeticError(f"{name} action counter has {action_count}, expected {expected_total_calls}")

    return {
        "name": name,
        "rhs_count": int(field.shape[-1]),
        "dtype": str(field.dtype),
        "device": "CPU NumPy",
        "Y_actions_per_root_application_for_batch": actions_one_application,
        "timing_warmups": WARMUPS,
        "timing_repetitions": TIMING_REPETITIONS,
        "median_apply_walltime_seconds": float(np.median(timing_samples)),
        "all_apply_walltimes_seconds": timing_samples,
        "single_batch_fft_reference_residual_norm": absolute_error,
        "single_batch_fft_reference_relative_residual": relative_error,
        "arithmetic_status": "MEASURED_SINGLE_BATCH_ONLY; no uniform floating-point operator receipt",
    }


def _write_plot(path: Path, neumann_coefficients: list[Fraction],
                bernstein_coefficients: list[Fraction],
                gap_certificates: list[dict[str, Any]],
                finite_gaps: dict[str, dict[str, float]],
                arms: list[dict[str, Any]]) -> None:
    u_grid = np.linspace(0.0, 1.0, 2001)
    t_grid = np.sqrt(u_grid)
    neumann_gap = t_grid - _polyval_float(neumann_coefficients, u_grid)
    bernstein_gap = t_grid - _polyval_float(bernstein_coefficients, u_grid)
    fig, axes = plt.subplots(1, 2, figsize=(12.3, 4.8), constrained_layout=True)
    axes[0].plot(u_grid, neumann_gap, label="fixed Neumann m=4", color="#c55a4a")
    axes[0].plot(u_grid, bernstein_gap, label="Bernstein/Clenshaw d=4", color="#3a7d68")
    colors = {"fixed Neumann m=4": "#c55a4a", "Bernstein/Clenshaw d=4": "#3a7d68"}
    for cert in gap_certificates:
        name = cert["method"]
        axes[0].axhspan(cert["global_gap_lower_decimal"],
                        cert["global_gap_upper_decimal"],
                        color=colors[name], alpha=0.12)
        t0 = float(Fraction(cert["grid_max_t_exact"]))
        axes[0].axvline(t0 * t0, color=colors[name], linestyle=":", alpha=0.55)
    axes[0].set_xlabel("u in [0,1]")
    axes[0].set_ylabel("sqrt(u) − p(u)")
    axes[0].set_title("Exact rational global gap envelopes")
    axes[0].grid(alpha=0.25)
    axes[0].legend(frameon=False, fontsize=8)

    labels = [arm["name"] for arm in arms]
    x = np.arange(len(labels))
    finite_values = [finite_gaps[label]["max_gap"] for label in labels]
    upper_values = [next(item["global_gap_upper_decimal"] for item in gap_certificates
                         if item["method"] == label) for label in labels]
    width = 0.34
    axes[1].bar(x - width / 2, finite_values, width,
                label=f"finite L={LATTICE_LENGTH} Fourier spectrum", color="#5576a1")
    axes[1].bar(x + width / 2, upper_values, width,
                label="certified continuous upper", color="#d1a24b")
    top = max(max(finite_values), max(upper_values))
    axes[1].set_ylim(0.0, top * 1.48)
    for index, arm in enumerate(arms):
        axes[1].text(index, top * 1.08,
                     f"finite {finite_values[index]:.6f}\nupper {upper_values[index]:.6f}\n"
                     f"8 Y; {arm['median_apply_walltime_seconds']*1e3:.2f} ms/batch",
                     ha="center", va="bottom", fontsize=8)
    axes[1].set_xticks(x, labels, rotation=8)
    axes[1].set_ylabel("root approximation error")
    axes[1].set_title("Same periodic stencil, batch and action budget")
    axes[1].grid(axis="y", alpha=0.25)
    axes[1].legend(frameon=False, fontsize=8)
    fig.suptitle("D11 root-only CPU comparison (identity-link development fixture)")
    fig.savefig(path, dpi=180)
    plt.close(fig)


def build(output_dir: Path = DEFAULT_OUT) -> dict[str, Any]:
    output_dir = output_dir.resolve()
    if output_dir.exists():
        raise FileExistsError(f"refusing to overwrite report directory: {output_dir}")

    neumann_coefficients = _neumann_power_coefficients(NEUMANN_STEPS)
    bernstein_controls = [
        _lower_sqrt_control(index, DEGREE) for index in range(DEGREE + 1)
    ]
    bernstein_coefficients = _bernstein_power_coefficients(bernstein_controls)
    neumann_controls = _power_to_bernstein_controls(neumann_coefficients, DEGREE)
    # Bind the scalar target to the same exact coefficient constructor used by
    # the production-facing Clenshaw routine.
    exact_chebyshev = bernstein_sqrt_chebyshev_coefficients(DEGREE)
    if len(exact_chebyshev) != DEGREE + 1:
        raise ArithmeticError("Bernstein Clenshaw coefficient degree changed")
    if _chebyshev_to_power_u(exact_chebyshev) != bernstein_coefficients:
        raise ArithmeticError("Bernstein control polynomial differs from Clenshaw coefficients")
    if neumann_controls != [Fraction(0), Fraction(15, 32), Fraction(17, 24),
                            Fraction(7, 8), Fraction(1)]:
        raise ArithmeticError("degree-four Neumann polynomial/control conversion changed")

    gap_certificates = [
        _certified_gap_envelope("fixed Neumann m=4", neumann_coefficients,
                                DEGREE, GRID_INTERVALS),
        _certified_gap_envelope("Bernstein/Clenshaw d=4", bernstein_coefficients,
                                DEGREE, GRID_INTERVALS),
    ]
    neumann_cert, bernstein_cert = gap_certificates
    strict_ordering = (
        Fraction(bernstein_cert["global_gap_upper_exact"])
        < Fraction(neumann_cert["global_gap_lower_exact"])
    )
    if not strict_ordering:
        raise ArithmeticError("degree-four global root-gap ordering is not separated")

    shared_setup_start = time.perf_counter()
    shape = (LATTICE_LENGTH,) * 3
    identity = np.eye(3, dtype=np.complex128)
    links = np.broadcast_to(identity, (3, *shape, 3, 3)).copy()
    coefficients = np.ones((3, *shape), dtype=np.float64)
    rng = np.random.default_rng(FIELD_SEED)
    field = (rng.standard_normal(size=(*shape, 3, RHS_COUNT))
             + 1j * rng.standard_normal(size=(*shape, 3, RHS_COUNT))).astype(np.complex128)
    shared_setup_seconds = time.perf_counter() - shared_setup_start

    y_values, u_values = _fourier_spectrum(LATTICE_LENGTH)
    u_grid = np.linspace(0.0, 1.0, GRID_INTERVALS + 1)
    finite_gaps: dict[str, dict[str, float]] = {}
    for label, polynomial in (("fixed Neumann m=4", neumann_coefficients),
                              ("Bernstein/Clenshaw d=4", bernstein_coefficients)):
        gap = np.sqrt(u_values) - _polyval_float(polynomial, u_values)
        flat_index = int(np.argmax(gap))
        finite_gaps[label] = {
            "max_gap": float(gap.flat[flat_index]),
            "u_at_max": float(u_values.flat[flat_index]),
            "y_at_max": float(y_values.flat[flat_index]),
            "eigenmode_flat_index": flat_index,
        }

    # Check the matrix-free CPU stencil against its closed-form free Fourier
    # symbol and a bilinear Hermiticity identity before timing either arm.
    y_field = _canonical_y(field, links, coefficients)
    field_fft = np.fft.fftn(field, axes=(0, 1, 2))
    y_fft = np.fft.fftn(y_field, axes=(0, 1, 2))
    symbol_residual = float(np.linalg.norm(
        (y_fft - y_values[..., None, None] * field_fft).ravel()
    ) / max(float(np.linalg.norm(y_fft.ravel())), 1e-300))
    rng_check = np.random.default_rng(FIELD_SEED + 1)
    left = (rng_check.normal(size=field.shape) + 1j * rng_check.normal(size=field.shape))
    right = (rng_check.normal(size=field.shape) + 1j * rng_check.normal(size=field.shape))
    left_y = _canonical_y(left, links, coefficients)
    right_y = _canonical_y(right, links, coefficients)
    hermiticity_residual = float(abs(np.vdot(left, right_y) - np.vdot(left_y, right))
                                 / (np.linalg.norm(left.ravel()) * np.linalg.norm(right.ravel())))

    bernstein_setup_start = time.perf_counter()
    bernstein_sqrt_chebyshev_coefficients.cache_clear()
    setup_coefficients = bernstein_sqrt_chebyshev_coefficients(DEGREE)
    bernstein_setup_seconds = time.perf_counter() - bernstein_setup_start
    if setup_coefficients != exact_chebyshev:
        raise ArithmeticError("cold Bernstein coefficient setup differs from pinned exact coefficients")

    arms = [
        _run_arm("fixed Neumann m=4",
                 lambda apply_y, value: apply_sqrt_u_fixed_neumann(
                     apply_y, value, iterations=NEUMANN_STEPS,
                 ), field, links, coefficients, neumann_coefficients),
        _run_arm("Bernstein/Clenshaw d=4",
                 lambda apply_y, value: apply_sqrt_u_bernstein_clenshaw(
                     apply_y, value, degree=DEGREE,
                 ), field, links, coefficients, bernstein_coefficients),
    ]

    output_dir.mkdir(parents=True)
    scalar_csv = output_dir / "scalar_gap.csv"
    with scalar_csv.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["u", "fixed_neumann_gap", "bernstein_gap"])
        for u in u_grid:
            t = math.sqrt(float(u))
            writer.writerow([f"{u:.17g}",
                             f"{t - float(_polyval_float(neumann_coefficients, float(u))):.17g}",
                             f"{t - float(_polyval_float(bernstein_coefficients, float(u))):.17g}"])

    finite_rows = output_dir / "finite_fourier_spectrum.csv"
    with finite_rows.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["mode_z", "mode_y", "mode_x", "y_eigenvalue", "u_eigenvalue",
                         "neumann_gap", "bernstein_gap"])
        modes = np.indices((LATTICE_LENGTH,) * 3).reshape(3, -1).T
        for mode, y_value, u_value in zip(modes, y_values.ravel(), u_values.ravel()):
            root = math.sqrt(float(u_value))
            writer.writerow([*map(int, mode), f"{float(y_value):.17g}",
                             f"{float(u_value):.17g}",
                             f"{root - float(_polyval_float(neumann_coefficients, float(u_value))):.17g}",
                             f"{root - float(_polyval_float(bernstein_coefficients, float(u_value))):.17g}"])

    _write_plot(output_dir / "same_y_root_comparison.png", neumann_coefficients,
                bernstein_coefficients, gap_certificates, finite_gaps, arms)
    summary = {
        "schema": "d11-same-canonical-y-root-comparison-v1",
        "status": "CPU_IDENTITY_LINK_STENCIL_DIAGNOSTIC_ONLY",
        "production_status": "NOT_READY/UNCERTIFIED",
        "physical_score": None,
        "evidence_class": "matrix-free periodic CPU hopping stencil with exact identity links; not production gauge data",
        "operator_contract": {
            "K": "I + sum_i(T_i + T_i^dagger) via tasks.optimize_gaussian.kernels.apply_kernel with unit coefficients",
            "Y": "(K + 5 I)/12 = I/2 + sum_i(T_i + T_i^dagger)/12",
            "identity_link_fourier_Y": "1/2 + (cos(k_z)+cos(k_y)+cos(k_x))/6",
            "identity_link_spectrum": "Y in [0,1] exactly for a periodic even lattice; U=4Y(I-Y) in [0,1]",
            "shape_zyx_color_rhs": list(field.shape),
            "link_shape_direction_zyx_color_color": list(links.shape),
            "link_dtype": str(links.dtype),
            "link_unitarity": "exact identity matrices; no approximate-gauge expansion",
            "hermiticity_bilinear_residual_observed": hermiticity_residual,
            "fourier_symbol_relative_residual_observed": symbol_residual,
        },
        "comparison": {
            "fixed_neumann": {
                "iterations": NEUMANN_STEPS,
                "exact_polynomial": "(15 U - 11 U^2 + 5 U^3 - U^4)/8",
                "bernstein_controls_exact": [_fraction_text(value) for value in neumann_controls],
                "continuous_scalar_gap_certificate": neumann_cert,
                "finite_lattice_spectral_gap_estimate": finite_gaps["fixed Neumann m=4"],
            },
            "bernstein_clenshaw": {
                "degree": DEGREE,
                "bernstein_controls_exact": [_fraction_text(value) for value in bernstein_controls],
                "continuous_scalar_gap_certificate": bernstein_cert,
                "finite_lattice_spectral_gap_estimate": finite_gaps["Bernstein/Clenshaw d=4"],
            },
            "same_Y_action_budget_per_root_and_RHS": 2 * DEGREE,
            "strict_continuous_error_ordering": "Bernstein degree-4 upper < Neumann degree-4 lower" if strict_ordering else "UNRESOLVED",
            "runtime_scope": "root-only; no D_i, P accumulation, Gaussian outer sandwich, solver objective or SLSQP comparison",
        },
        "runtime": {
            "shared_setup_walltime_seconds": shared_setup_seconds,
            "bernstein_cold_coefficient_setup_walltime_seconds": bernstein_setup_seconds,
            "fixed_neumann_setup_walltime_seconds": 0.0,
            "arms": arms,
            "timings_are": "local NumPy CPU medians with two warmups and seven repeats; diagnostic only, not a hardware performance claim",
        },
        "planned_valid_failed_abstained": {"planned": 2, "valid": 2, "failed": 0, "abstained": 0},
        "limits": [
            "Identity links validate the canonical stencil and U domain but do not represent the public Q0 archive or production SU(3) gauge ensemble.",
            "FFT residuals are measured for two deterministic RHS; they are not uniform operator-norm rounding receipts.",
            "The scalar exact-rational enclosure proves the degree-four continuous approximation ordering only; it does not prove full learned-smear ordering for noncommuting D_i.",
            "No GPU, MPI, SLSQP, learned-W training, bounded block-risk, sealed input, or physical score was run.",
        ],
        "source_sha256": {relative: _sha256(ROOT / relative) for relative in SOURCE_PATHS},
    }
    _write_json(output_dir / "summary.json", summary)
    readme = f"""# D11 degree-four root comparison on one canonical matrix-free Y

**Result:** under identical degree-4 root work (8 Y calls per RHS), the exact Bernstein lower polynomial has a strictly smaller continuous scalar gap than the fixed Neumann polynomial. This is a root-approximation result, not a learned-smear or physical-risk winner.

The CPU operator is the existing periodic stencil `tasks/optimize_gaussian/kernels.py::apply_kernel` with three identity-link directions and unit directional coefficients. Its output is `K=I+Σ(Tᵢ+Tᵢ†)`, and the tested operator is `Y=(K+5I)/12 = I/2+Σ(Tᵢ+Tᵢ†)/12`. For periodic identity links, the exact Fourier symbol is `Y(k)=1/2+[cos(k_z)+cos(k_y)+cos(k_x)]/6`; hence `spec(Y)⊂[0,1]` and `U=4Y(I−Y)∈[0,1]`. A 12³ volume includes a mode near the continuous worst-gap region. The RHS shape is `{field.shape}` (`complex128`, batch {RHS_COUNT}).

The fixed Neumann polynomial is `Q₄(U)=UΣⱼ₌₀³[(I−U)/2]ʲ=(15U−11U²+5U³−U⁴)/8`. The competing Bernstein polynomial uses the repository's exact rational downward-rounded controls. Both are applied through the same `apply_y`; each root action uses exactly 8 Y applications. CPU walltimes and two-RHS FFT residuals are in `summary.json`; walltimes are a local microbenchmark only.

## Strict continuous-domain scalar comparison

For each exact rational polynomial `p`, this report evaluates `F(t)=t−p(t²)` on an exact `Fraction` grid with {GRID_INTERVALS} intervals. Bernstein controls also give exact bounds on `||p′||` and `||p″||`, and thus `|F″|≤28`; the chord interpolation remainder bounds the global maximum by `max_grid(F)+28/(8N²)`. Exact lower and upper endpoints are in `summary.json`. They are separated: Bernstein upper `{bernstein_cert['global_gap_upper_decimal']:.12g}` < Neumann lower `{neumann_cert['global_gap_lower_decimal']:.12g}`. The chart plots the continuous gap functions and certified global-max enclosures.

![Same-stencil degree-four root comparison](same_y_root_comparison.png)

Text flow: `exact identity links -> canonical apply_kernel -> common Y callback -> Q4 Neumann and degree-4 Bernstein/Clenshaw with 8 Y calls each -> exact scalar global-gap enclosures + finite-volume Fourier spectrum -> two-RHS FFT residual and CPU timing -> stop before full-smear / physical inference`.

The gap enclosure only ranks the exact root polynomials. It does not imply `p(U) K p(U) ⪯ sqrt(U) K sqrt(U)` when local controls do not commute with Y; the appropriate error statement is a norm bound such as `||p K p − S K S||≤2||p−S||` under `0≤K≤I`. The FFT residual is measured for this batch and is not an all-RHS floating-point operator bound. Runtime positivity, the local `D_i` sandwich, accumulated `P`, the outer `G²`, GPU timing, trained-W/SLSQP comparison, and bounded block-risk remain open. Keep Optimize `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed inputs closed.
"""
    (output_dir / "README.md").write_text(readme, encoding="utf-8")
    generated = ["README.md", "summary.json", "scalar_gap.csv",
                 "finite_fourier_spectrum.csv", "same_y_root_comparison.png"]
    artifact_hashes = {name: _sha256(output_dir / name) for name in generated}
    _write_json(output_dir / "artifact_hashes.json", artifact_hashes)
    return summary


if __name__ == "__main__":
    result = build()
    print(json.dumps({
        "output": str(DEFAULT_OUT),
        "status": result["status"],
        "arms": result["runtime"]["arms"],
        "global_gap_bounds": {
            "neumann": result["comparison"]["fixed_neumann"]["continuous_scalar_gap_certificate"],
            "bernstein": result["comparison"]["bernstein_clenshaw"]["continuous_scalar_gap_certificate"],
        },
    }, indent=2, sort_keys=True))
