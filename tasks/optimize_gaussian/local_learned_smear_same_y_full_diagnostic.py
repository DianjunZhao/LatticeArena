"""Noncommuting local-control/full-sandwich comparison on canonical CPU Y.

This is a deterministic identity-link development fixture.  It separates the
exact rational polynomial target from the binary64 matrix-free execution and
the ideal square-root smear; none is a production physical score.
"""
from __future__ import annotations

import hashlib
import json
import time
from fractions import Fraction
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .kernels import _divide_complex_by_real, apply_kernel
from .local_learned_smear_clenshaw import (
    _lower_sqrt_control,
    bernstein_sqrt_clenshaw_parameters,
    bernstein_sqrt_chebyshev_coefficients,
)
from .local_learned_smear_fixed_neumann import (
    apply_local_fixed_neumann_smear_factorized,
)
from .local_learned_smear_odd_factorization import (
    apply_local_bernstein_smear_factorized_clenshaw,
)
from .local_learned_smear_same_y_diagnostic import (
    _bernstein_power_coefficients,
    _chebyshev_to_power_u,
    _neumann_power_coefficients,
)
from .local_learned_smear_rational_sqrt import fixed_neumann_root_error_upper


ROOT = Path(__file__).resolve().parents[2]
TASK_DIR = Path(__file__).resolve().parent
DEFAULT_OUT = TASK_DIR / "local_learned_smear_same_y_full_20261203_v7"
LENGTH = 4
NCOLOR = 3
DEGREE = 4
NEUMANN_STEPS = 4
RHS_COUNT = 2
SEED = 20261205
WARMUPS = 2
REPEATS = 7
SOURCE_PATHS = (
    "tasks/optimize_gaussian/local_learned_smear_same_y_full_diagnostic.py",
    "tasks/optimize_gaussian/local_learned_smear_same_y_diagnostic.py",
    "tasks/optimize_gaussian/local_learned_smear_fixed_neumann.py",
    "tasks/optimize_gaussian/local_learned_smear_odd_factorization.py",
    "tasks/optimize_gaussian/local_learned_smear_clenshaw.py",
    "tasks/optimize_gaussian/kernels.py",
    "tests/test_optimize_local_learned_smear_fixed_neumann.py",
)
Sparse = list[dict[int, Fraction]]


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _write_json(path: Path, value: Any) -> None:
    path.write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n",
                    encoding="utf-8")


def _identity_sparse(n: int) -> Sparse:
    return [{index: Fraction(1)} for index in range(n)]


def _sparse_add(left: Sparse, right: Sparse, a: Fraction = Fraction(1),
                b: Fraction = Fraction(1)) -> Sparse:
    result: Sparse = []
    for left_row, right_row in zip(left, right):
        row: dict[int, Fraction] = {}
        for index, value in left_row.items():
            row[index] = row.get(index, Fraction(0)) + a * value
        for index, value in right_row.items():
            row[index] = row.get(index, Fraction(0)) + b * value
        result.append({index: value for index, value in row.items() if value})
    return result


def _sparse_scale(matrix: Sparse, factor: Fraction) -> Sparse:
    return [{index: factor * value for index, value in row.items() if factor * value}
            for row in matrix]


def _sparse_matmul(left: Sparse, right: Sparse) -> Sparse:
    result: Sparse = []
    for left_row in left:
        row: dict[int, Fraction] = {}
        for middle, left_value in left_row.items():
            for column, right_value in right[middle].items():
                row[column] = row.get(column, Fraction(0)) + left_value * right_value
        result.append({index: value for index, value in row.items() if value})
    return result


def _sparse_right_diag(matrix: Sparse, diagonal: list[Fraction]) -> Sparse:
    return [{column: value * diagonal[column] for column, value in entries.items()
             if value * diagonal[column]}
            for entries in matrix]


def _sparse_diagonal(diagonal: list[Fraction]) -> Sparse:
    return [{index: value} for index, value in enumerate(diagonal) if value]


def _sparse_poly(matrix: Sparse, coefficients: list[Fraction]) -> Sparse:
    result = _sparse_scale(_identity_sparse(len(matrix)), coefficients[0])
    power = _identity_sparse(len(matrix))
    for coefficient in coefficients[1:]:
        power = _sparse_matmul(power, matrix)
        result = _sparse_add(result, power, b=coefficient)
    return result


def _sparse_to_dense(matrix: Sparse) -> np.ndarray:
    dense = np.zeros((len(matrix), len(matrix)), dtype=np.float64)
    for row, entries in enumerate(matrix):
        for column, value in entries.items():
            dense[row, column] = float(value)
    return dense


def _exact_identity_y(length: int, ncolor: int) -> Sparse:
    volume = length**3
    dimension = volume * ncolor
    rows: Sparse = [dict() for _ in range(dimension)]

    def site_index(z: int, y: int, x: int) -> int:
        return (z * length + y) * length + x

    for z in range(length):
        for y in range(length):
            for x in range(length):
                site = (z, y, x)
                site_id = site_index(*site)
                for color in range(ncolor):
                    row = site_id * ncolor + color
                    rows[row][row] = Fraction(1, 2)
                    for direction in range(3):
                        axis = 2 - direction
                        for step in (-1, 1):
                            neighbour = list(site)
                            neighbour[axis] = (neighbour[axis] + step) % length
                            column = site_index(*neighbour) * ncolor + color
                            rows[row][column] = rows[row].get(column, Fraction(0)) + Fraction(1, 12)
    return rows


def _exact_polynomial_smear(y: Sparse, controls: np.ndarray,
                            root_coefficients: list[Fraction]) -> Sparse:
    n = len(y)
    identity = _identity_sparse(n)
    one_minus_y = _sparse_add(identity, y, b=Fraction(-1))
    y2 = _sparse_matmul(y, y)
    a = _sparse_matmul(y, one_minus_y)
    u = _sparse_scale(a, Fraction(4))
    root = _sparse_poly(u, root_coefficients)
    d = []
    for index in range(5):
        raw = [Fraction(str(value)) for value in np.repeat(controls[index].reshape(-1), NCOLOR)]
        d.append(raw)
    d0, d1, d2, d3, d4 = d
    k = _sparse_add(
        _sparse_matmul(_sparse_right_diag(one_minus_y, d1), one_minus_y),
        _sparse_matmul(_sparse_right_diag(y, d3), y),
    )
    # R0 D0 R0 + Q K Q + 6 A D2 A + Y^2 D4 Y^2; the R2 factors' sqrt(6)
    # cancel exactly in the two-sided product.
    r0_d0 = _sparse_matmul(
        _sparse_right_diag(_sparse_matmul(one_minus_y, one_minus_y), d0),
        _sparse_matmul(one_minus_y, one_minus_y),
    )
    odd = _sparse_matmul(_sparse_matmul(root, k), root)
    r2 = _sparse_scale(
        _sparse_matmul(_sparse_right_diag(a, d2), a), Fraction(6),
    )
    r4 = _sparse_matmul(_sparse_right_diag(y2, d4), y2)
    return _sparse_add(_sparse_add(_sparse_add(r0_d0, odd), r2), r4)


def _exact_g2(y: Sparse) -> Sparse:
    identity = _identity_sparse(len(y))
    # G=I+0.1*Σ(T+T†)=0.4I+1.2Y = 2/5 I + 6/5 Y.
    g = _sparse_add(_sparse_scale(identity, Fraction(2, 5)),
                    _sparse_scale(y, Fraction(6, 5)))
    return _sparse_matmul(g, g)


def _matrix_free_y(value: np.ndarray, links: np.ndarray,
                   coefficients: np.ndarray, shape: tuple[int, int, int]) -> np.ndarray:
    lattice = value.reshape(*shape, NCOLOR, value.shape[-1])
    kernel = apply_kernel(lattice, links, coefficients)
    return _divide_complex_by_real(
        kernel + 5.0 * lattice, 12.0,
    ).reshape(value.shape)


def _method(kind: str, apply_y, value: np.ndarray, controls: np.ndarray) -> np.ndarray:
    if kind == "fixed_neumann":
        return apply_local_fixed_neumann_smear_factorized(
            apply_y, value, controls, iterations=NEUMANN_STEPS, ncolor=NCOLOR,
        )
    return apply_local_bernstein_smear_factorized_clenshaw(
        apply_y, value, controls, degree=DEGREE, ncolor=NCOLOR,
    )


def _run_matrix_free(kind: str, input_matrix: np.ndarray, links: np.ndarray,
                     coefficients: np.ndarray, shape: tuple[int, int, int],
                     controls: np.ndarray, *, full: bool) -> tuple[np.ndarray, int]:
    count = 0

    def counted_y(value: np.ndarray) -> np.ndarray:
        nonlocal count
        count += 1
        return _matrix_free_y(value, links, coefficients, shape)

    if not full:
        output = _method(kind, counted_y, input_matrix, controls)
        return output, count

    def apply_g(value: np.ndarray) -> np.ndarray:
        return 0.4 * value + 1.2 * counted_y(value)

    def apply_g2(value: np.ndarray) -> np.ndarray:
        return apply_g(apply_g(value))

    output = apply_g2(_method(kind, counted_y, apply_g2(input_matrix), controls))
    return output, count


def _operator_properties(matrix: np.ndarray) -> dict[str, float]:
    hermitian = 0.5 * (matrix + matrix.conj().T)
    eigenvalues = np.linalg.eigvalsh(hermitian)
    return {
        "hermiticity_residual_2norm": float(np.linalg.norm(matrix - matrix.conj().T, ord=2)),
        "minimum_eigenvalue_symmetric_part": float(eigenvalues[0]),
        "maximum_eigenvalue_symmetric_part": float(eigenvalues[-1]),
    }


def _plot(path: Path, rows: list[dict[str, Any]]) -> None:
    group_x = np.arange(2)
    width = 0.32
    colors = ["#c55a4a", "#3a7d68"]
    labels = [row["method"] for row in rows]
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.8))
    fig.subplots_adjust(left=0.08, right=0.98, top=0.83, bottom=0.20, wspace=0.28)

    for offset, (row, label, color) in enumerate(zip(rows, labels, colors)):
        values = [row["P_exact_polynomial_vs_ideal_bias_2norm"],
                  row["G2PG2_exact_polynomial_vs_ideal_bias_2norm"]]
        bars = axes[0].bar(group_x + (offset - 0.5) * width, values, width,
                           label=label, color=color)
        for bar, value in zip(bars, values):
            axes[0].text(bar.get_x() + bar.get_width() / 2, value * 1.025,
                         f"{value:.3g}", ha="center", va="bottom", fontsize=8)
    axes[0].set_xticks(group_x, ["P", "G²PG²"])
    axes[0].set_ylabel("spectral 2-norm error")
    axes[0].set_title("Exact rational polynomial vs ideal-root reference", fontsize=10)
    axes[0].grid(axis="y", alpha=0.25)
    axes[0].legend(frameon=False, fontsize=8)

    runtime_keys = [
        ("P_runtime_matrix_shadow_vs_exact_fraction_2norm", "P"),
        ("G2PG2_runtime_matrix_shadow_vs_exact_fraction_2norm", "G²PG²"),
    ]
    markers = ["o", "s"]
    all_logs = []
    for offset, row in enumerate(rows):
        values = [row[key] for key, _ in runtime_keys]
        logs = np.log10(values)
        all_logs.extend(logs.tolist())
        axes[1].plot(group_x, logs, marker=markers[offset], color=colors[offset],
                     linewidth=1.3, label=row["method"])
        for x_value, y_value, value in zip(group_x, logs, values):
            axes[1].annotate(f"{value:.2e}", (x_value, y_value),
                             xytext=(0, -17 if offset == 0 else 11),
                             textcoords="offset points", ha="center",
                             va="top" if offset == 0 else "bottom",
                             fontsize=8, color=colors[offset])
    axes[1].set_ylim(min(all_logs) - 0.22, max(all_logs) + 0.30)
    axes[1].set_xticks(group_x, ["P", "G²PG²"])
    axes[1].set_ylabel("log₁₀ spectral 2-norm residual")
    axes[1].set_title("Matrix-free binary64 basis shadow vs exact Fraction target", fontsize=10)
    axes[1].grid(alpha=0.25)
    axes[1].legend(frameon=False, fontsize=8)
    timing = "   ".join(
        f"{row['method'].split()[0]} full action: {row['median_G2PG2_apply_walltime_seconds']*1e3:.2f} ms / 2 RHS"
        for row in rows
    )
    fig.suptitle("Noncommuting dyadic controls; identity-link canonical stencil", fontsize=13)
    fig.text(0.5, 0.055, f"Action budget: P=32 Y calls; G²PG²=36 Y calls. {timing}",
             ha="center", fontsize=8.5)
    fig.savefig(path, dpi=180)
    plt.close(fig)


def build(output_dir: Path = DEFAULT_OUT) -> dict[str, Any]:
    output_dir = output_dir.resolve()
    if output_dir.exists():
        raise FileExistsError(f"refusing to overwrite full-smear report: {output_dir}")
    shape = (LENGTH, LENGTH, LENGTH)
    dimension = LENGTH**3 * NCOLOR
    identity = np.eye(NCOLOR, dtype=np.complex128)
    links = np.broadcast_to(identity, (3, *shape, NCOLOR, NCOLOR)).copy()
    coefficients = np.ones((3, *shape), dtype=np.float64)
    rng = np.random.default_rng(SEED)
    controls = rng.integers(0, 5, size=(5, *shape)).astype(np.float64) / 4.0
    controls[4] = 1.0
    rhs = (rng.standard_normal(size=(dimension, RHS_COUNT))
           + 1j * rng.standard_normal(size=(dimension, RHS_COUNT)))

    exact_y_rows = _exact_identity_y(LENGTH, NCOLOR)
    exact_y = _sparse_to_dense(exact_y_rows)
    stencil_y = _matrix_free_y(np.eye(dimension, dtype=np.complex128), links,
                               coefficients, shape)
    y_matrix_free = stencil_y
    y_dense_residual = float(np.linalg.norm(y_matrix_free - exact_y, ord=2))
    if y_dense_residual > 2e-14:
        raise ArithmeticError("canonical CPU Y does not match exact Fraction periodic stencil")
    if np.linalg.norm(exact_y - exact_y.T, ord=2) != 0.0:
        raise ArithmeticError("exact identity-link Y stencil is not symmetric")
    if np.linalg.eigvalsh(exact_y)[0] < -1e-14 or np.linalg.eigvalsh(exact_y)[-1] > 1 + 1e-14:
        raise ArithmeticError("identity-link Y spectrum escaped [0,1]")

    d1_float = np.diag(np.repeat(controls[1].reshape(-1), NCOLOR))
    commutator_norm = float(np.linalg.norm(exact_y @ d1_float - d1_float @ exact_y, ord=2))
    if commutator_norm <= 1e-6:
        raise ArithmeticError("the nonconstant D1 fixture accidentally commutes with Y")

    # Exact polynomial targets and the exact rational Gaussian outer operator.
    neumann_coefficients = _neumann_power_coefficients(NEUMANN_STEPS)
    bernstein_controls = [_lower_sqrt_control(index, DEGREE)
                          for index in range(DEGREE + 1)]
    bernstein_coefficients = _bernstein_power_coefficients(bernstein_controls)
    exact_chebyshev = bernstein_sqrt_chebyshev_coefficients(DEGREE)
    if (len(exact_chebyshev) != DEGREE + 1
            or _chebyshev_to_power_u(exact_chebyshev) != bernstein_coefficients):
        raise ArithmeticError("degree-four Bernstein Clenshaw coefficients changed")
    g2_rows = _exact_g2(exact_y_rows)
    g2 = _sparse_to_dense(g2_rows)
    identity_dense = np.eye(dimension, dtype=np.float64)
    y_eigenvalues, y_eigenvectors = np.linalg.eigh(exact_y)
    u_eigenvalues_unclipped = 4.0 * y_eigenvalues * (1.0 - y_eigenvalues)
    # The exact identity-link Fourier spectrum is in [0,1].  Eigh may return
    # endpoint values a few ulps outside that interval, so clipping here is a
    # numerical realization of the analytically known support, not evidence
    # that the floating eigensolver itself certified the endpoints.
    u_eigenvalues = np.clip(u_eigenvalues_unclipped, 0.0, 1.0)
    root = (y_eigenvectors * np.sqrt(u_eigenvalues)) @ y_eigenvectors.T

    direct = [np.diag(np.repeat(controls[index].reshape(-1), NCOLOR))
              for index in range(5)]
    one_minus_y = identity_dense - exact_y
    a = exact_y @ one_minus_y
    y2 = exact_y @ exact_y
    r0 = one_minus_y @ one_minus_y
    r2 = np.sqrt(6.0) * a
    k = one_minus_y @ direct[1] @ one_minus_y + exact_y @ direct[3] @ exact_y
    ideal_p = (r0 @ direct[0] @ r0 + root @ k @ root
               + r2 @ direct[2] @ r2 + y2 @ direct[4] @ y2)
    ideal_full = g2 @ ideal_p @ g2

    # Repeat the exact rational sparse construction for each root polynomial.
    exact_targets = {
        "fixed_neumann": _exact_polynomial_smear(exact_y_rows, controls,
                                                 neumann_coefficients),
        "bernstein_clenshaw": _exact_polynomial_smear(exact_y_rows, controls,
                                                      bernstein_coefficients),
    }
    rows = []
    for kind, label in (("fixed_neumann", "fixed Neumann m=4"),
                        ("bernstein_clenshaw", "Bernstein/Clenshaw d=4")):
        p_exact = _sparse_to_dense(exact_targets[kind])
        p_exact_full_rows = _sparse_matmul(
            _sparse_matmul(g2_rows, exact_targets[kind]), g2_rows,
        )
        p_exact_full = _sparse_to_dense(p_exact_full_rows)

        p_shadow, p_calls = _run_matrix_free(
            kind, np.eye(dimension, dtype=np.complex128), links, coefficients,
            shape, controls, full=False,
        )
        full_shadow, full_calls = _run_matrix_free(
            kind, np.eye(dimension, dtype=np.complex128), links, coefficients,
            shape, controls, full=True,
        )
        if p_calls != 32 or full_calls != 36:
            raise ArithmeticError(f"{label}: expected P=32 and G²PG²=36 Y calls, got {p_calls}/{full_calls}")

        p_rounding = float(np.linalg.norm(p_shadow - p_exact, ord=2))
        sandwich_rounding = float(np.linalg.norm(full_shadow - p_exact_full, ord=2))
        p_bias = float(np.linalg.norm(p_exact - ideal_p, ord=2))
        sandwich_bias = float(np.linalg.norm(p_exact_full - ideal_full, ord=2))
        runtime_p_properties = _operator_properties(p_shadow)
        runtime_full_properties = _operator_properties(full_shadow)

        # One fixed two-RHS trial keeps an explicit vector-scope receipt beside
        # the full-basis linear-shadow norm.  It does not upgrade to all RHS.
        p_trial, trial_p_calls = _run_matrix_free(
            kind, rhs, links, coefficients, shape, controls, full=False,
        )
        full_trial, trial_full_calls = _run_matrix_free(
            kind, rhs, links, coefficients, shape, controls, full=True,
        )
        if trial_p_calls != 32 or trial_full_calls != 36:
            raise ArithmeticError("two-RHS action count changed")
        trial_p_residual = float(np.linalg.norm(p_trial - p_exact @ rhs))
        trial_full_residual = float(np.linalg.norm(full_trial - p_exact_full @ rhs))

        timing_samples = []
        for _ in range(WARMUPS):
            _run_matrix_free(kind, rhs, links, coefficients, shape, controls, full=True)
        for _ in range(REPEATS):
            start = time.perf_counter()
            _run_matrix_free(kind, rhs, links, coefficients, shape, controls, full=True)
            timing_samples.append(time.perf_counter() - start)

        rows.append({
            "method": label,
            "P_Y_actions_per_rhs": p_calls,
            "G2PG2_Y_actions_per_rhs": full_calls,
            "P_exact_polynomial_vs_ideal_bias_2norm": p_bias,
            "P_runtime_matrix_shadow_vs_exact_fraction_2norm": p_rounding,
            "G2PG2_exact_polynomial_vs_ideal_bias_2norm": sandwich_bias,
            "G2PG2_runtime_matrix_shadow_vs_exact_fraction_2norm": sandwich_rounding,
            "P_runtime_properties": runtime_p_properties,
            "G2PG2_runtime_properties": runtime_full_properties,
            "two_rhs_P_runtime_residual_norm": trial_p_residual,
            "two_rhs_G2PG2_runtime_residual_norm": trial_full_residual,
            "median_G2PG2_apply_walltime_seconds": float(np.median(timing_samples)),
            "G2PG2_timing_repeats": REPEATS,
            "G2PG2_timing_warmups": WARMUPS,
            "scope": "exact all-basis Fraction target plus measured binary64 basis matrix shadow; actual float map is not proven linear",
        })

    neumann_epsilon = float(fixed_neumann_root_error_upper(NEUMANN_STEPS))
    bernstein_epsilon = float(
        bernstein_sqrt_clenshaw_parameters(DEGREE)["sqrt_sup_error_upper_exact_polynomial"]
    )
    if rows[0]["P_exact_polynomial_vs_ideal_bias_2norm"] > 2.0 * neumann_epsilon + 1e-10:
        raise ArithmeticError("Neumann exact-polynomial P bias exceeds the uniform root-error contract")
    if rows[1]["P_exact_polynomial_vs_ideal_bias_2norm"] > 2.0 * bernstein_epsilon + 1e-10:
        raise ArithmeticError("Bernstein exact-polynomial P bias exceeds its conservative root bound")

    output_dir.mkdir(parents=True)
    summary = {
        "schema": "d11-same-canonical-y-noncommuting-full-smear-v1",
        "status": "CPU_IDENTITY_LINK_NONCOMMUTING_CONTROL_DIAGNOSTIC_ONLY",
        "production_status": "NOT_READY/UNCERTIFIED",
        "physical_score": None,
        "evidence_class": "exact rational finite-volume polynomial target plus binary64 canonical matrix-free shadow",
        "fixture": {
            "shape_zyx": list(shape),
            "ncolor": NCOLOR,
            "matrix_dimension": dimension,
            "rhs_count_for_timing": RHS_COUNT,
            "dtype": "complex128",
            "links": "exact identity SU(3), periodic",
            "controls": "seeded nonconstant dyadic values in {0,1/4,1/2,3/4,1}; D4=I",
            "commutator_norm_Y_D1_2": commutator_norm,
            "canonical_stencil_vs_exact_fraction_Y_2norm": y_dense_residual,
            "exact_Y_symmetric": True,
            "analytic_Y_spectrum_exact_from_identity_link_fourier_symbol": [0, 1],
            "eigensolver_observed_Y_endpoint_values_binary64": [
                float(y_eigenvalues[0]), float(y_eigenvalues[-1]),
            ],
            "analytic_U_spectrum_exact_from_Y_in_0_1": [0, 1],
            "eigensolver_observed_U_extrema_before_clipping_binary64": [
                float(u_eigenvalues_unclipped.min()), float(u_eigenvalues_unclipped.max()),
            ],
            "eigensolver_U_values_clipped_to_analytic_support_for_root_target": [
                float(u_eigenvalues.min()), float(u_eigenvalues.max()),
            ],
        },
        "cost_contract": {
            "root_Y_actions_per_root_per_rhs": 8,
            "full_P_Y_actions_per_rhs": 32,
            "G2PG2_Y_actions_per_rhs": 36,
            "objective_gradient_evaluation_budget": 160,
            "separate_cost_units": "Y stencil calls and objective/gradient calls are separate accounting dimensions",
        },
        "uniform_root_error_upper_used_for_P_bias_checks": {
            "fixed_neumann_exact": neumann_epsilon,
            "bernstein_exact_polynomial": bernstein_epsilon,
            "conditional_full_P_bias_upper": "2 * root error, using ||K||<=1 and exact shared-root factorization",
        },
        "rows": rows,
        "decomposition": {
            "approximation_bias": "exact rational polynomial finite-volume matrix minus double-precision ideal sqrt(U) operator target",
            "runtime_residual": "matrix-free binary64 output on all basis columns minus exact Fraction polynomial matrix converted to binary64",
            "warning": "all-basis columns describe a linearized shadow only; actual floating-point primitives can depend on RHS magnitudes and are not uniformly certified",
        },
        "planned_valid_failed_abstained": {"planned": 2, "valid": 2, "failed": 0, "abstained": 0},
        "limits": [
            "Identity-link fixture validates canonical Y and noncommuting site controls; it is not an ensemble or production source.",
            "The exact polynomial target is full finite-volume Fraction arithmetic, while ideal-root comparison uses a double-precision eigensolver.",
            "No outward uniform binary64 operator receipt, GPU/MPI measurement, trained-W, SLSQP, bounded block-risk, sealed input, or physical score was produced.",
            "The root-gap result alone does not order full noncommuting smears; this report measures one frozen dyadic control fixture only.",
        ],
        "source_sha256": {path: _sha256(ROOT / path) for path in SOURCE_PATHS},
    }
    _write_json(output_dir / "summary.json", summary)
    _plot(output_dir / "full_smear_error_decomposition.png", rows)
    readme = f"""# Noncommuting local-control full-smear CPU comparison

The exact rational reference uses the same periodic canonical `Y` stencil as the root report, on a `4³` identity-link lattice with 3 colors. A deterministic dyadic `D1` has `||[Y,D1]||₂={commutator_norm:.6g}>0`; all controls lie in `[0,1]` and `D4=I`. We compare fixed Neumann `Q₄(U)` and degree-4 Bernstein/Clenshaw `p₄(U)` inside the same odd-factorized local operator, preserving `D_i` order.

## Accounting and error decomposition

Each arm uses 8 `Y` actions per root and 32 per full `P`; the four Gaussian `G` applications in `G²PG²` bring the total to 36. This stencil-call count is separate from the 160 objective/gradient evaluation budget. `summary.json` gives, for both `P` and `G²PG²`, (1) exact rational polynomial approximation bias relative to the ideal square-root target and (2) measured binary64 matrix-free basis-shadow residual relative to the exact Fraction polynomial matrix. It also includes a two-RHS residual and seven-run apply-time median.

![Full-smear bias and runtime residual decomposition](full_smear_error_decomposition.png)

The exact periodic identity-link Fourier symbol proves `spec(Y)=[0,1]` and hence `spec(U)=[0,1]`. The ideal square-root target uses a dense Hermitian eigensolver in binary64; its observed endpoint eigenvalues are recorded separately from the analytic interval, and the corresponding U eigenvalues are clipped to that known interval only to evaluate the reference root. This clipping is not treated as a spectral certificate. Polynomial targets and Y/G/control products use exact `Fraction` sparse rows. The full-basis runtime matrix is an observed linearized shadow only. Floating-point execution can be RHS-dependent, so this is not a uniform operator-rounding certificate. The plot separates approximation bias from matrix-free arithmetic discrepancy rather than combining them into a single score.

Text flow: `identity-link periodic Fourier proof of [0,1] -> exact Fraction Y and polynomial targets -> separately record eigensolver endpoint roundoff and reference clipping -> nonconstant dyadic D_i with [Y,D1]≠0 -> binary64 matrix-free P and G²PG² -> approximation bias / runtime residual split -> stop before production or physical inference`.

The positivity argument is termwise (`A D_i A ⪯ A²` and `ΣR_i²=I`), not a Loewner ordering between two weighted smears with noncommuting `D_i`. The root approximation error bounds provide a conditional norm error; they do not predict which full local-control fixture wins. This fixture does not authenticate production SU(3)/layout bytes, bound all floating-point RHS, compare trained-W/SLSQP risk, or close GPU and physical gates. Keep `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed inputs closed.
"""
    (output_dir / "README.md").write_text(readme, encoding="utf-8")
    generated = ["README.md", "summary.json", "full_smear_error_decomposition.png"]
    _write_json(output_dir / "artifact_hashes.json",
                {name: _sha256(output_dir / name) for name in generated})
    return summary


if __name__ == "__main__":
    result = build()
    print(json.dumps({"output": str(DEFAULT_OUT), "status": result["status"],
                      "rows": result["rows"], "cost_contract": result["cost_contract"]},
                     indent=2, sort_keys=True))
