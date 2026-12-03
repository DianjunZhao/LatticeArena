"""Non-overlapping, named-RHS macro-stage error ledger for D11 CPU probes."""
from __future__ import annotations

import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .local_learned_smear_same_y_diagnostic import (
    _bernstein_power_coefficients,
    _lower_sqrt_control,
    _neumann_power_coefficients,
)
from .local_learned_smear_same_y_full_diagnostic import (
    LENGTH,
    NCOLOR,
    _exact_g2,
    _exact_identity_y,
    _exact_polynomial_smear,
    _matrix_free_y,
    _method,
    _run_matrix_free,
)
from .local_learned_smear_subnormal_domain_diagnostic import _identity_fixture


ROOT = Path(__file__).resolve().parents[2]
TASK_DIR = Path(__file__).resolve().parent
DEFAULT_OUT = TASK_DIR / "local_learned_smear_macro_error_ledger_20261203_v1"
NORMAL_SEED = 20261203
METHODS = ("fixed_neumann", "bernstein_clenshaw")
SOURCE_PATHS = (
    "tasks/optimize_gaussian/local_learned_smear_macro_error_ledger.py",
    "tasks/optimize_gaussian/local_learned_smear_subnormal_domain_diagnostic.py",
    "tasks/optimize_gaussian/local_learned_smear_same_y_full_diagnostic.py",
    "tasks/optimize_gaussian/local_learned_smear_same_y_diagnostic.py",
    "tasks/optimize_gaussian/local_learned_smear_fixed_neumann.py",
    "tasks/optimize_gaussian/local_learned_smear_odd_factorization.py",
    "tasks/optimize_gaussian/local_learned_smear_clenshaw.py",
    "tasks/optimize_gaussian/kernels.py",
    "tests/test_optimize_local_learned_smear_macro_error_ledger.py",
)

ExactVector = list[tuple[Fraction, Fraction]]
Sparse = list[dict[int, Fraction]]


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _canonical_sha256(value: object) -> str:
    encoded = json.dumps(value, sort_keys=True, separators=(",", ":")).encode()
    return hashlib.sha256(encoded).hexdigest()


def _qtext(value: Fraction) -> str:
    return f"{value.numerator}/{value.denominator}"


def _float_vector_hash(value: np.ndarray) -> str:
    return hashlib.sha256(np.ascontiguousarray(value).tobytes()).hexdigest()


def _sparse_sha256(matrix: Sparse) -> str:
    return _canonical_sha256([
        [[column, _qtext(weight)] for column, weight in sorted(row.items())]
        for row in matrix
    ])


def _exact_vector(value: np.ndarray) -> ExactVector:
    flat = np.asarray(value).reshape(-1)
    if not np.isfinite(flat).all():
        raise ValueError("named RHS stage contains a non-finite component")
    return [
        (Fraction.from_float(float(item.real)), Fraction.from_float(float(item.imag)))
        for item in flat
    ]


def _apply_sparse(matrix: Sparse, vector: ExactVector) -> ExactVector:
    if len(matrix) != len(vector):
        raise ValueError("exact matrix/vector dimensions disagree")
    result: ExactVector = []
    for row in matrix:
        real = Fraction(0)
        imag = Fraction(0)
        for column, weight in row.items():
            real += weight * vector[column][0]
            imag += weight * vector[column][1]
        result.append((real, imag))
    return result


def _vector_add(left: ExactVector, right: ExactVector) -> ExactVector:
    if len(left) != len(right):
        raise ValueError("exact vector dimensions disagree")
    return [(a[0] + b[0], a[1] + b[1]) for a, b in zip(left, right)]


def _vector_sub(left: ExactVector, right: ExactVector) -> ExactVector:
    if len(left) != len(right):
        raise ValueError("exact vector dimensions disagree")
    return [(a[0] - b[0], a[1] - b[1]) for a, b in zip(left, right)]


def _vector_norm_squared(vector: ExactVector) -> Fraction:
    return sum((real * real + imag * imag for real, imag in vector), Fraction(0))


def _sqrt_upper(value: Fraction, digits: int = 30) -> Fraction:
    if value < 0:
        raise ValueError("squared norm must be nonnegative")
    if value == 0:
        return Fraction(0)
    scale = 10**digits
    scaled_numerator = value.numerator * scale * scale
    root = math.isqrt(scaled_numerator // value.denominator)
    if root * root * value.denominator < scaled_numerator:
        root += 1
    return Fraction(root, scale)


def _fraction_float(value: Fraction) -> float:
    return float(value)


def _normal_rhs() -> tuple[np.ndarray, dict[str, Any]]:
    rng = np.random.default_rng(NORMAL_SEED)
    value = rng.standard_normal((LENGTH**3 * NCOLOR, 1))
    value = value + 1j * rng.standard_normal((LENGTH**3 * NCOLOR, 1))
    value = (value / np.linalg.norm(value)).astype(np.complex128)
    contract = {
        "seed": NORMAL_SEED,
        "normalization": "binary64 Euclidean norm to one",
    }
    return value, contract


def _method_coefficients() -> dict[str, list[Fraction]]:
    bernstein_controls = [_lower_sqrt_control(index, 4) for index in range(5)]
    return {
        "fixed_neumann": _neumann_power_coefficients(iterations=4),
        "bernstein_clenshaw": _bernstein_power_coefficients(bernstein_controls),
    }


def evaluate_macro_error_ledger() -> dict[str, Any]:
    """Evaluate the exact vector identity for left-P-right runtime errors."""
    shape, links, coefficients, controls = _identity_fixture()
    value, rhs_contract = _normal_rhs()
    named_input_metadata = {
        "rhs_name": "normal_complex_multicomponent",
        "rhs_contract": rhs_contract,
        "dtype": str(value.dtype),
        "shape": list(value.shape),
        "layout": "flattened site-major then color; one RHS",
    }
    input_hash = hashlib.sha256(
        value.tobytes() + json.dumps(named_input_metadata, sort_keys=True,
                                     separators=(",", ":")).encode()
    ).hexdigest()
    controls_hash = hashlib.sha256(
        controls.tobytes() + json.dumps({
            "dtype": str(controls.dtype), "shape": list(controls.shape),
            "seed": 20261205, "D4": "identity",
        }, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()

    exact_y = _exact_identity_y(LENGTH, NCOLOR)
    exact_g2 = _exact_g2(exact_y)
    exact_y_hash = _sparse_sha256(exact_y)
    exact_g2_hash = _sparse_sha256(exact_g2)
    source_hashes = {path: _sha256(ROOT / path) for path in SOURCE_PATHS}
    coefficients_by_method = _method_coefficients()
    rows: list[dict[str, Any]] = []

    for method in METHODS:
        exact_p = _exact_polynomial_smear(
            exact_y, controls, coefficients_by_method[method],
        )
        exact_p_hash = _sparse_sha256(exact_p)
        root_coefficients_hash = _canonical_sha256(
            [_qtext(item) for item in coefficients_by_method[method]],
        )
        operator_chain_hash = _canonical_sha256({
            "exact_y_sha256": exact_y_hash,
            "exact_g2_sha256": exact_g2_hash,
            "exact_p_sha256": exact_p_hash,
            "root_coefficients_sha256": root_coefficients_hash,
            "controls_sha256": controls_hash,
            "named_input_sha256": input_hash,
            "source_sha256": source_hashes,
            "layout": "flattened site-major then color; one complex128 RHS",
            "method": method,
        })
        calls = 0

        def counted_y(argument: np.ndarray) -> np.ndarray:
            nonlocal calls
            calls += 1
            return _matrix_free_y(argument, links, coefficients, shape)

        def apply_g(argument: np.ndarray) -> np.ndarray:
            return 0.4 * argument + 1.2 * counted_y(argument)

        def apply_g2(argument: np.ndarray) -> np.ndarray:
            return apply_g(apply_g(argument))

        left = apply_g2(value)
        middle = _method(method, counted_y, left, controls)
        final = apply_g2(middle)
        traced_calls = calls

        replay, replay_calls = _run_matrix_free(
            method, value, links, coefficients, shape, controls, full=True,
        )
        if not np.array_equal(final, replay):
            raise ArithmeticError(f"{method}: macro trace differs from production path")
        if traced_calls != 36 or replay_calls != 36:
            raise ArithmeticError(f"{method}: expected 36 Y calls, got {traced_calls}/{replay_calls}")

        exact_input = _exact_vector(value)
        exact_left_runtime = _exact_vector(left)
        exact_middle_runtime = _exact_vector(middle)
        exact_final_runtime = _exact_vector(final)

        delta_left = _vector_sub(
            exact_left_runtime, _apply_sparse(exact_g2, exact_input),
        )
        delta_middle = _vector_sub(
            exact_middle_runtime, _apply_sparse(exact_p, exact_left_runtime),
        )
        delta_right = _vector_sub(
            exact_final_runtime, _apply_sparse(exact_g2, exact_middle_runtime),
        )

        propagated_left = _apply_sparse(
            exact_g2, _apply_sparse(exact_p, delta_left),
        )
        propagated_middle = _apply_sparse(exact_g2, delta_middle)
        total_target = _apply_sparse(
            exact_g2,
            _apply_sparse(exact_p, _apply_sparse(exact_g2, exact_input)),
        )
        total_error = _vector_sub(exact_final_runtime, total_target)
        recomposed = _vector_add(
            _vector_add(propagated_left, propagated_middle), delta_right,
        )
        identity_remainder = _vector_sub(total_error, recomposed)
        omitted_right_remainder = _vector_sub(
            total_error, _vector_add(propagated_left, propagated_middle),
        )
        wrong_left_propagation = _apply_sparse(exact_g2, delta_left)
        wrong_left_remainder = _vector_sub(
            total_error,
            _vector_add(
                _vector_add(wrong_left_propagation, propagated_middle), delta_right,
            ),
        )
        identity_exact_zero = all(real == 0 and imag == 0
                                  for real, imag in identity_remainder)
        if not identity_exact_zero:
            raise ArithmeticError(f"{method}: exact macro-stage error identity failed")
        missing_right_squared = _vector_norm_squared(omitted_right_remainder)
        wrong_left_squared = _vector_norm_squared(wrong_left_remainder)
        if missing_right_squared == 0 or wrong_left_squared == 0:
            raise ArithmeticError(f"{method}: macro-stage negative control did not detect the error")

        named_vectors = {
            "delta_left_local": delta_left,
            "delta_middle_local": delta_middle,
            "delta_right_local": delta_right,
            "left_error_after_P_and_right_G2": propagated_left,
            "middle_error_after_right_G2": propagated_middle,
            "right_error": delta_right,
            "total_error": total_error,
            "identity_remainder": identity_remainder,
        }
        norm_rows = {}
        for name, vector in named_vectors.items():
            squared = _vector_norm_squared(vector)
            upper = _sqrt_upper(squared)
            norm_rows[name] = {
                "norm_squared_exact": _qtext(squared),
                "norm_l2_upper_exact": _qtext(upper),
                "norm_l2_upper_decimal": f"{float(upper):.17g}",
                "vector_sha256": _canonical_sha256([
                    [_qtext(real), _qtext(imag)] for real, imag in vector
                ]),
            }

        triangle_upper = sum((Fraction(norm_rows[name]["norm_l2_upper_exact"])
                              for name in (
                                  "left_error_after_P_and_right_G2",
                                  "middle_error_after_right_G2",
                                  "right_error",
                              )), Fraction(0))
        total_squared = _vector_norm_squared(total_error)
        if triangle_upper * triangle_upper < total_squared:
            raise ArithmeticError(f"{method}: triangle upper bound underestimates total error")

        rows.append({
            "method": method,
            "named_input_sha256": input_hash,
            "controls_sha256": controls_hash,
            "exact_polynomial_target_sha256": _canonical_sha256({
                "matrix_sha256": exact_p_hash,
            }),
            "exact_y_sha256": exact_y_hash,
            "exact_g2_sha256": exact_g2_hash,
            "root_coefficients_sha256": root_coefficients_hash,
            "operator_chain_sha256": operator_chain_hash,
            "stage_output_sha256": {
                "after_left_G2": _float_vector_hash(left),
                "after_P": _float_vector_hash(middle),
                "after_right_G2": _float_vector_hash(final),
            },
            "y_action_calls": traced_calls,
            "production_path_byte_equal": True,
            "macro_identity_exact_zero": identity_exact_zero,
            "negative_controls": {
                "omitted_right_residual_remainder_squared_exact": _qtext(missing_right_squared),
                "omitted_right_detected": True,
                "wrong_left_propagation_remainder_squared_exact": _qtext(wrong_left_squared),
                "wrong_left_propagation_detected": True,
            },
            "norms": norm_rows,
            "triangle_upper_exact": _qtext(triangle_upper),
            "triangle_upper_decimal": f"{float(triangle_upper):.17g}",
            "total_error_l2_upper_exact": norm_rows["total_error"]["norm_l2_upper_exact"],
        })

    return {
        "schema": "d11-pointwise-macro-error-ledger-v1",
        "evidence_class": "deterministic CPU identity-link fixture; exact dyadic stage vectors and exact Fraction operators",
        "production_status": "NOT_READY/UNCERTIFIED",
        "physical_score": None,
        "fixture": {
            "shape_zyx": list(shape),
            "ncolor": NCOLOR,
            "dtype": str(value.dtype),
            "links": "identity SU(3); periodic",
            "operator": "canonical Y=(K+5I)/12 and G=2/5 I+6/5Y",
            "controls": "seeded nonconstant dyadic values in {0,1/4,1/2,3/4,1}; D4=I",
            "rhs_contract": rhs_contract,
            "named_input_metadata": named_input_metadata,
            "named_input_sha256": input_hash,
            "controls_sha256": controls_hash,
        },
        "macro_error_identity": {
            "left_stage_residual": "delta_L = G2_hat(x) - G2_exact(x)",
            "middle_stage_residual": "delta_P = P_hat(x_L_hat) - P_exact(x_L_hat)",
            "right_stage_residual": "delta_R = G2_hat(x_P_hat) - G2_exact(x_P_hat)",
            "exact_vector_identity": "final_hat - G2 P_exact G2 x = G2 P_exact delta_L + G2 delta_P + delta_R",
            "scope": "pointwise named RHS; exact Fraction target operators and exact dyadic binary64 outputs",
            "excluded": "internal root/Y/D_i/K/P arithmetic breakdown, outward GPU/MPI receipt, uniform operator-norm certificate, approximation bias, and physical risk",
        },
        "action_contract": {
            "P_y_actions": 32,
            "left_G2_y_actions": 2,
            "right_G2_y_actions": 2,
            "total_y_actions": 36,
            "rhs_count": 1,
        },
        "rows": rows,
        "planned_valid_failed_abstained": {
            "diagnostic_method_arms": {"planned": 2, "valid": 2, "failed": 0, "abstained": 0},
            "production_physics_arms": {"planned": 1, "valid": 0, "failed": 0, "abstained": 1},
        },
        "conclusion": {
            "verified": "The two method-specific macro error decompositions recombine to their exact Fraction-target end-to-end vector residual, and both traced outputs are byte-identical to the existing full matrix-free path.",
            "inferred": "The macro ledger avoids double-counting nested Y/G residual views by assigning one residual at each sequential G2, P, and G2 boundary.",
            "not_established": "No internal primitive-stage outward residuals, GPU/MPI behavior, source-bound SU(3) input, trained-W, SLSQP comparison, bounded physical risk, or production score was evaluated.",
        },
        "source_sha256": source_hashes,
    }


def _plot(path: Path, summary: dict[str, Any]) -> None:
    rows = summary["rows"]
    labels = ["left error propagated", "P error propagated", "right error", "total residual"]
    keys = [
        "left_error_after_P_and_right_G2",
        "middle_error_after_right_G2",
        "right_error",
        "total_error",
    ]
    colors = ["#4778a8", "#d18f32", "#5b9a72", "#5d4a83"]
    x = np.arange(len(rows))
    width = 0.18
    fig, axes = plt.subplots(1, 2, figsize=(12.4, 4.8))
    fig.subplots_adjust(left=0.08, right=0.98, top=0.84, bottom=0.25, wspace=0.30)
    for offset, (key, label, color) in enumerate(zip(keys, labels, colors)):
        values = [float(Fraction(row["norms"][key]["norm_l2_upper_exact"]))
                  for row in rows]
        axes[0].bar(x + (offset - 1.5) * width, values, width,
                    label=label, color=color)
    axes[0].set_yscale("log")
    axes[0].set_ylim(8.0e-17, 1.0e-15)
    axes[0].set_xticks(x, ["fixed Neumann", "Bernstein d=4"])
    axes[0].set_ylabel("exact dyadic/Fraction L2 norm upper bound")
    axes[0].set_title("Non-overlapping propagated error vectors", fontsize=10)
    axes[0].grid(axis="y", alpha=0.25)
    axes[0].legend(frameon=False, fontsize=7, loc="upper right")

    totals = [float(Fraction(row["norms"]["total_error"]["norm_l2_upper_exact"]))
              for row in rows]
    triangles = [float(Fraction(row["triangle_upper_exact"])) for row in rows]
    bars = axes[1].bar(x - 0.18, totals, 0.36, color="#5d4a83",
                       label="end-to-end residual")
    axes[1].bar(x + 0.18, triangles, 0.36, color="#7aa6c2",
                label="sum of propagated-vector norms")
    for bar, value in zip(bars, totals):
        axes[1].text(bar.get_x() + bar.get_width() / 2, value * 1.08,
                     f"{value:.1e}", ha="center", va="bottom", fontsize=8)
    axes[1].set_yscale("log")
    axes[1].set_ylim(8.0e-17, 1.0e-15)
    axes[1].set_xticks(x, ["fixed Neumann", "Bernstein d=4"])
    axes[1].set_ylabel("L2 norm upper bound")
    axes[1].set_title("Exact vector sum vs triangle envelope", fontsize=10)
    axes[1].grid(axis="y", alpha=0.25)
    axes[1].legend(frameon=False, fontsize=8)
    fig.suptitle("D11 pointwise macro-stage residual ledger | 36 Y calls per arm", fontsize=12)
    fig.text(0.5, 0.06,
             "Normal complex RHS seed 20261203; identity-link 4³ lattice; no GPU or production data",
             ha="center", fontsize=8.5)
    fig.savefig(path, dpi=180)
    plt.close(fig)


def build(output_dir: Path = DEFAULT_OUT) -> dict[str, Any]:
    output_dir = output_dir.resolve()
    if output_dir.exists():
        raise FileExistsError(f"refusing to overwrite macro-error report: {output_dir}")
    summary = evaluate_macro_error_ledger()
    output_dir.mkdir(parents=True)
    _plot(output_dir / "macro_error_ledger.png", summary)
    readme = """# D11 pointwise macro-stage error ledger

Evidence class: deterministic CPU identity-link fixture with exact Fraction operators and exact dyadic representations of the observed binary64 stage vectors.

The run uses the existing 4^3 periodic identity-link Y stencil, three colors, the same seeded nonconstant dyadic controls, and the normalized complex multi-component RHS (seed 20261203) as the preceding normal-range probe. It evaluates fixed Neumann m=4 and Bernstein/Clenshaw d=4 as separate method-specific polynomial targets.

## Error flow

    x -> left G^2 -> xL -> P -> xP -> right G^2 -> final
          deltaL             deltaP                 deltaR

Each delta is the observed binary64 stage output minus the exact Fraction operator applied to that stage's exact dyadic input. The exact, non-overlapping vector identity is

    final - G^2 P G^2 x = G^2 P deltaL + G^2 deltaP + deltaR.

The first figure panel plots the three propagated error vectors and the total residual. The second compares the exact total-vector norm with the triangle envelope from the three propagated-vector norms. The component vectors are summed before taking the total norm; their scalar norms are not treated as additive errors.

![Macro-stage vector residual ledger](macro_error_ledger.png)

Both traced arms make 36 Y calls and match the existing full matrix-free path byte-for-byte. The operator application and decomposition use exact Fraction arithmetic; recorded runtime outputs are converted from their binary64 real/imaginary components to exact dyadic rationals. This is a pointwise fixture, not a uniform error certificate.

## Limits and next boundary

The P-stage residual still groups its internal Y callbacks, root recurrence, local D_i operations, K construction, branch accumulation, and vector additions. Therefore this closes only the outer macro-stage overlap issue; it does not produce the requested internal primitive DAG ledger or outward runtime receipt. The plot compares arithmetic residuals against each arm's own exact polynomial target, so it does not rank approximation quality. No production SU(3) source, GPU/MPI path, physical risk, trained-W, or same-budget SLSQP comparison was run. Production remains NOT_READY/UNCERTIFIED, physical_score is null, and sealed inputs remain closed.

Reproduce from the repository root with:

    PYTHONPATH=. python -m tasks.optimize_gaussian.local_learned_smear_macro_error_ledger
    PYTHONPATH=. pytest -q tests/test_optimize_local_learned_smear_macro_error_ledger.py

The runner refuses to overwrite an existing versioned report. See summary.json for exact squared norms, outward 30-decimal norm upper bounds, vector hashes, target hashes, and source hashes.
"""
    (output_dir / "README.md").write_text(readme, encoding="utf-8")
    (output_dir / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    artifact_paths = ("README.md", "summary.json", "macro_error_ledger.png")
    (output_dir / "SHA256SUMS").write_text(
        "".join(f"{_sha256(output_dir / name)}  {name}\n" for name in artifact_paths),
        encoding="utf-8",
    )
    return summary


if __name__ == "__main__":
    result = build()
    print(json.dumps({
        "output_directory": str(DEFAULT_OUT),
        "rows": [{
            "method": row["method"],
            "identity_exact_zero": row["macro_identity_exact_zero"],
            "total_residual": row["total_error_l2_upper_exact"],
            "triangle_upper": row["triangle_upper_exact"],
            "y_calls": row["y_action_calls"],
        } for row in result["rows"]],
        "production_status": result["production_status"],
    }, indent=2, sort_keys=True))
