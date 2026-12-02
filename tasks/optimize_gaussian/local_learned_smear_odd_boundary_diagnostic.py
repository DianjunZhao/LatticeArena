"""CPU boundary and multiple-RHS checks for the D11 odd-root factorization."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .local_learned_smear import local_bernstein_smear
from .local_learned_smear_clenshaw import apply_local_bernstein_smear_clenshaw
from .local_learned_smear_odd_factorization import (
    apply_local_bernstein_smear_factorized_clenshaw,
    factorized_clenshaw_parameters,
)


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / "tasks/optimize_gaussian/local_learned_smear_odd_boundary_cpu_20261203_v1"
SOURCE_FILES = (
    "tasks/optimize_gaussian/local_learned_smear.py",
    "tasks/optimize_gaussian/local_learned_smear_clenshaw.py",
    "tasks/optimize_gaussian/local_learned_smear_odd_factorization.py",
    "tasks/optimize_gaussian/local_learned_smear_odd_boundary_diagnostic.py",
    "tests/test_optimize_local_learned_smear_odd_boundary.py",
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _counted_apply(y: np.ndarray, counter: dict[str, int]):
    def apply(value):
        counter["calls"] += 1
        return y @ value
    return apply


def _matrix_from_action(action, dimension: int) -> tuple[np.ndarray, int]:
    counter = {"calls": 0}
    identity = np.eye(dimension, dtype=np.complex128)
    matrix = action(_counted_apply(action.y, counter), identity)
    # One callback processes all identity columns at once; each callback is one
    # Y application to every RHS column, so this is also the per-vector count.
    return matrix, counter["calls"]


def build(output_dir: Path = DEFAULT_OUT, *, seed: int = 20261203,
          degree: int = 32) -> dict:
    if output_dir.exists():
        raise FileExistsError(f"refusing to overwrite boundary diagnostic: {output_dir}")
    rng = np.random.default_rng(seed)
    dimension, n_rhs = 6, 3
    raw = rng.normal(size=(dimension, dimension)) + 1j * rng.normal(
        size=(dimension, dimension)
    )
    unitary, _ = np.linalg.qr(raw)
    spectrum = np.asarray([0.0, 1e-8, 0.17, 0.73, 1.0 - 1e-8, 1.0])
    y = (unitary * spectrum) @ unitary.conj().T
    controls = rng.uniform(0.03, 0.97, size=(5, dimension, 1, 1))
    controls[4] = 1.0
    parameters = factorized_clenshaw_parameters(degree)

    def factorized_action(apply_y, value):
        return apply_local_bernstein_smear_factorized_clenshaw(
            apply_y, value, controls, degree=degree, ncolor=1,
        )

    def baseline_action(apply_y, value):
        return apply_local_bernstein_smear_clenshaw(
            apply_y, value, controls, degree=degree, ncolor=1,
        )

    factorized_action.y = y
    baseline_action.y = y
    factorized_matrix, factorized_calls = _matrix_from_action(
        factorized_action, dimension,
    )
    baseline_matrix, baseline_calls = _matrix_from_action(
        baseline_action, dimension,
    )
    dense_target = local_bernstein_smear(y, controls, ncolor=1)
    factorized_error = float(np.linalg.norm(factorized_matrix - dense_target, ord=2))
    baseline_error = float(np.linalg.norm(baseline_matrix - dense_target, ord=2))
    factorized_spectrum = np.linalg.eigvalsh(
        0.5 * (factorized_matrix + factorized_matrix.conj().T)
    )

    vectors = rng.normal(size=(dimension, n_rhs)) + 1j * rng.normal(
        size=(dimension, n_rhs)
    )
    batch_counter = {"calls": 0}
    batched = apply_local_bernstein_smear_factorized_clenshaw(
        _counted_apply(y, batch_counter), vectors, controls,
        degree=degree, ncolor=1,
    )
    separate = np.column_stack([
        apply_local_bernstein_smear_factorized_clenshaw(
            lambda value: y @ value, vectors[:, index], controls,
            degree=degree, ncolor=1,
        )
        for index in range(n_rhs)
    ])
    multi_rhs_error = float(np.linalg.norm(batched - separate))

    endpoint_controls = np.zeros((5, dimension, 1, 1), dtype=np.float64)
    endpoint_controls[0, :, 0, 0] = np.linspace(0.15, 0.85, dimension)
    endpoint_controls[1:4, :, 0, 0] = 0.37
    endpoint_controls[4] = 1.0
    endpoint_vectors = rng.normal(size=(dimension, 2)) + 1j * rng.normal(
        size=(dimension, 2)
    )
    y_zero_error = float(np.linalg.norm(
        apply_local_bernstein_smear_factorized_clenshaw(
            lambda value: np.zeros_like(value), endpoint_vectors,
            endpoint_controls, degree=degree, ncolor=1,
        ) - endpoint_controls[0, :, 0, 0, None] * endpoint_vectors
    ))
    y_identity_error = float(np.linalg.norm(
        apply_local_bernstein_smear_factorized_clenshaw(
            lambda value: value, endpoint_vectors,
            endpoint_controls, degree=degree, ncolor=1,
        ) - endpoint_vectors
    ))

    output_dir.mkdir(parents=True, exist_ok=False)
    _plot(output_dir / "spectral_boundary_and_cost.png", factorized_error,
          baseline_error, float(parameters[
              "coefficient_converted_polynomial_smear_error_upper"
          ]), factorized_calls, baseline_calls, degree, factorized_spectrum)
    summary = {
        "classification": "SYNTHETIC_D11_MATRIX_FREE_BOUNDARY_DIAGNOSTIC",
        "physical_score": None,
        "seed": seed,
        "degree": degree,
        "dimension": dimension,
        "n_rhs": n_rhs,
        "operator_fixture": {
            "Y": "dense callback used only as a matrix-free apply_y fixture",
            "eigenvalues": spectrum.tolist(),
            "unitary_conjugation": "seeded complex QR basis; local controls do not commute with Y",
            "D_shape": list(controls.shape),
            "D4_identity": bool(np.all(controls[4] == 1.0)),
        },
        "spectral_edge_results": {
            "factorized_operator_error": factorized_error,
            "baseline_clenshaw_operator_error": baseline_error,
            "coefficient_converted_polynomial_error_bound_before_runtime_rounding": float(
                parameters["coefficient_converted_polynomial_smear_error_upper"]
            ),
            "factorized_eigenvalue_min": float(factorized_spectrum[0]),
            "factorized_eigenvalue_max": float(factorized_spectrum[-1]),
            "factorized_y_applications_per_vector": factorized_calls,
            "baseline_y_applications_per_vector": baseline_calls,
            "multi_rhs_batch_vs_separate_frobenius_error": multi_rhs_error,
            "batched_apply_y_calls": batch_counter["calls"],
            "equivalent_factorized_y_vector_applications_for_batch": n_rhs * factorized_calls,
        },
        "exact_operator_endpoints": {
            "Y_zero_expected": "P=D0 when D4=I and all higher Bernstein blocks vanish",
            "Y_zero_observed_frobenius_error": y_zero_error,
            "Y_identity_expected": "P=I from B4=I and D4=I",
            "Y_identity_observed_frobenius_error": y_identity_error,
        },
        "denominators": {
            "cpu_synthetic_cases": {"planned": 3, "valid": 3,
                                    "failed": 0, "abstained": 0},
            "production_d11_runs": {"planned": 1, "valid": 0,
                                    "failed": 0, "abstained": 1},
        },
        "boundary": [
            "The fixture uses a dense Hermitian Y matrix behind a matrix-free callback; no canonical application stencil is present in this repo path.",
            "The finite-dimensional check covers noncommuting controls, multiple RHS, eigenvalues at/near 0 and 1, and exact D0/D4 endpoints.",
            "The approximation bound excludes binary64 recurrence and apply_y runtime residuals.",
            "No source-bound SU(3) links, epsilon_num receipt, GPU timing, or D06 paired-risk measurement is established.",
        ],
        "source_hashes": {name: _sha256(ROOT / name) for name in SOURCE_FILES},
        "text_flow": [
            "freeze a unitary-conjugated Y spectrum including 0, near-zero, near-one and 1",
            "apply noncommuting site controls through a matrix-free callback",
            "compare factorized and unshared Clenshaw actions to the dense square-root target",
            "check three-RHS batched action against separate columns",
            "check Y=0 -> D0 and Y=I,D4=I -> identity",
            "report Y-action counts and keep runtime/source/GPU claims open",
        ],
    }
    (output_dir / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    readme = f"""# D11 odd-factorization CPU boundary checks

This run exercises the current generic matrix-free `apply_y` interface on a
seeded, dense Hermitian contraction. Its eigenvalues are
`{spectrum.tolist()}`; a complex unitary basis makes `Y` non-diagonal in the
site basis, while the local diagonal `D_i` controls therefore do not commute
with it. This is a finite CPU fixture, not the application's canonical
matrix-free lattice stencil.

At degree `{degree}`, the factorized action's dense spectral-norm error against
the exact dense-square-root target is `{factorized_error:.6g}`; the scalar
polynomial bound before recurrence/apply rounding is
`{parameters['coefficient_converted_polynomial_smear_error_upper']:.6g}`.
The unshared Clenshaw baseline error is `{baseline_error:.6g}`. The factorized
operator's observed spectrum is
`[{factorized_spectrum[0]:.8g}, {factorized_spectrum[-1]:.8g}]`.
For three simultaneous RHS, the batched result differs from separate columns
by Frobenius norm `{multi_rhs_error:.3g}`.

The exact endpoint checks give `Y=0 -> P=D0` with Frobenius error
`{y_zero_error:.3g}` and `Y=I, D4=I -> P=I` with error
`{y_identity_error:.3g}`. The action count is `{factorized_calls}` versus
`{baseline_calls}` Y applications per RHS at this degree.

![D11 edge-spectrum error, contraction and action count](spectral_boundary_and_cost.png)

Text flow: `seeded Hermitian contraction with boundary eigenvalues -> local
noncommuting D_i -> factorized/shared Clenshaw and unshared baseline -> dense
exact-sqrt reference -> batched-RHS and Y=0/I endpoint checks -> count Y calls`.
No canonical production stencil, outward runtime residual, source-bound link
receipt, GPU cost, or D06 risk comparison is included. Keep D11/Optimize
`NOT_READY/UNCERTIFIED`, `physical_score=null`, sealed inputs closed.
"""
    (output_dir / "README.md").write_text(readme, encoding="utf-8")
    artifact_hashes = {
        name: _sha256(output_dir / name)
        for name in ("README.md", "summary.json", "spectral_boundary_and_cost.png")
    }
    (output_dir / "artifact_hashes.json").write_text(
        json.dumps(artifact_hashes, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return summary


def _plot(path: Path, factorized_error: float, baseline_error: float,
          bound: float, factorized_calls: int, baseline_calls: int,
          degree: int, spectrum: np.ndarray) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.5))
    axes[0].bar([0, 1, 2], [factorized_error, baseline_error, bound],
                color=["#287b88", "#bd5b4e", "#999999"])
    axes[0].set_yscale("log")
    axes[0].set_xticks([0, 1, 2], ["factorized", "unshared\nClenshaw", "polynomial\nerror bound"])
    axes[0].set_ylabel("operator spectral-norm error")
    axes[0].set_title(f"Boundary spectrum; degree {degree}")
    axes[0].grid(axis="y", alpha=0.2)
    axes[1].bar([0, 1], [factorized_calls, baseline_calls],
                color=["#287b88", "#bd5b4e"])
    axes[1].set_xticks([0, 1], ["odd-root\nfactorized", "five independent\nroots"])
    axes[1].set_ylabel("Y applications per RHS")
    axes[1].set_title("Shared-root cost")
    axes[1].grid(axis="y", alpha=0.2)
    fig.suptitle(
        f"D11 CPU edge check: eig(P_d)=[{spectrum[0]:.2g}, {spectrum[-1]:.2g}]",
        fontsize=12,
    )
    fig.tight_layout()
    fig.savefig(path, dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    summary = build()
    print(json.dumps({
        "classification": summary["classification"],
        "spectral_edge_results": summary["spectral_edge_results"],
        "exact_operator_endpoints": summary["exact_operator_endpoints"],
    }, indent=2, sort_keys=True))
