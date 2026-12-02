"""Measure Bernstein-polynomial square-root error and matrix-free work on a toy."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import sys
from time import perf_counter

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from tasks.optimize_gaussian.local_learned_smear import (
    gaussian_two_step_sandwich,
    local_bernstein_smear,
    local_control_fields,
)
from tasks.optimize_gaussian.local_learned_smear_diagnostic import (
    COEFFICIENTS,
    _dense_y,
    _toy_links,
)
from tasks.optimize_gaussian.local_learned_smear_matrix_free import (
    apply_gaussian_sandwich,
    apply_local_bernstein_smear,
    bernstein_sqrt_parameters,
)


DEFAULT_OUT = ROOT / "tasks/optimize_gaussian/local_learned_smear_matrix_free_cpu_20261202_v1"
SOURCE_PATHS = (
    "tasks/optimize_gaussian/local_learned_smear_matrix_free_diagnostic.py",
    "tasks/optimize_gaussian/local_learned_smear_matrix_free.py",
    "tasks/optimize_gaussian/local_learned_smear.py",
    "tasks/optimize_gaussian/local_learned_smear_diagnostic.py",
    "tasks/optimize_gaussian/features.py",
    "tasks/optimize_gaussian/kernels.py",
    "tests/test_optimize_local_learned_smear_matrix_free.py",
)
DEGREES = (1, 2, 4, 8, 16, 32, 64)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _counted_y(matrix, counter):
    def apply(value):
        counter[0] += 1
        return matrix @ value
    return apply


def run(out_dir: Path = DEFAULT_OUT):
    links = _toy_links()
    y = _dense_y(links)
    controls = local_control_fields(links, COEFFICIENTS)
    exact_p = local_bernstein_smear(y, controls)
    exact_sandwich = gaussian_two_step_sandwich(y, exact_p)
    size = y.shape[0]
    identity = np.eye(size, dtype=np.complex128)
    y_eigenvalues, eigenvectors = np.linalg.eigh(y)
    endpoint_mode = eigenvectors[:, -1]
    endpoint_present = bool(abs(float(y_eigenvalues[-1]) - 1.0) <= 1e-12)
    rows = []

    for degree in DEGREES:
        parameters = bernstein_sqrt_parameters(degree)
        count_p = [0]
        apply_y_p = _counted_y(y, count_p)
        started = perf_counter()
        p_matrix_raw = apply_local_bernstein_smear(
            apply_y_p, identity, controls, degree=degree,
        )
        p_seconds = perf_counter() - started
        p_matrix = 0.5 * (p_matrix_raw + p_matrix_raw.conj().T)

        count_sandwich = [0]
        apply_y_sandwich = _counted_y(y, count_sandwich)
        started = perf_counter()
        sandwich_raw = apply_gaussian_sandwich(
            apply_y_sandwich, identity, controls, degree=degree,
        )
        sandwich_seconds = perf_counter() - started
        sandwich = 0.5 * (sandwich_raw + sandwich_raw.conj().T)

        p_eigenvalues = np.linalg.eigvalsh(p_matrix)
        sandwich_eigenvalues = np.linalg.eigvalsh(sandwich)
        rows.append({
            **parameters,
            "smear_operator_error_observed": float(np.linalg.norm(p_matrix - exact_p, ord=2)),
            "gaussian_sandwich_error_observed": float(
                np.linalg.norm(sandwich - exact_sandwich, ord=2)
            ),
            "p_eigenvalue_range_observed": [
                float(p_eigenvalues[0]), float(p_eigenvalues[-1]),
            ],
            "sandwich_eigenvalue_range_observed": [
                float(sandwich_eigenvalues[0]), float(sandwich_eigenvalues[-1]),
            ],
            "endpoint_mode_present": endpoint_present,
            "endpoint_mode_residual": (
                float(np.linalg.norm(p_matrix @ endpoint_mode - endpoint_mode))
                if endpoint_present else None
            ),
            "y_operator_calls_for_dense_multi_rhs_P": count_p[0],
            "y_operator_calls_for_dense_multi_rhs_sandwich": count_sandwich[0],
            "dense_multi_rhs_P_seconds": p_seconds,
            "dense_multi_rhs_sandwich_seconds": sandwich_seconds,
        })

    out_dir.mkdir(parents=True, exist_ok=True)
    with (out_dir / "degree_summary.csv").open("w", encoding="utf-8") as stream:
        stream.write(
            "degree,sqrt_error_upper,smear_error_upper,smear_error_observed,"
            "sandwich_error_upper,sandwich_error_observed,y_calls_per_smear_vector,"
            "y_calls_per_sandwich_vector,endpoint_mode_residual\n"
        )
        for row in rows:
            endpoint_residual = row["endpoint_mode_residual"]
            endpoint_text = "" if endpoint_residual is None else f"{endpoint_residual:.17g}"
            stream.write(
                f"{row['degree']},{row['sqrt_sup_error_upper']:.17g},"
                f"{row['smear_operator_error_upper']:.17g},"
                f"{row['smear_operator_error_observed']:.17g},"
                f"{row['gaussian_sandwich_error_upper']:.17g},"
                f"{row['gaussian_sandwich_error_observed']:.17g},"
                f"{row['y_matvecs_per_smear_vector']},"
                f"{row['y_matvecs_per_gaussian_sandwich_vector']},"
                f"{endpoint_text}\n"
            )

    degrees = np.asarray(DEGREES)
    observed = np.asarray([row["smear_operator_error_observed"] for row in rows])
    bound = np.asarray([min(1.0, row["smear_operator_error_upper"]) for row in rows])
    calls = np.asarray([row["y_matvecs_per_smear_vector"] for row in rows])
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6), constrained_layout=True)
    axes[0].loglog(degrees, observed, "o-", label="observed ||P_d − P_exact||₂")
    axes[0].loglog(degrees, bound, "s--", label="uniform bound min(1, 10δ_d)")
    axes[0].set_xticks(degrees, [str(value) for value in degrees])
    axes[0].set_xlabel("Bernstein degree d for each sqrt(B_i)")
    axes[0].set_ylabel("operator error")
    axes[0].set_title("Approximation error on synthetic 2³ SU(3) links")
    axes[0].legend(fontsize=8)
    axes[1].loglog(degrees, calls, "o-", label="Y applications per P-vector")
    axes[1].loglog(degrees, 2 * degrees * (degrees + 1), "s--",
                   label="one sqrt(B_i) action")
    axes[1].set_xticks(degrees, [str(value) for value in degrees])
    axes[1].set_xlabel("Bernstein degree d")
    axes[1].set_ylabel("matrix-free Y applications")
    axes[1].set_title("de Casteljau work grows quadratically in d")
    axes[1].legend(fontsize=8)
    fig.suptitle("Local learned-smear matrix-free sqrt — deterministic CPU toy")
    fig.savefig(out_dir / "sqrt_error_and_cost.png", dpi=160)
    plt.close(fig)

    summary = {
        "schema": "optimize-local-learned-smear-matrix-free-diagnostic-v1",
        "classification": "SYNTHETIC_CPU_POLYNOMIAL_MATRIX_FREE_MECHANISM_ONLY",
        "grid": [2, 2, 2],
        "color": "SU(3)",
        "degrees": rows,
        "exact_reference": "dense eigendecomposition on the same synthetic Y and controls",
        "matrix_free_cost_model": (
            "de Casteljau d(d+1)/2 Bernstein-block actions per sqrt(B_i); "
            "four Y actions per block; ten root actions per P vector; four extra Y actions for G^2 P G^2"
        ),
        "denominator": {"planned": len(DEGREES), "valid": len(rows), "failed": 0, "abstained": 0},
        "physical_evidence_denominator": {"planned": 1, "valid": 0, "failed": 0, "abstained": 1},
        "physical_score": None,
        "certified": False,
        "limitations": [
            "all links and controls are synthetic; no D11 RunSpec or held-out objective was used",
            "the uniform scalar approximation and operator bounds assume exact arithmetic and 0<=Y<=I",
            "the matrix-free toy uses dense Y multiplication and its wall times are not GPU or stencil benchmarks",
            "the general uniform error bound is conservative; observed errors on this single toy do not certify production error",
            "floating-point recurrence, link provenance, source/kernel error and positivity margins lack outward receipts",
            "no D06 same-budget optimizer comparison or physical score was produced",
        ],
        "text_flow": (
            "synthetic links -> dense toy Y -> exact sqrt(B_i) baseline -> "
            "matrix-free de Casteljau sqrt action -> sandwich each D_i -> "
            "measure operator error, spectrum, endpoint and Y-call count -> plot error/cost"
        ),
    }
    (out_dir / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    protocol = {
        "schema": "optimize-local-learned-smear-matrix-free-protocol-v1",
        "source_paths": list(SOURCE_PATHS),
        "grid": [2, 2, 2],
        "degrees": list(DEGREES),
        "bernstein_sqrt": "b_d(x)=sum_k sqrt(k/d) C(d,k) x^k (1-x)^(d-k)",
        "recurrence": "de Casteljau: b_k <- b_k + B_i(Y)(b_{k+1}-b_k)",
        "controls": "same frozen local plaquette sigmoid coefficients and D4=I as dense toy",
        "cost": "20 d(d+1) Y applications per P vector; +4 for Gaussian sandwich",
        "data_class": "generated synthetic links only; no external, production or sealed source",
        "rounding": "NumPy float64/complex128 recurrence; no outward numerical-error receipt",
    }
    (out_dir / "protocol.json").write_text(
        json.dumps(protocol, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    source_hashes = {name: _sha256(ROOT / name) for name in SOURCE_PATHS}
    (out_dir / "source_hashes.json").write_text(
        json.dumps({"sources": source_hashes}, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    snapshot = out_dir / "source_snapshot"
    snapshot.mkdir(exist_ok=True)
    for name in SOURCE_PATHS:
        (snapshot / name.replace("/", "__")).write_bytes((ROOT / name).read_bytes())
    readme = """# Local Bernstein smear matrix-free square-root diagnostic

**Classification:** synthetic deterministic CPU mechanism check only. `physical_score=null`; no physical links, sealed split, GPU, QUDA, production score, or held-out objective was read.

![Observed approximation error and matrix-free work](sqrt_error_and_cost.png)

The scalar degree-d Bernstein approximation is `b_d(x)=sum_k sqrt(k/d) C(d,k) x^k (1-x)^(d-k)=E[sqrt(K/d)]`, with `K~Binomial(d,x)`. Jensen gives `0<=b_d(x)<=sqrt(x)`, and `b_d(0)=0`, `b_d(1)=1`. A tangent-line bound for the concave square root, split at `x=1/(2d)`, gives the conservative uniform error `sqrt(x)-b_d(x)<=1/sqrt(2d)`. Applying this polynomial to `B_i(Y)` preserves positivity and gives `0<=b_d(B_i)<=sqrt(B_i)`. Therefore `b_d(B_i) D_i b_d(B_i)<=B_i` when `0<=D_i<=I`; summing over i preserves `0<=P_d<=I`, and `D4=I` keeps the `Y=I` endpoint exactly in real arithmetic.

The de Casteljau recurrence uses `d(d+1)/2` applications of each `B_i`; each degree-4 block uses four `Y` applications. Ten root actions make the smear cost `20*d*(d+1)` `Y` applications per vector, and the Gaussian sandwich adds four. This is a quadratic-work, stable toy recurrence; the plotted wall times batch dense right-hand sides and are not a production lattice-stencil or GPU benchmark. The general bound on `||P_d-P_exact||₂` is `10/sqrt(2d)` (also at most 1 because both are contractions), so the certified-arithmetic guarantee is conservative at the degrees shown. Observed errors are from one synthetic field only.

Text flow: `synthetic 2³ SU(3) links -> local plaquette controls and fixed D4 -> dense eigensolver exact reference -> matrix-free de Casteljau action for each sqrt(B_i) -> positive sandwiches -> compare P and G²PG² spectra/errors -> plot observed error and Y-call cost`.

Not established: outward floating-point error, source/link provenance, held-out learning, objective improvement, same-budget D06 performance, production memory, or GPU speed. Keep D11/Optimize `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed inputs closed. Reproduce with `python tasks/optimize_gaussian/local_learned_smear_matrix_free_diagnostic.py`.
"""
    (out_dir / "README.md").write_text(readme, encoding="utf-8")
    artifact_names = [
        "README.md", "degree_summary.csv", "protocol.json", "source_hashes.json",
        "summary.json", "sqrt_error_and_cost.png",
        *[f"source_snapshot/{name.replace('/', '__')}" for name in SOURCE_PATHS],
    ]
    artifacts = {name: _sha256(out_dir / name) for name in artifact_names}
    (out_dir / "artifact_hashes.json").write_text(
        json.dumps({"artifacts": artifacts}, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return summary


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    print(json.dumps(run(args.out), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
