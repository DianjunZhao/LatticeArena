"""Reproduce a tiny synthetic CPU check of the local Bernstein smear candidate."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from tasks.optimize_gaussian.kernels import apply_kernel
from tasks.optimize_gaussian.local_learned_smear import (
    bernstein_blocks_dense,
    gaussian_two_step_sandwich,
    local_bernstein_smear,
    local_control_fields,
)


DEFAULT_OUT = ROOT / "tasks/optimize_gaussian/local_learned_smear_cpu_20261202_v1"
SOURCE_PATHS = (
    "tasks/optimize_gaussian/local_learned_smear_diagnostic.py",
    "tasks/optimize_gaussian/local_learned_smear.py",
    "tasks/optimize_gaussian/features.py",
    "tasks/optimize_gaussian/kernels.py",
)
SEED = 20261202
COEFFICIENTS = np.asarray([
    [-0.7, 1.2], [0.1, -0.9], [-1.0, 0.5], [0.3, 0.2],
])
FIXED_BASELINE = np.asarray([0.05, 0.2, 0.45, 0.75, 1.0])


def _random_su3(rng):
    q, _ = np.linalg.qr(rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))
    q[:, -1] *= np.exp(-1j * np.angle(np.linalg.det(q)))
    return q


def _toy_links(seed=SEED, shape=(2, 2, 2)):
    rng = np.random.default_rng(seed)
    return np.asarray([
        np.asarray([_random_su3(rng) for _ in range(np.prod(shape))]).reshape(*shape, 3, 3)
        for _ in range(3)
    ])


def _gauge_transform(links, seed=2718):
    rng = np.random.default_rng(seed)
    g = np.asarray([
        _random_su3(rng) for _ in range(np.prod(links.shape[1:4]))
    ]).reshape(*links.shape[1:4], 3, 3)
    changed = []
    for direction in range(3):
        g_plus = np.roll(g, -1, axis=2 - direction)
        changed.append(g @ links[direction] @ g_plus.conj().swapaxes(-1, -2))
    return np.asarray(changed), g


def _dense_y(links):
    z, y, x = links.shape[1:4]
    size = z * y * x * 3
    basis = np.eye(size, dtype=np.complex128).reshape(z, y, x, 3, size)
    kernel = apply_kernel(basis, links, np.ones((3, z, y, x)))
    identity = np.eye(size)
    return (identity + (kernel.reshape(size, size) - identity) / 6.0) / 2.0


def _site_color_gauge_matrix(g):
    size = int(np.prod(g.shape[:3])) * 3
    out = np.zeros((size, size), dtype=np.complex128)
    for site, matrix in enumerate(g.reshape(-1, 3, 3)):
        sl = slice(3 * site, 3 * site + 3)
        out[sl, sl] = matrix
    return out


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(out_dir: Path = DEFAULT_OUT):
    links = _toy_links()
    changed_links, gauge_field = _gauge_transform(links)
    y = _dense_y(links)
    changed_y = _dense_y(changed_links)
    controls = local_control_fields(links, COEFFICIENTS)
    changed_controls = local_control_fields(changed_links, COEFFICIENTS)
    mean_controls = np.mean(controls, axis=(1, 2, 3))
    mean_matched = np.broadcast_to(mean_controls[:, None, None, None], controls.shape)
    fixed = np.broadcast_to(FIXED_BASELINE[:, None, None, None], controls.shape)

    p_local = local_bernstein_smear(y, controls)
    p_mean = local_bernstein_smear(y, mean_matched)
    p_fixed = local_bernstein_smear(y, fixed)
    p_changed = local_bernstein_smear(changed_y, changed_controls)
    sandwich = gaussian_two_step_sandwich(y, p_local)
    sandwich_changed = gaussian_two_step_sandwich(changed_y, p_changed)
    gauge = _site_color_gauge_matrix(gauge_field)
    local_eigs = np.linalg.eigvalsh(p_local)
    mean_eigs = np.linalg.eigvalsh(p_mean)
    fixed_eigs = np.linalg.eigvalsh(p_fixed)
    sandwich_eigs = np.linalg.eigvalsh(sandwich)
    wrong = 0.5 * (np.diag([1.0, 0.0]) @ (0.5 * np.ones((2, 2)))
                   + (0.5 * np.ones((2, 2))) @ np.diag([1.0, 0.0]))
    unitarity = np.linalg.norm(
        links.conj().swapaxes(-1, -2) @ links - np.eye(3), ord=2, axis=(-2, -1),
    )
    determinant = np.abs(np.linalg.det(links) - 1.0)
    residuals = {
        "Y_gauge_covariance_fro": float(np.linalg.norm(changed_y - gauge @ y @ gauge.conj().T)),
        "plaquette_control_max_abs": float(np.max(np.abs(changed_controls - controls))),
        "P_gauge_covariance_fro": float(np.linalg.norm(p_changed - gauge @ p_local @ gauge.conj().T)),
        "G2PG2_gauge_covariance_fro": float(np.linalg.norm(
            sandwich_changed - gauge @ sandwich @ gauge.conj().T,
        )),
    }

    out_dir.mkdir(parents=True, exist_ok=True)
    out_dir.joinpath("controls.csv").write_text(
        "control,spatial_mean,spatial_min,spatial_max\n" + "".join(
            f"D{i},{mean_controls[i]:.17g},{controls[i].min():.17g},{controls[i].max():.17g}\n"
            for i in range(5)
        ), encoding="utf-8",
    )
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.5), constrained_layout=True)
    idx = np.arange(local_eigs.size)
    axes[0].plot(idx, local_eigs, "o-", label="local plaquette controls")
    axes[0].plot(idx, mean_eigs, "s--", label="constant at same mean controls")
    axes[0].plot(idx, fixed_eigs, "^:", label="fixed degree-4 controls")
    axes[0].axhline(0.0, color="black", linewidth=0.8)
    axes[0].axhline(1.0, color="black", linewidth=0.8)
    axes[0].set_ylim(-0.04, 1.04)
    axes[0].set_xlabel("sorted eigenvalue index")
    axes[0].set_ylabel("eigenvalue of P")
    axes[0].set_title("All candidate spectra remain in [0,1]")
    axes[0].legend(fontsize=8)
    labels = ["local − mean-matched", "local − fixed", "P covariance", "G²PG² covariance"]
    values = [
        float(np.linalg.norm(p_local - p_mean, ord=2)),
        float(np.linalg.norm(p_local - p_fixed, ord=2)),
        residuals["P_gauge_covariance_fro"], residuals["G2PG2_gauge_covariance_fro"],
    ]
    axes[1].bar(np.arange(len(values)), values, color=["#377eb8", "#4daf4a", "#984ea3", "#ff7f00"])
    for index, value in enumerate(values):
        axes[1].annotate(f"{value:.2e}", (index, value), xytext=(0, 4),
                         textcoords="offset points", ha="center", fontsize=8)
    axes[1].set_xticks(np.arange(len(values)), labels, rotation=18, ha="right")
    axes[1].set_ylabel("operator 2-norm / Frobenius residual")
    axes[1].set_title("Mechanism differences and covariance residuals")
    axes[1].text(
        0.02, 0.98,
        f"min eig(G²PG²)={sandwich_eigs[0]:.3g}\n"
        f"max eig(G²PG²)={sandwich_eigs[-1]:.3g} ≤ 1.6⁴={1.6**4:.4g}\n"
        f"wrong anticommutator min eig={np.linalg.eigvalsh(wrong)[0]:.3g}",
        transform=axes[1].transAxes, va="top", ha="left", fontsize=8,
        bbox={"boxstyle": "round", "facecolor": "white", "alpha": 0.85},
    )
    fig.suptitle("Local Bernstein smear — synthetic 2³ SU(3) CPU mechanism check")
    fig.savefig(out_dir / "local_smear_operator.png", dpi=160)
    plt.close(fig)

    summary = {
        "schema": "optimize-local-learned-smear-diagnostic-v1",
        "classification": "SYNTHETIC_CPU_OPERATOR_MECHANISM_ONLY",
        "grid": [2, 2, 2],
        "color": "SU(3)",
        "seed": SEED,
        "coefficients": COEFFICIENTS.tolist(),
        "fixed_baseline_controls": FIXED_BASELINE.tolist(),
        "local_control_summary": {
            f"D{i}": {"mean": float(mean_controls[i]), "min": float(controls[i].min()),
                      "max": float(controls[i].max())} for i in range(5)
        },
        "P_eigenvalue_ranges": {
            "local": [float(local_eigs[0]), float(local_eigs[-1])],
            "constant_same_mean": [float(mean_eigs[0]), float(mean_eigs[-1])],
            "fixed_degree4": [float(fixed_eigs[0]), float(fixed_eigs[-1])],
        },
        "spectral_norm_differences": {
            "local_vs_constant_same_mean": float(np.linalg.norm(p_local - p_mean, ord=2)),
            "local_vs_fixed_degree4": float(np.linalg.norm(p_local - p_fixed, ord=2)),
        },
        "G2PG2_eigenvalue_range": [float(sandwich_eigs[0]), float(sandwich_eigs[-1])],
        "theoretical_G2PG2_norm_bound_for_unitary_links": 1.6**4,
        "gauge_covariance_residuals": residuals,
        "link_residuals": {
            "max_unitarity_operator_norm": float(unitarity.max()),
            "max_abs_determinant_minus_one": float(determinant.max()),
        },
        "unsandwiched_anticommutator_negative_control": {
            "determinant": float(np.linalg.det(wrong)),
            "minimum_eigenvalue": float(np.linalg.eigvalsh(wrong)[0]),
        },
        "denominator": {"planned": 1, "valid": 1, "failed": 0, "abstained": 0},
        "physical_score": None,
        "certified": False,
        "claims": [
            "finite dense arithmetic on one deterministic synthetic 2^3 SU(3) field",
            "the sampled local operator is positive and below identity within float64 tolerance",
            "gauge covariance is checked numerically under one random local gauge transform",
            "local-vs-constant differences are operator changes, not objective improvement",
        ],
        "not_established": [
            "learned coefficients or held-out generalization",
            "monotone spectral response for spatially varying controls",
            "outward-rounded matrix square roots or link-source error bounds",
            "matrix-free implementation, operation count or GPU performance",
            "physical loss, same-budget D06 comparison or production authorization",
        ],
    }
    (out_dir / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    protocol = {
        "schema": "optimize-local-learned-smear-protocol-v1",
        "source_paths": list(SOURCE_PATHS),
        "grid": [2, 2, 2],
        "link_layout": "(direction,z,y,x,color,color)",
        "field_layout_for_dense_operator": "(z,y,x,color,rhs)",
        "feature": "mean of three normalized real plaquette traces at each site",
        "controls": "sigmoid(intercept_i+slope_i*feature), i=0..3; D4=I",
        "operator": "sum_i sqrt(B_i(Y)) D_i(U) sqrt(B_i(Y))",
        "fixed_baseline_controls": FIXED_BASELINE.tolist(),
        "data_class": "generated synthetic SU(3) links; no external or sealed input",
        "rounding": "NumPy float64/complex128 eigendecomposition; no outward error receipt",
    }
    (out_dir / "protocol.json").write_text(
        json.dumps(protocol, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    source_hashes = {
        name: _sha256(ROOT / name) for name in SOURCE_PATHS
    }
    (out_dir / "source_hashes.json").write_text(
        json.dumps({"sources": source_hashes}, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    snapshot_dir = out_dir / "source_snapshot"
    snapshot_dir.mkdir(exist_ok=True)
    for name in SOURCE_PATHS:
        dest = snapshot_dir / name.replace("/", "__")
        dest.write_bytes((ROOT / name).read_bytes())
    readme = """# Local Bernstein smear CPU mechanism diagnostic

**Classification:** deterministic synthetic CPU mechanism check only. `physical_score=null`; no physical gauge source, sealed split, GPU, QUDA, or production score was read.

![Operator spectra and gauge-covariance residuals](local_smear_operator.png)

The script generates one periodic `2^3` synthetic SU(3) link field and a second copy under one random local SU(3) gauge transformation. The local feature is the site average of the three normalized real plaquette traces. Four bounded sigmoid control fields are constructed from frozen illustrative coefficients and `D4=I`; no parameter fitting occurs. For `Y=I+H/12`, the dense toy implementation evaluates `P_U=sum_i sqrt(B_i(Y)) D_i(U) sqrt(B_i(Y))` and the two-step Gaussian sandwich `G^2 P_U G^2`, with `G=0.4I+1.2Y`.

Text flow: `synthetic SU(3) links -> local plaquette trace -> four bounded controls + D4=I -> dense Bernstein eigendecomposition -> positivity/contraction spectrum -> random gauge transform -> plaquette/control/P covariance residuals -> compare local P with mean-matched and fixed controls -> anticommutator negative control`.

The positive contraction follows algebraically when `0<=D_i<=I` and the Bernstein blocks are positive and sum to identity. Numerics here check one finite toy instance only. Gauge covariance is checked numerically for one transformed field. The mean-matched and fixed-control operator differences are not losses and say nothing about which smear performs better. The included `D=diag(1,0)`, `B=1/2[[1,1],[1,1]]` anticommutator negative control has a negative eigenvalue, illustrating why the symmetric sandwich order matters.

Not established: learned coefficients, physical held-out improvement, spatially varying monotonicity, matrix-free square-root cost, rigorous rounding/source bounds, same-budget optimizer comparison, or GPU behavior. Keep D11 and Optimize `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed inputs closed. Reproduce from the repository root with `python tasks/optimize_gaussian/local_learned_smear_diagnostic.py`.
"""
    (out_dir / "README.md").write_text(readme, encoding="utf-8")
    artifact_names = [
        "README.md", "controls.csv", "local_smear_operator.png", "protocol.json",
        "source_hashes.json", "summary.json",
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
