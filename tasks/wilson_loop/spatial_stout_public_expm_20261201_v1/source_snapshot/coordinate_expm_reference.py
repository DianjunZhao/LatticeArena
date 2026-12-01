"""Cross-check spatial stout with explicit coordinates and SciPy's expm.

This is a deterministic small-lattice CPU implementation check. It reads no
gauge configurations and does not establish production-kernel equivalence.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import itertools
import json
import math
import shutil
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scipy
from scipy.linalg import expm

from tasks.wilson_loop.spatial_stout_cpu import apply_spatial_stout_step


TASK = Path(__file__).resolve().parent
ROOT = TASK.parents[1]
DEFAULT_OUT = TASK / "spatial_stout_expm_reference_20261201_v1"
SCHEMA = "wilson-spatial-stout-explicit-expm-reference-v1"
SEED = 20261201
SHAPE_XYZT = (2, 3, 2, 2)
RHO = 0.10
STEPS = 5
TOL = 5e-12


def _shift(coord: tuple[int, int, int, int], direction: int, amount: int,
           shape: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
    result = list(coord)
    result[direction] = (result[direction] + amount) % shape[direction]
    return tuple(result)


def _random_su3(rng: np.random.Generator) -> np.ndarray:
    matrix = (rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))) / math.sqrt(2.0)
    q, _ = np.linalg.qr(matrix)
    q *= np.exp(-1j * np.angle(np.linalg.det(q)) / 3.0)
    return q


def _random_field() -> np.ndarray:
    rng = np.random.default_rng(SEED)
    links = np.empty((4, *SHAPE_XYZT, 3, 3), dtype=np.complex128)
    for direction in range(4):
        for coord in itertools.product(*(range(n) for n in SHAPE_XYZT)):
            links[(direction, *coord)] = _random_su3(rng)
    return links


def explicit_expm_step(links: np.ndarray, rho: float) -> np.ndarray:
    """Reference Eqs. (1)-(3): scalar coordinates and generic matrix expm."""
    shape = tuple(int(value) for value in links.shape[1:5])
    identity = np.eye(3, dtype=np.complex128)
    result = links.copy()
    for mu in range(3):
        for x in itertools.product(*(range(n) for n in shape)):
            staple = np.zeros((3, 3), dtype=np.complex128)
            for nu in range(3):
                if nu == mu:
                    continue
                x_plus_nu = _shift(x, nu, +1, shape)
                x_plus_mu = _shift(x, mu, +1, shape)
                x_minus_nu = _shift(x, nu, -1, shape)
                x_minus_nu_plus_mu = _shift(x_minus_nu, mu, +1, shape)

                forward = (
                    links[(nu, *x)]
                    @ links[(mu, *x_plus_nu)]
                    @ links[(nu, *x_plus_mu)].conj().T
                )
                backward = (
                    links[(nu, *x_minus_nu)].conj().T
                    @ links[(mu, *x_minus_nu)]
                    @ links[(nu, *x_minus_nu_plus_mu)]
                )
                staple += rho * (forward + backward)

            u_mu = links[(mu, *x)]
            omega = staple @ u_mu.conj().T
            anti = omega.conj().T - omega
            q = 0.5j * (anti - (np.trace(anti) / 3.0) * identity)
            result[(mu, *x)] = expm(1j * q) @ u_mu
    return result


def _matrix_residuals(links: np.ndarray) -> tuple[float, float]:
    max_gram = 0.0
    max_det = 0.0
    identity = np.eye(3, dtype=np.complex128)
    for mu in range(3):
        for coord in itertools.product(*(range(n) for n in links.shape[1:5])):
            u = links[(mu, *coord)]
            max_gram = max(max_gram, float(np.linalg.norm(u.conj().T @ u - identity, ord="fro")))
            max_det = max(max_det, float(abs(np.linalg.det(u) - 1.0)))
    return max_gram, max_det


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _write_json(path: Path, value: Any) -> None:
    path.write_text(json.dumps(value, indent=2, sort_keys=True,
                               allow_nan=False) + "\n", encoding="utf-8")


def _plot(path: Path, rows: list[dict[str, Any]]) -> None:
    steps = [int(row["step"]) for row in rows]
    difference = [float(row["max_link_frobenius_difference"]) for row in rows]
    gram = [float(row["max_spatial_gram_residual_expm"]) for row in rows]
    det = [float(row["max_spatial_determinant_residual_expm"]) for row in rows]
    fig, axes = plt.subplots(1, 2, figsize=(11.6, 4.8), constrained_layout=True)
    axes[0].semilogy(steps, difference, marker="o", linewidth=2,
                     label="roll/eigh candidate vs coordinate/expm")
    axes[0].axhline(TOL, color="#b2182b", linestyle="--", label=f"acceptance tol {TOL:g}")
    axes[0].set(xlabel="simultaneous stout step", ylabel="max link Frobenius difference",
                title="Independent coordinate + expm cross-check")
    axes[0].grid(True, which="both", alpha=0.25)
    axes[0].legend(fontsize=8)

    axes[1].semilogy(steps, gram, marker="o", label=r"max $||U^\dagger U-I||_F$")
    axes[1].semilogy(steps, det, marker="s", label=r"max $|\det U-1|$")
    axes[1].axhline(TOL, color="#b2182b", linestyle="--", label=f"acceptance tol {TOL:g}")
    axes[1].set(xlabel="simultaneous stout step", ylabel="maximum spatial-link residual",
                title="Group residuals: explicit/expm reference")
    axes[1].grid(True, which="both", alpha=0.25)
    axes[1].legend(fontsize=8)
    fig.suptitle("Deterministic SU(3) small-lattice CPU development check", fontsize=12)
    fig.savefig(path, dpi=180)
    plt.close(fig)


def build(output: Path) -> dict[str, Any]:
    if output.exists():
        raise FileExistsError(f"refusing to overwrite existing report directory: {output}")
    output.mkdir(parents=True)
    snapshots = output / "source_snapshot"
    snapshots.mkdir()
    shutil.copy2(Path(__file__), snapshots / Path(__file__).name)
    candidate_path = TASK / "spatial_stout_cpu.py"
    shutil.copy2(candidate_path, snapshots / candidate_path.name)
    requirements_path = ROOT / "requirements.txt"
    shutil.copy2(requirements_path, snapshots / requirements_path.name)

    protocol = {
        "schema": f"{SCHEMA}-protocol-v1",
        "shape_xyzt": list(SHAPE_XYZT),
        "input": "deterministic random SU(3) links; no gauge files read",
        "seed": SEED,
        "boundary": "periodic in x,y,z,t",
        "rho_spatial": RHO,
        "steps": STEPS,
        "spatial_only": True,
        "temporal_links": "copied unchanged",
        "candidate": "np.roll staples + Hermitian eigh matrix exponential",
        "reference": "nested scalar-coordinate staples + scipy.linalg.expm",
        "tolerance": TOL,
        "scipy_runtime": scipy.__version__,
        "pinned_scipy_requirement": "1.18.1 (repository requirements.txt)",
        "estimand_scope": "implementation equivalence only; no C/F physics inference",
    }
    _write_json(output / "protocol.json", protocol)

    initial = _random_field()
    candidate = initial.copy()
    reference = initial.copy()
    rows: list[dict[str, Any]] = []
    for step in range(1, STEPS + 1):
        candidate = apply_spatial_stout_step(candidate, rho=RHO)
        reference = explicit_expm_step(reference, rho=RHO)
        max_frob = 0.0
        max_abs = 0.0
        for mu in range(3):
            for coord in itertools.product(*(range(n) for n in SHAPE_XYZT)):
                delta = candidate[(mu, *coord)] - reference[(mu, *coord)]
                max_frob = max(max_frob, float(np.linalg.norm(delta, ord="fro")))
                max_abs = max(max_abs, float(np.max(np.abs(delta))))
        temporal_candidate_delta = float(np.max(np.abs(candidate[3] - initial[3])))
        temporal_reference_delta = float(np.max(np.abs(reference[3] - initial[3])))
        gram, determinant = _matrix_residuals(reference)
        passed = (max_frob <= TOL and max_abs <= TOL
                  and temporal_candidate_delta == 0.0
                  and temporal_reference_delta == 0.0
                  and gram <= TOL and determinant <= TOL)
        rows.append({
            "step": step,
            "max_link_frobenius_difference": max_frob,
            "max_matrix_entry_difference": max_abs,
            "max_temporal_change_candidate": temporal_candidate_delta,
            "max_temporal_change_reference": temporal_reference_delta,
            "max_spatial_gram_residual_expm": gram,
            "max_spatial_determinant_residual_expm": determinant,
            "pass_tolerance": passed,
            "planned": 1,
            "valid": int(passed),
            "failed": int(not passed),
            "abstained": 0,
        })
    with (output / "step_diagnostics.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    _plot(output / "independent_expm_crosscheck.png", rows)

    source_files = {
        "spatial_stout_expm_reference_diagnostic.py": _sha(Path(__file__)),
        "spatial_stout_cpu.py": _sha(candidate_path),
        "requirements.txt": _sha(requirements_path),
    }
    all_passed = all(row["pass_tolerance"] for row in rows)
    summary = {
        "schema": SCHEMA,
        "classification": "CPU_IMPLEMENTATION_CROSSCHECK_ONLY",
        "shape_xyzt": list(SHAPE_XYZT),
        "seed": SEED,
        "rho": RHO,
        "steps": STEPS,
        "tolerance": TOL,
        "scipy_runtime": scipy.__version__,
        "max_link_frobenius_difference": max(row["max_link_frobenius_difference"] for row in rows),
        "max_matrix_entry_difference": max(row["max_matrix_entry_difference"] for row in rows),
        "max_temporal_change": max(max(row["max_temporal_change_candidate"],
                                       row["max_temporal_change_reference"]) for row in rows),
        "max_spatial_gram_residual_expm": max(row["max_spatial_gram_residual_expm"] for row in rows),
        "max_spatial_determinant_residual_expm": max(row["max_spatial_determinant_residual_expm"] for row in rows),
        "denominators": {
            "per_step": {"planned": STEPS, "valid": sum(row["valid"] for row in rows),
                         "failed": sum(row["failed"] for row in rows), "abstained": 0},
            "physical_source_or_kernel_authorization": {"planned": 1, "valid": 0,
                                                        "failed": 0, "abstained": 1},
        },
        "source_hashes_sha256": source_files,
        "status": {
            "C_estimand": "finite-T Creutz chi(2,5)",
            "F_estimand": "absolute ground-state static force",
            "task": "NOT_READY/UNCERTIFIED",
            "F": "GROUND_STATE_FORCE_UNCERTIFIED",
            "physical_score": None,
            "sealed_data_access": "none",
        },
        "validity": [
            "This checks the same Morningstar-Peardon update formula using distinct coordinate and matrix-exponential implementations.",
            "The synthetic 2x3x2x2 periodic SU(3) field is not production data.",
            "It does not establish equivalence to the production exporter/kernel, target Nt=16 chain, MBB coverage, or C precision gate.",
            "It does not supply F-lane Nt=16/32 correlation matrices, contamination bounds, positive force reference, or error budget.",
            "Runtime SciPy version is recorded; requirements.txt pins 1.18.1.",
        ],
    }
    _write_json(output / "summary.json", summary)

    readme = f"""# Spatial stout independent CPU reference check

**Development check only.** This compares the existing `np.roll` / Hermitian-eigensolver implementation with a separate nested-coordinate implementation using `scipy.linalg.expm`. No gauge configurations, target Wilson measurements, GPU, QUDA, or sealed inputs are read. The task remains `NOT_READY/UNCERTIFIED`; F remains `GROUND_STATE_FORCE_UNCERTIFIED` and `physical_score=null`.

## Frozen numerical setup

- Lattice: periodic `2×3×2×2` in `(x,y,z,t)`, all link matrices `SU(3)`.
- Field seed: `{SEED}`; spatial stout weight `rho={RHO}`; `{STEPS}` simultaneous steps.
- Spatial directions only are updated; time links are copied unchanged.
- Candidate: vectorized staple shifts with `np.roll`, `Q` Hermitian eigendecomposition for `exp(iQ)`.
- Reference: explicit coordinate lookup for every staple leg, `scipy.linalg.expm(iQ)`.
- Acceptance tolerance: `{TOL:g}` for max link Frobenius and matrix-entry difference, Gram residual, and determinant residual.
- Runtime SciPy: `{scipy.__version__}`; repository requirement pin: `scipy==1.18.1`.

The implemented staple and update convention follows Morningstar and Peardon, Eqs. (1)–(3):

```text
C_mu(x) = sum_{{nu != mu}} rho_mu,nu [ U_nu(x) U_mu(x+nu) U_nu†(x+mu)
                                   + U_nu†(x-nu) U_mu(x-nu) U_nu(x-nu+mu) ]
Omega_mu = C_mu U_mu†
Q_mu = i/2 (Omega_mu†-Omega_mu) - i/(2N) Tr(Omega_mu†-Omega_mu)
U_mu' = exp(i Q_mu) U_mu
```

Source: [Morningstar & Peardon, *Analytic Smearing of SU(3) Link Variables in Lattice QCD*, arXiv:hep-lat/0311018](https://arxiv.org/abs/hep-lat/0311018).

## Result

Across the five consecutive updates, maximum candidate/reference link Frobenius difference was `{summary['max_link_frobenius_difference']:.6e}`; maximum matrix-entry difference was `{summary['max_matrix_entry_difference']:.6e}`. The reference kept temporal links fixed with maximum change `{summary['max_temporal_change']:.1e}`. Its worst spatial Gram and determinant residuals were `{summary['max_spatial_gram_residual_expm']:.6e}` and `{summary['max_spatial_determinant_residual_expm']:.6e}`. Per-step denominator: `{STEPS}/{summary['denominators']['per_step']['valid']}/{summary['denominators']['per_step']['failed']}/0` (planned/valid/failed/abstained).

![Stepwise comparison of the two stout implementations](independent_expm_crosscheck.png)

## Boundary and next action

This is stronger than a staple-only comparison because it independently recomputes both staple paths and the matrix exponential through five nonlinear steps. It remains a second CPU implementation of the same formula, not a production-kernel receipt. The next C-lane action is to compare the exact production/exporter kernel, ordered link convention, and update schedule against this reference on a small authorized source snapshot; only then bind a target `Nt=16` ordered chain and run the frozen MBB/coverage/precision procedure. F remains separate and needs matched `Nt=16/32` correlation matrices, reviewed q/h/x contamination bounds, positive force lower bound, and the frozen error budget. Topology-selected `Nt=32` public configurations and this synthetic patch cannot supply those inputs.

Reproduce from repository root:

```bash
python -m tasks.wilson_loop.spatial_stout_expm_reference_diagnostic \\
  --output tasks/wilson_loop/spatial_stout_expm_reference_20261201_v1
```

The source snapshots (including the dependency pin), protocol, step-level CSV, summary, plot, and SHA-256 artifact manifest are included in this directory.
"""
    (output / "README.md").write_text(readme, encoding="utf-8")

    artifact_hashes = {}
    for path in sorted(output.rglob("*")):
        if path.is_file() and path.name != "artifact_hashes.json":
            artifact_hashes[path.relative_to(output).as_posix()] = _sha(path)
    _write_json(output / "artifact_hashes.json", {
        "schema": f"{SCHEMA}-artifact-hashes-v1",
        "files": artifact_hashes,
    })
    if not all_passed:
        raise ArithmeticError("independent stout/expm cross-check exceeded the frozen tolerance")
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    summary = build(args.output)
    print(json.dumps({
        "report": str(args.output),
        "max_link_frobenius_difference": summary["max_link_frobenius_difference"],
        "max_matrix_entry_difference": summary["max_matrix_entry_difference"],
        "per_step_denominator": summary["denominators"]["per_step"],
        "physical_status": summary["status"],
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
