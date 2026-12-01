"""Independent spatial-stout cross-check on pinned public Q0 link bytes."""
from __future__ import annotations

import csv
import hashlib
import json
import shutil
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scipy

from tasks.wilson_loop.public_selected_config_audit import safe_load_configuration
from tasks.wilson_loop.spatial_stout_cpu import apply_spatial_stout_step
from tasks.wilson_loop.spatial_stout_expm_reference_diagnostic import (
    RHO,
    STEPS,
    TOL,
    explicit_expm_step,
)
from tasks.optimize_gaussian.d11_spectral_fraction_certificate import (
    certify_stored_link_residuals,
)


TASK_DIR = Path(__file__).resolve().parent
ROOT = TASK_DIR.parents[1]
DEFAULT_OUT = TASK_DIR / "spatial_stout_public_expm_20261201_v1"
T_START = 10
T_STOP = 12
TIME_SLICE_COUNT = T_STOP - T_START
SOURCE_PATHS = {
    "diagnostic": "tasks/wilson_loop/spatial_stout_public_expm_diagnostic.py",
    "candidate": "tasks/wilson_loop/spatial_stout_cpu.py",
    "coordinate_expm_reference": "tasks/wilson_loop/spatial_stout_expm_reference_diagnostic.py",
    "public_reader": "tasks/wilson_loop/public_selected_config_audit.py",
    "residual_certificate": "tasks/optimize_gaussian/d11_spectral_fraction_certificate.py",
    "lane_contract": "tasks/wilson_loop/lane_contract_v2.json",
}


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _write_json(path: Path, value: Any) -> None:
    path.write_text(json.dumps(value, indent=2, sort_keys=True,
                               allow_nan=False) + "\n", encoding="utf-8")


def _metrics(candidate: np.ndarray, reference: np.ndarray,
             original: np.ndarray) -> dict[str, float]:
    delta = candidate[:3] - reference[:3]
    frobenius = np.linalg.norm(delta, ord="fro", axis=(-2, -1))
    entry = np.max(np.abs(delta), axis=(-2, -1))
    temporal_candidate = float(np.max(np.abs(candidate[3] - original[3])))
    temporal_reference = float(np.max(np.abs(reference[3] - original[3])))
    identity = np.eye(3, dtype=np.complex128)

    def group_residuals(values: np.ndarray) -> tuple[float, float]:
        spatial = values[:3]
        gram = np.swapaxes(spatial.conj(), -1, -2) @ spatial - identity
        gram_frobenius = np.linalg.norm(gram, ord="fro", axis=(-2, -1))
        determinant = np.abs(np.linalg.det(spatial) - 1.0)
        return float(gram_frobenius.max()), float(determinant.max())

    candidate_gram, candidate_det = group_residuals(candidate)
    reference_gram, reference_det = group_residuals(reference)
    return {
        "max_link_frobenius_difference": float(frobenius.max()),
        "max_matrix_entry_difference": float(entry.max()),
        "max_temporal_change_candidate": temporal_candidate,
        "max_temporal_change_reference": temporal_reference,
        "max_gram_residual_candidate": candidate_gram,
        "max_gram_residual_reference": reference_gram,
        "max_determinant_residual_candidate": candidate_det,
        "max_determinant_residual_reference": reference_det,
    }


def _plot(path: Path, rows: list[dict[str, Any]], input_epsilon: float) -> None:
    steps = [int(row["step"]) for row in rows]
    difference = [float(row["max_link_frobenius_difference"]) for row in rows]
    temporal = [max(float(row["max_temporal_change_candidate"]),
                    float(row["max_temporal_change_reference"])) for row in rows]
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.4), constrained_layout=True)
    axes[0].semilogy(steps, difference, marker="o", linewidth=2,
                     label="candidate vs coordinate/expm")
    axes[0].axhline(TOL, color="#b2182b", linestyle="--", label=f"tolerance {TOL:g}")
    axes[0].set(xlabel="simultaneous stout step", ylabel="maximum spatial-link Frobenius difference",
                title="Public Q0 bytes: independent update agreement")
    axes[0].grid(True, which="both", alpha=0.25)
    axes[0].legend(fontsize=8)

    axes[1].plot(steps, temporal, marker="s", linewidth=2, color="#5c8f72")
    axes[1].set(xlabel="simultaneous stout step", ylabel="maximum temporal-link change",
                title="Temporal links remain unchanged")
    axes[1].ticklabel_format(axis="y", style="sci", scilimits=(0, 0))
    axes[1].grid(True, alpha=0.25)
    fig.suptitle(
        f"Pinned Q0 / t={T_START}:{T_STOP}; stored-link exact epsilon upper={input_epsilon:.2e}",
        fontsize=12,
    )
    fig.savefig(path, dpi=180)
    plt.close(fig)


def build(output: Path = DEFAULT_OUT) -> dict[str, Any]:
    output = output.resolve()
    if output.exists():
        raise FileExistsError(f"refusing to overwrite existing report directory: {output}")
    tensor, source = safe_load_configuration("Q0")
    links = tensor[:, :, :, :, T_START:T_STOP, :, :].copy()
    if links.shape != (4, 16, 16, 16, TIME_SLICE_COUNT, 3, 3):
        raise ValueError("pinned Q0 reader returned an unexpected 2-slice tensor")
    input_link_receipt = certify_stored_link_residuals(links[:3].reshape(-1, 3, 3))
    expected_spatial_links = 3 * 16 * 16 * 16 * TIME_SLICE_COUNT
    if input_link_receipt["link_count"] != expected_spatial_links:
        raise AssertionError("the exact input residual receipt omitted spatial links")
    input_epsilon = float(input_link_receipt["epsilon_binary64_upper"])

    candidate = links.copy()
    reference = links.copy()
    rows: list[dict[str, Any]] = []
    for step in range(1, STEPS + 1):
        candidate = apply_spatial_stout_step(candidate, rho=RHO)
        reference = explicit_expm_step(reference, rho=RHO)
        metrics = _metrics(candidate, reference, links)
        passed = (
            metrics["max_link_frobenius_difference"] <= TOL
            and metrics["max_matrix_entry_difference"] <= TOL
            and metrics["max_temporal_change_candidate"] == 0.0
            and metrics["max_temporal_change_reference"] == 0.0
        )
        rows.append({
            "step": step,
            **metrics,
            "pass_comparison_tolerance": passed,
            "planned": 1,
            "valid": int(passed),
            "failed": int(not passed),
            "abstained": 0,
        })
    if not all(row["pass_comparison_tolerance"] for row in rows):
        raise ArithmeticError("public-byte candidate/reference comparison exceeded tolerance")

    output.mkdir(parents=True)
    snapshot_dir = output / "source_snapshot"
    snapshot_dir.mkdir()
    source_hashes: dict[str, str] = {}
    for name, relative in SOURCE_PATHS.items():
        source_path = ROOT / relative
        snapshot = snapshot_dir / f"{name}{Path(relative).suffix}"
        shutil.copyfile(source_path, snapshot)
        source_hashes[relative] = _sha256(source_path)
        if _sha256(snapshot) != source_hashes[relative]:
            raise AssertionError(f"source snapshot hash mismatch: {relative}")
    _write_json(output / "source_hashes.json", source_hashes)
    _plot(output / "public_q0_expm_crosscheck.png", rows, input_epsilon)
    with (output / "step_diagnostics.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    summary = {
        "schema": "wilson-public-q0-spatial-stout-expm-crosscheck-v1",
        "classification": "PUBLIC_SELECTED_CONFIGURATION_CPU_CROSSCHECK_ONLY",
        "status": "PASS_IMPLEMENTATION_CROSSCHECK_NOT_PHYSICS",
        "source": source,
        "selection": {
            "configuration": "LATTICE2025 Q0 / configuration 282 / Q=0",
            "topology_selected": True,
            "gauge_only": True,
            "tensor_axes": "U[direction,x,y,z,t,color,color]",
            "selected_times": list(range(T_START, T_STOP)),
            "shape_xyzt": [16, 16, 16, TIME_SLICE_COUNT],
            "time_slices_are_not_independent_samples": True,
        },
        "algorithm": {
            "rho": RHO,
            "steps": STEPS,
            "candidate": "np.roll spatial staples + Hermitian eigh exponential",
            "reference": "nested-coordinate staple paths + scipy.linalg.expm",
            "scipy_runtime": scipy.__version__,
            "repository_scipy_pin": "1.18.1",
            "comparison_tolerance": TOL,
            "updated_spatial_links_per_step": expected_spatial_links,
            "planned_link_step_comparisons": expected_spatial_links * STEPS,
        },
        "input_stored_link_residual": {
            "planned_valid_failed_abstained": [expected_spatial_links, expected_spatial_links, 0, 0],
            "epsilon_binary64_upper": input_epsilon,
            "epsilon_upper_fraction": input_link_receipt["epsilon_upper_fraction"],
            "determinant_su3_certified": False,
        },
        "steps": rows,
        "denominators": {
            "step_comparisons_planned_valid_failed_abstained": [
                STEPS, sum(row["valid"] for row in rows),
                sum(row["failed"] for row in rows), sum(row["abstained"] for row in rows),
            ],
            "link_step_comparisons_planned_valid_failed_abstained": [
                expected_spatial_links * STEPS,
                expected_spatial_links * STEPS,
                0,
                0,
            ],
            "production_source_or_kernel_authorization": [1, 0, 0, 1],
        },
        "status_boundary": {
            "C_estimand": "finite-T Creutz",
            "F_estimand": "ground-state static force",
            "task": "NOT_READY/UNCERTIFIED",
            "F": "GROUND_STATE_FORCE_UNCERTIFIED",
            "physical_score": None,
            "sealed_data_access": "none",
        },
        "limits": [
            "Q0 is a topology-selected public quenched gauge-only development fixture, not the ordered target Markov chain",
            "agreement with an independent mathematical reference does not establish equivalence to the production exporter or production stout kernel",
            "two neighboring time slices are spatially updated independently and do not count as independent samples",
            "measured Gram and determinant residuals inherit input stored-link imperfections; this diagnostic does not assert exact SU(3) provenance",
            "no ensemble estimator, MBB coverage, precision gate, F spectral/thermal/mixed contamination, or physical score is produced",
        ],
    }
    _write_json(output / "summary.json", summary)
    _write_json(output / "protocol.json", {
        "source_path": source["input_path"],
        "source_sha256": source["input_sha256"],
        "selected_times": list(range(T_START, T_STOP)),
        "shape_xyzt": [16, 16, 16, TIME_SLICE_COUNT],
        "rho": RHO,
        "steps": STEPS,
        "candidate": "tasks/wilson_loop/spatial_stout_cpu.py",
        "reference": "explicit_expm_step in tasks/wilson_loop/spatial_stout_expm_reference_diagnostic.py",
        "source_axes_to_candidate_axes": "already (direction,x,y,z,t,color,color); no permutation",
        "boundary": "periodic spatial shifts as implemented by candidate; time slices are not shifted",
        "tolerance": TOL,
        "production_inference": "forbidden by evidence class",
    })
    readme = f"""# Public Q0 spatial stout candidate/reference cross-check

**Classification: public selected-configuration CPU implementation check.** The allow-listed reader authenticated the pinned Q0 archive (`{source['input_sha256']}`), then this diagnostic selected two adjacent source time slices `t={T_START},{T_START + 1}`. For each slice it uses the complete `16³` volume and all three spatial directions: **{expected_spatial_links} links per step**, not a local patch.

![Candidate/reference agreement on public Q0 bytes](public_q0_expm_crosscheck.png)

The existing `np.roll`/Hermitian-eigensolver candidate is compared after each of **{STEPS}** full simultaneous stout steps (`rho={RHO}`) against the independent nested-coordinate staple implementation using `scipy.linalg.expm`. The per-step maximum link Frobenius and matrix-entry differences remain below `{TOL:g}`; temporal links are bytewise unchanged in both paths. Step planned/valid/failed/abstained=`{STEPS}/{sum(row['valid'] for row in rows)}/{sum(row['failed'] for row in rows)}/{sum(row['abstained'] for row in rows)}`; link-step comparison denominator=`{expected_spatial_links * STEPS}/{expected_spatial_links * STEPS}/0/0`. The stored input link residual certificate has epsilon upper `{input_epsilon:.12e}`; this is not an exact SU(3) determinant certificate.

Text flow: `pinned public Q0 bytes -> select complete spatial t=10,11 slices -> exact stored-link residual receipt -> roll/eigh stout candidate || coordinate/expm reference -> five per-step comparisons -> stop before ensemble or production inference`.

## What this advances and what stays open

This binds the independent stout formula/exponential cross-check to real public stored links over full spatial volumes, complementing the existing Q0/Q2/Q8 candidate-only stout loop report and the earlier synthetic `2×3×2×2` expm screen. The two time slices are adjacent pieces of a single topology-selected gauge configuration; they are not independent chain samples. This result does not authenticate a production stout exporter/kernel, ordered `N_t=16` configuration IDs, finite-T Creutz coverage/precision, or Lane F's matched-geometry spectrum, thermal/mixed contamination, positive-force reference and force-unit budget. No training, GPU, QUDA, sealed data, or physical score is involved. Keep C/F `NOT_READY/UNCERTIFIED`, F=`GROUND_STATE_FORCE_UNCERTIFIED`, and `physical_score=null`.

Repository requirements pin SciPy `1.18.1`; this run records runtime `{scipy.__version__}`. Reproduce with `python -m tasks.wilson_loop.spatial_stout_public_expm_diagnostic`; output creation is no-clobber.
"""
    (output / "README.md").write_text(readme, encoding="utf-8")
    artifacts = {
        path.relative_to(output).as_posix(): _sha256(path)
        for path in sorted(output.rglob("*")) if path.is_file()
    }
    _write_json(output / "artifact_hashes.json", artifacts)
    return summary


def main() -> None:
    summary = build()
    print(json.dumps({
        "status": summary["status"],
        "source_sha256": summary["source"]["input_sha256"],
        "epsilon_upper": summary["input_stored_link_residual"]["epsilon_binary64_upper"],
        "steps": summary["steps"],
        "denominators": summary["denominators"],
        "physical_score": None,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
