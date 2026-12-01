"""Exact-dyadic matrix-free Clenshaw check on a periodic subcube of public Q0 links."""
from __future__ import annotations

import hashlib
import json
import shutil
from fractions import Fraction
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tasks.optimize_gaussian.d11_matrix_free_clenshaw_rounding import (
    audit_matrix_free_hopping_clenshaw,
    to_jsonable_complex_audit,
)
from tasks.optimize_gaussian.d11_spectral_fraction_certificate import (
    certify_stored_link_residuals,
)
from tasks.wilson_loop.public_selected_config_audit import safe_load_configuration


TASK_DIR = Path(__file__).resolve().parent
ROOT = TASK_DIR.parents[1]
DEFAULT_OUT = TASK_DIR / "d11_public_subset_matrix_free_20261201_v1"
CONTROL_POINTS = [0.2, 0.4, 0.6, 0.8, 1.0]
SOURCE_PATHS = {
    "diagnostic": "tasks/optimize_gaussian/d11_public_subset_matrix_free_diagnostic.py",
    "matrix_free_audit": "tasks/optimize_gaussian/d11_matrix_free_clenshaw_rounding.py",
    "spectral_certificate": "tasks/optimize_gaussian/d11_spectral_fraction_certificate.py",
    "clenshaw_bound": "tasks/optimize_gaussian/d11_clenshaw_rounding_bound.py",
    "chebyshev_baseline": "tasks/optimize_gaussian/chebyshev_baseline.py",
    "kernels": "tasks/optimize_gaussian/kernels.py",
    "features": "tasks/optimize_gaussian/features.py",
    "public_reader": "tasks/wilson_loop/public_selected_config_audit.py",
}
ORIGIN_XYZT = (2, 13, 11, 10)
PATCH_SHAPE_ZYX = (2, 2, 2)
FIELD_SEED = 20261202
CPU_RESIDUAL_CAP = 1e-7


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _write_json(path: Path, payload: Any) -> None:
    path.write_text(json.dumps(payload, indent=2, sort_keys=True,
                               allow_nan=False) + chr(10), encoding="utf-8")


def _plot(path: Path, audit: dict[str, Any]) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.3), constrained_layout=True)
    actual = float(audit["actual_error_norm_upper"])
    total = float(audit["total_error_bound"])
    labels = ["exact output" + chr(10) + "difference",
              "propagated" + chr(10) + "upper bound"]
    axes[0].bar(labels, [actual, total], color=["#3982a8", "#bd684a"])
    axes[0].set_yscale("log")
    axes[0].set_ylabel("L2 norm")
    axes[0].set_title("Stored binary64 inputs, exact dyadic comparison")
    axes[0].grid(axis="y", alpha=0.25)
    axes[0].text(0, actual * 1.25, f"{actual:.2e}", ha="center", fontsize=9)
    axes[0].text(1, total * 0.62, f"{total:.2e}", ha="center", va="center",
                 fontsize=9, color="white", fontweight="bold")

    contributions = [float(value) for value in audit["step_error_contributions"]]
    axes[1].bar(np.arange(len(contributions)), contributions, color="#627f58")
    axes[1].set_yscale("log")
    axes[1].set_xticks(np.arange(len(contributions)), [f"k={k}" for k in range(len(contributions))])
    axes[1].set_xlabel("Clenshaw recurrence degree")
    axes[1].set_ylabel("propagated local-error contribution")
    axes[1].set_title("Exact-dyadic recurrence error budget")
    axes[1].grid(axis="y", alpha=0.25)
    fig.suptitle("Q0-derived 2×2×2 periodic patch; not the full production operator")
    fig.savefig(path, dpi=170)
    plt.close(fig)


def build(output: Path = DEFAULT_OUT) -> dict[str, Any]:
    output = output.resolve()
    if output.exists():
        raise FileExistsError(f"refusing to overwrite existing report directory: {output}")

    tensor, source = safe_load_configuration("Q0")
    x, y, z, t = ORIGIN_XYZT
    links = tensor[:3, x:x + 2, y:y + 2, z:z + 2, t, :, :].transpose(0, 3, 2, 1, 4, 5).copy()
    if links.shape != (3, *PATCH_SHAPE_ZYX, 3, 3):
        raise AssertionError("subcube link layout changed")
    link_residual = certify_stored_link_residuals(links.reshape(-1, 3, 3))
    if link_residual["link_count"] != 24:
        raise AssertionError("the 2^3 patch must contain exactly 24 spatial links")
    epsilon = Fraction(link_residual["epsilon_upper_fraction"])
    if Fraction.from_float(CPU_RESIDUAL_CAP) < epsilon:
        raise ValueError("selected public links exceed the configured CPU consumer cap")

    rng = np.random.default_rng(FIELD_SEED)
    field = (rng.normal(size=(2, 2, 2, 3, 1))
             + 1j * rng.normal(size=(2, 2, 2, 3, 1))).astype(np.complex128)
    audit = audit_matrix_free_hopping_clenshaw(
        CONTROL_POINTS, links, field,
        unitarity_residual_bound=CPU_RESIDUAL_CAP,
    )
    if not audit["error_identity_verified"] or not audit["bound_contains_exact_output"]:
        raise ArithmeticError("exact-dyadic matrix-free Clenshaw audit did not verify its checks")

    output.mkdir(parents=True)
    snapshot_dir = output / "source_snapshot"
    snapshot_dir.mkdir()
    for name, relative in SOURCE_PATHS.items():
        shutil.copyfile(ROOT / relative, snapshot_dir / f"{name}.py")
    _plot(output / "matrix_free_clenshaw_error.png", audit)

    summary = {
        "schema": "d11-public-link-derived-periodic-subcube-matrix-free-clenshaw-v1",
        "status": audit["status"],
        "physical_status": "NOT_READY/UNCERTIFIED",
        "physical_score": None,
        "source": source,
        "patch": {
            "origin_xyzt": list(ORIGIN_XYZT),
            "shape_zyx": list(PATCH_SHAPE_ZYX),
            "tensor_axes": "U[mu,x,y,z,t,color,color] -> links[mu,z,y,x,color,color]",
            "selected_time_slice": t,
            "local_periodic_boundary": True,
            "local_periodic_boundary_is_not_the_original_16x16x16_boundary": True,
            "operator_dimension": audit["operator_dimension"],
            "spatial_links_planned_valid_failed_abstained": [24, 24, 0, 0],
        },
        "exact_link_residual": link_residual,
        "cpu_consumer_residual_cap": CPU_RESIDUAL_CAP,
        "controls": CONTROL_POINTS,
        "field_seed": FIELD_SEED,
        "audit": to_jsonable_complex_audit(audit),
        "limits": [
            "this is a periodic 2^3 operator assembled from selected public Q0 stored links, not a restriction of the full 16^3 operator because patch boundary neighbors are wrapped locally",
            "the exact residual covers the selected 24 stored spatial links; the caller cap is checked against that receipt but is not a full production reader receipt",
            "the audit covers the current NumPy matrix-free stencil and degree-4 Clenshaw recurrence only; outer G^2, GPU/MPI, production source authorization, and physical score are excluded",
        ],
    }
    _write_json(output / "summary.json", summary)
    protocol = {
        "source_path": source["input_path"],
        "source_sha256": source["input_sha256"],
        "pinned_configuration": "LATTICE2025 Q0 / configuration 282 / Q=0",
        "patch_origin_xyzt": list(ORIGIN_XYZT),
        "patch_shape_zyx": list(PATCH_SHAPE_ZYX),
        "field_seed": FIELD_SEED,
        "controls": CONTROL_POINTS,
        "cpu_consumer_residual_cap": CPU_RESIDUAL_CAP,
        "operator": "X=(apply_kernel(I)-I)/6; exact target X assembled from the same selected stored link values; local (z,y,x) periodic shifts",
        "rounding_semantics": "stored binary64 complex components interpreted as exact dyadic real/imaginary parts; per-step residuals measured against exact Fraction recurrence",
        "physical_score": None,
    }
    _write_json(output / "protocol.json", protocol)
    actual = float(audit["actual_error_norm_upper"])
    upper = float(audit["total_error_bound"])
    readme = f"""# D11 exact matrix-free Clenshaw audit on a Q0-derived patch

**CPU arithmetic development only.** The source is the pinned, allow-listed LATTICE2025 Q0 tensor (configuration 282, Q=0), not a task-authorized Optimize ensemble. The diagnostic takes the 2×2×2 spatial patch at source `(x,y,z,t)={ORIGIN_XYZT}` and uses it as its own periodic lattice. That local wrap means it is a real-byte arithmetic fixture, not the actual full-lattice operator restriction.

![Exact matrix-free Clenshaw error and bound](matrix_free_clenshaw_error.png)

The patch contains 24 stored spatial links. Their components are interpreted as exact binary64 dyadic values; the worst-link spectral residual upper bound is `{float(epsilon):.12e}`. This is below the consumer cap `{CPU_RESIDUAL_CAP:.1e}`, passed explicitly to the CPU link validator. A deterministic complex field (seed `{FIELD_SEED}`) is filtered with degree-4 controls `{CONTROL_POINTS}`. The exact rational matrix assembled from the same stored links is Hermitian; the instrumented CPU recurrence matches the existing helper output exactly, and its exact-dyadic error identity and propagated norm bound both verify. The exact output-difference norm upper is `{actual:.6e}` and the recurrence-plus-coefficient bound is `{upper:.6e}`.

Text flow: `pinned Q0 source hash -> select 24 link bytes around the known worst-link location -> exact stored-link residual receipt -> explicit CPU residual cap -> matrix-free NumPy Clenshaw -> exact Fraction error identity + norm enclosure -> stop before full-lattice/production claim`.

## Boundary and next work

This advances the matrix-free arithmetic exercise from hand-built SU(3) fixtures to a patch of actual public stored link values. It does **not** certify the original `16^3` operator: the selected patch uses local periodic wrapping, and its values are not an ordered sample. The source is topology-selected `Nt=32` gauge-only data, not a production D11 RunSpec. The diagnostic also excludes both outer `G^2` applications, GPU/MPI backend differences, independent SU(3)/source authorization review, and the same-budget trainable-W/SLSQP/degree-4 comparison. `physical_score=null`; Optimize remains `NOT_READY/UNCERTIFIED`; sealed inputs remain closed.

Next, bind the complete permitted source snapshot and ordered production link IDs; do not extrapolate this 24-link receipt to other sites. Then extend exact residual propagation to the full matrix-free source under its actual boundary contract and include pre/post `G^2` errors before any three-arm comparison. Reproduce with `python -m tasks.optimize_gaussian.d11_public_subset_matrix_free_diagnostic`; the output path is no-clobber.
"""
    (output / "README.md").write_text(readme, encoding="utf-8")

    hashes = {
        path.relative_to(output).as_posix(): _sha256(path)
        for path in sorted(output.rglob("*")) if path.is_file()
    }
    _write_json(output / "artifact_hashes.json", hashes)
    return summary


def main() -> None:
    summary = build()
    print(json.dumps({
        "status": summary["status"],
        "patch": summary["patch"],
        "epsilon": summary["exact_link_residual"]["epsilon_binary64_upper"],
        "actual_error_upper": summary["audit"]["actual_error_norm_upper"],
        "total_error_bound": summary["audit"]["total_error_bound"],
        "physical_score": None,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
