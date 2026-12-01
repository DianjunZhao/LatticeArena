"""Synthetic link-to-epsilon-to-spectral-guard diagnostic for D11."""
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

from tasks.optimize_gaussian.d11_spectral_fraction_certificate import (
    build_d11_fraction_certificate,
    certify_stored_link_residuals,
)


TASK_DIR = Path(__file__).resolve().parent
ROOT = TASK_DIR.parents[1]
DEFAULT_OUT = TASK_DIR / "d11_link_residual_20261201_v2"
SOURCE_PATHS = {
    "diagnostic": "tasks/optimize_gaussian/d11_link_residual_pipeline_diagnostic.py",
    "certificate": "tasks/optimize_gaussian/d11_spectral_fraction_certificate.py",
    "baseline": "tasks/optimize_gaussian/chebyshev_baseline.py",
    "test": "tests/test_optimize_d11_spectral_fraction_certificate.py",
}


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _write_json(path: Path, value: Any) -> None:
    path.write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n",
                    encoding="utf-8")


def _fixtures() -> list[dict[str, Any]]:
    identity = np.eye(3, dtype=np.complex128)
    permutation = np.asarray(
        [[0, 1, 0], [-1, 0, 0], [0, 0, 1]], dtype=np.complex128,
    )
    shear = np.eye(3, dtype=np.complex128)
    shear[0, 1] = 1j * 1e-3
    scale = float(np.sqrt(1.001))
    scaled = np.diag([scale, 1.0, 1.0]).astype(np.complex128)
    cases = []
    for name, matrix in (
        ("identity_exact", identity),
        ("permutation_exact", permutation),
        ("complex_shear_binary64", shear),
        ("diagonal_scale_binary64", scaled),
    ):
        cases.append({
            "name": name,
            "real": matrix.real.tolist(),
            "imag": matrix.imag.tolist(),
            "interpretation": "stored float64 components are exact dyadic inputs",
        })
    return cases


def _plot(output: Path, rows: list[dict[str, Any]]) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(14.2, 4.8))
    fig.subplots_adjust(left=0.065, right=0.99, bottom=0.27, top=0.82, wspace=0.34)
    x = np.arange(len(rows))
    labels = [row["case"].replace("_", "\n") for row in rows]
    epsilon = [row["epsilon_binary64_upper"] for row in rows]
    b0 = [row["minimum_b0_binary64_ceiling"] for row in rows]
    norm = [row["sandwich_operator_norm_binary64_upper"] for row in rows]
    colors = ["#559a77", "#559a77", "#3b77a8", "#d49b4a"]
    axes[0].bar(x, epsilon, color=colors)
    axes[0].set_xticks(x, labels)
    axes[0].set_ylabel("outward ε upper bound")
    axes[0].set_title("Exact dyadic Gram residual")
    axes[0].grid(axis="y", alpha=0.25)
    for index, value in enumerate(epsilon):
        axes[0].annotate(f"{value:.3g}", (index, value), xytext=(0, 4),
                         textcoords="offset points", ha="center", fontsize=8)

    axes[1].bar(x, b0, color="#b54b35")
    axes[1].set_xticks(x, labels)
    axes[1].set_ylabel("required Bernstein b₀ floor")
    axes[1].set_title("Coefficient constraint")
    axes[1].set_ylim(0.0, max(b0) * 1.15 if max(b0) > 0 else 1.0)
    axes[1].grid(axis="y", alpha=0.25)

    axes[2].bar(x, norm, color="#3b77a8")
    axes[2].set_xticks(x, labels)
    axes[2].set_ylabel("||G²P₄(H)G²|| upper")
    axes[2].set_title("Sandwich norm certificate")
    axes[2].set_ylim(min(norm) - 0.001, max(norm) + 0.001)
    axes[2].axhline(norm[0], color="#559a77", linestyle=":", linewidth=1,
                    label="exact-unitary value")
    axes[2].grid(axis="y", alpha=0.25)
    axes[2].legend(frameon=False, fontsize=8, loc="upper left")
    fig.suptitle("D11 stored links → exact Gram residual → expanded-spectrum guard", y=0.96)
    fig.savefig(output / "link_residual_to_guard.png", dpi=180)
    plt.close(fig)


def build(output: str | Path = DEFAULT_OUT) -> dict[str, Any]:
    output = Path(output)
    if output.exists():
        raise FileExistsError(f"refusing to overwrite existing D11 link report: {output}")
    output.mkdir(parents=True)
    snapshots = output / "source_snapshot"
    snapshots.mkdir()
    source_records = {}
    for name, relative in SOURCE_PATHS.items():
        source = ROOT / relative
        snapshot = snapshots / f"{name}.py"
        shutil.copyfile(source, snapshot)
        source_records[name] = {
            "path": relative,
            "sha256": _sha(source),
            "snapshot": str(snapshot.relative_to(output)),
        }

    cases = _fixtures()
    cases_path = output / "cases.json"
    _write_json(cases_path, {
        "schema": "d11-stored-link-exact-dyadic-fixtures-v1",
        "purpose": "synthetic method demonstration only; no production gauge bytes",
        "link_cases": cases,
    })

    rows = []
    detailed = []
    for case in cases:
        matrix = np.asarray(case["real"], dtype=np.float64) + 1j * np.asarray(
            case["imag"], dtype=np.float64,
        )
        link_receipt = certify_stored_link_residuals(matrix)
        epsilon = link_receipt["epsilon_binary64_upper"]
        seed = build_d11_fraction_certificate(
            epsilon, [1.0, 1.0, 1.0, 1.0, 1.0], gaussian_alpha=0.1,
        )
        b0 = seed["minimum_b0_binary64_ceiling"]
        controls = [b0, max(b0, 0.25), max(b0, 0.5), max(b0, 0.75), 1.0]
        guard = build_d11_fraction_certificate(
            epsilon, controls, gaussian_alpha=0.1,
        )
        row = {
            "case": case["name"],
            "link_index": link_receipt["worst_link_index"],
            "link_count": link_receipt["link_count"],
            "epsilon_upper_fraction": link_receipt["epsilon_upper_fraction"],
            "epsilon_binary64_upper": epsilon,
            "selected_norm_bound": link_receipt["norm_bound"],
            "frobenius_norm_upper_fraction": link_receipt["per_link"][0][
                "frobenius_norm_upper_fraction"
            ],
            "induced_norm_upper_fraction": link_receipt["per_link"][0][
                "induced_norm_upper_fraction"
            ],
            "minimum_b0_binary64_ceiling": guard["minimum_b0_binary64_ceiling"],
            "y_float_outward_interval": guard["y_float_outward_interval"],
            "sandwich_operator_norm_binary64_upper": guard[
                "sandwich_operator_norm_binary64_upper"
            ],
        }
        rows.append(row)
        detailed.append({"case": case["name"], "link_receipt": link_receipt, "guard": guard})

    with (output / "case_results.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    _write_json(output / "link_certificates.json", detailed)
    summary = {
        "schema": "d11-link-residual-pipeline-diagnostic-v1",
        "status": "STORED_LINK_ARITHMETIC_CERTIFIED_SYNTHETIC_ONLY",
        "link_cases": {"planned": len(rows), "valid": len(rows), "failed": 0, "abstained": 0},
        "physical_evidence": {"planned": 1, "valid": 0, "failed": 0, "abstained": 1},
        "residual_method": "exact rational U^dagger U-I; min(Frobenius, induced 1/infinity norm upper bounds)",
        "epsilon_is_source_authenticated": False,
        "su3_determinant_certified": False,
        "operator_roundoff_certified": False,
        "physical_status": "NOT_READY/UNCERTIFIED",
        "physical_score": None,
        "sealed_inputs": "closed",
        "rows": rows,
    }
    _write_json(output / "summary.json", summary)
    protocol = {
        "schema": "d11-link-residual-pipeline-protocol-v1",
        "source_hashes": source_records,
        "input_hashes": {"cases.json": _sha(cases_path)},
        "dataflow": [
            "capture stored 3x3 real/imaginary binary64 link components",
            "form U^dagger U-I with exact Fraction arithmetic",
            "bound spectral norm by min(Frobenius, induced 1/infinity)",
            "round epsilon upward and pass it to the exact-rational D11 guard",
            "preserve source-authentication and production denominators as open",
        ],
        "assumptions": [
            "the listed matrices are method fixtures, not production gauge links",
            "the input arrays are the exact stored values intended for certification",
            "the D11 scalar derivation is conditional on epsilon bounding every link",
        ],
        "not_certified": [
            "production file identity, bytes, authorization, or per-link coverage",
            "det(U)=1 or production SU(3) provenance",
            "operator construction and Clenshaw floating-point errors",
            "same-budget solver comparison or physical score",
        ],
    }
    _write_json(output / "protocol.json", protocol)
    readme = """# D11 exact stored-link residual → spectral guard

This diagnostic connects the previous conditional scalar guard to an exact receipt for the stored values of each 3×3 link. For each finite binary floating input, components are promoted exactly to binary64 dyadic rationals. The code forms `R=U†U-I` entry-by-entry using rational arithmetic. It bounds `||R||₂` by the smaller of `||R||F` and `sqrt(||R||₁||R||∞)`, with each algebraic square root enclosed on the 192-bit dyadic grid. The resulting binary64 `epsilon` is rounded upward and passed to the D11 expanded-spectrum certificate.

![Stored-link residuals and their propagated D11 bounds](link_residual_to_guard.png)

|Synthetic stored link|`epsilon` upper|`b₀` floor|sandwich norm upper|
|---|---:|---:|---:|
""" + "".join(
        f"|{row['case']}|{row['epsilon_binary64_upper']:.16g}|"
        f"{row['minimum_b0_binary64_ceiling']:.16g}|"
        f"{row['sandwich_operator_norm_binary64_upper']:.16g}|\n"
        for row in rows
    ) + """

Text flow: `stored matrix components → exact Gram residual → outward spectral-norm cap → scalar H/y interval → Bernstein floor and sandwich norm`. The identity and permutation fixtures have exactly zero residual. The shear and diagonal-scale examples show nonzero residual propagation. Per-link exact rational records, input arrays, code snapshots, hashes, and full denominators are retained in this folder.

This is a synthetic reader-to-bound example. Exact arithmetic establishes a bound for the stored matrix values only. It does not establish that an authorized production source contains those values, that the production inventory is complete, or that links have `det(U)=1`. It also does not bound floating-point errors when constructing `H` or running Clenshaw. Production evidence remains `1/0/0/1`, `NOT_READY/UNCERTIFIED`, `physical_score=null`, sealed inputs closed.

Reproduce from the repository root with `python -m tasks.optimize_gaussian.d11_link_residual_pipeline_diagnostic`.
"""
    (output / "README.md").write_text(readme, encoding="utf-8")
    _plot(output, rows)
    artifacts = {
        str(path.relative_to(output)): _sha(path)
        for path in sorted(output.rglob("*"))
        if path.is_file() and path.name != "artifact_hashes.json"
    }
    _write_json(output / "artifact_hashes.json", artifacts)
    return summary


if __name__ == "__main__":
    print(json.dumps(build(), indent=2, sort_keys=True))
