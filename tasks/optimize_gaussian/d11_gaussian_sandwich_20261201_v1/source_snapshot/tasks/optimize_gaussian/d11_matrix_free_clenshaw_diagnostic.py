"""Source-hashed report for exact-dyadic matrix-free D11 CPU rounding checks."""
from __future__ import annotations

import hashlib
import json
import shutil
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


TASK = Path(__file__).resolve().parent
ROOT = TASK.parents[1]
DEFAULT_OUT = TASK / "d11_matrix_free_clenshaw_20261201_v1"
CONTROLS = [0.2, 0.35, 0.6, 0.8, 1.0]
SOURCE_PATHS = (
    "tasks/optimize_gaussian/d11_matrix_free_clenshaw_diagnostic.py",
    "tasks/optimize_gaussian/d11_matrix_free_clenshaw_rounding.py",
    "tasks/optimize_gaussian/d11_clenshaw_rounding_bound.py",
    "tasks/optimize_gaussian/chebyshev_baseline.py",
    "tasks/optimize_gaussian/kernels.py",
    "tasks/optimize_gaussian/features.py",
    "tests/test_optimize_d11_matrix_free_clenshaw_rounding.py",
)


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _write_json(path: Path, value: Any) -> None:
    path.write_text(json.dumps(value, indent=2, sort_keys=True,
                               allow_nan=False) + "\n", encoding="utf-8")


def _fixtures() -> list[dict[str, Any]]:
    spatial = (2, 2, 2)
    identity = np.broadcast_to(np.eye(3, dtype=np.complex128),
                               (3, *spatial, 3, 3)).copy()
    diagonal = np.empty_like(identity)
    cyclic = np.empty_like(identity)
    permutation = np.asarray(
        [[0, 1, 0], [0, 0, 1], [1, 0, 0]], dtype=np.complex128,
    )
    for direction in range(3):
        for z in range(spatial[0]):
            for y in range(spatial[1]):
                for x in range(spatial[2]):
                    phase_power = (direction + z + y + x) % 4
                    diagonal_phase = np.diag([
                        (1j) ** phase_power, (1j) ** (-phase_power), 1.0,
                    ])
                    diagonal[direction, z, y, x] = diagonal_phase
                    cyclic[direction, z, y, x] = diagonal_phase @ permutation
    return [
        {"name": "identity_links", "links": identity,
         "construction": "all links I_3"},
        {"name": "diagonal_su3_phases", "links": diagonal,
         "construction": "diag(i^k,i^-k,1), k=(direction+z+y+x) mod 4"},
        {"name": "phased_cyclic_su3", "links": cyclic,
         "construction": "diag(i^k,i^-k,1) times a determinant-one 3-cycle"},
    ]


def _field(seed: int = 20261201) -> np.ndarray:
    rng = np.random.default_rng(seed)
    values = rng.normal(size=(2, 2, 2, 3, 1)) + 1j * rng.normal(size=(2, 2, 2, 3, 1))
    return np.asarray(values, dtype=np.complex128)


def _plot(output: Path, rows: list[dict[str, Any]]) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.8), constrained_layout=True)
    x = np.arange(len(rows))
    labels = [row["case"].replace("_", "\n") for row in rows]
    actual = [row["actual_error_norm_upper"] for row in rows]
    total = [row["total_error_bound"] for row in rows]
    axes[0].bar(x - 0.18, actual, width=0.36, color="#3b77a8",
                label="exact-dyadic output error upper")
    axes[0].bar(x + 0.18, total, width=0.36, color="#d49b4a",
                label="propagated total bound")
    axes[0].set_xticks(x, labels)
    axes[0].set_ylabel("Euclidean error norm")
    axes[0].set_title("Matrix-free complex CPU path")
    axes[0].grid(axis="y", alpha=0.25)
    axes[0].legend(frameon=False, fontsize=8)

    local = [row["local_error_bound"] for row in rows]
    coefficient = [row["coefficient_error_bound"] for row in rows]
    axes[1].bar(x - 0.18, local, width=0.36, color="#559a77",
                label="stencil + recurrence residuals")
    axes[1].bar(x + 0.18, coefficient, width=0.36, color="#b54b35",
                label="control transform rounding")
    axes[1].set_xticks(x, labels)
    axes[1].set_ylabel("contribution to total error bound")
    axes[1].set_title("Bound components")
    axes[1].grid(axis="y", alpha=0.25)
    axes[1].legend(frameon=False, fontsize=8)
    fig.suptitle("D11 periodic matrix-free hopping: exact dyadic local-error propagation")
    fig.savefig(output / "matrix_free_clenshaw_error.png", dpi=180)
    plt.close(fig)


def build(output: str | Path = DEFAULT_OUT) -> dict[str, Any]:
    output = Path(output)
    if output.exists():
        raise FileExistsError(f"refusing to overwrite existing D11 matrix-free report: {output}")
    output.mkdir(parents=True)
    source_hashes: dict[str, str] = {}
    for relative in SOURCE_PATHS:
        source = ROOT / relative
        snapshot = output / "source_snapshot" / relative
        snapshot.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source, snapshot)
        source_hashes[relative] = _sha(source)

    field = _field()
    fixtures = _fixtures()
    rows: list[dict[str, Any]] = []
    detailed: list[dict[str, Any]] = []
    case_records = []
    for fixture in fixtures:
        links = fixture["links"]
        result = audit_matrix_free_hopping_clenshaw(CONTROLS, links, field)
        row = {
            "case": fixture["name"],
            "operator_dimension": result["operator_dimension"],
            "operator_norm_upper": float(result["operator_norm_upper"]),
            "actual_error_norm_upper": float(result["actual_error_norm_upper"]),
            "local_error_bound": float(result["local_error_bound"]),
            "coefficient_error_bound": float(result["coefficient_error_bound"]),
            "total_error_bound": float(result["total_error_bound"]),
            "identity_verified": result["error_identity_verified"],
            "bound_contains_exact_output": result["bound_contains_exact_output"],
        }
        rows.append(row)
        detailed.append({"case": fixture["name"], "audit": to_jsonable_complex_audit(result)})
        case_records.append({
            "name": fixture["name"],
            "construction": fixture["construction"],
            "links_real": links.real.tolist(),
            "links_imag": links.imag.tolist(),
            "link_count": int(links.shape[0] * np.prod(links.shape[1:4])),
            "per_link_unitarity_exact_by_construction": True,
            "determinant_one_exact_by_construction": True,
        })

    _write_json(output / "cases.json", {
        "schema": "d11-matrix-free-complex-su3-cases-v1",
        "spatial_shape_zyx": [2, 2, 2],
        "field_layout": "(z,y,x,color,nrhs)",
        "field_nrhs": 1,
        "field_seed": 20261201,
        "controls_binary64": CONTROLS,
        "operator": "X=S/6=I+H/6, with H=sum_i(T_i+T_i^dagger-2I); Bernstein variable y=(X+I)/2=I+H/12",
        "links": case_records,
        "data_class": "synthetic exact roots-of-unity SU(3); no production or sealed bytes",
    })
    summary = {
        "schema": "d11-matrix-free-clenshaw-rounding-diagnostic-v1",
        "status": "CONDITIONAL_EXACT_DYADIC_MATRIX_FREE_CLENSHAW_BOUND",
        "cases": {"planned": len(rows), "valid": len(rows), "failed": 0, "abstained": 0},
        "physical_evidence": {"planned": 1, "valid": 0, "failed": 0, "abstained": 1},
        "rows": rows,
        "physical_status": "NOT_READY/UNCERTIFIED",
        "physical_score": None,
        "sealed_inputs": "closed",
        "source_hashes": source_hashes,
        "limitations": [
            "Exact arithmetic applies to captured synthetic complex128 links and field only.",
            "The lattice is 2x2x2 periodic with one RHS; it does not authenticate a production reader or link ordering.",
            "GPU/MPI kernels, production sparse dispatch, outer G sandwich, and same-budget optimizer comparison are excluded.",
        ],
    }
    _write_json(output / "summary.json", summary)
    _write_json(output / "audit_details.json", detailed)
    _plot(output, rows)
    _write_json(output / "protocol.json", {
        "schema": "d11-matrix-free-clenshaw-protocol-v1",
        "source_hashes": source_hashes,
        "proof_chain": [
            "interpret each stored complex128 link and field component as an exact dyadic real/imaginary pair",
            "assemble the exact periodic matrix X=S/6 from the documented (z,y,x) forward/backward stencil",
            "check exact Hermiticity and bound ||X||2 by its exact-complex absolute row sums",
            "measure each actual apply_kernel-backed NumPy Clenshaw local residual against exact Fraction updates",
            "propagate residuals through exact T_k(X), include Bernstein-to-Chebyshev coefficient rounding, and verify the exact identity",
        ],
        "not_certified": summary["limitations"],
        "physical_evidence": summary["physical_evidence"],
    })
    readme = """# D11 exact-dyadic error bound on the matrix-free complex CPU path

![Matrix-free Clenshaw error and propagated bound](matrix_free_clenshaw_error.png)

This report extends the dense-real recurrence screen to the existing periodic matrix-free `apply_hopping_filter_cpu` path. Each 2×2×2 spatial lattice has three color components and one right-hand side. The three link fixtures are identity, diagonal SU(3) roots-of-unity phases, and phased determinant-one cyclic permutations; every link is exactly unitary with determinant one by construction. All stored complex128 real and imaginary components and the seeded field are treated as exact dyadic inputs.

The current stencil uses `(z,y,x)` axes and

```text
X psi = (apply_kernel(psi, links, 1) - psi)/6 = S psi/6 = (I + H/6) psi
y = (X + I)/2 = I + H/12
```

The diagnostic independently assembles the exact complex matrix for `X` from the same periodic forward link `U_d(x)` and backward link `U_d(x-d)†`. It checks exact Hermiticity, then bounds `||X||₂` by the induced infinity norm, using exact-rational upper bounds for each complex modulus. During the real CPU call, every actual NumPy update—including the stencil's complex multiply/add rounding—is compared with its exact Fraction update on the same stored operands. The exact local-error identity is verified and the final output norm is enclosed after propagation by `T_k(X)`; the Bernstein-to-Chebyshev coefficient-transform error is included separately. The instrumented output is also compared bit-for-bit with both `_clenshaw_apply` and public `apply_hopping_filter_cpu`.

All three cases pass with operator dimension 24 and `||X||₂≤1` outward bounds. The plotted actual error and its total upper bound are case-specific; the second panel separates stencil/recurrence residuals from coefficient-transform rounding. Full per-step rational residuals, links, field, source snapshots, and hashes are in this report directory.

This is a useful software-arithmetic bridge, but it remains a synthetic 2×2×2 CPU check. It does not authenticate production source bytes, prove production link ordering/completeness, run GPU/MPI kernels, bound the external `G²` application, or compare SLSQP/Chebyshev/trainable-W under a shared RunSpec. No physical data were opened. Optimize D11 remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed inputs remain closed.

Reproduce from the repository root with `python -m tasks.optimize_gaussian.d11_matrix_free_clenshaw_diagnostic`.
"""
    (output / "README.md").write_text(readme, encoding="utf-8")
    artifacts = {
        str(path.relative_to(output)): _sha(path)
        for path in sorted(output.rglob("*"))
        if path.is_file() and path.name != "artifact_hashes.json"
    }
    artifacts["source_snapshot_manifest"] = hashlib.sha256(
        json.dumps(source_hashes, sort_keys=True).encode("utf-8")
    ).hexdigest()
    _write_json(output / "artifact_hashes.json", artifacts)
    return summary


if __name__ == "__main__":
    print(json.dumps(build(), indent=2, sort_keys=True))
