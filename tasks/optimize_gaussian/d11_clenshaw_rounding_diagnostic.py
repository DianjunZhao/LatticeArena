"""Build a source-hashed CPU report for D11 Clenshaw roundoff propagation."""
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

from tasks.optimize_gaussian.d11_clenshaw_rounding_bound import (
    audit_clenshaw_rounding,
    to_jsonable,
)


TASK_DIR = Path(__file__).resolve().parent
ROOT = TASK_DIR.parents[1]
DEFAULT_OUT = TASK_DIR / "d11_clenshaw_rounding_20261201_v1"
SOURCE_PATHS = (
    "tasks/optimize_gaussian/d11_clenshaw_rounding_diagnostic.py",
    "tasks/optimize_gaussian/d11_clenshaw_rounding_bound.py",
    "tasks/optimize_gaussian/chebyshev_baseline.py",
    "tests/test_optimize_d11_clenshaw_rounding_bound.py",
)
CONTROLS = np.asarray([0.2, 0.35, 0.6, 0.8, 1.0], dtype=np.float64)


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _write_json(path: Path, value: Any) -> None:
    path.write_text(json.dumps(value, indent=2, sort_keys=True,
                               allow_nan=False) + "\n", encoding="utf-8")


def _fixtures() -> list[dict[str, Any]]:
    return [
        {
            "name": "contractive_dense",
            "operator": [[0.9, 0.05, 0.0], [0.05, 0.5, 0.05], [0.0, 0.05, 0.3]],
            "field": [0.123456789, -0.7, 1.2],
            "meaning": "symmetric dense operator with ||X||_infinity <= 1",
        },
        {
            "name": "mild_norm_expansion",
            "operator": [[1.02, 0.01, 0.0], [0.01, 0.65, 0.04], [0.0, 0.04, -0.4]],
            "field": [1.0 / 7.0, -math_sqrt_two(), 0.3333333333333333],
            "meaning": "symmetric operator whose row-sum bound exceeds one",
        },
        {
            "name": "spectral_endpoints",
            "operator": [[-1.0, 0.0, 0.0], [0.0, 0.25, 0.0], [0.0, 0.0, 1.0]],
            "field": [0.5, -0.125, 1.25],
            "meaning": "diagonal endpoint spectrum, operator norm exactly one",
        },
    ]


def math_sqrt_two() -> float:
    # A deterministic stored binary64 input; its exact dyadic value is audited.
    return float(np.sqrt(2.0))


def _plot(output: Path, rows: list[dict[str, Any]]) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 5.1), constrained_layout=True)
    x = np.arange(len(rows))
    labels = [row["case"].replace("_", "\n") for row in rows]
    actual = [max(row["actual_error_norm_upper"], 1e-300) for row in rows]
    bounds = [row["total_error_bound"] for row in rows]
    axes[0].bar(x - 0.18, actual, width=0.36, color="#3b77a8",
                label="exact target error (outward norm upper)")
    axes[0].bar(x + 0.18, bounds, width=0.36, color="#d49b4a",
                label="propagated upper bound")
    axes[0].set_yscale("log")
    axes[0].set_ylim(1e-18, max(bounds) * 2.0)
    axes[0].set_xticks(x, labels)
    axes[0].set_ylabel("Euclidean output error")
    axes[0].set_title("Computed Clenshaw output vs exact polynomial")
    axes[0].grid(axis="y", alpha=0.25)
    axes[0].legend(frameon=False, fontsize=8)

    width = 0.34
    local = np.asarray([row["local_error_bound"] for row in rows])
    coefficient = np.asarray([row["coefficient_error_bound"] for row in rows])
    axes[1].bar(x - width / 2, local, width=width, color="#559a77",
                label="recurrence residuals")
    axes[1].bar(x + width / 2, coefficient, width=width, color="#b54b35",
                label="Bernstein→Chebyshev rounding")
    axes[1].set_yscale("log")
    axes[1].set_ylim(min(local.min(), coefficient.min()) * 0.5,
                     max(local.max(), coefficient.max()) * 2.0)
    axes[1].set_xticks(x, labels)
    axes[1].set_ylabel("contribution to total error bound")
    axes[1].set_title("Bound split by arithmetic source")
    axes[1].grid(axis="y", alpha=0.25)
    axes[1].legend(frameon=False, fontsize=8)
    fig.suptitle("D11 degree-4 Clenshaw: exact dyadic local-error propagation")
    fig.savefig(output / "clenshaw_error_budget.png", dpi=180)
    plt.close(fig)


def build(output: str | Path = DEFAULT_OUT) -> dict[str, Any]:
    output = Path(output)
    if output.exists():
        raise FileExistsError(f"refusing to overwrite existing D11 report: {output}")
    output.mkdir(parents=True)
    (output / "source_snapshot").mkdir()
    source_hashes: dict[str, str] = {}
    for relative in SOURCE_PATHS:
        original = ROOT / relative
        snapshot = output / "source_snapshot" / relative
        snapshot.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(original, snapshot)
        source_hashes[relative] = _sha(original)

    fixtures = _fixtures()
    _write_json(output / "cases.json", {
        "schema": "d11-clenshaw-rounding-cases-v1",
        "controls_binary64": CONTROLS.tolist(),
        "cases": fixtures,
        "input_interpretation": "each stored binary64 entry is an exact dyadic rational for the audit",
        "scope": "synthetic small dense matrices only; no production gauge or sparse operator bytes",
    })

    rows: list[dict[str, Any]] = []
    detailed: list[dict[str, Any]] = []
    for fixture in fixtures:
        result = audit_clenshaw_rounding(
            CONTROLS,
            np.asarray(fixture["operator"], dtype=np.float64),
            np.asarray(fixture["field"], dtype=np.float64),
        )
        actual_norm_upper = float(result["actual_error_norm_upper"])
        row = {
            "case": fixture["name"],
            "operator_norm_upper": float(result["operator_norm_upper"]),
            "actual_error_norm_upper": actual_norm_upper,
            "actual_error_norm_upper_exact_fraction": to_jsonable(
                result["actual_error_norm_upper"]
            ),
            "local_error_bound": float(result["local_error_bound"]),
            "coefficient_error_bound": float(result["coefficient_error_bound"]),
            "total_error_bound": float(result["total_error_bound"]),
            "identity_verified": result["error_identity_verified"],
            "bound_contains_exact_output": result["bound_contains_exact_output"],
        }
        rows.append(row)
        detailed.append({"case": fixture["name"], "audit": to_jsonable(result)})

    summary = {
        "schema": "d11-clenshaw-rounding-diagnostic-v1",
        "status": "CONDITIONAL_DYADIC_CLENSHAW_ROUNDING_SCREEN",
        "cases": {"planned": len(rows), "valid": len(rows), "failed": 0, "abstained": 0},
        "physical_evidence": {"planned": 1, "valid": 0, "failed": 0, "abstained": 1},
        "physical_status": "NOT_READY/UNCERTIFIED",
        "physical_score": None,
        "sealed_inputs": "closed",
        "rows": rows,
    }
    _write_json(output / "summary.json", summary)
    _write_json(output / "audit_details.json", detailed)
    protocol = {
        "schema": "d11-clenshaw-rounding-protocol-v1",
        "source_hashes": source_hashes,
        "input_hashes": {"cases.json": _sha(output / "cases.json")},
        "arithmetic": [
            "stored binary64 matrix, field, controls, and coefficients are exact dyadic inputs",
            "each NumPy recurrence update residual is measured against exact Fraction arithmetic",
            "the recurrence error identity is checked exactly: e_out=sum_k T_k(X)e_k + sum_k delta_a_k T_k(X)psi",
            "||X||_2 is upper bounded by max(1, maximum absolute row sum) for the exactly symmetric stored matrix",
            "||T_k(X)||_2 is bounded by T_k(s), s=max(1, row-sum upper bound), and all norm uppers round outward",
        ],
        "proof_chain": [
            "capture each actual degree-four CPU Clenshaw update",
            "subtract exact-rational recurrence on the same stored operands to obtain local residual vectors",
            "propagate local residuals through T_k(X) and include coefficient-transform rounding",
            "verify the exact vector identity and enclose the output error norm",
        ],
        "not_certified": [
            "matrix-free production H/link construction error or completeness of production link input",
            "sparse/GPU/MPI kernels, backend-specific reductions, or different operation ordering",
            "the gauge ensemble, bounded-risk score, statistical coverage, or Optimize D11 same-budget comparison",
            "physical objective or score; no sealed inputs were read",
        ],
    }
    _write_json(output / "protocol.json", protocol)
    _plot(output, rows)
    readme = """# D11 degree-4 Clenshaw rounding screen

This report adds a conditional CPU arithmetic bound for the frozen degree-4 Chebyshev smear. It uses three deterministic, small, dense, real-symmetric synthetic operators. Every stored binary64 matrix entry, field component, Bernstein control, and transformed coefficient is interpreted as its exact dyadic rational value.

For the exact stored operator `X` and field `psi`, the floating-point Clenshaw loop is replayed update by update. At each update the code records a local residual `e_k = computed_k - (2 X b_{k+1} - b_{k+2} + a_k psi)` using exact `Fraction` arithmetic on the stored operands. It checks the resulting identity exactly:

```text
computed_output - sum_k a_k T_k(X) psi
  = sum_k T_k(X) e_k + sum_k (a_k_float - a_k_exact) T_k(X) psi
```

Because `X` is exactly symmetric, its spectral norm is bounded by the maximum absolute row sum. For `s=max(1, ||X||_infinity)`, `||T_k(X)||₂ ≤ T_k(s)`. The helper outward-bounds the residual-vector norms and the control-transform contribution, then checks that the resulting bound contains the exact-rational output error. The figure compares this error with its upper bound and separates recurrence residuals from coefficient-transform rounding.

This closes a CPU method boundary for the actual NumPy operations on the captured toy arrays. It does not bound matrix-free `H` construction, link/source completeness, sparse/GPU/MPI arithmetic, an applied production filter, the `G` sandwich, same-budget optimizer performance, or physical risk. No production or sealed inputs were opened. Optimize D11 remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed inputs remain closed.

Reproduce from the repository root with `python -m tasks.optimize_gaussian.d11_clenshaw_rounding_diagnostic`.

![Observed exact-dyadic Clenshaw error and its propagated upper bound](clenshaw_error_budget.png)
"""
    (output / "README.md").write_text(readme, encoding="utf-8")

    artifact_hashes = {
        str(path.relative_to(output)): _sha(path)
        for path in sorted(output.rglob("*"))
        if path.is_file() and path.name != "artifact_hashes.json"
    }
    artifact_hashes["source_snapshot_manifest"] = hashlib.sha256(
        json.dumps(source_hashes, sort_keys=True).encode("utf-8")
    ).hexdigest()
    _write_json(output / "artifact_hashes.json", artifact_hashes)
    return summary


if __name__ == "__main__":
    print(json.dumps(build(), indent=2, sort_keys=True))
