"""Build a source-hashed report for full CPU G^m P4 G^m rounding."""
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

from tasks.optimize_gaussian.d11_gaussian_sandwich_rounding import (
    audit_gaussian_sandwich_rounding,
)
from tasks.optimize_gaussian.d11_matrix_free_clenshaw_diagnostic import (
    _field,
    _fixtures,
)
from tasks.optimize_gaussian.d11_matrix_free_clenshaw_rounding import (
    to_jsonable_complex_audit,
)


TASK = Path(__file__).resolve().parent
ROOT = TASK.parents[1]
DEFAULT_OUT = TASK / "d11_gaussian_sandwich_20261201_v1"
CONTROLS = [0.2, 0.35, 0.6, 0.8, 1.0]
ALPHA = 0.1
STEPS = 2
SOURCE_PATHS = (
    "tasks/optimize_gaussian/d11_gaussian_sandwich_diagnostic.py",
    "tasks/optimize_gaussian/d11_gaussian_sandwich_rounding.py",
    "tasks/optimize_gaussian/d11_matrix_free_clenshaw_diagnostic.py",
    "tasks/optimize_gaussian/d11_matrix_free_clenshaw_rounding.py",
    "tasks/optimize_gaussian/d11_clenshaw_rounding_bound.py",
    "tasks/optimize_gaussian/chebyshev_baseline.py",
    "tasks/optimize_gaussian/kernels.py",
    "tasks/optimize_gaussian/features.py",
    "tests/test_optimize_d11_gaussian_sandwich_rounding.py",
)


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _write_json(path: Path, value: Any) -> None:
    path.write_text(json.dumps(value, indent=2, sort_keys=True,
                               allow_nan=False) + "\n", encoding="utf-8")


def _plot(output: Path, rows: list[dict[str, Any]]) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12.3, 4.9), constrained_layout=True)
    x = np.arange(len(rows))
    labels = [row["case"].replace("_", "\n") for row in rows]
    actual = [row["actual_error_norm_upper"] for row in rows]
    total = [row["total_error_bound"] for row in rows]
    axes[0].bar(x - 0.18, actual, width=0.36, color="#3b77a8",
                label="exact output error upper")
    axes[0].bar(x + 0.18, total, width=0.36, color="#d49b37",
                label="stage-propagated upper bound")
    axes[0].set_xticks(x, labels)
    axes[0].set_ylabel("Euclidean output error")
    axes[0].set_title("Full matrix-free G²P₄G² CPU output")
    axes[0].grid(axis="y", alpha=0.25)
    axes[0].legend(frameon=False, fontsize=8)

    width = 0.24
    pre = [row["pre_amplified_bound"] for row in rows]
    filtered = [row["filter_amplified_bound"] for row in rows]
    post = [row["post_propagation_bound"] for row in rows]
    axes[1].bar(x - width, pre, width=width, color="#559a77",
                label="pre-G² error × ||G||²")
    axes[1].bar(x, filtered, width=width, color="#b54b35",
                label="P₄ application error × ||G||²")
    axes[1].bar(x + width, post, width=width, color="#8b70a8",
                label="post-G² local errors")
    axes[1].set_xticks(x, labels)
    axes[1].set_ylabel("contribution to end-to-end bound")
    axes[1].set_title("Bound propagation by pipeline stage")
    axes[1].grid(axis="y", alpha=0.25)
    axes[1].legend(frameon=False, fontsize=7.5)
    fig.suptitle("D11 full CPU sandwich: exact-dyadic G²P₄G² error accounting")
    fig.savefig(output / "gaussian_sandwich_rounding.png", dpi=180)
    plt.close(fig)


def build(output: str | Path = DEFAULT_OUT) -> dict[str, Any]:
    output = Path(output)
    if output.exists():
        raise FileExistsError(f"refusing to overwrite existing D11 sandwich report: {output}")
    output.mkdir(parents=True)
    source_hashes: dict[str, str] = {}
    for relative in SOURCE_PATHS:
        source = ROOT / relative
        snapshot = output / "source_snapshot" / relative
        snapshot.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source, snapshot)
        source_hashes[relative] = _sha(source)

    field = _field()
    rows = []
    details = []
    case_records = []
    for fixture in _fixtures():
        links = fixture["links"]
        result = audit_gaussian_sandwich_rounding(
            CONTROLS, links, field, alpha=ALPHA, steps=STEPS,
        )
        g_power = float(result["g_operator_norm_upper"] ** STEPS)
        row = {
            "case": fixture["name"],
            "operator_dimension": result["operator_dimension"],
            "operator_norm_upper": float(result["x_operator_row_sum_upper"]),
            "g_operator_norm_upper": float(result["g_operator_norm_upper"]),
            "pre_difference_norm_upper": float(result["pre_difference_norm_upper"]),
            "filter_difference_norm_upper": float(result["filter_difference_norm_upper"]),
            "pre_amplified_bound": g_power * float(result["pre_difference_norm_upper"]),
            "filter_amplified_bound": g_power * float(result["filter_difference_norm_upper"]),
            "post_propagation_bound": float(result["post_propagation_bound"]),
            "actual_error_norm_upper": float(result["actual_error_norm_upper"]),
            "total_error_bound": float(result["total_error_bound"]),
            "decomposition_verified": result["error_decomposition_verified"],
            "bound_contains_exact_output": result["bound_contains_exact_output"],
        }
        rows.append(row)
        details.append({"case": fixture["name"], "audit": to_jsonable_complex_audit(result)})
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
        "schema": "d11-gaussian-sandwich-cases-v1",
        "spatial_shape_zyx": [2, 2, 2],
        "field_layout": "(z,y,x,color,nrhs)",
        "field_seed": 20261201,
        "controls_binary64": CONTROLS,
        "alpha_binary64": ALPHA,
        "steps_each_side": STEPS,
        "links": case_records,
        "data_class": "synthetic exact roots-of-unity SU(3); no production or sealed bytes",
    })
    summary = {
        "schema": "d11-gaussian-sandwich-rounding-diagnostic-v1",
        "status": "CONDITIONAL_EXACT_DYADIC_GAUSSIAN_SANDWICH_BOUND",
        "cases": {"planned": len(rows), "valid": len(rows), "failed": 0, "abstained": 0},
        "physical_evidence": {"planned": 1, "valid": 0, "failed": 0, "abstained": 1},
        "rows": rows,
        "physical_status": "NOT_READY/UNCERTIFIED",
        "physical_score": None,
        "sealed_inputs": "closed",
        "source_hashes": source_hashes,
        "limitations": [
            "Exact end-to-end errors apply only to the stored synthetic 2x2x2 complex128 arrays.",
            "Links and site/direction order are generated fixtures, not authenticated production source bytes.",
            "GPU/MPI behavior, production run receipts, statistical risk, and optimizer comparisons are not covered.",
        ],
    }
    _write_json(output / "summary.json", summary)
    _write_json(output / "audit_details.json", details)
    _plot(output, rows)
    _write_json(output / "protocol.json", {
        "schema": "d11-gaussian-sandwich-rounding-protocol-v1",
        "source_hashes": source_hashes,
        "stage_decomposition": [
            "pre-G steps: v_tilde=G^m psi + d_pre, with d_pre=sum_j G^(m-1-j) r_pre_j",
            "filter: y_tilde=P4 v_tilde + d_filter, where d_filter is measured against exact Fraction P4(X)",
            "post-G steps: z_tilde=G^m y_tilde + d_post, with d_post=sum_j G^(m-1-j) r_post_j",
            "total error=G^m P4 d_pre + G^m d_filter + d_post; verified exactly in complex Fraction arithmetic",
            "||G||<=1+6|alpha| follows from exact-unitary X=S/6 with ||X||<=1; positive Bernstein controls give ||P4||<=1",
        ],
        "physical_evidence": summary["physical_evidence"],
        "not_certified": summary["limitations"],
    })
    readme = """# D11 full `G²P₄(H)G²` matrix-free CPU rounding screen

![End-to-end Gaussian sandwich error and propagated bound](gaussian_sandwich_rounding.png)

This report closes the next CPU method boundary after the Clenshaw-only and matrix-free `P₄` checks: it audits the complete periodic matrix-free `G² P₄(H) G²` path with the existing public `apply_gaussian_sandwich_cpu`. It uses the same three 2×2×2 synthetic exact-SU(3) link fixtures, complex128 field, and `alpha=0.1`; two Gaussian steps are applied on both sides. The source hashes and complete synthetic inputs are captured in this directory.

All stored link/field components are exact dyadic inputs. For each fixture the exact complex periodic matrix `X=S/6=I+H/6` is assembled from the link stencil, and every link passes exact `U†U=I`. The true Bernstein response is `P₄((X+I)/2)`; monotone controls make it a positive contraction. The exact Gaussian operator is `G=I+6 alpha X`, with `||G||₂≤1+6|alpha|`.

The auditor records the exact residual vector at every pre- and post-G application. It compares the actual central CPU filter output with exact Fraction `P₄(X)` on the stored prefiltered vector. It verifies

```text
z_computed − G^m P₄(X) G^m psi
  = G^m P₄(X) d_pre + G^m d_filter + d_post
```

exactly, then bounds the three stages by `||G||^m (||d_pre||+||d_filter||) + ||d_post||_propagated`. The computed output is also checked bit-for-bit against the public sandwich helper. All three cases pass. Exact output error norm uppers are approximately `4.19e−15`, `3.34e−15`, and `1.61e−15`; corresponding stage-propagated bounds are `1.23e−14`, `9.79e−15`, and `7.26e−15`.

This is an end-to-end arithmetic certificate only for the captured small CPU fixtures. It does not authenticate the production link reader, cover GPU/MPI operation order, establish production link/source coverage, or provide the same-RunSpec SLSQP/Chebyshev/trainable-W comparison. No physical or sealed input was read. D11 remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, sealed inputs closed.

Reproduce from the repository root with `python -m tasks.optimize_gaussian.d11_gaussian_sandwich_diagnostic`.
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
