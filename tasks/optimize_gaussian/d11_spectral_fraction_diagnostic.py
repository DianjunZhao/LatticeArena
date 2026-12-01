"""Render a source-hashed D11 exact-rational spectral-guard screen."""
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

from tasks.optimize_gaussian.chebyshev_baseline import (
    approximate_unitarity_spectral_guard,
    approximate_unitarity_spectral_parameters,
)
from tasks.optimize_gaussian.d11_spectral_fraction_certificate import (
    build_d11_fraction_certificate,
)


TASK_DIR = Path(__file__).resolve().parent
ROOT = TASK_DIR.parents[1]
DEFAULT_OUT = TASK_DIR / "d11_spectral_fraction_20261201_v1"
EPSILONS = (0.0, 1e-20, 1e-5, 1e-3, 1e-2, 1e-1)
SOURCE_PATHS = {
    "diagnostic": "tasks/optimize_gaussian/d11_spectral_fraction_diagnostic.py",
    "certificate": "tasks/optimize_gaussian/d11_spectral_fraction_certificate.py",
    "baseline": "tasks/optimize_gaussian/chebyshev_baseline.py",
    "test": "tests/test_optimize_d11_spectral_fraction_certificate.py",
}


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _write_json(path: Path, value: Any) -> None:
    path.write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n",
                    encoding="utf-8")


def _plot(output: Path, rows: list[dict[str, Any]]) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12.0, 5.0))
    fig.subplots_adjust(left=0.085, right=0.91, bottom=0.22, top=0.83, wspace=0.28)

    y = np.arange(len(rows))
    for index, row in enumerate(rows):
        lo, hi = row["y_float_outward_interval"]
        axes[0].hlines(index, lo, hi, color="#3b77a8", linewidth=3)
        axes[0].plot([lo, hi], [index, index], "o", color="#3b77a8", markersize=4)
    axes[0].axvspan(0.0, 1.0, color="#8ab59b", alpha=0.18, label="exact-unitary [0,1]")
    axes[0].set_yticks(y, [f"ε={row['epsilon']:.1g}" for row in rows])
    axes[0].set_xlabel("certified enclosing interval for y = I + H/12")
    axes[0].set_title("Expanded spectral domain")
    axes[0].grid(axis="x", alpha=0.25)
    axes[0].legend(frameon=False, loc="lower right", fontsize=8)

    x = np.arange(len(rows))
    floors = [row["minimum_b0_binary64_ceiling"] for row in rows]
    norms = [row["sandwich_operator_norm_binary64_upper"] for row in rows]
    axes[1].plot(x, floors, "o-", color="#b54b35", label="required Bernstein b₀ floor")
    axes[1].set_ylabel("minimum b₀", color="#b54b35")
    axes[1].tick_params(axis="y", labelcolor="#b54b35")
    axes[1].set_ylim(bottom=0.0)
    ax2 = axes[1].twinx()
    ax2.plot(x, norms, "s--", color="#3b77a8", label="sandwich norm upper bound")
    ax2.set_ylabel("||G² P₄(H) G²|| upper bound", color="#3b77a8")
    ax2.tick_params(axis="y", labelcolor="#3b77a8")
    axes[1].set_xticks(x, [f"{row['epsilon']:.0e}" for row in rows], rotation=25)
    axes[1].set_xlabel("assumed worst-link ε")
    axes[1].set_title("Coefficient floor and operator bound")
    axes[1].grid(axis="y", alpha=0.25)
    handles1, labels1 = axes[1].get_legend_handles_labels()
    handles2, labels2 = ax2.get_legend_handles_labels()
    axes[1].legend(handles1 + handles2, labels1 + labels2,
                   frameon=False, loc="upper left", fontsize=8)

    fig.suptitle("D11 exact-rational guard propagation from an assumed link residual", y=0.96)
    fig.savefig(output / "spectral_fraction_certificate.png", dpi=180)
    plt.close(fig)


def build(output: str | Path = DEFAULT_OUT) -> dict[str, Any]:
    output = Path(output)
    if output.exists():
        raise FileExistsError(f"refusing to overwrite existing D11 report: {output}")
    output.mkdir(parents=True)
    snapshot_dir = output / "source_snapshot"
    snapshot_dir.mkdir()
    source_records: dict[str, dict[str, str]] = {}
    for name, relative in SOURCE_PATHS.items():
        original = ROOT / relative
        snapshot = snapshot_dir / f"{name}.py"
        shutil.copyfile(original, snapshot)
        source_records[name] = {
            "path": relative,
            "sha256": _sha(original),
            "snapshot": str(snapshot.relative_to(output)),
        }

    rows = []
    for epsilon in EPSILONS:
        float_parameters = approximate_unitarity_spectral_parameters(epsilon)
        rational_floor = build_d11_fraction_certificate(
            epsilon, [1.0, 1.0, 1.0, 1.0, 1.0], gaussian_alpha=0.1,
        )["minimum_b0_binary64_ceiling"]
        b0 = max(float_parameters["minimum_b0"], rational_floor)
        controls = [b0, max(b0, 0.25), max(b0, 0.5), max(b0, 0.75), 1.0]
        float_guard = approximate_unitarity_spectral_guard(
            epsilon, controls, gaussian_alpha=0.1,
        )
        certificate = build_d11_fraction_certificate(
            epsilon, controls, gaussian_alpha=0.1,
        )
        rows.append({
            "epsilon": epsilon,
            "assumption": "exact binary64 dyadic upper bound, not measured source evidence",
            "controls": controls,
            "float_helper_y_interval": float_parameters["y_interval"],
            "y_float_outward_interval": certificate["y_float_outward_interval"],
            "d_float_outward_interval": certificate["d_float_outward_interval"],
            "minimum_b0_binary64_ceiling": certificate["minimum_b0_binary64_ceiling"],
            "float_helper_b0": float_parameters["minimum_b0"],
            "bernstein_response_float_outward_interval": certificate[
                "bernstein_response_float_outward_interval"
            ],
            "float_helper_response_upper": float_guard[
                "bernstein_response_upper_bound"
            ],
            "sandwich_operator_norm_binary64_upper": certificate[
                "sandwich_operator_norm_binary64_upper"
            ],
            "float_helper_sandwich_upper": float_guard[
                "sandwich_operator_norm_upper"
            ],
            "certificate": certificate,
        })

    summary = {
        "schema": "d11-spectral-fraction-diagnostic-v1",
        "status": "CONDITIONAL_SCALAR_GUARD_CERTIFIED",
        "method": "exact Fraction propagation with integer-square-root dyadic bracket for sqrt(1+epsilon)",
        "cases": {"planned": len(rows), "valid": len(rows), "failed": 0, "abstained": 0},
        "physical_evidence": {"planned": 1, "valid": 0, "failed": 0, "abstained": 1},
        "assumption": "The supplied epsilon is a true operator-norm residual upper bound for every spatial link.",
        "epsilon_source_residual_certified": False,
        "operator_roundoff_certified": False,
        "physical_status": "NOT_READY/UNCERTIFIED",
        "physical_score": None,
        "sealed_inputs": "closed",
        "rows": [
            {key: value for key, value in row.items() if key != "certificate"}
            for row in rows
        ],
    }
    _write_json(output / "summary.json", summary)
    _write_json(output / "cases.json", {
        "schema": "d11-spectral-fraction-cases-v1",
        "epsilon_binary64_values": list(EPSILONS),
        "gaussian_alpha": 0.1,
        "control_rule": "[b0_floor,max(b0_floor,.25),max(b0_floor,.5),max(b0_floor,.75),1]",
        "sqrt_bits": 192,
        "scope": "scalar mathematical propagation only; no production link or operator bytes",
    })
    with (output / "case_results.jsonl").open("w", encoding="utf-8") as stream:
        for row in rows:
            stream.write(json.dumps(row, sort_keys=True, allow_nan=False) + "\n")
    protocol = {
        "schema": "d11-spectral-fraction-protocol-v1",
        "source_hashes": source_records,
        "input_hashes": {"cases.json": _sha(output / "cases.json")},
        "arithmetic": "All finite decimal outputs are directed outward from exact Fraction values; epsilon and alpha are exact binary64 dyadics.",
        "proof_chain": [
            "epsilon -> exact upper bound on ||U^dagger U-I||_2",
            "integer sqrt bracket -> outward link norm and d",
            "operator norm triangle bound -> H and y intervals",
            "exact Bernstein derivative/positivity and response bounds",
            "affine G(y) endpoint bound -> positive sandwich norm bound",
        ],
        "not_certified": [
            "the provenance or truth of epsilon for production links",
            "SU(3) determinant constraint",
            "floating-point H construction and Clenshaw application error",
            "same-budget optimizer comparison or production score",
        ],
    }
    _write_json(output / "protocol.json", protocol)
    readme = """# D11 exact-rational expanded-spectrum guard

This CPU diagnostic checks the scalar proof chain from an **assumed** worst-link residual cap to an outward enclosure for the spatial spectrum, degree-4 Bernstein response, and Gaussian sandwich norm. Each supplied epsilon is interpreted as its exact binary64 dyadic value; square roots are enclosed by integer-square-root bounds on a 192-bit dyadic grid, and all later arithmetic uses exact `Fraction` operations. Decimal endpoints in the report are rounded outward by exact comparison against their represented dyadic values.

For every spatial link assume `||U†U-I||₂ ≤ ε`. Then `||U||₂ ≤ s=sqrt(1+ε)`. With `d=(s-1)/2`, the three-direction hopping operator obeys `spec(H)⊂[-12(1+d),12d]`, hence `y=I+H/12∈[-d,1+d]`. For monotone degree-4 Bernstein controls `0≤b₀≤…≤b₄=1`,

```text
|P₄′(y)| ≤ 4(1-b₀)(1+2d)³
c = 4d(1+2d)³
b₀ ≥ c/(1+c)  =>  0 ≤ P₄(y) ≤ 1+c(1-b₀)
Gα(y)=1-6α+12αy
||Gα² P₄(H) Gα²|| ≤ max(|Gα(-d)|,|Gα(1+d)|)⁴ [1+c(1-b₀)]
```

The plot shows the expanded `y` interval, required `b₀` floor, and sandwich norm upper bound for six assumed epsilon values. The included code compares these rational enclosures with the existing float64 design helper. This certificate closes only the scalar arithmetic propagation under the stated epsilon assumption. It does **not** show that any production link satisfies epsilon, does not impose `det(U)=1`, and does not bound rounding in the applied `H` or Clenshaw recurrence. Physical evidence remains `1/0/0/1`, `NOT_READY/UNCERTIFIED`, `physical_score=null`, sealed inputs closed.

Reproduce from the repository root with `python -m tasks.optimize_gaussian.d11_spectral_fraction_diagnostic`.

![Expanded spectrum, coefficient floor, and sandwich bound](spectral_fraction_certificate.png)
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
