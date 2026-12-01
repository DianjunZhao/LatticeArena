"""Screen a divided-difference design basis on all v23 unresolved D04 boxes."""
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

from tasks.optimize_gaussian.d04_continuous_profile_interval import (
    continuous_profile_box_lower_bound,
    synthetic_profile_region,
)


TASK_DIR = Path(__file__).resolve().parent
ROOT = TASK_DIR.parents[1]
INPUT_REPORT = TASK_DIR / "d04_continuous_profile_taylor_20261201_v23"
DEFAULT_OUT = TASK_DIR / "d04_divided_difference_unresolved_20261201_v2"
MIN_NEW_EXCLUDED_DOMAIN_FRACTION = 0.01
SOURCE_PATHS = {
    "diagnostic": "tasks/optimize_gaussian/d04_divided_difference_diagnostic.py",
    "interval_bound": "tasks/optimize_gaussian/d04_continuous_profile_interval.py",
    "raw_reader": "tasks/optimize_gaussian/d04_raw_reference.py",
    "hotelling": "tasks/optimize_gaussian/d04_matrix_normal_hotelling.py",
    "test": "tests/test_optimize_d04_continuous_profile_gap_bound.py",
}
INPUT_PATHS = {
    "v23_leaf_boxes": "tasks/optimize_gaussian/d04_continuous_profile_taylor_20261201_v23/leaf_boxes.csv",
    "v23_summary": "tasks/optimize_gaussian/d04_continuous_profile_taylor_20261201_v23/summary.json",
}


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _write_json(path: Path, value: Any) -> None:
    path.write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n",
                    encoding="utf-8")


def _plot(out: Path, rows: list[dict[str, Any]], summary: dict[str, Any]) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 5.0))
    fig.subplots_adjust(left=0.08, right=0.98, bottom=0.25, top=0.82, wspace=0.15)
    counts = summary["boxes"]
    labels = ["rank premise\ncertified", "rank premise\nabstained",
              "stronger than\nexisting bound", "newly\nexcluded"]
    values = [counts["rank_certified"], counts["rank_abstained"],
              counts["stronger_than_existing"], counts["newly_excluded"]]
    colors = ["#3b77a8", "#e3b455", "#559a77", "#b54b35"]
    bars = axes[0].bar(np.arange(4), values, color=colors, width=0.72)
    for bar, value in zip(bars, values):
        axes[0].text(bar.get_x() + bar.get_width() / 2, value + 0.8, str(value),
                     ha="center", va="bottom", fontsize=9)
    axes[0].set_xticks(np.arange(4), labels)
    axes[0].set_ylim(0, max(values + [1]) * 1.18)
    axes[0].set_ylabel("number of v23 unresolved leaves")
    axes[0].set_title(f"Rank gate and improvements (N={len(rows)})")
    axes[0].grid(axis="y", alpha=0.22)

    domain = summary["domain_area"]
    old_excluded = summary["baseline_excluded_area"] / domain
    new_excluded = summary["newly_excluded_area"] / domain
    unresolved = summary["remaining_unresolved_area"] / domain
    axes[1].barh([0], [old_excluded], color="#559a77", label="already excluded")
    axes[1].barh([0], [new_excluded], left=[old_excluded], color="#3b77a8",
                 label="newly excluded by basis change")
    axes[1].barh([0], [unresolved], left=[old_excluded + new_excluded],
                 color="#e3b455", label="still unresolved")
    axes[1].set_xlim(0.0, 1.0)
    axes[1].set_yticks([])
    axes[1].set_xlabel("fraction of full feasible domain")
    axes[1].set_title("Effect on v23 full-domain area")
    handles, legend_labels = axes[1].get_legend_handles_labels()
    axes[1].grid(axis="x", alpha=0.22)
    fig.legend(handles, legend_labels, frameon=False, fontsize=8, loc="lower center",
               bbox_to_anchor=(0.5, 0.06), ncol=3)
    fig.suptitle("D04 divided-difference basis + inverse-norm sigma bound: unresolved-box screen",
                 y=0.96)
    fig.savefig(out / "divided_difference_unresolved_screen.png", dpi=180)
    plt.close(fig)


def build(output: str | Path = DEFAULT_OUT) -> dict[str, Any]:
    out = Path(output)
    if out.exists():
        raise FileExistsError(f"refusing to overwrite existing D04 divided-difference report: {out}")
    out.mkdir(parents=True)
    source_snapshot = out / "source_snapshot"
    input_snapshot = out / "input_snapshot"
    source_snapshot.mkdir()
    input_snapshot.mkdir()

    source_records: dict[str, dict[str, str]] = {}
    for name, relative in SOURCE_PATHS.items():
        original = ROOT / relative
        snapshot = source_snapshot / f"{name}.py"
        shutil.copyfile(original, snapshot)
        source_records[name] = {
            "path": relative,
            "sha256": _sha(original),
            "snapshot": str(snapshot.relative_to(out)),
        }
    input_records: dict[str, dict[str, str]] = {}
    for name, relative in INPUT_PATHS.items():
        original = ROOT / relative
        snapshot = input_snapshot / original.name
        shutil.copyfile(original, snapshot)
        input_records[name] = {
            "path": relative,
            "sha256": _sha(original),
            "snapshot": str(snapshot.relative_to(out)),
        }

    input_summary = json.loads((ROOT / INPUT_PATHS["v23_summary"]).read_text())
    domain_area = float(input_summary["feasible_area_disposition"]["domain_area"])
    baseline_excluded_area = float(
        input_summary["feasible_area_disposition"]["excluded_area"]
    )
    with (ROOT / INPUT_PATHS["v23_leaf_boxes"]).open(newline="", encoding="utf-8") as stream:
        input_rows = [row for row in csv.DictReader(stream)
                      if row["disposition"] == "unresolved"]

    region, _ = synthetic_profile_region()
    rows: list[dict[str, Any]] = []
    errors: list[dict[str, Any]] = []
    for input_row in input_rows:
        try:
            box = tuple(json.loads(input_row["box"]))
            result = continuous_profile_box_lower_bound(
                region, box, precision_dps=45,
                projector_gap_mode="taylor_tangent_wedin_1x",
                column_scale_mode="center_unit_norm",
                basis_mode="state_divided_difference",
                sigma_bound_mode="inverse_induced_norm",
            )
            q_before = float(input_row["quadratic_lower"])
            q_after = float(result["quadratic_lower"])
            area = float(input_row["feasible_area"])
            cutoff = float(result["cutoff_upper"])
            rows.append({
                "source_leaf_id": int(input_row["node_id"]),
                "box": list(box),
                "m0_center": float(result["center_masses"][0]),
                "m0_hi": box[1],
                "feasible_area": area,
                "rank_certified": bool(result.get("full_rank_certified_for_box", False)),
                "basis_mode": result.get("basis_mode", "state_divided_difference"),
                "sigma_min_lower": result.get("center_design_sigma_min_lower"),
                "gram_inverse_frobenius_upper": result.get("center_gram_inverse_frobenius_upper"),
                "gram_inverse_induced_upper": result.get("center_gram_inverse_induced_upper"),
                "delta_design_upper": result.get("delta_design_frobenius_upper"),
                "quadratic_lower_before": q_before,
                "quadratic_lower_after": q_after,
                "quadratic_lower_gain": q_after - q_before,
                "cutoff_upper": cutoff,
                "stronger_than_existing": q_after > q_before,
                "newly_excluded": q_before <= float(input_row["cutoff_upper"])
                                    and q_after > cutoff,
                "status": result["status"],
            })
        except Exception as exc:  # retain full denominator and name every failed leaf
            errors.append({"source_leaf_id": int(input_row["node_id"]),
                           "error": f"{type(exc).__name__}: {exc}"})

    rank_certified = sum(row["rank_certified"] for row in rows)
    rank_abstained = len(input_rows) - rank_certified - len(errors)
    stronger = [row for row in rows if row["stronger_than_existing"]]
    newly_excluded = [row for row in rows if row["newly_excluded"]]
    newly_excluded_area = sum(row["feasible_area"] for row in newly_excluded)
    baseline_unresolved_area = sum(float(row["feasible_area"]) for row in input_rows)
    remaining_unresolved_area = baseline_unresolved_area - newly_excluded_area
    summary = {
        "schema": "optimize-d04-divided-difference-unresolved-screen-v2",
        "status": "PROMISING_REQUIRES_GLOBAL_REPLAY" if (
            newly_excluded_area / domain_area >= MIN_NEW_EXCLUDED_DOMAIN_FRACTION
        ) else "NO_GO_FOR_GLOBAL_BNB",
        "method": "per-channel divided-difference basis with analytic A4P f(m0)/m0 limit, Taylor-tangent enclosure, and min(inverse Frobenius, induced 1/inf) center-Gram norm upper bound",
        "inputs": "all unresolved feasible leaves from fixed synthetic v23 report; no production or sealed data",
        "minimum_newly_excluded_fraction_to_justify_global_replay": MIN_NEW_EXCLUDED_DOMAIN_FRACTION,
        "domain_area": domain_area,
        "baseline_excluded_area": baseline_excluded_area,
        "baseline_unresolved_area": baseline_unresolved_area,
        "newly_excluded_area": newly_excluded_area,
        "newly_excluded_domain_fraction": newly_excluded_area / domain_area,
        "remaining_unresolved_area": remaining_unresolved_area,
        "boxes": {
            "planned": len(input_rows),
            "rank_certified": rank_certified,
            "rank_abstained": rank_abstained,
            "failed": len(errors),
            "stronger_than_existing": len(stronger),
            "newly_excluded": len(newly_excluded),
        },
        "maximum_quadratic_lower_gain": max(
            (row["quadratic_lower_gain"] for row in rows), default=0.0,
        ),
        "sigma_bound_mode": "inverse_induced_norm",
        "global_profile_status": "CONTINUOUS_DOMAIN_COVERED_WITH_UNRESOLVED_BOXES",
        "physical_status": "NOT_READY/UNCERTIFIED",
        "physical_score": None,
        "sealed_inputs": "closed",
        "errors": errors,
    }
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with (out / "unresolved_leaf_comparison.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    _write_json(out / "summary.json", summary)
    protocol = {
        "schema": "optimize-d04-divided-difference-unresolved-protocol-v2",
        "source_hashes": source_records,
        "input_hashes": input_records,
        "bound_scope": "fixed synthetic known-R Hotelling region and all v23 unresolved feasible leaves; arithmetic method screen only",
        "reparameterization": "per-point fitted column spaces are equal for m0>0; at m0=0 the analytic A4P limit adds a direction, enlarging the model span and making exclusion conservative",
        "rank_policy": "if interval method cannot certify full rank for the transformed enclosing design, the leaf remains unresolved",
        "decision_rule": f"global replay only if new exclusions cover at least {MIN_NEW_EXCLUDED_DOMAIN_FRACTION:.1%} of full feasible domain",
        "precision_dps": 45,
        "projector_gap_mode": "taylor_tangent_wedin_1x",
        "column_scale_mode": "center_unit_norm",
        "basis_mode": "state_divided_difference",
        "sigma_bound_mode": "inverse_induced_norm",
    }
    _write_json(out / "protocol.json", protocol)
    readme = f"""# D04 divided-difference basis screen on v23 unresolved boxes

For each PP channel, the two original columns `(f(m0), f(m1))` are replaced by `(f(m0), [f(m1)-f(m0)]/(m1-m0))`. For positive mass gap this is an invertible basis change and leaves the fitted column space exactly unchanged. The A4P first column is additionally scaled to `f(m0)/m0`, with its analytic derivative limit at `m0=0`; there the transformed span can be larger than the original rank-deficient span, which is conservative for a residual lower bound. The exponential divided difference is evaluated with the entire `exprel(z)=(exp(z)-1)/z` function and interval endpoint bounds, avoiding cancellation near small mass gaps. Center singular values use the smaller of a Frobenius inverse bound and the induced `sqrt(||G^-1||_1 ||G^-1||_infinity)` bound, both enclosed with directed interval arithmetic.

![Rank gate and full-domain area impact of the divided-difference basis](divided_difference_unresolved_screen.png)

The diagnostic reevaluated all `{len(input_rows)}` feasible leaves unresolved in v23, with per-leaf input boxes and before/after bounds in `unresolved_leaf_comparison.csv`. Rank was certified on `{rank_certified}/{len(input_rows)}` boxes; `{rank_abstained}` remained rank-abstained; `{len(errors)}` evaluation errors were retained explicitly. The new basis gave a stronger lower bound on `{len(stronger)}` boxes and newly excluded `{len(newly_excluded)}` boxes with area `{newly_excluded_area:.12g}` (`{newly_excluded_area/domain_area:.6%}` of the complete feasible domain). The frozen threshold for a global replay is `{MIN_NEW_EXCLUDED_DOMAIN_FRACTION:.1%}`; status: **{summary['status']}**.

Text flow: `v23 unresolved leaves -> exact channel-wise column-space reparameterization -> interval enclosure of divided differences -> certified rank and projector gap -> compare Q lower bound with v23 -> preserve every abstained box -> replay only above the predeclared area threshold`.

This is an arithmetic-method screen on one synthetic known-`R`, matrix-normal region. It does not authenticate D04 inputs, covariance assumptions, finite-sample coverage, an E-reference, or a physical mass interval. Physical status remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed inputs remain closed.
"""
    (out / "README.md").write_text(readme, encoding="utf-8")
    _plot(out, rows, summary)
    artifacts = {
        str(path.relative_to(out)): _sha(path)
        for path in sorted(out.rglob("*"))
        if path.is_file() and path.name != "artifact_hashes.json"
    }
    _write_json(out / "artifact_hashes.json", artifacts)
    return summary


if __name__ == "__main__":
    print(json.dumps(build(), indent=2, sort_keys=True))
