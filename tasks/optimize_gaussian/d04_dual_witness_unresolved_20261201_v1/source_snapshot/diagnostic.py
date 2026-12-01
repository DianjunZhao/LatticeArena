"""Screen an opt-in directional residual lower bound on all v23 unresolved boxes."""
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
DEFAULT_OUT = TASK_DIR / "d04_dual_witness_unresolved_20261201_v1"
MIN_NEW_EXCLUDED_DOMAIN_FRACTION = 0.01
SOURCE_PATHS = {
    "diagnostic": "tasks/optimize_gaussian/d04_dual_witness_diagnostic.py",
    "interval_bound": "tasks/optimize_gaussian/d04_continuous_profile_interval.py",
    "raw_reader": "tasks/optimize_gaussian/d04_raw_reference.py",
    "hotelling": "tasks/optimize_gaussian/d04_matrix_normal_hotelling.py",
    "synthetic_region": "tasks/optimize_gaussian/d04_hotelling_known_r_diagnostic.py",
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


def _write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _plot(out: Path, rows: list[dict[str, Any]], summary: dict[str, Any]) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 5.0))
    fig.subplots_adjust(left=0.08, right=0.98, bottom=0.25, top=0.82, wspace=0.15)
    counts = summary["boxes"]
    labels = ["rank premise\ncertified", "rank premise\nabstained",
              "stronger than\nexisting bound", "newly\nexcluded"]
    values = [counts["dual_valid"], counts["dual_abstained_rank_or_evaluation"],
              counts["dual_bound_stronger_than_existing"], counts["newly_excluded"]]
    colors = ["#3b77a8", "#e3b455", "#559a77", "#b54b35"]
    bars = axes[0].bar(np.arange(4), values, color=colors, width=0.72)
    for bar, value in zip(bars, values):
        axes[0].text(bar.get_x() + bar.get_width() / 2, value + 0.8, str(value),
                     ha="center", va="bottom", fontsize=9)
    axes[0].set_xticks(np.arange(4), labels)
    axes[0].set_ylim(0, max(values + [1]) * 1.18)
    axes[0].set_ylabel("number of v23 unresolved leaves")
    axes[0].set_title(f"Rank gate and improvement counts (N={len(rows)})")
    axes[0].grid(axis="y", alpha=0.22)

    domain = summary["domain_area"]
    old_excluded = summary["baseline_excluded_area"] / domain
    new_excluded = summary["newly_excluded_area"] / domain
    unresolved = summary["remaining_unresolved_area"] / domain
    axes[1].barh([0], [old_excluded], color="#559a77", label="already excluded")
    axes[1].barh([0], [new_excluded], left=[old_excluded], color="#3b77a8",
                 label="newly excluded by dual witness")
    axes[1].barh([0], [unresolved], left=[old_excluded + new_excluded],
                 color="#e3b455", label="still unresolved")
    axes[1].set_xlim(0.0, 1.0)
    axes[1].set_yticks([])
    axes[1].set_xlabel("fraction of full feasible domain")
    axes[1].set_title("The new witness adds no global exclusion area")
    handles, legend_labels = axes[1].get_legend_handles_labels()
    axes[1].grid(axis="x", alpha=0.22)
    fig.legend(handles, legend_labels, frameon=False, fontsize=8, loc="lower center",
               bbox_to_anchor=(0.5, 0.06), ncol=3)
    fig.suptitle("D04 directional residual witness: fixed-budget unresolved-box screen", y=0.96)
    fig.savefig(out / "dual_witness_unresolved_screen.png", dpi=180)
    plt.close(fig)


def build(output: str | Path = DEFAULT_OUT) -> dict[str, Any]:
    out = Path(output)
    if out.exists():
        raise FileExistsError(f"refusing to overwrite existing D04 dual-witness report: {out}")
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
    with (ROOT / INPUT_PATHS["v23_leaf_boxes"]).open(newline="", encoding="utf-8") as stream:
        input_rows = [row for row in csv.DictReader(stream)
                      if row["disposition"] == "unresolved"]
    region, _ = synthetic_profile_region()
    rows: list[dict[str, Any]] = []
    errors: list[dict[str, Any]] = []
    base_excluded_area = float(input_summary["feasible_area_disposition"]["excluded_area"])
    for index, input_row in enumerate(input_rows):
        try:
            box = tuple(json.loads(input_row["box"]))
            result = continuous_profile_box_lower_bound(
                region,
                box,
                precision_dps=45,
                projector_gap_mode="taylor_tangent_wedin_1x",
                column_scale_mode="center_unit_norm",
                dual_witness_mode="fixed_center_residual",
            )
            q_old = float(input_row["quadratic_lower"])
            q_new = float(result["quadratic_lower"])
            area = float(input_row["feasible_area"])
            newly_excluded = (
                q_old <= float(input_row["cutoff_upper"])
                and q_new > float(result["cutoff_upper"])
            )
            dual_lower = result["residual_lower_dual_witness"]
            existing_lower = result["residual_lower_without_dual_witness"]
            rows.append({
                "source_leaf_id": int(input_row["node_id"]),
                "box": list(box),
                "m0_center": 0.5 * (box[0] + box[1]),
                "m0_hi": box[1],
                "feasible_area": area,
                "existing_residual_lower": existing_lower,
                "dual_witness_residual_lower": dual_lower,
                "dual_witness_used": bool(result["dual_witness_used"]),
                "full_rank_certified_for_box": bool(result["full_rank_certified_for_box"]),
                "quadratic_lower_before": q_old,
                "quadratic_lower_after": q_new,
                "quadratic_lower_gain": q_new - q_old,
                "cutoff_upper": float(result["cutoff_upper"]),
                "newly_excluded": newly_excluded,
                "status": result["status"],
            })
        except Exception as exc:  # report full planned denominator on any local failure
            errors.append({"source_leaf_id": int(input_row["node_id"]),
                           "error": f"{type(exc).__name__}: {exc}"})

    dual_valid = sum(bool(row["dual_witness_used"]) for row in rows)
    dual_abstained = len(input_rows) - dual_valid - len(errors)
    newly_excluded_rows = [row for row in rows if row["newly_excluded"]]
    newly_excluded_area = sum(row["feasible_area"] for row in newly_excluded_rows)
    baseline_unresolved_area = sum(float(row["feasible_area"]) for row in input_rows)
    remaining_unresolved_area = baseline_unresolved_area - newly_excluded_area
    stronger = [row for row in rows if row["dual_witness_used"] and
                row["dual_witness_residual_lower"] > row["existing_residual_lower"]]
    summary = {
        "schema": "optimize-d04-dual-witness-unresolved-screen-v1",
        "status": "NO_GO_FOR_GLOBAL_BNB" if (
            newly_excluded_area / domain_area < MIN_NEW_EXCLUDED_DOMAIN_FRACTION
        ) else "PROMISING_LOCAL_SCREEN_REQUIRES_GLOBAL_REPLAY",
        "method": "fixed center-residual dual vector u; bound residual by (|u^T y|-||y|| ||A^T u||/sigma_min(A))/||u|| with directed interval arithmetic",
        "inputs": "all unresolved feasible leaves from the fixed synthetic v23 report; no production or sealed data",
        "minimum_newly_excluded_fraction_to_justify_global_replay": MIN_NEW_EXCLUDED_DOMAIN_FRACTION,
        "domain_area": domain_area,
        "baseline_excluded_area": base_excluded_area,
        "baseline_unresolved_area": baseline_unresolved_area,
        "newly_excluded_area": newly_excluded_area,
        "newly_excluded_domain_fraction": newly_excluded_area / domain_area,
        "remaining_unresolved_area": remaining_unresolved_area,
        "boxes": {
            "planned": len(input_rows),
            "dual_valid": dual_valid,
            "dual_abstained_rank_or_evaluation": dual_abstained,
            "failed": len(errors),
            "newly_excluded": len(newly_excluded_rows),
            "dual_bound_stronger_than_existing": len(stronger),
        },
        "maximum_quadratic_lower_gain": max(
            (row["quadratic_lower_gain"] for row in rows), default=0.0,
        ),
        "global_profile_status": "CONTINUOUS_DOMAIN_COVERED_WITH_UNRESOLVED_BOXES",
        "physical_status": "NOT_READY/UNCERTIFIED",
        "physical_score": None,
        "sealed_inputs": "closed",
        "errors": errors,
    }
    _write_csv(out / "unresolved_leaf_comparison.csv", rows)
    _write_json(out / "summary.json", summary)
    protocol = {
        "schema": "optimize-d04-dual-witness-unresolved-protocol-v1",
        "source_hashes": source_records,
        "input_hashes": input_records,
        "bound_scope": "fixed stored synthetic Hotelling region and v23 unresolved leaves; no statistical or physical inference",
        "rank_policy": "if the current interval method does not certify full column rank, the dual-witness route abstains and the box remains unresolved",
        "decision_rule": f"run a global BnB replay only if the new bound excludes at least {MIN_NEW_EXCLUDED_DOMAIN_FRACTION:.1%} of the full feasible domain on this exhaustive unresolved-leaf screen",
        "precision_dps": 45,
        "column_scale_mode": "center_unit_norm",
    }
    _write_json(out / "protocol.json", protocol)
    readme = f"""# D04 directional dual-witness screen on v23 unresolved boxes

The v23 Taylor-tangent B&B ended under its frozen two-increment low-yield rule, so this diagnostic tests a different lower-bound construction without increasing the node budget. For any fixed nonzero vector `u` and design `A`,

```text
||P_perp(A) y|| >= |u^T y|/||u|| - ||P_A u|| ||y||/||u||
||P_A u|| <= ||A^T u|| / sigma_min(A)
```

The direction comes from the binary64 center residual, then its stored components are treated as exact dyadic inputs. The eight components of `A^T u`, the norm terms and the rank denominator are enclosed with directed interval arithmetic. If full rank cannot be certified for the box, the new route abstains there. The normal B&B bound remains the default; the witness is opt-in.

![Comparison of the dual witness with existing residual bounds and its effect on v23's full-domain area](dual_witness_unresolved_screen.png)

The screen reevaluated all `{len(input_rows)}` unresolved feasible leaves in the v23 report. Node-level denominators are in `summary.json`; per-leaf boxes and bounds are in `unresolved_leaf_comparison.csv`. The new witness was usable on `{dual_valid}/{len(input_rows)}` boxes and abstained on `{dual_abstained}` because a full-rank interval premise was unavailable. It was stronger than the existing residual lower bound on `{len(stronger)}` boxes, and it newly excluded `{len(newly_excluded_rows)}` boxes with total area `{newly_excluded_area:.12g}` (`{newly_excluded_area/domain_area:.6%}` of the full feasible domain). The operational bar for justifying a global replay is `{MIN_NEW_EXCLUDED_DOMAIN_FRACTION:.1%}`, matching the area-gain scale used in the v23 B&B stopping rule. Status: **{summary['status']}**.

The figure's left panel counts boxes that certify the rank premise, abstain at that gate, improve the existing bound, or become newly excluded. The right panel separates v23's previously excluded area from the newly excluded and still-unresolved area. Text flow: `v23 unresolved leaves -> fixed center residual u -> interval A^T u and sigma_min -> dual residual lower bound -> max with existing bounds -> newly excluded feasible area -> stop or propose a new global replay`.

This is a conditional arithmetic-method screen for one synthetic known-`R`, matrix-normal region. It does not create an Optimize reference, validate the Hotelling model, establish finite-sample coverage, or change D04/D06/D11 status. Global profile classification remains abstained; D04/D06/D11 remain `NOT_READY/UNCERTIFIED`, `physical_score=null`, with sealed inputs closed.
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
