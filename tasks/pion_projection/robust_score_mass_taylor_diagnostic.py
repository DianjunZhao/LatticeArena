"""Compare natural and second-order Taylor mass enclosures on fixed synthetic cases."""
from __future__ import annotations

import csv
import hashlib
import json
from decimal import Decimal
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tasks.pion_projection.robust_score_mass_interval import enclose_continuous_mass
from tasks.pion_projection.robust_score_mass_interval_diagnostic import CASES, DOMAIN
from tasks.pion_projection.robust_score_mass_taylor import enclose_continuous_mass_taylor2


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / "tasks/pion_projection/robust_score_mass_taylor_cpu_20261203_v1"
METHODS = ("natural", "taylor2")
SOURCE_PATHS = (
    "tasks/pion_projection/robust_score_mass_interval.py",
    "tasks/pion_projection/robust_score_mass_interval_diagnostic.py",
    "tasks/pion_projection/robust_score_mass_taylor.py",
    "tasks/pion_projection/robust_score_mass_taylor_diagnostic.py",
    "tests/test_pion_robust_score_mass_taylor.py",
)
ARTIFACTS = ("README.md", "summary.json", "mass_interval_method_comparison.png", "mass_cells.csv")


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _cell_rows(case_id: str, method: str, result: dict[str, Any]) -> list[dict[str, str]]:
    rows = []
    represented: set[tuple[str, str]] = set()
    unresolved = {(entry[0], entry[1]): entry[2]
                  for entry in result["unresolved_mass_intervals"]}
    for index, cell in enumerate(result["cell_enclosures"]):
        left, right = cell["mass_interval"]
        represented.add((left, right))
        reason = unresolved.get((left, right), cell.get("reason", ""))
        rows.append({
            "case_id": case_id, "method": method, "cell_index": str(index),
            "mass_lower": left, "mass_upper": right,
            "risk_ratio_lower": cell["risk_ratio"][0],
            "risk_ratio_upper": cell["risk_ratio"][1],
            "status": "UNRESOLVED" if reason else "ENCLOSED", "reason": reason,
        })
    for (left, right), reason in unresolved.items():
        if (left, right) not in represented:
            rows.append({
                "case_id": case_id, "method": method, "cell_index": "",
                "mass_lower": left, "mass_upper": right,
                "risk_ratio_lower": "", "risk_ratio_upper": "",
                "status": "ABSTAINED", "reason": reason,
            })
    return rows


def _unresolved_mass_length(result: dict[str, Any]) -> Decimal:
    total = Decimal(0)
    for left, right, _ in result["unresolved_mass_intervals"]:
        total += Decimal(right) - Decimal(left)
    return total


def _plot(path: Path, results: dict[str, dict[str, dict[str, Any]]]) -> None:
    case_ids = [case["case_id"] for case in CASES]
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.8))
    x = np.arange(len(case_ids))
    width = 0.34
    colors = {"natural": "#4778a8", "taylor2": "#c56c45"}
    for offset, method in enumerate(METHODS):
        complete_widths = []
        unresolved_lengths = []
        for case_id in case_ids:
            result = results[case_id][method]
            outer = result["global_risk_ratio_outer_enclosure"]
            if outer is None:
                complete_widths.append(np.nan)
            else:
                complete_widths.append(float(Decimal(outer[1]) - Decimal(outer[0])))
            unresolved_lengths.append(float(_unresolved_mass_length(result)))
        offsets = x + (offset - 0.5) * width
        axes[0].bar(offsets, np.nan_to_num(complete_widths, nan=0.0), width,
                    color=colors[method], label=method)
        for pos, value, result in zip(offsets, complete_widths,
                                      (results[case_id][method] for case_id in case_ids)):
            if np.isnan(value):
                axes[0].bar(pos, 0.02, width, color="white", edgecolor=colors[method],
                            hatch="///", linewidth=1.0)
                axes[0].text(pos, 0.024, "no\nouter", ha="center", va="bottom", fontsize=7)
        axes[1].bar(offsets, unresolved_lengths, width,
                    color=colors[method], label=method)
    axes[0].set_xticks(x, [name.replace("_", "\n") for name in case_ids], fontsize=7)
    axes[0].set_ylabel("global risk-ratio outer width (only if fully bounded)")
    axes[0].set_title("Available global outer enclosure")
    axes[1].set_xticks(x, [name.replace("_", "\n") for name in case_ids], fontsize=7)
    axes[1].set_ylabel("total mass length of retained unresolved cells")
    axes[1].set_title("Where each method abstains")
    for axis in axes:
        axis.grid(axis="y", alpha=0.25)
        axis.legend(frameon=False, fontsize=8)
    fig.suptitle("Natural intervals vs second-order shared-mass Taylor forms")
    fig.tight_layout()
    fig.savefig(path, dpi=180)
    plt.close(fig)


def run(output: Path = DEFAULT_OUT, *, max_cells: int = 512,
        target_width: str = "0.05") -> dict[str, Any]:
    if output.exists():
        raise FileExistsError(f"refusing to overwrite Taylor mass report: {output}")
    results: dict[str, dict[str, dict[str, Any]]] = {}
    rows: list[dict[str, str]] = []
    for case in CASES:
        case_id = case["case_id"]
        results[case_id] = {}
        common = {
            "ground_mass": case["ground_mass"],
            "local_ratio": case["local_ratio"],
            "candidate_ratio": case["candidate_ratio"],
            "mass_domain": DOMAIN,
            "target_ratio_width": target_width,
            "max_cells": max_cells,
        }
        results[case_id]["natural"] = enclose_continuous_mass(**common)
        results[case_id]["taylor2"] = enclose_continuous_mass_taylor2(**common)
        for method in METHODS:
            rows.extend(_cell_rows(case_id, method, results[case_id][method]))

    output.mkdir(parents=True, exist_ok=False)
    with (output / "mass_cells.csv").open("w", newline="", encoding="utf-8") as handle:
        fields = ("case_id", "method", "cell_index", "mass_lower", "mass_upper",
                  "risk_ratio_lower", "risk_ratio_upper", "status", "reason")
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    _plot(output / "mass_interval_method_comparison.png", results)

    case_summaries = {}
    for case_id, methods in results.items():
        case_summaries[case_id] = {}
        for method, result in methods.items():
            case_summaries[case_id][method] = {
                key: result[key] for key in (
                    "status", "cell_count", "unresolved_count", "outer_enclosure_complete",
                    "global_risk_ratio_outer_enclosure", "global_score_outer_enclosure_100",
                    "unresolved_mass_intervals",
                )
            }
            case_summaries[case_id][method]["unresolved_mass_length"] = str(
                _unresolved_mass_length(result)
            )
    planned = len(CASES) * len(METHODS)
    valid = sum(
        case_summaries[case_id][method]["outer_enclosure_complete"]
        for case_id in case_summaries for method in METHODS
    )
    summary = {
        "schema": "pion-noiseless-mass-natural-vs-taylor2-v1",
        "classification": "SYNTHETIC_NOISELESS_MASS_ENCLOSURE_METHOD_COMPARISON",
        "certified": False,
        "certified_arithmetic": True,
        "physical_score": None,
        "domain": list(DOMAIN),
        "estimand": "same noiseless amplitude-fit departure ratio D(local;m)/D(candidate;m) as the preceding mass-interval report",
        "methods": {
            "natural": "outward interval arithmetic with adaptive mass subdivision",
            "taylor2": "natural interval intersected with midpoint value + point first derivative * delta + 0.5 * interval second derivative * delta^2",
            "shared_variable": "one common continuous mass variable is propagated through amplitude fit and early-time departure by interval jets",
        },
        "protocol": {"max_cells_per_case_method": max_cells,
                     "target_ratio_width": target_width,
                     "method_comparison": "same synthetic cases and domain; each method retains its own full leaf partition"},
        "case_results": case_summaries,
        "scenario_denominator": {
            "planned": planned, "valid": valid, "failed": 0, "abstained": planned - valid,
            "unit": "synthetic spectrum x method; valid means a full outer risk-ratio enclosure exists",
        },
        "cell_denominator": {
            "planned": len(rows),
            "valid": sum(row["status"] == "ENCLOSED" for row in rows),
            "failed": 0,
            "abstained": sum(row["status"] != "ENCLOSED" for row in rows),
            "unit": "method-specific closed or unresolved mass cell; all retained in mass_cells.csv",
        },
        "text_flow": (
            "freeze original four synthetic signal cases -> run natural and second-order shared-mass Taylor on the same mass domain -> "
            "intersect sound enclosures -> split unresolved/wide cells within fixed budget -> retain every leaf and abstention -> "
            "compare outer widths and unresolved mass length -> keep physical score null"
        ),
        "limitations": [
            "second-order Taylor bound is deterministic and conditional on positive interval denominators and differentiable amplitude model",
            "neither method includes bootstrap variance, covariance weighting, dependent-block coverage, or physical reference uncertainty",
            "synthetic method comparison cannot certify PP/A4P data or the released v1 score",
            "no production, validation, or sealed input was accessed",
        ],
        "source_sha256": {path: _sha256(ROOT / path) for path in SOURCE_PATHS},
    }
    (output / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    readme = [
        "# Pion continuous-mass natural vs Taylor2 enclosure",
        "",
        "**Synthetic deterministic diagnostic only.** This compares two outward enclosures for the same noiseless amplitude-fit departure ratio over the same continuous mass domain. It is not `statistics.risk()` and it does not change the v1 evaluator.",
        "",
        "![Natural vs Taylor2 mass interval comparison](mass_interval_method_comparison.png)",
        "",
        "The second-order form keeps one common mass variable through the periodic shape, late-time amplitude fit, and early-time residuals. For each subinterval it bounds `D(m)` by `D(m0) + D'(m0)(m-m0) + 0.5 D''(I)(m-m0)^2`, intersects this with the existing natural interval, and then forms the positive ratio. `D'(m0)` is evaluated at a point interval; `D''(I)` is propagated as an outward interval jet. All method-specific subcells, including budget leaves and denominator-sign abstentions, are in `mass_cells.csv`.",
        "",
        "| Case | Natural full outer? | Natural cells / unresolved | Taylor2 full outer? | Taylor2 cells / unresolved |",
        "|---|---|---:|---|---:|",
    ]
    for case_id, methods in case_summaries.items():
        natural, taylor = methods["natural"], methods["taylor2"]
        readme.append(
            f"| `{case_id}` | {natural['outer_enclosure_complete']} | "
            f"{natural['cell_count']} / {natural['unresolved_count']} | "
            f"{taylor['outer_enclosure_complete']} | {taylor['cell_count']} / {taylor['unresolved_count']} |"
        )
    readme += [
        "",
        f"Scenario denominator: `{planned}/{valid}/{planned-valid}/0` planned/valid/failed/abstained; every natural and Taylor2 leaf is preserved. The paired comparison has its own fixed cell budget `{max_cells}` per case and method and target ratio width `{target_width}`. A complete outer ratio is reported only if unresolved cells do not contain an unbounded denominator gap; a budget-only leaf retains its own outward ratio.",
        "",
        "The Taylor2 remainder is sound only under its explicit positive-denominator checks. `ABSTAIN` is preserved whenever an interval division cannot prove positivity or the cell budget is exhausted. Narrower cells or a smaller reported width do not imply statistical coverage.",
        "",
        "Text flow: `same frozen synthetic signals -> common-mass interval jets -> point value/derivative + interval curvature remainder -> intersect natural bounds -> fixed-budget subdivision with full leaf denominator -> graph + CSV + hashes -> physical_score=null`.",
        "",
        "No PP/A4P, production, validation, or sealed data was used. The method study does not provide block dependence, simultaneous confidence, anchor/reference coverage, or a physical score; Pion remains `NOT_READY/UNCERTIFIED` and `physical_score=null`.",
        "",
    ]
    (output / "README.md").write_text("\n".join(readme), encoding="utf-8")
    artifacts = {name: _sha256(output / name) for name in ARTIFACTS}
    (output / "SHA256SUMS").write_text(
        "".join(f"{digest}  {name}\n" for name, digest in artifacts.items()),
        encoding="utf-8",
    )
    summary["artifact_sha256"] = artifacts
    return summary


def main() -> int:
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--max-cells", type=int, default=512)
    parser.add_argument("--target-width", default="0.05")
    args = parser.parse_args()
    result = run(args.output, max_cells=args.max_cells, target_width=args.target_width)
    print(json.dumps({
        "output": str(args.output),
        "denominator": result["scenario_denominator"],
        "case_summary": result["case_results"],
        "physical_score": None,
    }, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
