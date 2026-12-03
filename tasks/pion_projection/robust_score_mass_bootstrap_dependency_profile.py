"""Resource/dependency-pressure profile on one frozen synthetic Pion panel.

Only interval controls (cell budget and target ratio width) vary across rows.
The generated blocks, bootstrap indices/masses, arm covariances, estimand, and
mass domain stay fixed. This is a CPU diagnostic, not physical calibration.
"""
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

from tasks.pion_projection.robust_score_mass_bootstrap_diagnostic import (
    MASS_DOMAIN,
    ROOT,
    _array_hash,
    _interval_arm,
    build_synthetic_panel,
)
from tasks.pion_projection.robust_score_mass_bootstrap_interval import (
    enclose_complete_risk_ratio,
)


DEFAULT_OUT = ROOT / "tasks/pion_projection/robust_score_mass_bootstrap_dependency_profile_cpu_20261203_v1"
DEFAULT_BUDGETS = (16, 32, 64, 128, 256, 512)
DEFAULT_WIDTHS = ("0.10", "0.25", "0.50")
ARTIFACTS = ("README.md", "summary.json", "profile.csv", "cells.csv",
             "dependency_pressure.png")
SOURCE_PATHS = (
    "tasks/pion_projection/protocol.json",
    "tasks/pion_projection/statistics.py",
    "tasks/pion_projection/robust_score_mass_interval.py",
    "tasks/pion_projection/robust_score_mass_taylor.py",
    "tasks/pion_projection/robust_score_mass_bootstrap_interval.py",
    "tasks/pion_projection/robust_score_mass_bootstrap_diagnostic.py",
    "tasks/pion_projection/robust_score_mass_bootstrap_dependency_profile.py",
    "tests/test_pion_robust_score_mass_dependency_profile.py",
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def profile_cases(
    *,
    local: dict[str, Any],
    candidate: dict[str, Any],
    max_cells_values: tuple[int, ...],
    ratio_width_values: tuple[str, ...],
) -> list[dict[str, Any]]:
    """Run the declared Cartesian profile without changing any risk inputs."""
    rows = []
    for target_width in ratio_width_values:
        for max_cells in max_cells_values:
            result = enclose_complete_risk_ratio(
                local=local,
                candidate=candidate,
                mass_domain=MASS_DOMAIN,
                method="taylor2",
                target_ratio_width=target_width,
                max_cells=max_cells,
            )
            outer = result["global_risk_ratio_outer_enclosure"]
            if outer is not None:
                lo, hi = map(Decimal, outer)
                includes_one = lo <= Decimal(1) <= hi
                outer_width = str(hi - lo)
            else:
                includes_one = None
                outer_width = None
            leaf_widths = [
                Decimal(cell["risk_ratio"][1]) - Decimal(cell["risk_ratio"][0])
                for cell in result["cell_enclosures"]
            ]
            rows.append({
                "target_ratio_width": str(target_width),
                "max_cells": int(max_cells),
                "status": result["status"],
                "cell_count": result["cell_count"],
                "unresolved_count": result["unresolved_count"],
                "outer_enclosure_complete": result["outer_enclosure_complete"],
                "outer_risk_ratio": result["global_risk_ratio_outer_enclosure"],
                "outer_width": outer_width,
                "includes_equal_risk_1": includes_one,
                "max_leaf_width": str(max(leaf_widths)) if leaf_widths else None,
                "unresolved_mass_intervals": result["unresolved_mass_intervals"],
                "cell_enclosures": result["cell_enclosures"],
            })
    return rows


def _plot(path: Path, rows: list[dict[str, Any]]) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8))
    colors = {"0.10": "#4778a8", "0.25": "#c56c45", "0.50": "#4b8f65"}
    markers = {"0.10": "o", "0.25": "s", "0.50": "^"}
    for target in sorted({row["target_ratio_width"] for row in rows}, key=Decimal):
        group = [row for row in rows if row["target_ratio_width"] == target]
        color = colors.get(target, "#805ad5")
        marker = markers.get(target, "D")
        valid = [row for row in group if row["outer_width"] is not None]
        if valid:
            axes[0].plot(
                [row["max_cells"] for row in valid],
                [float(row["outer_width"]) for row in valid],
                marker=marker, color=color, label=f"target width {target}",
            )
        axes[1].plot(
            [row["max_cells"] for row in group],
            [row["unresolved_count"] for row in group],
            marker=marker, color=color, label=f"target width {target}",
        )
    axes[0].set_xscale("log", base=2)
    axes[0].set_yscale("log")
    axes[0].set_xlabel("maximum retained cells")
    axes[0].set_ylabel("global risk-ratio outer width")
    axes[0].set_title("Outer-envelope width vs compute budget")
    axes[0].grid(alpha=0.25, which="both")
    if any(row["outer_width"] is not None for row in rows):
        axes[0].legend(frameon=False)
    axes[1].set_xscale("log", base=2)
    axes[1].set_xlabel("maximum retained cells")
    axes[1].set_ylabel("unresolved mass cells")
    axes[1].set_title("Tolerance pressure / budget abstentions")
    axes[1].grid(alpha=0.25, which="both")
    axes[1].legend(frameon=False)
    fig.suptitle("Fixed-panel Taylor2 complete-risk dependency pressure")
    fig.tight_layout()
    fig.savefig(path, dpi=180)
    plt.close(fig)


def run(
    output: Path = DEFAULT_OUT,
    *,
    max_cells_values: tuple[int, ...] = DEFAULT_BUDGETS,
    ratio_width_values: tuple[str, ...] = DEFAULT_WIDTHS,
) -> dict[str, Any]:
    output = Path(output)
    if output.exists():
        raise FileExistsError(f"refusing to overwrite dependency profile: {output}")
    if not max_cells_values or not ratio_width_values:
        raise ValueError("profile requires at least one cell budget and one ratio width")
    if any(value < 1 for value in max_cells_values):
        raise ValueError("cell budgets must be positive")
    panel = build_synthetic_panel()
    local, candidate = map(
        _interval_arm, (panel["arms"]["local"], panel["arms"]["candidate"]),
    )
    rows = profile_cases(
        local=local,
        candidate=candidate,
        max_cells_values=tuple(max_cells_values),
        ratio_width_values=tuple(ratio_width_values),
    )
    panel_identity = {
        "seed": panel["seed"],
        "blocks_sha256": _array_hash(panel["data"]),
        "bootstrap_indices_sha256": _array_hash(panel["index"]),
        "bootstrap_masses_sha256": _array_hash(panel["bootstrap_masses"]),
        "local_mean_sha256": _array_hash(panel["arms"]["local"]["mean"]),
        "candidate_mean_sha256": _array_hash(panel["arms"]["candidate"]["mean"]),
        "local_inverse_sha256": _array_hash(panel["arms"]["local"]["inverse"]),
        "candidate_inverse_sha256": _array_hash(panel["arms"]["candidate"]["inverse"]),
    }
    panel_id = hashlib.sha256(
        json.dumps(panel_identity, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()
    for row in rows:
        row["panel_identity_sha256"] = panel_id

    output.mkdir(parents=True, exist_ok=False)
    profile_fields = (
        "panel_identity_sha256", "target_ratio_width", "max_cells", "status", "cell_count",
        "unresolved_count", "outer_enclosure_complete", "outer_risk_ratio",
        "outer_width", "includes_equal_risk_1", "max_leaf_width",
    )
    with (output / "profile.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=profile_fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows({key: json.dumps(row[key]) if isinstance(row[key], (list, dict))
                          else row[key] for key in profile_fields} for row in rows)
    cell_rows = []
    for case_index, row in enumerate(rows):
        for cell_index, cell in enumerate(row["cell_enclosures"]):
            cell_rows.append({
                "case_index": case_index,
                "target_ratio_width": row["target_ratio_width"],
                "max_cells": row["max_cells"],
                "cell_index": cell_index,
                "mass_lower": cell["mass_interval"][0],
                "mass_upper": cell["mass_interval"][1],
                "ratio_lower": cell["risk_ratio"][0],
                "ratio_upper": cell["risk_ratio"][1],
                "status": cell["status"],
                "reason": cell["reason"],
            })
    with (output / "cells.csv").open("w", newline="", encoding="utf-8") as handle:
        fields = ("case_index", "target_ratio_width", "max_cells", "cell_index",
                  "mass_lower", "mass_upper", "ratio_lower", "ratio_upper",
                  "status", "reason")
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(cell_rows)

    _plot(output / "dependency_pressure.png", rows)
    planned = len(rows)
    bounded = sum(row["outer_enclosure_complete"] for row in rows)
    useful = sum(row["outer_enclosure_complete"] and not row["includes_equal_risk_1"]
                 for row in rows)
    summary = {
        "schema": "pion-fixed-panel-complete-risk-dependency-pressure-v1",
        "classification": "SYNTHETIC_FROZEN_PANEL_COMPUTE_AND_INTERVAL_WIDTH_DIAGNOSTIC",
        "certified": False,
        "physical_score": None,
        "estimand": "statistics.risk() sample variance plus squared central departure; local/candidate ratio",
        "method": "Taylor2 complete-risk outward interval, with natural interval intersection",
        "mass_domain": list(MASS_DOMAIN),
        "panel_identity": panel_identity,
        "profile_axes": {"max_cells": list(max_cells_values),
                         "target_ratio_width": list(ratio_width_values)},
        "profile_rows": [{key: value for key, value in row.items()
                          if key not in {"cell_enclosures"}} for row in rows],
        "denominator": {"planned": planned, "bounded_outer": bounded,
                        "failed": 0, "abstained": planned - bounded,
                        "useful_excludes_one": useful,
                        "unit": "fixed-panel budget/tolerance profile setting"},
        "stopping_rule": (
            "Do not expand this synthetic panel if all bounded outer ratios still contain 1, "
            "or if tightening target width/increasing cell budget does not materially narrow "
            "the global outer width. Continue only with a predeclared precision target and "
            "a documented width reduction; otherwise prioritize independent real receipt intake."
        ),
        "text_flow": (
            "one deterministic 8-block/3-channel panel -> one fixed 12-row bootstrap index matrix "
            "and frozen bootstrap masses/covariances -> same complete variance-plus-departure "
            "estimand over mass [0.38,0.42] -> vary only max_cells and target_ratio_width -> "
            "Taylor2 interval partition -> outer width, unresolved cells, and equal-risk crossing -> "
            "stop synthetic expansion if no useful discrimination"
        ),
        "limitations": [
            "synthetic CPU fixture only; no chain-dependence coverage, real anchor/reference coverage, or production rounding proof",
            "the bootstrap masses and covariance matrices are frozen inputs, so the profile measures interval arithmetic pressure, not sampling uncertainty",
            "a finite outer interval can remain unresolved against the target width and can still cross equal risk",
            "no PP/A4P, production/validation blocks, gap/holdout, gauge, propagator, or sealed data were opened",
            "no physical ranking or calibration authorization follows from this diagnostic",
        ],
        "source_sha256": {name: _sha256(ROOT / name) for name in SOURCE_PATHS},
    }
    readme = [
        "# Fixed-panel dependency-pressure profile for complete synthetic Pion risk", "",
        "![Fixed-panel Taylor2 risk-ratio width and unresolved cells](dependency_pressure.png)", "",
        "The same deterministic 8-block/3-channel panel, bootstrap index matrix, fitted bootstrap masses, arm-specific late-time covariance, complete `statistics.risk()` estimand, and mass interval `[0.38, 0.42]` are held fixed. Each curve changes only the requested ratio-width tolerance; points change only the maximum subdivision-cell budget. `profile.csv` contains the outer envelope width and equal-risk crossing; `cells.csv` preserves cell-level ranges and budget-unresolved labels.", "",
        "Text flow: `fixed synthetic panel and bootstrap indices -> fixed complete-risk inputs -> vary only (max_cells, target_ratio_width) -> Taylor2 interval subdivision -> outer width + unresolved-cell count + whether ratio 1 remains possible -> stop/continue decision`. A smaller width target may consume the same or more cell budget; unresolved cells remain visible and are not silently dropped.", "",
        "| Target width | Max cells | Status | Leaves | Unresolved | Outer ratio | Outer width | Includes 1? |", "|---:|---:|---|---:|---:|---|---:|:---:|",
    ]
    for row in rows:
        readme.append(
            f"| {row['target_ratio_width']} | {row['max_cells']} | `{row['status']}` | "
            f"{row['cell_count']} | {row['unresolved_count']} | `{row['outer_risk_ratio']}` | "
            f"{row['outer_width']} | {row['includes_equal_risk_1']} |"
        )
    readme += [
        "",
        f"Denominator: `{planned}/{bounded}/0/{planned-bounded}` planned/bounded-outer/failed/abstained settings; `{useful}` settings have a bounded outer interval excluding 1. `summary.json` retains all unresolved mass intervals and the exact panel/index/covariance hashes.", "",
        "Interpretation: this profile probes numerical dependency and resource pressure in the interval enclosure. It does not narrow the bootstrap sampling distribution, establish calibration, or change the physical conclusion. If all bounded outer ratios still include 1, or additional cells/tighter width stop materially reducing the outer envelope, stop synthetic expansion and prioritize real independent block/anchor/source receipts. Status remains `NOT_READY/UNCERTIFIED`; `physical_score=null`; sealed inputs remain closed.", "",
    ]
    (output / "README.md").write_text("\n".join(readme), encoding="utf-8")
    summary["artifact_sha256"] = {
        name: _sha256(output / name) for name in ARTIFACTS if name != "summary.json"
    }
    (output / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    sums = {name: _sha256(output / name) for name in ARTIFACTS}
    (output / "SHA256SUMS").write_text(
        "".join(f"{digest}  {name}\n" for name, digest in sums.items()),
        encoding="utf-8",
    )
    return summary


def main() -> int:
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--budgets", nargs="+", type=int, default=DEFAULT_BUDGETS)
    parser.add_argument("--ratio-widths", nargs="+", default=DEFAULT_WIDTHS)
    args = parser.parse_args()
    result = run(args.output, max_cells_values=tuple(args.budgets),
                 ratio_width_values=tuple(args.ratio_widths))
    print(json.dumps({"output": str(args.output), "denominator": result["denominator"],
                      "profile_rows": result["profile_rows"],
                      "physical_score": None}, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
