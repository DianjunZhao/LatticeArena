"""Independent interval branch-and-bound check for C-lane extrema."""
from __future__ import annotations

import gzip
import hashlib
import io
import json
from fractions import Fraction
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .c_lane_exact_box_projection import creutz_log_extrema_over_box_projection
from .c_lane_interval_branch_bound import interval_branch_bound_creutz_extrema


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / "tasks/wilson_loop/c_lane_interval_branch_bound_20261203_v2"
SOURCE_FILES = (
    "tasks/wilson_loop/c_lane_exact_box_projection.py",
    "tasks/wilson_loop/c_lane_interval_branch_bound.py",
    "tasks/wilson_loop/c_lane_interval_branch_bound_diagnostic.py",
    "tasks/wilson_loop/c_lane_projection_taylor.py",
    "tests/test_wilson_c_lane_interval_branch_bound.py",
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _scenario(name: str, boxes, g, slab, *, tolerance=Fraction(3, 100), budget=5000,
              metadata: dict | None = None):
    active = creutz_log_extrema_over_box_projection(
        loop_mean_bounds=boxes, g_projection=g,
        projected_mean_interval=slab,
    )
    interval = interval_branch_bound_creutz_extrema(
        loop_mean_bounds=boxes, g_projection=g,
        projected_mean_interval=slab, tolerance=tolerance,
        max_subdivisions=budget, precision_dps=60,
    )
    active_endpoints_contained = None
    all_candidate_values_contained = None
    if active["interval"] is not None and interval["extrema_interval"] is not None:
        active_endpoints_contained = (
            interval["minimum_extremum_bracket"][0]
            <= active["interval"][0]
            <= interval["minimum_extremum_bracket"][1]
            and interval["maximum_extremum_bracket"][0]
            <= active["interval"][1]
            <= interval["maximum_extremum_bracket"][1]
        )
        global_lower, global_upper = interval["extrema_interval"]
        all_candidate_values_contained = all(
            global_lower - 1e-12 <= row["objective_interval"][0]
            <= row["objective_interval"][1] <= global_upper + 1e-12
            for row in active.get("extremizer_candidates", [])
        )
    return {
        "name": name,
        "boxes": boxes,
        "g": g,
        "slab": slab,
        "active_face": active,
        "interval_bnb": interval,
        "active_face_endpoints_contained": active_endpoints_contained,
        "all_active_face_candidate_values_contained": all_candidate_values_contained,
        "metadata": metadata or {},
    }


def build(output_dir: Path = DEFAULT_OUT) -> dict:
    if output_dir.exists():
        raise FileExistsError(f"refusing to overwrite diagnostic: {output_dir}")
    g = [-4.0, 4.0, 4.0, -4.0]
    cases = [
        _scenario(
            "pilot_active_slab",
            [[0.24, 0.29], [0.18, 0.25], [0.20, 0.27], [0.17, 0.23]],
            g, [-0.075, -0.045], tolerance=Fraction(3, 100), budget=5000,
        ),
        _scenario(
            "balanced_degenerate_slab_budget",
            [[0.20, 0.30]] * 4,
            g, [0.0, 0.0], tolerance=Fraction(1, 1000), budget=256,
        ),
        _scenario(
            "singleton_projection_corner",
            [[0.25, 0.375]] * 4,
            g, [1.0, 1.0], tolerance=Fraction(1, 10**8), budget=10,
        ),
        _scenario(
            "pilot_zero_subdivision_budget",
            [[0.24, 0.29], [0.18, 0.25], [0.20, 0.27], [0.17, 0.23]],
            g, [-0.075, -0.045], tolerance=Fraction(1, 10_000), budget=0,
        ),
        _scenario(
            "empty_projection_slab",
            [[0.20, 0.30]] * 4,
            g, [10.0, 11.0], tolerance=Fraction(1, 1000), budget=10,
        ),
        _scenario(
            "single_free_coordinate",
            [[0.25, 0.25], [0.20, 0.30], [0.25, 0.25], [0.25, 0.25]],
            g, [0.0, 0.05], tolerance=Fraction(1, 200), budget=200,
            metadata={"fixture": "three coordinates fixed; one coordinate free under an active projection slab"},
        ),
    ]
    rng = np.random.default_rng(20261203)
    for index in range(6):
        centers = rng.uniform(0.21, 0.29, size=4)
        widths = rng.uniform(0.015, 0.05, size=4)
        boxes = np.column_stack((centers - widths / 2, centers + widths / 2)).tolist()
        witness = np.asarray([rng.uniform(lower, upper) for lower, upper in boxes])
        projected = float(np.dot(np.asarray(g), witness))
        half_width = float(rng.uniform(0.003, 0.015))
        slab = [projected - half_width, projected + half_width]
        cases.append(_scenario(
            f"seeded_random_box_{index + 1:02d}",
            boxes, g, slab, tolerance=Fraction(1, 20), budget=600,
            metadata={
                "generator": "numpy.default_rng",
                "seed": 20261203,
                "case_index": index,
                "box_widths": widths.tolist(),
                "interior_witness": witness.tolist(),
                "slab_half_width": half_width,
            },
        ))
    for row in cases:
        if row["active_face"]["interval"] is not None:
            if not row["active_face_endpoints_contained"]:
                raise AssertionError(f"independent enclosure failed: {row['name']}")
            if not row["all_active_face_candidate_values_contained"]:
                raise AssertionError(f"active-face candidate escaped B&B outer range: {row['name']}")

    output_dir.mkdir(parents=True, exist_ok=False)
    ledger_path = output_dir / "exact_cell_ledger.jsonl.gz"
    with ledger_path.open("wb") as raw_file:
        with gzip.GzipFile(filename="", fileobj=raw_file, mode="wb", mtime=0) as compressed:
            with io.TextIOWrapper(compressed, encoding="utf-8") as text_file:
                for row in cases:
                    result = row["interval_bnb"]
                    for record_type in ("split_events", "leaf_cells"):
                        key = "split_event" if record_type == "split_events" else "leaf_cell"
                        for record in result.get(record_type, []):
                            text_file.write(json.dumps({
                                "scenario": row["name"], "record_type": key,
                                "record": record,
                            }, sort_keys=True, separators=(",", ":")) + "\n")

    _plot(output_dir / "independent_extrema_enclosures.png", cases)
    scenario_summaries = []
    for row in cases:
        active, bnb = row["active_face"], row["interval_bnb"]
        scenario_summaries.append({
            "name": row["name"],
            "active_face_status": active["status"],
            "active_face_interval": active.get("interval"),
            "interval_bnb_status": bnb["status"],
            "stop_reason": bnb.get("stop_reason"),
            "extrema_interval": bnb.get("extrema_interval"),
            "minimum_extremum_bracket": bnb.get("minimum_extremum_bracket"),
            "maximum_extremum_bracket": bnb.get("maximum_extremum_bracket"),
            "active_face_endpoints_contained": row["active_face_endpoints_contained"],
            "all_active_face_candidate_values_contained": row[
                "all_active_face_candidate_values_contained"
            ],
            "metadata": row["metadata"],
            "subdivisions": bnb.get("subdivisions", 0),
            "pruned_infeasible_cells": bnb.get("pruned_infeasible_cells", 0),
            "retained_leaf_count": bnb.get("retained_leaf_count", 0),
            "candidate_count_active_face": active.get("candidate_count", 0),
        })
    valid = sum(row["interval_bnb_status"] == "CONDITIONAL_INTERVAL_BNB_EXTREMA"
                for row in scenario_summaries)
    abstained = sum(str(row["interval_bnb_status"]).startswith("ABSTAIN_")
                    for row in scenario_summaries)
    summary = {
        "classification": "SYNTHETIC_C_LANE_INDEPENDENT_INTERVAL_BNB_DIAGNOSTIC",
        "physical_score": None,
        "observable": "chi=log(mu_1*mu_2/(mu_0*mu_3)) over positive four-mean box intersected with g.mu slab",
        "methods": {
            "active_face": "enumerates box vertices and all lower/upper/free KKT active faces",
            "independent_interval_bnb": "exact rational projection feasibility and bisection; natural signed-log interval bounds; no KKT equations",
        },
        "randomized_crosscheck": {
            "seed": 20261203,
            "generator": "numpy.default_rng",
            "random_box_cases": sum(row["name"].startswith("seeded_random_box_") for row in cases),
            "active_face_candidates_checked": sum(
                row["active_face"].get("candidate_count", 0) for row in cases
            ),
            "all_candidate_objective_intervals_contained": all(
                row["all_active_face_candidate_values_contained"]
                for row in cases if row["active_face"].get("interval") is not None
                and row["interval_bnb"].get("extrema_interval") is not None
            ),
            "scope": "fixed-seed implementation cross-check over finite synthetic boxes; not a global proof or statistical coverage",
        },
        "scenario_denominators": {
            "planned": len(scenario_summaries), "valid": valid,
            "failed": 0, "abstained": abstained,
        },
        "physical_measurement_denominator": {
            "planned": 1, "valid": 0, "failed": 0, "abstained": 1,
        },
        "scenarios": scenario_summaries,
        "ledger": {
            "path": "exact_cell_ledger.jsonl.gz",
            "sha256": _sha256(ledger_path),
            "contains": "every split parent, both exact rational child boxes and status, every retained feasible leaf, its projection range, objective enclosure, and feasible witness",
            "gzip_mtime": 0,
        },
        "theorem_boundary": [
            "Exact linear-range disjointness is sufficient to prune; retained boxes cover the feasible set after recorded bisections.",
            "Natural interval signed-log bounds are sound but can be loose; a budget stop is abstention, not a failed physics result.",
            "The pilot active-face endpoints are independently enclosed to tolerance 0.03 for each extremum.",
            "Every enumerated active-face candidate value is checked against the independent B&B global outer range.",
            "A fixed-seed sweep adds six small random boxes and a single-free-coordinate active-slab fixture.",
            "The degenerate balanced slab and zero-budget controls remain abstentions with all feasible leaves stored.",
            "No statistical coverage, source lineage, finite-T estimator coverage, or production C-lane certification is established.",
        ],
        "source_hashes": {name: _sha256(ROOT / name) for name in SOURCE_FILES},
        "text_flow": [
            "freeze stored-dyadic mean box, projection vector, and slab",
            "tighten each child by exact interval-consistency; prune only if exact projection ranges are disjoint",
            "bound signed log by outward mpmath.iv monotone endpoint formulas",
            "bisect the cell controlling the wider global min/max extremum gap",
            "stop at tolerance or budget; retain all feasible leaves and exact parent-child ledger",
            "compare independent enclosures with the active-face KKT candidates",
        ],
    }
    (output_dir / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    readme = """# Independent C-lane interval branch-and-bound check

This diagnostic checks the active-face/KKT extremizer with a separate global
enclosure that does not use KKT equations. For positive means
`mu=(mu0,mu1,mu2,mu3)`, the Creutz log is
`chi=-log(mu0)+log(mu1)+log(mu2)-log(mu3)`. On each rational mean box, the
code first computes the exact projection range. It prunes a cell only when
that range is disjoint from the frozen `g.mu` slab. Exact interval-consistency
updates tighten each coordinate without removing any feasible point. Signed
log monotonicity gives an outward interval for `chi` on every retained box.

The independent solver brackets the global minimum from below with the lowest
cell bound and from above with a feasible rational witness. It brackets the
global maximum in the reverse way. It bisects the cell responsible for the
larger remaining gap. `CONDITIONAL_INTERVAL_BNB_EXTREMA` means both extremum
brackets meet the requested tolerance. A budget stop is
`ABSTAIN_SUBDIVISION_BUDGET`; all current feasible leaves remain in the
compressed `exact_cell_ledger.jsonl.gz`, together with exact parent/child
bounds and statuses.

The pilot box/projection fixture is independently enclosed to width 0.03 per
extremum, and both active-face endpoints lie within their respective brackets.
All active-face candidate objective intervals are also checked against the
independent global outer range. The report adds a single-free-coordinate
fixture and six small random boxes from a fixed NumPy seed. Budget-abstained
random cases remain in the denominator with their feasible leaves preserved.
The balanced degenerate slab deliberately reaches its 256-split budget and
abstains; the singleton projection corner resolves with no splits; an empty
slab abstains before branching. The figure compares the global enclosures and
active-face result, then shows split and retained-leaf counts.

![Independent C-lane global enclosures and budget behavior](independent_extrema_enclosures.png)

These are synthetic arithmetic checks only. The interval method may be loose,
and its budget stop remains visible. It does not validate the MBB event,
`g` construction, statistical coverage, finite-T Creutz estimand, data source,
or any physical C-lane gate. C/F remain `NOT_READY/UNCERTIFIED`,
`physical_score=null`, sealed inputs closed.
"""
    (output_dir / "README.md").write_text(readme, encoding="utf-8")
    artifact_hashes = {
        name: _sha256(output_dir / name)
        for name in ("README.md", "summary.json", "independent_extrema_enclosures.png",
                     "exact_cell_ledger.jsonl.gz")
    }
    (output_dir / "artifact_hashes.json").write_text(
        json.dumps(artifact_hashes, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return summary


def _plot(path: Path, cases: list[dict]) -> None:
    plotted = [row for row in cases if row["active_face"].get("interval") is not None
               and row["interval_bnb"].get("extrema_interval") is not None]
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 6.2),
                             gridspec_kw={"width_ratios": [1.1, 1.0]})
    y = np.arange(len(plotted))
    for index, row in enumerate(plotted):
        active = row["active_face"]["interval"]
        bnb = row["interval_bnb"]
        axes[0].plot(active, [index + 0.12] * 2, "o-", color="#bd5b4e",
                     label="active-face/KKT" if index == 0 else None)
        axes[0].plot(bnb["extrema_interval"], [index - 0.12] * 2, "s-",
                     color="#287b88", label="independent interval B&B"
                     if index == 0 else None)
        if active[1] - active[0] < 0.015:
            axes[0].text(sum(active) / 2, index + 0.17,
                         f"{sum(active) / 2:.3f}", fontsize=7, ha="center")
        else:
            axes[0].text(active[0], index + 0.17, f"{active[0]:.3f}", fontsize=7,
                         ha="right")
            axes[0].text(active[1], index + 0.17, f"{active[1]:.3f}", fontsize=7,
                         ha="left")
    axes[0].axvline(0, color="#333333", linewidth=0.8, alpha=0.7)
    axes[0].set_yticks(y, [row["name"].replace("_", " ") for row in plotted])
    axes[0].set_xlabel("global Creutz-log range chi")
    axes[0].set_title("Active-face endpoints lie within B&B outer intervals")
    axes[0].legend(fontsize=8)
    axes[0].grid(axis="x", alpha=0.2)

    short_names = {
        "pilot_active_slab": "pilot",
        "balanced_degenerate_slab_budget": "ray",
        "singleton_projection_corner": "corner",
        "pilot_zero_subdivision_budget": "zero",
        "empty_projection_slab": "empty",
        "single_free_coordinate": "1 free",
    }
    names = [
        short_names.get(
            row["name"], row["name"].replace("seeded_random_box_", "R")
        )
        for row in cases
    ]
    subdivisions = [row["interval_bnb"].get("subdivisions", 0) for row in cases]
    leaves = [row["interval_bnb"].get("retained_leaf_count", 0) for row in cases]
    x = np.arange(len(cases))
    axes[1].bar(x - 0.18, subdivisions, width=0.36, color="#684c9b",
                label="subdivisions")
    axes[1].bar(x + 0.18, leaves, width=0.36, color="#86b7bb",
                label="retained feasible leaves")
    axes[1].set_xticks(x, names, fontsize=6)
    axes[1].set_yscale("symlog", linthresh=1)
    axes[1].set_ylabel("count (symlog scale)")
    axes[1].set_title("Budget stops retain unresolved cells")
    axes[1].legend(fontsize=8)
    axes[1].grid(axis="y", alpha=0.2)
    fig.suptitle("Wilson C lane: independent exact-feasibility interval B&B", fontsize=12)
    fig.tight_layout()
    fig.savefig(path, dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    result = build()
    print(json.dumps({
        "classification": result["classification"],
        "report_dir": str(DEFAULT_OUT),
        "scenario_denominators": result["scenario_denominators"],
        "randomized_crosscheck": result["randomized_crosscheck"],
        "scenarios": [
            {
                "name": row["name"],
                "status": row["interval_bnb_status"],
                "subdivisions": row["subdivisions"],
                "retained_leaf_count": row["retained_leaf_count"],
                "all_active_face_candidate_values_contained": row[
                    "all_active_face_candidate_values_contained"
                ],
            }
            for row in result["scenarios"]
        ],
        "ledger_sha256": result["ledger"]["sha256"],
    }, indent=2, sort_keys=True))
