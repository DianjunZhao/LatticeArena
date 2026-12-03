"""Fixed-seed cross-check of C-lane active-face extrema against affine B&B."""
from __future__ import annotations

import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .c_lane_exact_box_projection import creutz_log_extrema_over_box_projection
from .c_lane_interval_branch_bound import interval_branch_bound_creutz_extrema

ROOT = Path(__file__).resolve().parents[2]
TASK_DIR = Path(__file__).resolve().parent
DEFAULT_OUT = TASK_DIR / "c_lane_interval_multiseed_stress_20261203_v1"
G = np.asarray([-4.0, 4.0, 4.0, -4.0])
SEEDS = (20261201, 20261202, 20261203)
SOURCE_FILES = (
    "tasks/wilson_loop/c_lane_exact_box_projection.py",
    "tasks/wilson_loop/c_lane_interval_branch_bound.py",
    "tasks/wilson_loop/c_lane_interval_multiseed_stress_diagnostic.py",
    "tests/test_wilson_c_lane_interval_multiseed_stress.py",
)


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _scenario_specs(random_count: int = 24) -> list[dict]:
    if isinstance(random_count, bool) or not isinstance(random_count, int) or random_count < 1:
        raise ValueError("random_count must be a positive integer")
    cases: list[dict] = []
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        for index in range(random_count):
            lowers = np.exp(rng.uniform(math.log(1e-4), math.log(0.9), size=4))
            relative_widths = 10.0 ** rng.uniform(-5.0, -0.2, size=4)
            widths = lowers * relative_widths
            boxes = np.column_stack((lowers, lowers + widths))
            witness = np.asarray([rng.uniform(lo, hi) for lo, hi in boxes])
            projected_center = float(G @ witness)
            projected_span = float(np.abs(G) @ widths)
            half_width = max(1e-12, projected_span * 10.0 ** rng.uniform(-5.0, -0.3))
            slab = [
                float(np.nextafter(projected_center - half_width, -math.inf)),
                float(np.nextafter(projected_center + half_width, math.inf)),
            ]
            cases.append({
                "name": f"seed_{seed}_logscale_box_{index + 1:03d}",
                "seed": seed,
                "boxes": boxes.tolist(),
                "slab": slab,
                "witness": witness.tolist(),
                "category": "seeded_logscale_random",
                "relative_widths": relative_widths.tolist(),
            })

    corner_boxes = np.asarray([[0.2, 0.3]] * 4)
    corner = [0.2, 0.3, 0.3, 0.2]
    projected_exact = sum(
        Fraction.from_float(float(G[i])) * Fraction.from_float(corner[i])
        for i in range(4)
    )
    corner_float = float(projected_exact)
    cases.extend([
        {
            "name": "singleton_projection_corner",
            "boxes": corner_boxes.tolist(),
            "slab": [float(np.nextafter(corner_float, -math.inf)),
                     float(np.nextafter(corner_float, math.inf))],
            "witness": corner,
            "category": "exact_boundary",
        },
        {
            "name": "balanced_degenerate_ray",
            "boxes": [[0.2, 0.3]] * 4,
            "slab": [0.0, 0.0],
            "witness": [0.25] * 4,
            "category": "degenerate_active_slab",
            "max_subdivisions": 24,
        },
        {
            "name": "single_free_coordinate",
            "boxes": [[0.25, 0.25], [0.20, 0.30], [0.25, 0.25], [0.25, 0.25]],
            "slab": [0.0, 0.04],
            "witness": [0.25, 0.25, 0.25, 0.25],
            "category": "active_face_boundary",
        },
        {
            "name": "empty_projection_slab",
            "boxes": [[0.2, 0.3]] * 4,
            "slab": [10.0, 11.0],
            "witness": None,
            "category": "infeasible_negative_control",
        },
        {
            "name": "zero_subdivision_budget",
            "boxes": [[0.24, 0.29], [0.18, 0.25], [0.20, 0.27], [0.17, 0.23]],
            "slab": [-0.075, -0.045],
            "witness": [0.265, 0.215, 0.235, 0.20],
            "category": "budget_negative_control",
            "max_subdivisions": 0,
        },
    ])
    return cases


def _run_case(case: dict, *, tolerance: Fraction, default_budget: int) -> dict:
    boxes = np.asarray(case["boxes"], dtype=np.float64)
    slab = np.asarray(case["slab"], dtype=np.float64)
    budget = case.get("max_subdivisions", default_budget)
    active = creutz_log_extrema_over_box_projection(
        loop_mean_bounds=boxes,
        g_projection=G,
        projected_mean_interval=slab,
    )
    bnb = interval_branch_bound_creutz_extrema(
        loop_mean_bounds=boxes,
        g_projection=G,
        projected_mean_interval=slab,
        tolerance=tolerance,
        max_subdivisions=budget,
        precision_dps=80,
        objective_bound="affine_intersection",
    )
    active_interval = active.get("interval")
    bnb_interval = bnb.get("extrema_interval")
    if active_interval is None or bnb_interval is None:
        outcome = "ABSTAIN_NO_GLOBAL_INTERVAL"
        contained = None
    else:
        contained = bool(
            bnb_interval[0] - 1e-10 <= active_interval[0]
            and active_interval[1] <= bnb_interval[1] + 1e-10
        )
        outcome = "PASS_CANDIDATE_CONTAINMENT" if contained else "FAIL_ENDPOINT_ESCAPE"
    return {
        "name": case["name"],
        "category": case["category"],
        "boxes": case["boxes"],
        "slab": case["slab"],
        "active_face_status": active["status"],
        "active_face_interval": active_interval,
        "active_face_candidate_count": active.get("candidate_count", 0),
        "bnb_status": bnb["status"],
        "bnb_interval": bnb_interval,
        "bnb_subdivisions": bnb.get("subdivisions", 0),
        "bnb_pruned_infeasible": bnb.get("pruned_infeasible_cells", 0),
        "bnb_leaf_count": len(bnb.get("leaf_cells", [])),
        "containment": contained,
        "outcome": outcome,
        "witness": case.get("witness"),
    }


def build(output_dir: Path = DEFAULT_OUT, *, random_count: int = 24,
          max_subdivisions: int = 300, tolerance: Fraction = Fraction(3, 100)) -> dict:
    if output_dir.exists():
        raise FileExistsError(f"refusing to overwrite diagnostic: {output_dir}")
    if isinstance(max_subdivisions, bool) or not isinstance(max_subdivisions, int) or max_subdivisions < 0:
        raise ValueError("max_subdivisions must be a nonnegative integer")
    cases = _scenario_specs(random_count)
    rows = [_run_case(case, tolerance=tolerance, default_budget=max_subdivisions) for case in cases]
    counts = {key: sum(row["outcome"] == value for row in rows)
              for key, value in {
                  "valid": "PASS_CANDIDATE_CONTAINMENT",
                  "failed": "FAIL_ENDPOINT_ESCAPE",
                  "abstained": "ABSTAIN_NO_GLOBAL_INTERVAL",
              }.items()}
    bnb_status_counts: dict[str, int] = {}
    for row in rows:
        bnb_status_counts[row["bnb_status"]] = bnb_status_counts.get(row["bnb_status"], 0) + 1
    output_dir.mkdir(parents=True, exist_ok=False)
    _plot(output_dir / "active_face_vs_affine_bnb_stress.png", rows)
    summary = {
        "schema": "wilson-c-lane-multiseed-extrema-stress-v1",
        "classification": "SYNTHETIC_CPU_METHOD_STRESS_ONLY",
        "estimand": "finite-T Creutz C lane; no change to primary estimator",
        "production_status": "NOT_READY/UNCERTIFIED",
        "physical_score": None,
        "data_access": "no Wilson-loop production, sealed, confirmation, raw gauge, or external ensemble data read",
        "seed_values": list(SEEDS),
        "random_cases_per_seed": random_count,
        "random_case_count": random_count * len(SEEDS),
        "total_case_count": len(cases),
        "random_design": "positive log-scale lower means in [1e-4,0.9], relative widths 10^Uniform[-5,-0.2], interior witness, projection slab half-width 10^Uniform[-5,-0.3] times total signed span, with nextafter outward endpoints",
        "fixed_inputs": {"g_projection": G.tolist(), "tolerance": str(tolerance), "default_subdivision_budget": max_subdivisions, "precision_dps": 80},
        "scenario_denominator": {"planned": len(rows), **counts},
        "bnb_status_denominator": bnb_status_counts,
        "containment_tolerance": 1e-10,
        "rows": rows,
        "physical_receipt_denominator": {"planned": 1, "valid": 0, "failed": 0, "abstained": 1},
        "interpretation": "A pass means only that this finite active-face output is enclosed by this finite B&B output. Randomized boxes do not establish global implementation proof, coverage, source identity, or contamination control.",
        "source_hashes": {name: _sha(ROOT / name) for name in SOURCE_FILES},
    }
    (output_dir / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    readme = f"""# C-lane active-face versus affine B&B fixed-seed stress

**Synthetic CPU method stress only.** The finite-$T$ Creutz estimand is unchanged. No production, sealed, confirmation, raw gauge, or external ensemble data were read; Wilson remains `NOT_READY/UNCERTIFIED`, `physical_score=null`.

## Design

Three fixed seeds `{SEEDS}` each generate {random_count} positive boxes (total {random_count * len(SEEDS)}) spanning lower means from `1e-4` to `0.9`, relative box widths from `1e-5` to about `0.63`, and projection slabs between `1e-5` and about `0.50` of each box's total signed projection span. Slab endpoints are expanded with `nextafter`. Five named controls add an exact projection corner, a balanced degenerate ray, a single-free-coordinate face, an empty slab, and a zero-subdivision budget. Every feasible random box has a constructed interior witness.

Each feasible case is evaluated by the exact-rational active-face/KKT enumerator and independently by affine-intersection interval branch-and-bound with tolerance `{float(tolerance):.6g}`, precision 80 decimal digits, and at most {max_subdivisions} subdivisions. A pass means the active-face objective interval is contained in the returned B&B global enclosure to `1e-10`; budget-limited B&B results remain outer enclosures and are counted separately by status. The infeasible negative control correctly abstains.

## Results

Scenario denominator: **planned / valid / failed / abstained = {len(rows)} / {counts['valid']} / {counts['failed']} / {counts['abstained']}**. B&B status counts: `{json.dumps(bnb_status_counts, sort_keys=True)}`. Total subdivisions: **{sum(row['bnb_subdivisions'] for row in rows)}**. The plot compares active-face versus B&B enclosure widths and marks budget-limited cases.

![Active-face and affine B&B interval widths across stress boxes](active_face_vs_affine_bnb_stress.png)

```text
seeded positive mean boxes -> exact dyadic box/slab -> active-face/KKT candidates
  -> independent affine B&B enclosure -> candidate containment and budget ledger
  -> infeasible/budget controls abstain or retain outer intervals -> production gate unchanged
```

This finite stress checks specific scale/boundary cases only. It does not prove the algorithms for all real boxes, establish statistical coverage for the frozen six-event MBB, verify the producer's source chain, or provide q/thermal/mixed contamination bounds. The physical receipt denominator remains `1/0/0/1`; sealed inputs stay closed.
"""
    (output_dir / "README.md").write_text(readme)
    artifacts = {name: _sha(output_dir / name)
                 for name in ("README.md", "summary.json", "active_face_vs_affine_bnb_stress.png")}
    (output_dir / "artifact_hashes.json").write_text(json.dumps(artifacts, indent=2, sort_keys=True) + "\n")
    return summary


def _plot(path: Path, rows: list[dict]) -> None:
    labels = [row["name"] for row in rows]
    x = np.arange(len(rows))
    active_width = [
        (row["active_face_interval"][1] - row["active_face_interval"][0])
        if row["active_face_interval"] is not None else np.nan for row in rows
    ]
    bnb_width = [
        (row["bnb_interval"][1] - row["bnb_interval"][0])
        if row["bnb_interval"] is not None else np.nan for row in rows
    ]
    subdivisions = [row["bnb_subdivisions"] for row in rows]
    budget = np.asarray(["BUDGET" in row["bnb_status"] for row in rows])

    fig, axes = plt.subplots(2, 1, figsize=(14, 8), gridspec_kw={"height_ratios": [1.25, 1]})
    ax = axes[0]
    ax.plot(x, active_width, label="active-face objective interval width", marker=".", linewidth=1.0)
    ax.plot(x, bnb_width, label="affine B&B global outer width", marker=".", linewidth=1.0)
    ax.set_ylabel("objective interval width")
    ax.set_yscale("log")
    ax.grid(alpha=0.25)
    ax.legend()
    ax.set_title("Finite seeded stress: independent extrema methods over scale-varied boxes")

    ax = axes[1]
    colors = np.where(budget, "#d62728", "#1f77b4")
    ax.scatter(x, subdivisions, c=colors, s=22)
    ax.set_ylabel("B&B subdivisions")
    ax.set_xlabel("scenario index; see summary.json for case name")
    ax.grid(alpha=0.25)
    ax.text(0.99, 0.92, "red = subdivision budget reached", transform=ax.transAxes,
            horizontalalignment="right", verticalalignment="top", fontsize=9)
    ax.set_xlim(-1, len(labels))
    fig.tight_layout()
    fig.savefig(path, dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    result = build()
    print(json.dumps({
        "output": str(DEFAULT_OUT),
        "scenario_denominator": result["scenario_denominator"],
        "bnb_status_denominator": result["bnb_status_denominator"],
        "physical_receipt_denominator": result["physical_receipt_denominator"],
    }, indent=2))
