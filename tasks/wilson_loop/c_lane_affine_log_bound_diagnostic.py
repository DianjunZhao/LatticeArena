"""Compare natural and slab-aware affine bounds for C-lane interval B&B."""
from __future__ import annotations

import gzip
import hashlib
import io
import json
from fractions import Fraction
from itertools import product
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .c_lane_exact_box_projection import creutz_log_extrema_over_box_projection
from .c_lane_interval_branch_bound import interval_branch_bound_creutz_extrema

ROOT = Path(__file__).resolve().parents[2]
TASK_DIR = Path(__file__).resolve().parent
DEFAULT_OUT = TASK_DIR / "c_lane_affine_log_bound_20261203_v1"
G = [-4.0, 4.0, 4.0, -4.0]
METHODS = ("natural", "affine_intersection")
SOURCE_FILES = (
    "tasks/wilson_loop/c_lane_exact_box_projection.py",
    "tasks/wilson_loop/c_lane_interval_branch_bound.py",
    "tasks/wilson_loop/c_lane_affine_log_bound_diagnostic.py",
    "tests/test_wilson_c_lane_affine_log_bound.py",
)


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _scenario_specs() -> list[dict]:
    cases = [
        {"name": "pilot_active_slab",
         "boxes": [[0.24, 0.29], [0.18, 0.25], [0.20, 0.27], [0.17, 0.23]],
         "slab": [-0.075, -0.045], "tolerance": Fraction(3, 100), "budget": 5000},
        {"name": "balanced_degenerate_slab_budget", "boxes": [[0.20, 0.30]] * 4,
         "slab": [0.0, 0.0], "tolerance": Fraction(1, 1000), "budget": 256},
        {"name": "singleton_projection_corner", "boxes": [[0.25, 0.375]] * 4,
         "slab": [1.0, 1.0], "tolerance": Fraction(1, 10**8), "budget": 10},
        {"name": "pilot_zero_subdivision_budget",
         "boxes": [[0.24, 0.29], [0.18, 0.25], [0.20, 0.27], [0.17, 0.23]],
         "slab": [-0.075, -0.045], "tolerance": Fraction(1, 10_000), "budget": 0},
        {"name": "empty_projection_slab", "boxes": [[0.20, 0.30]] * 4,
         "slab": [10.0, 11.0], "tolerance": Fraction(1, 1000), "budget": 10},
        {"name": "single_free_coordinate",
         "boxes": [[0.25, 0.25], [0.20, 0.30], [0.25, 0.25], [0.25, 0.25]],
         "slab": [0.0, 0.05], "tolerance": Fraction(1, 200), "budget": 200},
    ]
    rng = np.random.default_rng(20261203)
    for index in range(6):
        centers = rng.uniform(0.21, 0.29, size=4)
        widths = rng.uniform(0.015, 0.05, size=4)
        boxes = np.column_stack((centers - widths / 2, centers + widths / 2)).tolist()
        witness = np.asarray([rng.uniform(lower, upper) for lower, upper in boxes])
        projected = float(np.dot(np.asarray(G), witness))
        half_width = float(rng.uniform(0.003, 0.015))
        cases.append({
            "name": f"seeded_random_box_{index + 1:02d}",
            "boxes": boxes,
            "slab": [projected - half_width, projected + half_width],
            "tolerance": Fraction(1, 20),
            "budget": 600,
            "metadata": {"seed": 20261203, "generator": "numpy.default_rng",
                         "case_index": index, "widths": widths.tolist(),
                         "interior_witness": witness.tolist(),
                         "slab_half_width": half_width},
        })
    return cases


def _candidate_containment(active: dict, result: dict) -> dict:
    outer = result.get("extrema_interval")
    if active.get("interval") is None or outer is None:
        return {"endpoints": None, "all_candidates": None}
    tolerance = 1e-12
    endpoints = (
        result["minimum_extremum_bracket"][0] - tolerance
        <= active["interval"][0]
        <= result["minimum_extremum_bracket"][1] + tolerance
        and result["maximum_extremum_bracket"][0] - tolerance
        <= active["interval"][1]
        <= result["maximum_extremum_bracket"][1] + tolerance
    )
    all_candidates = all(
        outer[0] - tolerance <= candidate["objective_interval"][0]
        <= candidate["objective_interval"][1] <= outer[1] + tolerance
        for candidate in active.get("extremizer_candidates", [])
    )
    return {"endpoints": endpoints, "all_candidates": all_candidates}


def _grid_crosscheck(pilot: dict, result: dict, levels: int = 7) -> dict:
    from mpmath.ctx_iv import MPIntervalContext

    boxes = tuple((Fraction.from_float(float(row[0])), Fraction.from_float(float(row[1])))
                  for row in pilot["boxes"])
    g = tuple(Fraction.from_float(float(value)) for value in G)
    slab = tuple(Fraction.from_float(float(value)) for value in pilot["slab"])
    outer = result["extrema_interval"]
    ctx = MPIntervalContext()
    ctx.dps = 70
    planned = levels ** 4
    feasible = checked = escaped = 0
    for indices in product(range(levels), repeat=4):
        point = tuple(lo + Fraction(index, levels - 1) * (hi - lo)
                      for index, (lo, hi) in zip(indices, boxes))
        projection = sum((weight * value for weight, value in zip(g, point)), Fraction(0))
        if not slab[0] <= projection <= slab[1]:
            continue
        feasible += 1
        value = ctx.mpf(0)
        for sign, coordinate in zip((-1, 1, 1, -1), point):
            value += sign * ctx.ln(ctx.mpf(coordinate.numerator) / coordinate.denominator)
        lower = math.nextafter(float(value.a), -math.inf)
        upper = math.nextafter(float(value.b), math.inf)
        checked += 1
        escaped += int(not (outer[0] <= lower and upper <= outer[1]))
    return {"grid_levels_per_axis": levels, "planned": planned,
            "feasible": feasible, "checked": checked, "escaped": escaped,
            "scope": "finite rational grid sanity check; affine-envelope proof supplies global soundness"}


def _plot(path: Path, scenarios: list[dict]) -> None:
    selected = [row for row in scenarios if row["active_face"].get("interval") is not None
                and row["methods"]["natural"].get("extrema_interval") is not None
                and row["methods"]["affine_intersection"].get("extrema_interval") is not None]
    fig, axes = plt.subplots(1, 2, figsize=(14.0, 6.0), constrained_layout=True)
    y = np.arange(len(selected))
    for i, row in enumerate(selected):
        active = row["active_face"]["interval"]
        axes[0].plot(active, [i + 0.22] * 2, "o-", color="#bd5b4e",
                     label="active-face/KKT" if i == 0 else None)
        for method, offset, color, label in (
            ("natural", 0.0, "#337a89", "natural interval"),
            ("affine_intersection", -0.22, "#684c9b", "slab-aware affine"),
        ):
            interval = row["methods"][method]["extrema_interval"]
            axes[0].plot(interval, [i + offset] * 2, "s-", color=color,
                         label=label if i == 0 else None)
    axes[0].axvline(0, color="#333333", linewidth=0.8, alpha=0.6)
    axes[0].set_yticks(y, [row["name"].replace("_", " ") for row in selected], fontsize=7)
    axes[0].set_xlabel("Creutz-log outer interval")
    axes[0].set_title("Both B&B bounds contain active-face candidates")
    axes[0].grid(axis="x", alpha=0.2)
    axes[0].legend(fontsize=8)

    names = [row["name"].replace("seeded_random_box_", "R") for row in scenarios]
    x = np.arange(len(scenarios))
    width = 0.36
    for method, offset, color, label in (
        ("natural", -width / 2, "#337a89", "natural"),
        ("affine_intersection", width / 2, "#684c9b", "affine intersection"),
    ):
        values = [row["methods"][method].get("subdivisions", 0) for row in scenarios]
        axes[1].bar(x + offset, values, width=width, color=color, label=label)
    axes[1].set_xticks(x, names, rotation=35, ha="right", fontsize=7)
    axes[1].set_yscale("symlog", linthresh=1)
    axes[1].set_ylabel("subdivisions (symlog)")
    axes[1].set_title("Exact slab-aware affine envelope reduces branching")
    axes[1].grid(axis="y", alpha=0.2)
    axes[1].legend(fontsize=8)
    fig.suptitle("Synthetic C-lane boxes; physical_score=null")
    fig.savefig(path, dpi=175)
    plt.close(fig)


def build(output_dir: Path = DEFAULT_OUT) -> dict:
    if output_dir.exists():
        raise FileExistsError(f"refusing to overwrite diagnostic: {output_dir}")
    scenarios = []
    for spec in _scenario_specs():
        active = creutz_log_extrema_over_box_projection(
            loop_mean_bounds=spec["boxes"], g_projection=G,
            projected_mean_interval=spec["slab"],
        )
        methods = {}
        for method in METHODS:
            result = interval_branch_bound_creutz_extrema(
                loop_mean_bounds=spec["boxes"], g_projection=G,
                projected_mean_interval=spec["slab"], tolerance=spec["tolerance"],
                max_subdivisions=spec["budget"], precision_dps=70,
                objective_bound=method,
            )
            checks = _candidate_containment(active, result)
            methods[method] = {
                "status": result["status"],
                "stop_reason": result.get("stop_reason"),
                "extrema_interval": result.get("extrema_interval"),
                "minimum_extremum_bracket": result.get("minimum_extremum_bracket"),
                "maximum_extremum_bracket": result.get("maximum_extremum_bracket"),
                "subdivisions": result.get("subdivisions", 0),
                "retained_leaf_count": result.get("retained_leaf_count", 0),
                "pruned_infeasible_cells": result.get("pruned_infeasible_cells", 0),
                "active_face_endpoints_contained": checks["endpoints"],
                "all_active_face_candidates_contained": checks["all_candidates"],
                "split_events": result.get("split_events", []),
                "leaf_cells": result.get("leaf_cells", []),
            }
        scenarios.append({
            "name": spec["name"],
            "boxes": spec["boxes"],
            "g": G,
            "slab": spec["slab"],
            "tolerance": str(spec["tolerance"]),
            "budget": spec["budget"],
            "metadata": spec.get("metadata", {}),
            "active_face": {
                "status": active["status"],
                "interval": active.get("interval"),
                "candidate_count": active.get("candidate_count", 0),
                "candidate_intervals": [row["objective_interval"]
                                         for row in active.get("extremizer_candidates", [])],
            },
            "methods": methods,
        })

    planned = len(scenarios)
    denominators = {}
    for method in METHODS:
        rows = [row["methods"][method] for row in scenarios]
        valid = sum(row["status"] == "CONDITIONAL_INTERVAL_BNB_EXTREMA" for row in rows)
        failed = sum(str(row["status"]).startswith("FAIL") for row in rows)
        denominators[method] = {"planned": planned, "valid": valid,
                                "failed": failed, "abstained": planned - valid - failed}

    pilot = scenarios[0]
    pilot_natural = pilot["methods"]["natural"]
    pilot_affine = pilot["methods"]["affine_intersection"]
    reduction = (pilot_natural["subdivisions"] / pilot_affine["subdivisions"]
                 if pilot_affine["subdivisions"] else None)
    grid = _grid_crosscheck(pilot, pilot_affine)
    total_candidate_checks = sum(row["active_face"]["candidate_count"] for row in scenarios)
    all_contained = all(
        row["methods"][method]["all_active_face_candidates_contained"] is not False
        for row in scenarios for method in METHODS
    )
    summary = {
        "classification": "SYNTHETIC_C_LANE_SLAB_AWARE_AFFINE_BOUND_DIAGNOSTIC",
        "physical_score": None,
        "observable": "chi=-log(mu0)+log(mu1)+log(mu2)-log(mu3) on positive box intersected with g.mu slab",
        "affine_bound": {
            "positive_log_lower": "secant chord",
            "positive_log_upper": "midpoint tangent",
            "negative_log_lower": "negative midpoint tangent",
            "negative_log_upper": "negative secant chord",
            "slab_lp": "exact rational vertex enumeration of box intersected with one closed linear slab",
            "transcendental_coefficients": "mpmath.iv enclosure, dyadic rational center, uniform coefficient error times coordinate upper bound",
            "reported_bound": "intersection of the natural monotone interval and the affine/tangent-secant envelope",
        },
        "pilot_subdivision_reduction_factor": reduction,
        "active_face_candidate_count": total_candidate_checks,
        "all_active_face_candidates_contained_by_both_methods": all_contained,
        "rational_grid_crosscheck": grid,
        "scenario_denominators_by_method": denominators,
        "physical_measurement_denominator": {"planned": 1, "valid": 0, "failed": 0, "abstained": 1},
        "scenarios": [{key: value for key, value in row.items() if key != "methods"} | {
            "methods": {method: {key: value for key, value in row["methods"][method].items()
                                 if key not in {"split_events", "leaf_cells"}}
                        for method in METHODS}
        } for row in scenarios],
        "theorem_boundary": [
            "Concavity/convexity gives the stated tangent/secant affine bounds on each positive coordinate interval.",
            "The affine objectives are optimized over the exact box/slab polytope; secant coefficient rounding is covered by an explicit uniform error term.",
            "The method is a sound deterministic enclosure for stored dyadic inputs; the finite rational grid is a diagnostic cross-check, not the proof.",
            "Fixed-seed active-face comparisons and budget controls do not establish statistical coverage, data lineage, or a physical C-lane score.",
        ],
        "source_hashes": {name: _sha(ROOT / name) for name in SOURCE_FILES},
        "text_flow": [
            "freeze positive mean box, projection g and closed slab",
            "derive tangent/secant affine envelopes for signed log terms",
            "optimize each rational-center affine form on the exact box/slab polytope",
            "add coefficient uncertainty and intersect with the natural interval enclosure",
            "run independent B&B and compare all active-face candidates, grid points and budget controls",
        ],
    }

    output_dir.mkdir(parents=True, exist_ok=False)
    ledger = output_dir / "affine_bound_cell_ledger.jsonl.gz"
    with ledger.open("wb") as raw:
        with gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as compressed:
            with io.TextIOWrapper(compressed, encoding="utf-8") as stream:
                for scenario in scenarios:
                    for method in METHODS:
                        result = scenario["methods"][method]
                        for record_type in ("split_events", "leaf_cells"):
                            for record in result[record_type]:
                                stream.write(json.dumps({
                                    "scenario": scenario["name"],
                                    "method": method,
                                    "record_type": record_type[:-1] if record_type.endswith("s") else record_type,
                                    "record": record,
                                }, sort_keys=True, separators=(",", ":")) + "\n")
    _plot(output_dir / "natural_vs_affine_intervals.png", scenarios)
    summary["ledger"] = {"path": ledger.name, "sha256": _sha(ledger),
                          "contains": "all split parents/children and terminal feasible leaves for both bound methods"}
    (output_dir / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    readme = f"""# C-lane slab-aware affine log bound

This synthetic CPU diagnostic compares the natural monotone signed-log interval with an affine envelope that uses the same exact box/slab geometry. For `+log(x)`, concavity gives a secant lower bound and tangent upper bound. For `-log(x)`, the negative tangent is a lower bound and the negative secant is an upper bound. Each affine form is optimized over the four-dimensional positive box intersected with the frozen `g·mu` slab by exact rational vertex enumeration. Secant slopes are enclosed with `mpmath.iv`, centered at dyadic rationals, and their coefficient errors are bounded uniformly over the coordinate box. The final cell interval intersects the affine result with the existing natural interval.

On the fixed pilot box, natural B&B used `{pilot_natural['subdivisions']}` subdivisions; the slab-aware affine intersection used `{pilot_affine['subdivisions']}` (factor `{reduction:.2f}x` fewer) at the same per-extremum tolerance `0.03`. The KKT active-face extrema are `{pilot['active_face']['interval']}`; both methods' outer intervals contain every enumerated active-face candidate. Across all fixed and seeded-random boxes, {total_candidate_checks} active-face candidates were checked against both methods. The pilot also has a `{grid['grid_levels_per_axis']}^4` exact rational grid with `{grid['checked']}` feasible points checked and `{grid['escaped']}` escapes.

The figure compares natural and affine outer intervals with the active-face candidate interval and shows subdivision counts for boundary, pilot, single-free-coordinate and six seeded-random fixtures. The compressed ledger stores every split and retained leaf for each method. Budget stops continue to retain all feasible cells. Method denominators are in `summary.json`; physical measurement remains `1/0/0/1` and `physical_score=null`.

Text flow: `freeze box/slab -> derive concavity tangent/secant envelopes -> exact rational slab LP extrema -> add interval coefficient error -> intersect safe bounds -> compare against KKT candidates and rational grid -> retain budget-abstained leaves`.

The deterministic affine enclosure is conditional only on the stored positive mean box and projection slab being valid. This report does not validate the data source, projection coverage, Markov/gap/TV conditions, paired MBB coverage, or the finite-T Creutz physical gate. C/F remain `NOT_READY/UNCERTIFIED`, sealed inputs closed.
"""
    (output_dir / "README.md").write_text(readme, encoding="utf-8")
    artifacts = {path.name: _sha(path) for path in sorted(output_dir.iterdir())
                 if path.is_file() and path.name != "artifact_hashes.json"}
    (output_dir / "artifact_hashes.json").write_text(
        json.dumps({"schema": "latticearena-artifact-hashes-v1", "files": artifacts},
                   indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    return summary


def main() -> int:
    result = build()
    print(json.dumps({
        "classification": result["classification"],
        "physical_score": result["physical_score"],
        "pilot_subdivision_reduction_factor": result["pilot_subdivision_reduction_factor"],
        "active_face_candidate_count": result["active_face_candidate_count"],
        "all_active_face_candidates_contained_by_both_methods": result[
            "all_active_face_candidates_contained_by_both_methods"],
        "rational_grid_crosscheck": result["rational_grid_crosscheck"],
        "scenario_denominators_by_method": result["scenario_denominators_by_method"],
    }, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
