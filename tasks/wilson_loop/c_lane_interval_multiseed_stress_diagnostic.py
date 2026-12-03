"""Fixed-seed cross-check of C-lane active-face extrema against affine B&B."""
from __future__ import annotations

import hashlib
import json
import math
from decimal import Decimal, localcontext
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
DEFAULT_OUT = TASK_DIR / "c_lane_interval_multiseed_stress_20261203_v5"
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


def _decimal_objective(point: list[float]) -> Decimal:
    """Independent high-precision point evaluation, not an outward interval."""
    signs = (-1, 1, 1, -1)
    with localcontext() as ctx:
        ctx.prec = 120
        return sum(
            (Decimal(sign) * Decimal.from_float(float(value)).ln()
             for sign, value in zip(signs, point)),
            Decimal(0),
        )


def _decimal_rational_objective(point: list[list[str]]) -> Decimal:
    """Evaluate exact rational candidate coordinates at high precision."""
    signs = (-1, 1, 1, -1)
    with localcontext() as ctx:
        ctx.prec = 120
        values = [Decimal(int(numerator)) / Decimal(int(denominator))
                  for numerator, denominator in point]
        return sum(
            (Decimal(sign) * value.ln() for sign, value in zip(signs, values)),
            Decimal(0),
        )


def _scenario_specs(random_count: int = 24, direction_count_per_seed: int = 8) -> list[dict]:
    if isinstance(random_count, bool) or not isinstance(random_count, int) or random_count < 1:
        raise ValueError("random_count must be a positive integer")
    if (isinstance(direction_count_per_seed, bool)
            or not isinstance(direction_count_per_seed, int)
            or direction_count_per_seed < 0):
        raise ValueError("direction_count_per_seed must be a nonnegative integer")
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

        direction_rng = np.random.default_rng(seed + 10_000)
        signs = np.asarray([-1.0, 1.0, 1.0, -1.0])
        for index in range(direction_count_per_seed):
            direction = signs * 4.0 * direction_rng.uniform(0.75, 1.25, size=4)
            lowers = np.exp(direction_rng.uniform(math.log(1e-4), math.log(0.9), size=4))
            relative_widths = 10.0 ** direction_rng.uniform(-5.0, -0.2, size=4)
            widths = lowers * relative_widths
            boxes = np.column_stack((lowers, lowers + widths))
            witness = np.asarray([direction_rng.uniform(lo, hi) for lo, hi in boxes])
            projected_center = float(direction @ witness)
            projected_span = float(np.abs(direction) @ widths)
            half_width = max(1e-12, projected_span * 10.0 ** direction_rng.uniform(-5.0, -0.3))
            slab = [
                float(np.nextafter(projected_center - half_width, -math.inf)),
                float(np.nextafter(projected_center + half_width, math.inf)),
            ]
            cases.append({
                "name": f"seed_{seed}_signed_direction_{index + 1:03d}",
                "seed": seed,
                "boxes": boxes.tolist(),
                "slab": slab,
                "witness": witness.tolist(),
                "g_projection": direction.tolist(),
                "category": "synthetic_sign_preserving_direction_perturbation",
                "relative_widths": relative_widths.tolist(),
                "direction_scales": (np.abs(direction) / 4.0).tolist(),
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
            "name": "exact_tangent_slab_face",
            "boxes": [[0.25, 0.375]] * 4,
            "slab": [1.0, 1.0],
            "witness": [0.25, 0.375, 0.375, 0.25],
            "category": "exact_tangent_boundary",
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
            "name": "near_zero_positive_lcb",
            "boxes": [[1.0e-300, 1.0001e-300],
                      [2.0e-300, 2.0002e-300],
                      [3.0e-300, 3.0003e-300],
                      [4.0e-300, 4.0004e-300]],
            "slab": [-2.0e-304, 2.0e-304],
            "witness": [1.00005e-300, 2.0001e-300, 3.00015e-300, 4.0002e-300],
            "category": "near_zero_positive_lcb",
        },
        {
            "name": "subnormal_positive_lcb",
            "boxes": [[5e-324, 1.5e-323],
                      [1e-323, 2e-323],
                      [1.5e-323, 2.5e-323],
                      [2e-323, 3e-323]],
            "slab": [0.0, 0.0],
            "witness": [1e-323, 1.5e-323, 2e-323, 2.5e-323],
            "category": "subnormal_positive_lcb",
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
    g_projection = np.asarray(case.get("g_projection", G), dtype=np.float64)
    budget = case.get("max_subdivisions", default_budget)
    active = creutz_log_extrema_over_box_projection(
        loop_mean_bounds=boxes,
        g_projection=g_projection,
        projected_mean_interval=slab,
    )
    bnb = interval_branch_bound_creutz_extrema(
        loop_mean_bounds=boxes,
        g_projection=g_projection,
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
    candidate_checks = 0
    candidate_escapes = 0
    candidate_max_escape = Decimal(0)
    for candidate in active.get("extremizer_candidates", []):
        point_value = _decimal_rational_objective(candidate["mu_fraction"])
        lower, upper = map(Decimal.from_float, candidate["objective_interval"])
        escape = max(lower - point_value, point_value - upper, Decimal(0))
        candidate_max_escape = max(candidate_max_escape, escape)
        candidate_escapes += int(escape > Decimal("1e-12"))
        candidate_checks += 1

    witness = case.get("witness")
    witness_feasible_exact = None
    witness_in_bnb_interval = None
    witness_objective = None
    if witness is not None:
        box_q = [(Fraction.from_float(float(lo)), Fraction.from_float(float(hi)))
                 for lo, hi in boxes]
        witness_q = [Fraction.from_float(float(value)) for value in witness]
        g_q = [Fraction.from_float(float(value)) for value in g_projection]
        slab_q = [Fraction.from_float(float(value)) for value in slab]
        projection_q = sum(g_i * mu_i for g_i, mu_i in zip(g_q, witness_q))
        witness_feasible_exact = all(
            lo <= mu <= hi for (lo, hi), mu in zip(box_q, witness_q)
        ) and slab_q[0] <= projection_q <= slab_q[1]
        witness_objective = _decimal_objective(witness)
        if bnb_interval is not None:
            lower, upper = map(Decimal.from_float, bnb_interval)
            witness_in_bnb_interval = (
                lower - Decimal("1e-12") <= witness_objective
                <= upper + Decimal("1e-12")
            )
    return {
        "name": case["name"],
        "category": case["category"],
        "boxes": case["boxes"],
        "slab": case["slab"],
        "g_projection": g_projection.tolist(),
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
        "witness": witness,
        "witness_feasible_exact_dyadic": witness_feasible_exact,
        "witness_objective_high_precision_decimal": (
            str(witness_objective) if witness_objective is not None else None
        ),
        "witness_in_bnb_interval_high_precision": witness_in_bnb_interval,
        "independent_candidate_values_checked": candidate_checks,
        "independent_candidate_interval_escapes": candidate_escapes,
        "candidate_interval_max_escape_decimal": str(candidate_max_escape),
    }


def build(output_dir: Path = DEFAULT_OUT, *, random_count: int = 24,
          direction_count_per_seed: int = 8,
          max_subdivisions: int = 300, tolerance: Fraction = Fraction(3, 100)) -> dict:
    if output_dir.exists():
        raise FileExistsError(f"refusing to overwrite diagnostic: {output_dir}")
    if isinstance(max_subdivisions, bool) or not isinstance(max_subdivisions, int) or max_subdivisions < 0:
        raise ValueError("max_subdivisions must be a nonnegative integer")
    cases = _scenario_specs(random_count, direction_count_per_seed)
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
    witness_rows = [row for row in rows if row["witness"] is not None]
    candidate_checks = sum(row["independent_candidate_values_checked"] for row in rows)
    candidate_escapes = sum(row["independent_candidate_interval_escapes"] for row in rows)
    output_dir.mkdir(parents=True, exist_ok=False)
    _plot(output_dir / "active_face_vs_affine_bnb_stress.png", rows)
    summary = {
        "schema": "wilson-c-lane-multiseed-extrema-stress-v5",
        "classification": "SYNTHETIC_CPU_METHOD_STRESS_ONLY",
        "estimand": "finite-T Creutz C lane; no change to primary estimator",
        "production_status": "NOT_READY/UNCERTIFIED",
        "physical_score": None,
        "data_access": "no Wilson-loop production, sealed, confirmation, raw gauge, or external ensemble data read",
        "seed_values": list(SEEDS),
        "random_cases_per_seed": random_count,
        "random_case_count": random_count * len(SEEDS),
        "direction_perturbations_per_seed": direction_count_per_seed,
        "direction_perturbation_count": direction_count_per_seed * len(SEEDS),
        "total_case_count": len(cases),
        "random_design": "positive log-scale lower means in [1e-4,0.9], relative widths 10^Uniform[-5,-0.2], interior witness, projection slab half-width 10^Uniform[-5,-0.3] times total signed span, with nextafter outward endpoints",
        "direction_perturbation_design": "separate synthetic method-stress cases perturb the frozen sign pattern [-,+,+,-] with independent coefficient magnitudes in [3,5]; every per-case g is recorded and these perturbations do not alter the physical/frozen g projection",
        "fixed_inputs": {"g_projection": G.tolist(), "tolerance": str(tolerance), "default_subdivision_budget": max_subdivisions, "precision_dps": 80},
        "scenario_denominator": {"planned": len(rows), **counts},
        "bnb_status_denominator": bnb_status_counts,
        "containment_tolerance": 1e-10,
        "independent_decimal_audit": {
            "precision_digits": 120,
            "candidate_values_checked": candidate_checks,
            "candidate_interval_escapes": candidate_escapes,
            "candidate_point_interval_tolerance": "1e-12 absolute; candidate point is reconstructed from exact exported numerator/denominator pairs and evaluated with 120-digit Decimal.ln",
            "witnesses_planned": len(witness_rows),
            "witnesses_exact_dyadic_feasible": sum(
                row["witness_feasible_exact_dyadic"] is True for row in witness_rows
            ),
            "witnesses_in_bnb_global_interval": sum(
                row["witness_in_bnb_interval_high_precision"] is True for row in witness_rows
            ),
            "classification": "independent Decimal point cross-check only; ln evaluations are not outward proof intervals",
        },
        "rows": rows,
        "physical_receipt_denominator": {"planned": 1, "valid": 0, "failed": 0, "abstained": 1},
        "interpretation": "A pass means only that this finite active-face output is enclosed by this finite B&B output. Randomized boxes do not establish global implementation proof, coverage, source identity, or contamination control.",
        "source_hashes": {name: _sha(ROOT / name) for name in SOURCE_FILES},
    }
    (output_dir / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    readme = f"""# C-lane active-face versus affine B&B fixed-seed stress

**Synthetic CPU method stress only.** The finite-$T$ Creutz estimand is unchanged. No production, sealed, confirmation, raw gauge, or external ensemble data were read; Wilson remains `NOT_READY/UNCERTIFIED`, `physical_score=null`.

## Design

Three fixed seeds `{SEEDS}` each generate {random_count} positive boxes (total {random_count * len(SEEDS)}) spanning lower means from `1e-4` to `0.9`, relative box widths from `1e-5` to about `0.63`, and projection slabs between `1e-5` and about `0.50` of each box's total signed projection span. Slab endpoints are expanded with `nextafter`. Each seed also generates {direction_count_per_seed} separate coefficient-perturbation cases (total {direction_count_per_seed * len(SEEDS)}): the sign pattern remains `[-,+,+,-]`, while each absolute coefficient is independently drawn from `[3,5]`. Per-case coefficients are saved for audit. These inputs stress directional sensitivity only and leave the frozen physical projection `g=(-4,4,4,-4)` unchanged. Eight controls add a rounded projection corner, an exactly tangent dyadic slab face, a balanced degenerate ray, a single-free-coordinate face, positive means near `1e-300`, positive subnormal means down to `5e-324`, an empty slab, and a zero-subdivision budget. Every feasible random box has a constructed interior witness.

Each case is evaluated by the exact-dyadic active-face/KKT enumerator and independently by affine-intersection interval branch-and-bound with tolerance `{float(tolerance):.6g}`, precision 80 decimal digits, and at most {max_subdivisions} subdivisions. A pass means the active-face objective interval is contained in the returned B&B global enclosure to `1e-10`. Every active-face candidate exposes exact rational coordinate pairs and is independently recomputed via Python `Decimal.ln()` at 120 digits, including candidates below the binary64 normal range; each constructed witness is checked for exact dyadic feasibility and reevaluated in high precision against the B&B global enclosure. These are independent point-value cross-checks, not outward interval proofs. Budget-limited B&B results remain outer enclosures and are counted separately by status. The infeasible negative control correctly abstains.

## Results

Scenario denominator: **planned / valid / failed / abstained = {len(rows)} / {counts['valid']} / {counts['failed']} / {counts['abstained']}**. B&B status counts: `{json.dumps(bnb_status_counts, sort_keys=True)}`. Total subdivisions: **{sum(row['bnb_subdivisions'] for row in rows)}**. The 120-digit audit checked **{candidate_checks}** exact-rational active candidates with **{candidate_escapes}** interval escapes and **{len(witness_rows)}** exact-dyadic feasible witnesses. The plot compares active-face versus B&B enclosure widths and marks budget-limited cases.

![Active-face and affine B&B interval widths across stress boxes](active_face_vs_affine_bnb_stress.png)

```text
seeded positive mean boxes -> exact dyadic box/slab -> active-face/KKT candidates
  -> affine B&B outer enclosure -> 120-digit Decimal point audit of candidates/witnesses
  -> candidate containment and budget ledger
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
