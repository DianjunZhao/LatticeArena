"""Synthetic CPU diagnostic for ellipsoid-box-slab Creutz intersections."""
from __future__ import annotations

import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from tasks.wilson_loop.creutz_ground_state_bridge import (
    exact_ellipsoid_creutz_stencil_extrema,
    exact_ellipsoid_polytope_creutz_stencil_extrema,
)


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / "tasks/wilson_loop/creutz_ellipsoid_polytope_20261204_v2"


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(output: Path = DEFAULT_OUT) -> dict[str, Any]:
    output.mkdir(parents=True, exist_ok=False)
    shape = [[Fraction(1, 10_000) if row == column else Fraction(0)
              for column in range(4)] for row in range(4)]
    center = [Fraction(0)] * 4
    objective = [Fraction(1), Fraction(-1), Fraction(-1), Fraction(1)]
    common_mode = [Fraction(1)] * 4
    slab = {
        "coefficients": common_mode,
        "lower": Fraction(3, 200),
        "upper": Fraction(3, 200),
    }
    box = [[Fraction(-3, 100), Fraction(3, 100)] for _ in range(4)]
    support_directions = [
        objective,
        [common_mode[index] + objective[index] for index in range(4)],
        [common_mode[index] - objective[index] for index in range(4)],
    ]
    witness = [Fraction(3, 800)] * 4

    ellipsoid = exact_ellipsoid_creutz_stencil_extrema(center, shape)
    polytope = exact_ellipsoid_polytope_creutz_stencil_extrema(
        center, shape, box, constraints=[slab],
        support_directions=support_directions, feasibility_witness=witness,
    )
    rational_lambdas = [Fraction(7, 8), Fraction(8, 9), Fraction(22, 25)]
    refined_directions = list(support_directions)
    for coefficient in rational_lambdas:
        refined_directions.extend([
            [common_mode[index] + coefficient * objective[index]
             for index in range(4)],
            [common_mode[index] - coefficient * objective[index]
             for index in range(4)],
        ])
    refined_polytope = exact_ellipsoid_polytope_creutz_stencil_extrema(
        center, shape, box, constraints=[slab],
        support_directions=refined_directions, feasibility_witness=witness,
    )
    analytic_radius = math.sqrt(7.0) / 200.0
    analytic_reference = [-analytic_radius, analytic_radius]
    baseline_upper_excess = (
        float(polytope["outward_float_interval"][1]) - analytic_radius
    )
    refined_upper_excess = (
        float(refined_polytope["outward_float_interval"][1]) - analytic_radius
    )
    if not (baseline_upper_excess > 0 and refined_upper_excess > 0):
        raise ArithmeticError("support-cut outer endpoints must exceed the analytic reference")
    endpoint_tightening_factor = baseline_upper_excess / refined_upper_excess

    intervals = [
        ("Ellipsoid objective support", ellipsoid["ellipsoid_outer_interval_float"],
         "#2563eb"),
        ("Rational support cuts + slab", polytope["outward_float_interval"],
         "#059669"),
        ("Refined rational support cuts", refined_polytope["outward_float_interval"],
         "#d97706"),
        ("Exact geometric reference", analytic_reference, "#9333ea"),
    ]
    fig, (ax, gap_ax) = plt.subplots(
        1, 2, figsize=(13.2, 4.9), constrained_layout=True,
        gridspec_kw={"width_ratios": [1.7, 1]},
    )
    for row, (label, interval, color) in enumerate(intervals):
        ax.plot(interval, [row, row], color=color, linewidth=9,
                solid_capstyle="round", alpha=0.88)
        ax.plot(interval, [row, row], "|", color="white", markersize=13,
                markeredgewidth=2)
        ax.text(0.99, row + 0.12,
                f"[{interval[0]:.6f}, {interval[1]:.6f}]",
                transform=ax.get_yaxis_transform(), ha="right", va="bottom",
                fontsize=9, color=color)
    ax.axvline(0.0, color="#111827", linewidth=1, alpha=0.6)
    ax.set_yticks(range(len(intervals)), [item[0] for item in intervals])
    ax.set_xlabel("signed Creutz projection  c·δ, c=(+1,−1,−1,+1)")
    ax.set_title("Ellipsoid, slab, and support-cut enclosures")
    ax.grid(axis="x", alpha=0.22)
    ax.set_xlim(-0.023, 0.023)
    ax.set_ylim(-0.45, len(intervals) - 0.55)

    gap_values = [baseline_upper_excess, refined_upper_excess]
    gap_labels = ["3 directions", "9 directions"]
    gap_colors = ["#059669", "#d97706"]
    gap_ax.bar(gap_labels, gap_values, color=gap_colors, width=0.62)
    gap_ax.set_yscale("log")
    gap_ax.set_ylabel("upper-endpoint excess over √7/200")
    gap_ax.set_title("Tighter directions cost more active sets")
    gap_ax.grid(axis="y", alpha=0.22, which="both")
    gap_ax.text(
        0.5, 0.96, f"tightening factor {endpoint_tightening_factor:.1f}×\n"
        f"basis count {polytope['basis_combinations_examined']:,} → "
        f"{refined_polytope['basis_combinations_examined']:,}",
        transform=gap_ax.transAxes, ha="center", va="top", fontsize=9,
    )
    figure = output / "ellipsoid_polytope_support.png"
    fig.savefig(figure, dpi=170)
    plt.close(fig)

    summary: dict[str, Any] = {
        "schema": "wilson-creutz-ellipsoid-polytope-diagnostic-v1",
        "status": "CONDITIONAL_NOT_CERTIFIED",
        "physical_score": None,
        "uses_production_or_sealed_data": False,
        "shape_matrix_semantics": "Q is the ellipsoid shape matrix, not a covariance",
        "shape_matrix_exact": [[str(value) for value in row] for row in shape],
        "delta_box_exact": [[str(lo), str(hi)] for lo, hi in box],
        "affine_slab_exact": {
            "coefficients": [str(value) for value in common_mode],
            "lower": str(slab["lower"]), "upper": str(slab["upper"]),
        },
        "support_directions_exact": [[str(value) for value in row]
                                      for row in support_directions],
        "refined_support_directions_exact": [[str(value) for value in row]
                                             for row in refined_directions],
        "support_direction_refinement": {
            "rational_lambdas_exact": [str(value) for value in rational_lambdas],
            "baseline_basis_combinations": polytope["basis_combinations_examined"],
            "refined_basis_combinations": refined_polytope["basis_combinations_examined"],
            "baseline_upper_endpoint_excess_float": baseline_upper_excess,
            "refined_upper_endpoint_excess_float": refined_upper_excess,
            "upper_endpoint_excess_tightening_factor": endpoint_tightening_factor,
            "interpretation": (
                "direction choice is tailored to this closed-form synthetic geometry; "
                "it is not a general producer rule or a physical residual model"
            ),
        },
        "feasibility_witness_exact": [str(value) for value in witness],
        "ellipsoid_result": ellipsoid,
        "polytope_result": polytope,
        "refined_polytope_result": refined_polytope,
        "analytic_reference": {
            "formula": "c·δ ∈ [-sqrt(7)/200, +sqrt(7)/200] for a·δ=3/200, ||δ||₂<=1/100",
            "interval_float": analytic_reference,
            "role": "closed-form geometry check; not the solver output",
        },
        "text_flow": (
            "exact Q and box -> exact affine slab -> baseline rational support cuts "
            "then additional rational directions near the synthetic active tangent "
            "-> exact Fraction active-set LP at each cut budget -> compare outer width "
            "and basis count against a closed-form reference -> source and coverage "
            "gates remain external"
        ),
        "source_sha256": {
            "creutz_ground_state_bridge.py": _sha256(
                ROOT / "tasks/wilson_loop/creutz_ground_state_bridge.py"),
            "test_wilson_creutz_ground_state_bridge.py": _sha256(
                ROOT / "tests/test_wilson_creutz_ground_state_bridge.py"),
            "creutz_ellipsoid_polytope_diagnostic.py": _sha256(Path(__file__)),
        },
    }
    (output / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    (output / "README.md").write_text(
        "# Joint ellipsoid and polytope support for the finite-T Creutz stencil\n\n"
        "This is a deterministic CPU-only synthetic geometry diagnostic. It reads "
        "no Wilson loops, production source package, or sealed data. Its output is "
        "conditional math evidence only; it does not establish source identity, "
        "joint coverage, or a physical force. C remains the finite-T Creutz lane; "
        "F remains the separate ground-state static-force lane. Both stay "
        "`NOT_READY/UNCERTIFIED`, with `physical_score=null`.\n\n"
        "The ellipsoid is `δ=μ+Q^(1/2)z`, `||z||₂≤1`, where `Q` is a shape "
        "matrix. The synthetic case uses `Q=I/10000`, the slab "
        "`δ₁+δ₂+δ₃+δ₄=3/200`, and a broad box `[-3/100,3/100]^4`. The "
        "objective is `c·δ`, `c=(+1,-1,-1,+1)`. Independent ellipsoid support "
        "gives `[-0.020000,0.020000]`; exact rational support cuts for `a`, "
        "`c`, `a+c`, and `a-c`, combined with the slab, give the outward outer "
        "interval shown in the figure. The supplied point `(3/800,...,3/800)` "
        "is checked exactly and has ellipsoid quadratic form `9/16`, proving "
        "non-emptiness of this synthetic box/slab/ellipsoid intersection.\n\n"
        "The report then adds six rational directions `a±λc` with `λ` in "
        "`{7/8,8/9,22/25}`. These are selected for this closed-form control, "
        "where the active support direction has an irrational coefficient near "
        "`sqrt(7)/3`; they are not selected from production data. The upper "
        "endpoint excess above `sqrt(7)/200` falls from about "
        f"`{baseline_upper_excess:.3g}` to `{refined_upper_excess:.3g}` "
        f"(factor `{endpoint_tightening_factor:.1f}`), while active-set basis "
        f"enumeration grows from `{polytope['basis_combinations_examined']}` to "
        f"`{refined_polytope['basis_combinations_examined']}`. Both are outward "
        "outer bounds; a tighter synthetic enclosure does not establish a better "
        "physical error model.\n\n"
        "For any rational direction `v`, the support cuts use an integer-square-root "
        "upper bracket for `sqrt(vᵀQv)`, so the resulting rational polytope "
        "contains the true ellipsoid intersection. Exact four-dimensional active-set "
        "enumeration then bounds the signed objective over that outer polytope. "
        "A witness proves feasibility only when it lies in the box, every slab, "
        "and the ellipsoid range with exact quadratic form at most one. If no "
        "witness is supplied, the solver reports feasibility as unchecked. An "
        "empty outer polytope proves inconsistency among the supplied conditional "
        "sets, not a physical failure.\n\n"
        "![Joint ellipsoid and refined rational support intervals](ellipsoid_polytope_support.png)\n\n"
        "Text flow: `source-bound marginal box + same-source affine slabs + "
        "ellipsoid shape/coverage receipt -> exact rational outer support cuts -> "
        "active-set extrema and optional common witness -> only then conditional "
        "tightening`. In the bridge API, a witness must also fall inside a "
        "certified inward sub-box of the four log-residual intervals. A real producer must still provide immutable source and "
        "normalization identities, the meaning and coverage multiplier of `Q`, "
        "joint coverage or an alpha ledger, and the four-cell ordering.\n",
        encoding="utf-8",
    )
    artifacts = [output / "README.md", output / "summary.json", figure]
    (output / "artifact_hashes.json").write_text(
        json.dumps({path.name: _sha256(path) for path in artifacts},
                   indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return summary


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True))
