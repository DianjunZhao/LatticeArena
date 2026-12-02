"""Stress bounded-risk intervals over a frozen finite Markov-rho family."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
import numpy as np

from tasks.pion_projection.robust_score_markov import (
    exact_coverage,
    exact_family_coverage,
    holdout_coverage,
    holdout_family_coverage,
    markov_positive_count_distribution,
    markov_mean_interval_over_rho_family,
    simulate_stationary_panels,
)


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / "tasks/pion_projection/robust_score_markov_family_20261203_v1"
SOURCE_PATHS = (
    "tasks/pion_projection/robust_score_markov.py",
    "tasks/pion_projection/robust_score_markov_family_diagnostic.py",
    "tests/test_pion_robust_score_markov.py",
)
RHO_FAMILY = (0.0, 0.5, 0.9)
CELLS = (
    {"cell_id": "risk-cell-A", "theta": -0.20, "rho_true": 0.0},
    {"cell_id": "risk-cell-B", "theta": 0.00, "rho_true": 0.5},
    {"cell_id": "risk-cell-C", "theta": 0.15, "rho_true": 0.9},
)
ALPHA_REFERENCE = 0.01
ALPHA_RISK = 0.04
N_BLOCKS = 64
SEED = 20261204


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _weighted_median(values: np.ndarray, weights: np.ndarray) -> float:
    order = np.argsort(values)
    cumulative = np.cumsum(weights[order])
    index = int(np.searchsorted(cumulative, 0.5, side="left"))
    return float(values[order[min(index, len(order) - 1)]])


def run(
    out_dir: Path = DEFAULT_OUT,
    *,
    n_blocks: int = N_BLOCKS,
    replicates: int = 10000,
    seed: int = SEED,
) -> dict:
    if out_dir.exists():
        raise FileExistsError(f"refusing to overwrite finite-rho report: {out_dir}")
    if isinstance(n_blocks, bool) or not isinstance(n_blocks, int) or n_blocks < 8:
        raise ValueError("n_blocks must be an integer >= 8")
    if isinstance(replicates, bool) or not isinstance(replicates, int) or replicates < 1000:
        raise ValueError("replicates must be an integer >= 1000")
    if isinstance(seed, bool) or not isinstance(seed, int) or seed < 0:
        raise ValueError("seed must be a nonnegative integer")

    alpha_cell = ALPHA_RISK / len(CELLS)
    results = []
    for index, cell in enumerate(CELLS):
        theta, rho_true = cell["theta"], cell["rho_true"]
        robust = exact_family_coverage(
            n_blocks, theta, rho_true, RHO_FAMILY, alpha=alpha_cell,
        )
        iid = exact_coverage(
            n_blocks, theta, rho_true, 0.0, alpha=alpha_cell,
        )
        panels = simulate_stationary_panels(
            n=n_blocks, theta=theta, rho=rho_true, replicates=replicates,
            seed=seed + 1009 * index,
        )
        held_family = holdout_family_coverage(
            panels=panels, theta=theta, rho_family=RHO_FAMILY, alpha=alpha_cell,
        )
        held_iid = holdout_coverage(
            panels=panels, theta=theta, rho_assumed=0.0, alpha=alpha_cell,
        )
        truth = markov_positive_count_distribution(n_blocks, theta, rho_true)
        family_widths = np.asarray([
            markov_mean_interval_over_rho_family(k, n_blocks, RHO_FAMILY,
                                                 alpha=alpha_cell)[1]
            - markov_mean_interval_over_rho_family(k, n_blocks, RHO_FAMILY,
                                                   alpha=alpha_cell)[0]
            for k in range(n_blocks + 1)
        ])
        iid_intervals = iid["intervals"]
        iid_widths = np.asarray([hi - lo for lo, hi in iid_intervals])
        results.append({
            "cell_id": cell["cell_id"],
            "theta": theta,
            "rho_true": rho_true,
            "rho_true_in_frozen_family": robust["rho_true_in_declared_family"],
            "alpha_cell": alpha_cell,
            "exact_finite_family": {
                "coverage": robust["coverage"],
                "guaranteed_lower_bound": robust["guaranteed_lower_bound"],
                "count_values_covered": robust["covered_count_values"],
                "weighted_median_interval_width": _weighted_median(family_widths, truth),
            },
            "wrong_iid_assumption": {
                "coverage_under_true_markov_law": iid["coverage"],
                "weighted_median_interval_width": _weighted_median(iid_widths, truth),
            },
            "independent_holdout": {
                "finite_rho_family": held_family,
                "wrong_iid_assumption": held_iid,
            },
        })

    off_family = exact_family_coverage(
        n_blocks, 0.0, 0.7, RHO_FAMILY, alpha=alpha_cell,
    )
    out_dir.mkdir(parents=True, exist_ok=False)
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 5.6),
                             gridspec_kw={"width_ratios": [1.2, 1.0, 1.1]},
                             constrained_layout=True)
    x = np.arange(len(CELLS), dtype=float)
    width = 0.32
    family_cov = np.asarray([row["exact_finite_family"]["coverage"] for row in results])
    iid_cov = np.asarray([row["wrong_iid_assumption"]["coverage_under_true_markov_law"]
                          for row in results])
    axes[0].bar(x - width / 2, family_cov, width, color="#176B78",
                label="frozen rho-family hull")
    axes[0].bar(x + width / 2, iid_cov, width, color="#B44A4A",
                label="wrong iid assumption")
    for j, row in enumerate(results):
        for offset, key, color in [
            (-width / 2, "finite_rho_family", "#0E454E"),
            (width / 2, "wrong_iid_assumption", "#752E2E"),
        ]:
            held = row["independent_holdout"][key]
            lo, hi = held["wilson_95"]
            axes[0].errorbar(x[j] + offset, held["coverage"],
                             yerr=[[held["coverage"] - lo], [hi - held["coverage"]]],
                             fmt="o", color=color, capsize=3, markersize=4,
                             label="independent holdout (95% Wilson)" if j == 0 and offset < 0 else None,
                             zorder=5)
    axes[0].axhline(1.0 - alpha_cell, color="#333333", linestyle="--",
                    linewidth=1.1, label=f"nominal per cell {1-alpha_cell:.4f}")
    axes[0].set_ylim(0.0, 1.035)
    axes[0].set_xticks(x, [f"rho={cell['rho_true']:.1f}\ntheta={cell['theta']:.2f}"
                           for cell in CELLS])
    axes[0].set_ylabel("marginal coverage")
    axes[0].set_title("Exact finite-family coverage")
    axes[0].grid(axis="y", alpha=0.2)
    axes[0].legend(fontsize=7, loc="lower left")

    family_widths = [row["exact_finite_family"]["weighted_median_interval_width"]
                     for row in results]
    iid_widths = [row["wrong_iid_assumption"]["weighted_median_interval_width"]
                  for row in results]
    axes[1].bar(x - width / 2, family_widths, width, color="#176B78",
                label="frozen rho-family hull")
    axes[1].bar(x + width / 2, iid_widths, width, color="#B44A4A",
                label="iid assumption")
    axes[1].set_xticks(x, [f"rho={cell['rho_true']:.1f}" for cell in CELLS])
    axes[1].set_ylabel("weighted median interval width")
    axes[1].set_title("Coverage costs interval width")
    axes[1].grid(axis="y", alpha=0.2)
    axes[1].legend(fontsize=8)

    ax = axes[2]
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    ax.set_title("Finite-model guarantee and its boundary")
    flow = [
        (0.5, 0.84, "Freeze finite rho set\n{0, 0.5, 0.9} and alpha ledger"),
        (0.5, 0.61, "Invert exact count law\nfor every rho in the set"),
        (0.5, 0.38, "Take union hull of intervals\n(no extra alpha split across rho)"),
        (0.5, 0.15, "Coverage guarantee only if\ntrue rho belongs to this finite set"),
    ]
    for i, (cx, cy, label) in enumerate(flow):
        box = FancyBboxPatch((cx - 0.42, cy - 0.075), 0.84, 0.15,
                             boxstyle="round,pad=0.012,rounding_size=0.02",
                             linewidth=1.0,
                             edgecolor="#176B78" if i < 3 else "#9B2C2C",
                             facecolor="#EAF4F4" if i < 3 else "#FBECEC")
        ax.add_patch(box)
        ax.text(cx, cy, label, ha="center", va="center", fontsize=8)
        if i < len(flow) - 1:
            ax.add_patch(FancyArrowPatch((cx, cy - 0.085),
                                         (cx, flow[i + 1][1] + 0.085),
                                         arrowstyle="-|>", mutation_scale=10,
                                         linewidth=1.0, color="#4A5568"))
    ax.text(0.5, 0.02, "off-grid rho=0.7: descriptive only; no guarantee",
            ha="center", va="bottom", fontsize=7, color="#9B2C2C")
    fig.savefig(out_dir / "finite_rho_family_coverage.png", dpi=170)
    plt.close(fig)

    protocol = {
        "schema": "pion-bounded-block-risk-markov-rho-family-v1",
        "classification": "SYNTHETIC_FINITE_MARKOV_FAMILY_METHOD_STUDY",
        "estimand": "E[L_local-L_candidate] for block losses in [0,1]",
        "physical_score": None,
        "rho_family": list(RHO_FAMILY),
        "n_blocks_per_panel": n_blocks,
        "alpha_ledger": {
            "alpha_total": ALPHA_REFERENCE + ALPHA_RISK,
            "alpha_reference_reserved": ALPHA_REFERENCE,
            "alpha_risk": ALPHA_RISK,
            "risk_cells": len(CELLS),
            "alpha_per_risk_cell": alpha_cell,
            "rho_family_adjustment": 0.0,
            "reason": "the interval is the hull of all model-specific intervals; when the true rho is a family member, it contains that true-rho interval",
        },
        "coverage_theorem_scope": {
            "claim": "for every rho_true in the frozen finite family, family-hull coverage is at least the known-rho equal-tail interval coverage at the same alpha",
            "finite_family_only": True,
            "continuous_rho_range_guarantee": False,
            "rho_true_outside_family": "report coverage as descriptive and set guaranteed_lower_bound=null",
        },
        "cells": results,
        "off_family_sensitivity": {
            "rho_true": 0.7,
            "theta": 0.0,
            "observed_exact_law_coverage": off_family["coverage"],
            "rho_true_in_family": off_family["rho_true_in_declared_family"],
            "guaranteed_lower_bound": off_family["guaranteed_lower_bound"],
            "interpretation": "off-family coverage is displayed only as a sensitivity value; the finite-family theorem does not apply",
        },
        "denominators": {
            "risk_cells": {"planned": len(CELLS), "valid": len(CELLS), "failed": 0, "abstained": 0},
            "rho_models": {"planned": len(RHO_FAMILY), "valid": len(RHO_FAMILY), "failed": 0, "abstained": 0},
            "independent_holdout_panels": {
                "planned": len(CELLS) * replicates,
                "valid": len(CELLS) * replicates,
                "failed": 0, "abstained": 0,
            },
            "within_panel_states": {
                "planned": len(CELLS) * replicates * n_blocks,
                "valid": len(CELLS) * replicates * n_blocks,
                "failed": 0, "abstained": 0,
            },
            "off_family_sensitivity_cells": {"planned": 1, "valid": 1, "failed": 0, "abstained": 0},
        },
        "holdout_seed": seed,
        "limits": [
            "rho_true must be known to belong to the frozen finite set for the coverage claim",
            "stationary two-state Markov law and binary bounded loss are synthetic assumptions",
            "float64 DP/inversion is not outward-rounded",
            "this does not calibrate v1 nonlinear amplitude/q risk or physical dependence",
            "no PP/A4P, validation, confirmation, or sealed data were read",
        ],
        "source_hashes": {name: _sha256(ROOT / name) for name in SOURCE_PATHS},
    }
    (out_dir / "protocol.json").write_text(json.dumps(protocol, indent=2, sort_keys=True) + "\n")
    summary = {
        "schema": protocol["schema"],
        "classification": protocol["classification"],
        "physical_score": None,
        "rho_family": list(RHO_FAMILY),
        "alpha_per_risk_cell": alpha_cell,
        "coverage_by_rho": [
            {"rho_true": row["rho_true"], "coverage": row["exact_finite_family"]["coverage"],
             "lower_bound": row["exact_finite_family"]["guaranteed_lower_bound"],
             "wrong_iid_coverage": row["wrong_iid_assumption"]["coverage_under_true_markov_law"],
             "family_width": row["exact_finite_family"]["weighted_median_interval_width"],
             "iid_width": row["wrong_iid_assumption"]["weighted_median_interval_width"]}
            for row in results
        ],
        "off_family_sensitivity": protocol["off_family_sensitivity"],
        "denominators": protocol["denominators"],
        "note": "conditional method result only; not a physical dependence calibration",
    }
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    exact_coverage_text = ", ".join(
        f"rho={row['rho_true']:.1f}: {row['exact_finite_family']['coverage']:.5f}"
        for row in results
    )
    iid_coverage_text = ", ".join(
        f"{row['wrong_iid_assumption']['coverage_under_true_markov_law']:.5f}"
        for row in results
    )
    family_width_text = ", ".join(
        f"{row['exact_finite_family']['weighted_median_interval_width']:.4f}"
        for row in results
    )
    iid_width_text = ", ".join(
        f"{row['wrong_iid_assumption']['weighted_median_interval_width']:.4f}"
        for row in results
    )
    readme = f"""# Pion bounded block-risk: finite Markov persistence family

This is a synthetic calibration extension for the separate estimand E[L_local-L_candidate], where each block loss lies in [0,1]. It does not replace the v1 risk ratio and does not read PP/A4P, validation, confirmation or sealed data. The official physical score remains null.

## Rule

Freeze the finite persistence family rho in {list(RHO_FAMILY)}. For every observed positive-state count K, compute the exact equal-tail interval for theta under each rho and return the hull of those intervals. If the true rho is one of the frozen values, the hull contains the interval built under the true rho for every K. Thus its coverage is at least that known-rho interval's coverage; alpha is not divided by the number of rho candidates. The three predeclared risk cells still receive alpha_risk/3 = {alpha_cell:.8f} each, with alpha_reference={ALPHA_REFERENCE:.2f} held for a future reference-family event.

This guarantee is conditional on membership in the finite family. It does not cover every rho in [0,0.9]. The off-family rho=0.7 result is displayed as a descriptive sensitivity only and its guaranteed lower bound is null, even if its observed exact-law coverage looks high.

![Finite-rho family exact and holdout coverage](finite_rho_family_coverage.png)

The left panel compares exact-law family-hull coverage with iid-assumed intervals under the three family-member chains; markers show independent holdout coverage with 95% Wilson intervals. The middle panel shows the corresponding weighted-median width cost. The right panel gives the finite-family coverage argument and the off-grid boundary. Exact family coverage is {exact_coverage_text}; the wrong-iid values are {iid_coverage_text}. Family widths are {family_width_text}; iid widths are {iid_width_text}.

Denominators: risk cells {len(CELLS)}/{len(CELLS)}/0/0; rho models {len(RHO_FAMILY)}/{len(RHO_FAMILY)}/0/0; independent holdout panels {len(CELLS)*replicates}/{len(CELLS)*replicates}/0/0; within-panel states {len(CELLS)*replicates*n_blocks}/{len(CELLS)*replicates*n_blocks}/0/0; off-family sensitivity 1/1/0/0. Counts are planned/valid/failed/abstained. Holdout panels are independent across rows; Markov states remain dependent within each row.

The recipe assumes stationarity, the two-state transition parameterization already documented by the known-rho prototype, binary losses and float64 DP/root finding. It does not prove the physical block process lies in this finite set, calibrate the nonlinear v1 amplitude/refit pipeline, establish independent blocks, or give outward-rounded numerical certification. A physical use requires an independent dependence receipt that places the actual chain inside the frozen family, plus source/reviewer lineage and held-out calibration. Otherwise abstain and keep `physical_score=null`, `NOT_READY/UNCERTIFIED`, and sealed data closed.
"""
    (out_dir / "README.md").write_text(readme, encoding="utf-8")
    artifacts = sorted(path for path in out_dir.iterdir() if path.is_file())
    (out_dir / "artifact_hashes.json").write_text(json.dumps(
        {"artifacts": {path.name: _sha256(path) for path in artifacts}},
        indent=2, sort_keys=True) + "\n")
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--replicates", type=int, default=10000)
    parser.add_argument("--seed", type=int, default=SEED)
    args = parser.parse_args()
    print(json.dumps(run(args.output, replicates=args.replicates, seed=args.seed), indent=2))


if __name__ == "__main__":
    main()
