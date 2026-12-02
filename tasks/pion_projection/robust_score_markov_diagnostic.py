"""Calibrate a separate bounded paired-risk contrast under known Markov laws."""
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
    holdout_coverage,
    markov_positive_count_distribution,
    simulate_stationary_panels,
)


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / "tasks/pion_projection/robust_score_markov_20261203_v1"
SOURCE_PATHS = (
    "tasks/pion_projection/robust_score_markov.py",
    "tasks/pion_projection/robust_score_markov_diagnostic.py",
    "tests/test_pion_robust_score_markov.py",
)
SEED = 20261203
N_BLOCKS = 64
ALPHA_REFERENCE = 0.01
ALPHA_RISK = 0.04
CELLS = (
    {"cell_id": "risk-cell-A", "theta": -0.20, "rho": 0.0},
    {"cell_id": "risk-cell-B", "theta": 0.00, "rho": 0.5},
    {"cell_id": "risk-cell-C", "theta": 0.15, "rho": 0.9},
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _weighted_median(values: np.ndarray, weights: np.ndarray) -> float:
    order = np.argsort(values)
    ordered_values = values[order]
    cumulative = np.cumsum(weights[order])
    index = int(np.searchsorted(cumulative, 0.5, side="left"))
    return float(ordered_values[min(index, len(ordered_values) - 1)])


def run(
    out_dir: Path = DEFAULT_OUT,
    *,
    n_blocks: int = N_BLOCKS,
    replicates: int = 10000,
    seed: int = SEED,
) -> dict:
    if out_dir.exists():
        raise FileExistsError(f"refusing to overwrite Markov calibration report: {out_dir}")
    if isinstance(n_blocks, bool) or not isinstance(n_blocks, int) or n_blocks < 8:
        raise ValueError("n_blocks must be an integer >= 8")
    if isinstance(replicates, bool) or not isinstance(replicates, int) or replicates < 1000:
        raise ValueError("replicates must be an integer >= 1000")
    if isinstance(seed, bool) or not isinstance(seed, int) or seed < 0:
        raise ValueError("seed must be a nonnegative integer")
    alpha_cell = ALPHA_RISK / len(CELLS)
    cell_results = []
    for index, cell in enumerate(CELLS):
        theta, rho = cell["theta"], cell["rho"]
        exact_matched = exact_coverage(
            n_blocks, theta, rho, rho, alpha=alpha_cell,
        )
        exact_iid = exact_coverage(
            n_blocks, theta, rho, 0.0, alpha=alpha_cell,
        )
        panels = simulate_stationary_panels(
            n=n_blocks, theta=theta, rho=rho, replicates=replicates,
            seed=seed + 1009 * index,
        )
        held_matched = holdout_coverage(
            panels=panels, theta=theta, rho_assumed=rho, alpha=alpha_cell,
        )
        held_iid = holdout_coverage(
            panels=panels, theta=theta, rho_assumed=0.0, alpha=alpha_cell,
        )
        truth = markov_positive_count_distribution(n_blocks, theta, rho)
        matched_widths = np.asarray([hi - lo for lo, hi in exact_matched["intervals"]])
        iid_widths = np.asarray([hi - lo for lo, hi in exact_iid["intervals"]])
        cell_results.append({
            "cell_id": cell["cell_id"],
            "true_mean_bounded_risk_difference": theta,
            "rho_true": rho,
            "n_blocks_per_panel": n_blocks,
            "alpha_cell": alpha_cell,
            "exact_markov_law": {
                "coverage": exact_matched["coverage"],
                "nominal_lower_bound": 1.0 - alpha_cell,
                "interval_width_weighted_median": _weighted_median(matched_widths, truth),
                "count_values_covered": exact_matched["covered_count_values"],
            },
            "wrong_iid_law": {
                "coverage_under_true_markov_law": exact_iid["coverage"],
                "interval_width_weighted_median": _weighted_median(iid_widths, truth),
                "count_values_covered": exact_iid["covered_count_values"],
            },
            "independent_holdout_markov_panels": {
                "known_markov_law": held_matched,
                "wrong_iid_law": held_iid,
            },
            "planned_denominator": {
                "panels": {"planned": replicates, "valid": replicates,
                           "failed": 0, "abstained": 0},
                "within_panel_states": {"planned": replicates * n_blocks,
                                         "valid": replicates * n_blocks,
                                         "failed": 0, "abstained": 0},
            },
        })

    exact_family_coverage_independent = float(np.prod([
        item["exact_markov_law"]["coverage"] for item in cell_results
    ]))
    iid_family_coverage_independent = float(np.prod([
        item["wrong_iid_law"]["coverage_under_true_markov_law"]
        for item in cell_results
    ]))
    lower_exact_family_bound = 1.0 - ALPHA_RISK

    out_dir.mkdir(parents=True, exist_ok=False)
    fig, (coverage_ax, width_ax, flow_ax) = plt.subplots(
        1, 3, figsize=(16.0, 5.8), gridspec_kw={"width_ratios": [1.2, 1.0, 1.05]},
        constrained_layout=True,
    )
    x = np.arange(len(CELLS), dtype=float)
    bar_width = 0.31
    exact_vals = np.asarray([item["exact_markov_law"]["coverage"] for item in cell_results])
    iid_vals = np.asarray([item["wrong_iid_law"]["coverage_under_true_markov_law"]
                           for item in cell_results])
    coverage_ax.bar(x - bar_width / 2, exact_vals, width=bar_width,
                    color="#176B78", label="known Markov rho: exact law")
    coverage_ax.bar(x + bar_width / 2, iid_vals, width=bar_width,
                    color="#B44A4A", label="wrong iid assumption")
    for j, item in enumerate(cell_results):
        for offset, key, color in [
            (-bar_width / 2, "known_markov_law", "#0E454E"),
            (bar_width / 2, "wrong_iid_law", "#752E2E"),
        ]:
            held = item["independent_holdout_markov_panels"][key]
            center = held["coverage"]
            lower, upper = held["wilson_95"]
            coverage_ax.errorbar(
                x[j] + offset, center,
                yerr=[[center - lower], [upper - center]],
                fmt="o", color=color, capsize=3, markersize=4,
                label="independent holdout (95% Wilson)" if j == 0 and offset < 0 else None,
                zorder=4,
            )
    coverage_ax.axhline(1.0 - alpha_cell, color="#333333", linestyle="--",
                        linewidth=1.1, label=f"nominal per cell = {1-alpha_cell:.4f}")
    coverage_ax.set_ylim(0.0, 1.035)
    coverage_ax.set_xticks(x, [f"rho={cell['rho']:.1f}\ntheta={cell['theta']:.2f}" for cell in CELLS])
    coverage_ax.set_ylabel("marginal interval coverage")
    coverage_ax.set_title("Markov-aware intervals retain coverage")
    coverage_ax.legend(fontsize=7, loc="lower left")
    coverage_ax.grid(axis="y", alpha=0.2)

    exact_widths = np.asarray([item["exact_markov_law"]["interval_width_weighted_median"]
                               for item in cell_results])
    iid_widths = np.asarray([item["wrong_iid_law"]["interval_width_weighted_median"]
                             for item in cell_results])
    width_ax.bar(x - bar_width / 2, exact_widths, width=bar_width,
                 color="#176B78", label="known Markov rho")
    width_ax.bar(x + bar_width / 2, iid_widths, width=bar_width,
                 color="#B44A4A", label="iid assumption")
    width_ax.set_xticks(x, [f"rho={cell['rho']:.1f}" for cell in CELLS])
    width_ax.set_ylabel("risk-difference interval width")
    width_ax.set_title("Dependence widens the uncertainty set")
    width_ax.legend(fontsize=8)
    width_ax.grid(axis="y", alpha=0.2)

    flow_ax.set_xlim(0, 1)
    flow_ax.set_ylim(0, 1)
    flow_ax.axis("off")
    flow_ax.set_title("Calibration and independent check")
    flow_boxes = [
        (0.50, 0.85, "Bounded paired losses\nLlocal=(1+X)/2, LK=(1−X)/2"),
        (0.50, 0.66, "Known stationary two-state law\nmean theta, persistence rho"),
        (0.50, 0.47, "Finite-state DP for count K\ninvert equal-tail tests"),
        (0.50, 0.28, "Freeze intervals and alpha/M\nthen draw independent holdout panels"),
        (0.50, 0.09, "Report coverage + all failures\nphysical score remains null"),
    ]
    for index, (cx, cy, label) in enumerate(flow_boxes):
        box = FancyBboxPatch(
            (cx - 0.42, cy - 0.065), 0.84, 0.13,
            boxstyle="round,pad=0.012,rounding_size=0.02",
            linewidth=1.0, edgecolor="#176B78" if index < 4 else "#9B2C2C",
            facecolor="#EAF4F4" if index < 4 else "#FBECEC",
        )
        flow_ax.add_patch(box)
        flow_ax.text(cx, cy, label, ha="center", va="center", fontsize=8)
        if index < len(flow_boxes) - 1:
            flow_ax.add_patch(FancyArrowPatch(
                (cx, cy - 0.075), (cx, flow_boxes[index + 1][1] + 0.075),
                arrowstyle="-|>", mutation_scale=10, linewidth=1.0, color="#4A5568",
            ))
    flow_ax.text(0.5, 0.98,
                 "Panels are independent across rows; states are dependent within each row",
                 ha="center", va="top", fontsize=7, color="#555555", wrap=True)
    fig.savefig(out_dir / "markov_bounded_risk_coverage.png", dpi=170)
    plt.close(fig)

    csv_path = out_dir / "coverage_by_cell.csv"
    with csv_path.open("w", encoding="utf-8", newline="") as stream:
        stream.write(
            "cell_id,theta,rho,exact_markov_coverage,iid_assumed_coverage,"
            "holdout_markov_coverage,holdout_markov_ci_lower,holdout_markov_ci_upper,"
            "holdout_iid_coverage,holdout_iid_ci_lower,holdout_iid_ci_upper,"
            "markov_median_width,iid_median_width\n"
        )
        for item in cell_results:
            hold_markov = item["independent_holdout_markov_panels"]["known_markov_law"]
            hold_iid = item["independent_holdout_markov_panels"]["wrong_iid_law"]
            stream.write(
                f"{item['cell_id']},{item['true_mean_bounded_risk_difference']:.17g},"
                f"{item['rho_true']:.17g},{item['exact_markov_law']['coverage']:.17g},"
                f"{item['wrong_iid_law']['coverage_under_true_markov_law']:.17g},"
                f"{hold_markov['coverage']:.17g},{hold_markov['wilson_95'][0]:.17g},"
                f"{hold_markov['wilson_95'][1]:.17g},{hold_iid['coverage']:.17g},"
                f"{hold_iid['wilson_95'][0]:.17g},{hold_iid['wilson_95'][1]:.17g},"
                f"{item['exact_markov_law']['interval_width_weighted_median']:.17g},"
                f"{item['wrong_iid_law']['interval_width_weighted_median']:.17g}\n"
            )

    summary = {
        "schema": "pion-bounded-risk-markov-calibration-v1",
        "classification": "SYNTHETIC_KNOWN_MARKOV_LAW_METHOD_STUDY",
        "estimand": "secondary bounded paired block-risk difference, not v1 risk or score",
        "certified": False,
        "physical_score": None,
        "seed": seed,
        "n_blocks_per_panel": n_blocks,
        "independent_holdout_replicates_per_cell": replicates,
        "alpha_ledger": {
            "alpha_reference_reserved": ALPHA_REFERENCE,
            "alpha_bounded_risk_family": ALPHA_RISK,
            "number_of_predeclared_cells": len(CELLS),
            "alpha_per_cell": alpha_cell,
            "conditional_family_coverage_lower_bound": lower_exact_family_bound,
            "reference_coverage_event": "fixed known synthetic family; alpha_reference is reserved but not spent",
        },
        "chain_model": {
            "states": [-1, 1],
            "stationary_mean": "theta",
            "persistence_eigenvalue": "rho in [0,1)",
            "transition_minus_to_plus": "(1-rho)*(1+theta)/2",
            "transition_plus_to_minus": "(1-rho)*(1-theta)/2",
            "paired_losses": {
                "local": "(1+X)/2",
                "candidate": "(1-X)/2",
                "target": "E[L_local-L_candidate]=E[X]=theta",
            },
            "interval": "invert inclusive equal-tail Markov count-law tests; float64 DP and root solve, not outward-rounded",
        },
        "cells": cell_results,
        "familywise": {
            "independent_cell_exact_markov_coverage": exact_family_coverage_independent,
            "independent_cell_wrong_iid_coverage": iid_family_coverage_independent,
            "bonferroni_coverage_lower_bound_under_matched_law": lower_exact_family_bound,
            "independence_note": "product values describe the diagnostic generator's independent cells; the Bonferroni guarantee needs no cross-cell independence",
        },
        "denominators": {
            "planned_risk_cells": {"planned": len(CELLS), "valid": len(CELLS), "failed": 0, "abstained": 0},
            "independent_holdout_panels": {"planned": len(CELLS) * replicates, "valid": len(CELLS) * replicates, "failed": 0, "abstained": 0},
            "within_panel_dependent_block_states": {"planned": len(CELLS) * replicates * n_blocks, "valid": len(CELLS) * replicates * n_blocks, "failed": 0, "abstained": 0},
            "physical_reference_calibration_panels": {"planned": 0, "valid": 0, "failed": 0, "abstained": 0},
        },
        "limitations": [
            "the persistence rho is known by construction; estimating or bounding rho from an actual trajectory is not solved",
            "binary losses and one scalar mean difference do not reproduce the nonlinear Pion q/amplitude/risk pipeline",
            "the reference cells are synthetic and have no joint PP/A4P coverage receipt",
            "float64 dynamic programming and root finding are not outward-rounded numerical certificates",
            "holdout panels verify the frozen method independently but cannot authenticate a real chain law",
            "the finite-family v1 score, source-bound reader and physical_score remain unchanged",
        ],
        "source_paths": list(SOURCE_PATHS),
        "text_flow": "bounded paired losses -> known stationary Markov transition law -> finite-state count distribution -> equal-tail interval inversion with alpha divided across cells -> independent Markov holdout panels -> compare against wrong iid assumption -> retain diagnostic-only status",
    }
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    protocol = {
        "schema": "pion-bounded-risk-markov-calibration-protocol-v1",
        "seed": seed,
        "n_blocks_per_panel": n_blocks,
        "independent_holdout_replicates_per_cell": replicates,
        "cells": list(CELLS),
        "alpha_reference_reserved": ALPHA_REFERENCE,
        "alpha_bounded_risk_family": ALPHA_RISK,
        "alpha_per_cell": alpha_cell,
        "paired_loss_map": {"local": "(1+X)/2", "candidate": "(1-X)/2"},
        "Markov_transition": {
            "minus_to_plus": "(1-rho)*(1+theta)/2",
            "plus_to_minus": "(1-rho)*(1-theta)/2",
        },
        "interval": "inclusive equal-tail inversion of the exact finite-state count law; double precision numerical evaluation",
        "holdout_rule": "all interval rules frozen before independent holdout seeds are used; no quantile tuning on holdout",
        "score_status": "not a v1 score; physical_score=null",
    }
    (out_dir / "protocol.json").write_text(json.dumps(protocol, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    source_hashes = {path: _sha256(ROOT / path) for path in SOURCE_PATHS}
    (out_dir / "source_hashes.json").write_text(json.dumps(source_hashes, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    readme = f"""# Pion bounded-risk difference under a known Markov law

**Synthetic CPU method study only.** The estimand is the separate bounded paired block-risk difference, not v1 risk and not the v1 ratio score. `physical_score=null`; no PP/A4P, gauge, propagator, validation or sealed bytes were read.

For each predeclared cell let `X_t∈{{−1,+1}}`, with stationary mean `theta` and known persistence eigenvalue `rho∈[0,1)`. The paired losses are `L_local=(1+X_t)/2` and `L_candidate=(1−X_t)/2`, so both lie in `[0,1]` and `E[L_local−L_candidate]=theta`. The transition probabilities are `P(−→+)=(1−rho)(1+theta)/2` and `P(+→−)=(1−rho)(1−theta)/2`. The chain starts in stationarity.

The reader computes the finite-state distribution of `K=#{{t:X_t=+1}}` by dynamic programming. For each observed `K`, it inverts inclusive equal-tail tests to form an interval for `theta`; each of three predeclared cells receives `alpha_risk/3=0.013333…`. For `rho≥0`, the transition kernel is ordered in `theta`, so the two tail equations define the interval. The calculation uses float64 dynamic programming and root finding; this is the exact sampling law for the toy model, numerically evaluated, not an outward-rounded certificate.

The independent holdout rows are generated after the interval rule and alpha allocation are frozen. States inside each 64-block row remain Markov-dependent. The chart compares the model-matched interval with an interval that incorrectly assumes `rho=0`, and shows independent holdout coverage with 95% Wilson intervals.

![Known-Markov bounded-risk interval coverage and workflow](markov_bounded_risk_coverage.png)

At `rho=0.5`, model-matched exact coverage is `{cell_results[1]['exact_markov_law']['coverage']:.3f}` while the iid-assumed interval covers `{cell_results[1]['wrong_iid_law']['coverage_under_true_markov_law']:.3f}` under the true Markov law. At `rho=0.9`, the corresponding values are `{cell_results[2]['exact_markov_law']['coverage']:.3f}` and `{cell_results[2]['wrong_iid_law']['coverage_under_true_markov_law']:.3f}`. High-persistence matched intervals are wide because 64 adjacent states carry much less information than 64 independent draws. The independent holdout results and cellwise 95% Wilson intervals are in `coverage_by_cell.csv` and `summary.json`.

Text flow: `bounded paired losses -> known stationary two-state Markov law -> finite-state count DP -> equal-tail interval inversion with alpha/3 -> independent holdout panels -> compare with iid misspecification -> no physical score`.

The three risk cells have exact truth by construction and are not physical reference shapes, so the `0.01` reference-coverage budget is reserved and not spent in this method test. Conditional familywise coverage under the matched law is at least `1−0.04=0.96` by Bonferroni, without assuming independence between cells. The displayed exact product coverage assumes the diagnostic cells are independent and is only an additional simulation summary.

The known `rho`, binary loss mapping, fixed finite cell family and known reference set are strong assumptions. A real Pion application still needs raw-source recomputation of amplitude and `q(t;f)`, candidate-blind joint PP/A4P coverage, and an independently justified dependence bound or held-out dependence calibration. This prototype does not calibrate the existing unbounded v1 risk, estimate `rho`, resolve continuous shape boxes, or certify dependence of an actual Markov trajectory. Failures remain in planned denominators, and no v1 code or score was changed.
"""
    (out_dir / "README.md").write_text(readme, encoding="utf-8")
    artifact_names = (
        "README.md", "markov_bounded_risk_coverage.png", "coverage_by_cell.csv",
        "summary.json", "protocol.json", "source_hashes.json",
    )
    artifacts = {name: _sha256(out_dir / name) for name in artifact_names}
    (out_dir / "artifact_hashes.json").write_text(json.dumps({"artifacts": artifacts}, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--n-blocks", type=int, default=N_BLOCKS)
    parser.add_argument("--replicates", type=int, default=10000)
    parser.add_argument("--seed", type=int, default=SEED)
    args = parser.parse_args()
    print(json.dumps(run(args.output, n_blocks=args.n_blocks,
                         replicates=args.replicates, seed=args.seed), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
