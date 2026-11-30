"""Signed initial-law TV stress for the target-adaptive Pion IUT prototype."""
from __future__ import annotations

import csv
import hashlib
import json
import math
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tasks.pion_projection.iut_adaptive_support_markov_calibration_diagnostic import (
    ALPHA_ANCHOR,
    ALPHA_SCORE,
    ALPHA_TOTAL,
    ANCHOR_SHIFT,
    M_STAR,
    POST_BURN_IN_TV,
    ROOT,
    _route_decisions,
    _wilson,
)


TASK_DIR = Path(__file__).resolve().parent
DEFAULT_OUT = TASK_DIR / "bounded_block_risk_iut_initial_tv_sign_20261201_v1"
N_BLOCKS = 20_000
N_REPLICATES = 2_500
SEED = 20261202138
RHO = 0.5
GAMMA_PS = 1.0 - RHO**2
MEANS = [0.05, 0.20, 0.20]
_SOURCES = {
    "diagnostic": Path(__file__),
    "adaptive_markov_screen": TASK_DIR / "iut_adaptive_support_markov_calibration_diagnostic.py",
    "adaptive_reducer": TASK_DIR / "bounded_block_risk_iut_adaptive_support.py",
    "tests": ROOT / "tests/test_pion_iut_adaptive_support_initial_tv_sign.py",
}


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _simulate_signed_initial(
    rng: np.random.Generator,
    *,
    shift_sign: int,
    blocks: int,
    replicates: int,
) -> tuple[np.ndarray, np.ndarray]:
    if shift_sign not in {-1, 1}:
        raise ValueError("shift_sign must be -1 or +1")
    p = np.asarray([(mean + 0.25) / 0.5 for mean in MEANS])
    delta = shift_sign * POST_BURN_IN_TV
    state = rng.random((replicates, len(MEANS))) < (p + delta)[None, :]
    first_plus = state[:, 0].copy()
    counts = state.astype(np.int32)
    for _ in range(1, blocks):
        next_probability = np.where(
            state,
            p[None, :] + (1.0 - p[None, :]) * RHO,
            p[None, :] * (1.0 - RHO),
        )
        state = rng.random(state.shape) < next_probability
        counts += state
    return counts, first_plus


def _one_sign(
    rng: np.random.Generator,
    *,
    shift_sign: int,
    blocks: int,
    replicates: int,
) -> dict[str, Any]:
    counts, first_plus = _simulate_signed_initial(
        rng, shift_sign=shift_sign, blocks=blocks, replicates=replicates,
    )
    route = _route_decisions(
        counts=counts,
        first_plus=first_plus,
        blocks=blocks,
        rho=RHO,
        initial_tv=POST_BURN_IN_TV,
        miss_probability=0.0,
        rng=rng,
    )
    route.pop("endpoint_lcb_for_test")
    raw_means = 0.25 * (2.0 * counts[:, 0] / blocks - 1.0)
    empirical = float(raw_means.mean())
    mcse = float(raw_means.std(ddof=1) / math.sqrt(replicates))
    exact_shift = (
        shift_sign * 0.5 * POST_BURN_IN_TV
        * (1.0 - RHO**blocks) / (blocks * (1.0 - RHO))
    )
    expected_finite_plan_mean = MEANS[0] + exact_shift
    midpoint_lambda = float(route["midpoint_lambda"])
    return {
        "initial_shift_sign": shift_sign,
        "post_burn_in_tv_bound": POST_BURN_IN_TV,
        "gamma_ps_exact": GAMMA_PS,
        "stationary_alpha_after_tv": route["stationary_alpha_after_tv"],
        "unit_support_markov_radius": route["gap_radius_unit_support"],
        "midpoint_lambda": midpoint_lambda,
        "adaptive_raw_tv_mean_penalty": 2.0 * midpoint_lambda * POST_BURN_IN_TV,
        "fixed_support_raw_tv_mean_penalty": 2.0 * POST_BURN_IN_TV,
        "anchor_shift_original_units": ANCHOR_SHIFT,
        "exact_finite_plan_raw_mean_shift_at_m_star": exact_shift,
        "expected_finite_plan_null_mean": expected_finite_plan_mean,
        "empirical_raw_mean": empirical,
        "empirical_mcse": mcse,
        "empirical_mc95": [empirical - 1.96 * mcse, empirical + 1.96 * mcse],
        "route_results": route["route_results"],
        "target_coverage": route["target_coverage"],
        "target_coverage_denominator": route["target_coverage_denominator"],
        "block_denominator_per_replicate": route["block_denominator_per_replicate"],
        "comparison_denominator_per_replicate": route[
            "comparison_denominator_per_replicate"],
    }


def build(
    output: str | Path = DEFAULT_OUT,
    *,
    blocks: int = N_BLOCKS,
    replicates: int = N_REPLICATES,
    seed: int = SEED,
) -> Path:
    out = Path(output)
    if out.exists():
        raise FileExistsError(f"refusing to overwrite signed-TV report: {out}")
    if blocks < 1 or replicates < 2:
        raise ValueError("blocks must be positive and replicates at least two")
    out.mkdir(parents=True)
    rng = np.random.default_rng(seed)
    rows = [_one_sign(rng, shift_sign=sign, blocks=blocks, replicates=replicates)
            for sign in (1, -1)]

    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.7), constrained_layout=True)
    colors = {"adaptive": "#2c73a8", "fixed_support": "#b55d39"}
    x = np.arange(2)
    width = 0.34
    for offset, route in ((-width / 2, "adaptive"), (width / 2, "fixed_support")):
        rate = np.asarray([row["route_results"][route]["joint_release_rate"] for row in rows])
        low = np.asarray([row["route_results"][route]["wilson95"][0] for row in rows])
        high = np.asarray([row["route_results"][route]["wilson95"][1] for row in rows])
        axes[0].bar(x + offset, rate, width, color=colors[route], alpha=0.86,
                    yerr=[np.maximum(rate - low, 0), np.maximum(high - rate, 0)],
                    capsize=3, label=route)
    axes[0].axhline(ALPHA_SCORE, color="#48515c", linestyle="--", label="score alpha=.04")
    axes[0].set_xticks(x, ["TV shift +.005", "TV shift −.005"])
    axes[0].set_ylim(0, ALPHA_TOTAL)
    axes[0].set_ylabel("joint release rate for a true null")
    axes[0].set_title("False release under both TV signs")
    axes[0].grid(axis="y", alpha=0.2)
    axes[0].legend(fontsize=8)

    for index, row in enumerate(rows):
        axes[1].errorbar(index, row["empirical_raw_mean"],
                         yerr=1.96 * row["empirical_mcse"], fmt="o", capsize=4,
                         color="#2c73a8", label="empirical mean ± 1.96 MCSE" if index == 0 else None)
        axes[1].axhline(row["expected_finite_plan_null_mean"],
                        color="#b5483f", linestyle="--",
                        label="exact finite-plan expectation" if index == 0 else None)
    axes[1].axhline(MEANS[0], color="#236b45", linestyle=":", label="stationary null mean=.05")
    axes[1].set_xticks(x, ["positive initial shift", "negative initial shift"])
    axes[1].set_ylabel("raw score mean at fixed m*")
    axes[1].set_title("Signed bias versus conservative mean correction")
    axes[1].grid(axis="y", alpha=0.2)
    axes[1].legend(fontsize=8)

    exact = [abs(row["exact_finite_plan_raw_mean_shift_at_m_star"]) for row in rows]
    worst = [row["adaptive_raw_tv_mean_penalty"] for row in rows]
    positions = np.arange(2)
    axes[2].bar(positions - width / 2, exact, width, color="#68a77b",
                label="exact toy finite-plan shift")
    axes[2].bar(positions + width / 2, worst, width, color="#b55d39",
                label="bound: 2 lambda TV")
    axes[2].set_yscale("log")
    axes[2].set_xticks(positions, ["+TV", "−TV"])
    axes[2].set_ylabel("absolute mean correction (raw-score units)")
    axes[2].set_title("Conservative correction is sign invariant")
    axes[2].grid(axis="y", alpha=0.2)
    axes[2].legend(fontsize=8)
    fig.suptitle(f"Pion adaptive IUT signed TV screen: N={blocks:,}, reps={replicates:,}")
    fig.savefig(out / "initial_tv_sign_stress.png", dpi=170)
    plt.close(fig)

    summary = {
        "schema": "pion-adaptive-iut-initial-tv-sign-screen-v1",
        "status": "SYNTHETIC_MARKOV_STRESS_ONLY",
        "seed": seed,
        "planned_blocks_per_replicate": blocks,
        "planned_replicates_per_sign": replicates,
        "stationary_means": MEANS,
        "transition_eigenvalue": RHO,
        "exact_gamma_ps": GAMMA_PS,
        "tv_bound": POST_BURN_IN_TV,
        "alpha_allocation": {"score": ALPHA_SCORE, "anchor": ALPHA_ANCHOR,
                             "total": ALPHA_TOTAL,
                             "stationary_alpha_after_tv": ALPHA_SCORE - POST_BURN_IN_TV},
        "rows": rows,
        "global_denominators": {
            "sign_cells": {"planned": 2, "valid": 2, "failed": 0, "abstained": 0},
            "replicates": {"planned": 2 * replicates, "valid": 2 * replicates,
                           "failed": 0, "abstained": 0},
            "physical_score": {"planned": 0, "valid": 0, "failed": 0, "abstained": 0},
        },
        "interpretation": "both signs use the same absolute TV probability and mean penalties; this finite toy is not a physical calibration",
    }
    (out / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    with (out / "signed_tv_results.csv").open("w", newline="", encoding="utf-8") as stream:
        fields = ["initial_shift_sign", "gamma_ps_exact", "stationary_alpha_after_tv",
                  "unit_support_markov_radius", "adaptive_raw_tv_mean_penalty",
                  "exact_finite_plan_raw_mean_shift_at_m_star", "expected_finite_plan_null_mean",
                  "empirical_raw_mean", "empirical_mcse", "target_coverage",
                  "adaptive_false_release_rate", "adaptive_wilson95_low",
                  "adaptive_wilson95_high", "fixed_false_release_rate",
                  "fixed_wilson95_low", "fixed_wilson95_high", "replicates",
                  "blocks_per_replicate"]
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({
                "initial_shift_sign": row["initial_shift_sign"],
                "gamma_ps_exact": row["gamma_ps_exact"],
                "stationary_alpha_after_tv": row["stationary_alpha_after_tv"],
                "unit_support_markov_radius": row["unit_support_markov_radius"],
                "adaptive_raw_tv_mean_penalty": row["adaptive_raw_tv_mean_penalty"],
                "exact_finite_plan_raw_mean_shift_at_m_star": row[
                    "exact_finite_plan_raw_mean_shift_at_m_star"],
                "expected_finite_plan_null_mean": row["expected_finite_plan_null_mean"],
                "empirical_raw_mean": row["empirical_raw_mean"],
                "empirical_mcse": row["empirical_mcse"],
                "target_coverage": row["target_coverage"],
                "adaptive_false_release_rate": row["route_results"]["adaptive"]["joint_release_rate"],
                "adaptive_wilson95_low": row["route_results"]["adaptive"]["wilson95"][0],
                "adaptive_wilson95_high": row["route_results"]["adaptive"]["wilson95"][1],
                "fixed_false_release_rate": row["route_results"]["fixed_support"]["joint_release_rate"],
                "fixed_wilson95_low": row["route_results"]["fixed_support"]["wilson95"][0],
                "fixed_wilson95_high": row["route_results"]["fixed_support"]["wilson95"][1],
                "replicates": replicates,
                "blocks_per_replicate": blocks,
            })
    protocol = {
        "schema": "pion-adaptive-iut-initial-tv-sign-protocol-v1",
        "signed_initial_shift": "scored chain starts from p_stationary +/- delta; transition matrix contracts the displacement by rho per block",
        "exact_finite_plan_shift": "sign * 0.5*delta*(1-rho^N)/(N*(1-rho)) for +/-0.25 raw score at m*",
        "theorem_penalty": "alpha_stationary=alpha_score-TV; raw-score mean shift bound=2*lambda*TV, independent of sign",
        "random_target_set": "endpoint interval depends on first block and always contains m*=1.55",
        "scope": "synthetic two-state chain and bounded score only; does not certify receipts or physical coverage",
    }
    sources = {name: {"path": str(path.relative_to(ROOT)), "sha256": _sha(path)}
               for name, path in _SOURCES.items()}
    (out / "protocol.json").write_text(json.dumps({"protocol": protocol,
                                                   "source_hashes": sources},
                                                  indent=2, sort_keys=True) + "\n",
                                         encoding="utf-8")
    readme = f"""# Adaptive Pion IUT: signed initial-TV stress

This report reruns the same reversible two-state null under positive and negative scored-path initial-law shifts. It checks that the Markov route uses the absolute TV bound for both the pointwise probability budget and finite-plan mean correction.

![Signed initial-TV stress](initial_tv_sign_stress.png)

For `rho={RHO}`, `gamma_ps=1-rho^2={GAMMA_PS}`, `N={blocks:,}`, and `TV={POST_BURN_IN_TV}`, stationary alpha is `.04-.005=.035` for the fixed-target family-one test. The exact finite-plan mean shift is `sign * 0.5*TV*(1-rho^N)/(N*(1-rho))`; its sign flips, while the conservative adaptive penalty `2*lambda*TV` and alpha spending stay unchanged. The common-bias shift remains `C={ANCHOR_SHIFT}` in raw-score units.

Each sign has `{replicates:,}` replicates and a data-dependent target interval that always includes `m*=1.55`. The false-release bars include Wilson 95% intervals; the middle panel compares empirical raw-score mean with the exact finite-plan expectation and stationary `.05` null; the right panel places the exact shift beside the sign-invariant theorem penalty. `signed_tv_results.csv` and `summary.json` retain exact denominators and MC uncertainty.

The report only checks this known chain and score. It does not verify a real `gamma_ps`, a burn-in receipt, target-set coverage, anchor bridge, common-bias receipt, or E-reference. Physical Pion evidence remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, with sealed inputs closed.
"""
    (out / "README.md").write_text(readme, encoding="utf-8")
    artifacts = {path.name: hashlib.sha256(path.read_bytes()).hexdigest()
                 for path in sorted(out.iterdir()) if path.is_file()}
    (out / "artifact_hashes.json").write_text(json.dumps(artifacts, indent=2, sort_keys=True) + "\n",
                                               encoding="utf-8")
    return out


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--blocks", type=int, default=N_BLOCKS)
    parser.add_argument("--replicates", type=int, default=N_REPLICATES)
    parser.add_argument("--seed", type=int, default=SEED)
    args = parser.parse_args()
    print(build(args.output, blocks=args.blocks, replicates=args.replicates, seed=args.seed))
