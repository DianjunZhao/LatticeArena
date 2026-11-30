"""IID synthetic null/power screen for the target-adaptive Pion IUT prototype."""
from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tasks.pion_projection.bounded_block_risk_markov_varying import (
    time_varying_markov_radius_from_gap_bound,
)


TASK_DIR = Path(__file__).resolve().parent
ROOT = TASK_DIR.parents[1]
DEFAULT_OUT = TASK_DIR / "bounded_block_risk_iut_adaptive_support_calibration_20261201_v1"
N_BLOCKS = 10_000
N_REPLICATES = 10_000
SEED = 20261201137
DOMAIN = (0.1, 3.0)
R = 2.9
M_STAR = 1.55
ALPHA_SCORE = 0.04
ALPHA_ANCHOR = 0.01
ALPHA_TOTAL = 0.05
THRESHOLD = 0.05
MISS_PROBABILITY = 0.009
_SOURCES = {
    "diagnostic": Path(__file__),
    "adaptive_iut": TASK_DIR / "bounded_block_risk_iut_adaptive_support.py",
    "markov_route": TASK_DIR / "bounded_block_risk_markov_varying.py",
    "tests": ROOT / "tests/test_pion_iut_adaptive_support_calibration.py",
}


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _wilson(successes: int, trials: int, z: float = 1.959963984540054) -> tuple[float, float]:
    p = successes / trials
    scale = 1.0 + z * z / trials
    center = (p + z * z / (2.0 * trials)) / scale
    half = z * np.sqrt(p * (1.0 - p) / trials + z * z / (4.0 * trials**2)) / scale
    return float(center - half), float(center + half)


def _probability_for_mean(mean: float) -> float:
    # Scores at m*=1.55 are exactly +/- 0.25 for the two prediction pairs.
    p = (mean + 0.25) / 0.5
    if not 0.0 <= p <= 1.0:
        raise ValueError("requested mean is outside the two-point score support")
    return p


def _target_bounds(
    *,
    rng: np.random.Generator,
    first_plus: np.ndarray,
    data_dependent: bool,
    miss_probability: float = 0.0,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    reps = first_plus.size
    if data_dependent:
        low = np.where(first_plus, 1.549, 1.548)
        high = np.where(first_plus, 1.551, 1.552)
    else:
        low = np.full(reps, M_STAR)
        high = np.full(reps, M_STAR)
    missed = np.zeros(reps, dtype=bool)
    if miss_probability:
        missed = rng.random(reps) < miss_probability
        low[missed] = DOMAIN[0]
        high[missed] = DOMAIN[0] + 0.1
    return low, high, missed


def _decision_rates(
    *,
    counts: np.ndarray,
    first_plus: np.ndarray,
    means: list[float],
    rng: np.random.Generator,
    data_dependent_target_set: bool,
    miss_probability: float = 0.0,
) -> dict[str, Any]:
    reps = int(counts.shape[0])
    low, high, missed = _target_bounds(
        rng=rng,
        first_plus=first_plus,
        data_dependent=data_dependent_target_set,
        miss_probability=miss_probability,
    )
    radius = time_varying_markov_radius_from_gap_bound(
        blocks=N_BLOCKS,
        gamma_ps_lower=1.0,  # IID block draws in this synthetic screen.
        family=1,
        alpha_stationary=ALPHA_SCORE,
    )["radius"]
    route_pass = {"adaptive": np.ones(reps, dtype=bool),
                  "fixed_support": np.ones(reps, dtype=bool)}
    for endpoint_targets in (low, high):
        t = (endpoint_targets - DOMAIN[0]) / (DOMAIN[1] - DOMAIN[0])
        m_bound = np.maximum(t**2, (1.0 - t)**2)
        lam = (1.0 + m_bound) / 2.0
        for comparison, mean in enumerate(means):
            p = _probability_for_mean(mean)
            # Positive pair: (reference,candidate)=(3.0,1.55), score +.25 at m*.
            plus = ((endpoint_targets - 3.0) ** 2
                    - (endpoint_targets - M_STAR) ** 2) / R**2
            # Negative pair reverses the two predictions, score -.25 at m*.
            minus = ((endpoint_targets - M_STAR) ** 2
                     - (endpoint_targets - 3.0) ** 2) / R**2
            empirical = (
                counts[:, comparison] * plus
                + (N_BLOCKS - counts[:, comparison]) * minus
            ) / N_BLOCKS
            adaptive_lcb = empirical - lam * radius
            fixed_lcb = empirical - radius
            route_pass["adaptive"] &= adaptive_lcb > THRESHOLD
            route_pass["fixed_support"] &= fixed_lcb > THRESHOLD

    rows = {}
    for route, passed in route_pass.items():
        successes = int(passed.sum())
        low_ci, high_ci = _wilson(successes, reps)
        rows[route] = {
            "joint_release_count": successes,
            "joint_release_rate": successes / reps,
            "wilson95": [low_ci, high_ci],
        }
    coverage = 1.0 - float(missed.mean())
    return {
        "route_results": rows,
        "target_set_coverage_empirical": coverage,
        "target_set_miss_count": int(missed.sum()),
        "target_set_coverage_denominator": {
            "planned": reps,
            "valid_covered": int((~missed).sum()),
            "failed": 0,
            "abstained": 0,
        },
        "block_denominator_per_rep": {
            "planned": N_BLOCKS,
            "valid": N_BLOCKS,
            "failed": 0,
            "abstained": 0,
        },
    }


def _simulate_case(
    rng: np.random.Generator,
    *,
    means: list[float],
    name: str,
    target_mode: str = "fixed",
    miss_probability: float = 0.0,
) -> dict[str, Any]:
    probabilities = np.asarray([_probability_for_mean(value) for value in means])
    first_plus = rng.random((N_REPLICATES, len(means))) < probabilities[None, :]
    rest = rng.binomial(
        N_BLOCKS - 1,
        probabilities[None, :],
        size=(N_REPLICATES, len(means)),
    )
    counts = rest + first_plus
    # The random target interval depends on the first score from comparator 1;
    # both on-coverage intervals contain the fixed m*=1.55.
    result = _decision_rates(
        counts=counts,
        first_plus=first_plus[:, 0],
        means=means,
        rng=rng,
        data_dependent_target_set=(target_mode == "data_dependent"),
        miss_probability=miss_probability,
    )
    null_components = [i for i, value in enumerate(means) if value <= THRESHOLD]
    result.update({
        "scenario": name,
        "expected_score_means_at_fixed_m_star": means,
        "null_comparator_indices": null_components,
        "target_mode": target_mode,
        "target_miss_probability_design": miss_probability,
        "simulation_replicates": N_REPLICATES,
        "planned_blocks_per_replicate": N_BLOCKS,
        "seed": SEED,
    })
    return result


def build(output: str | Path = DEFAULT_OUT) -> Path:
    out = Path(output)
    if out.exists():
        raise FileExistsError(f"refusing to overwrite Pion adaptive calibration report: {out}")
    out.mkdir(parents=True)
    rng = np.random.default_rng(SEED)
    scenarios = [
        _simulate_case(rng, means=[0.05, 0.20, 0.20],
                       name="one fixed true null; two positive components"),
        _simulate_case(rng, means=[0.05, 0.05, 0.05],
                       name="three fixed true nulls"),
        _simulate_case(rng, means=[0.05, 0.20, 0.20],
                       name="single null; score-dependent target interval with full coverage",
                       target_mode="data_dependent"),
        _simulate_case(rng, means=[0.05, 0.20, 0.20],
                       name="single null; score-dependent target interval with 0.9% miss",
                       target_mode="data_dependent",
                       miss_probability=MISS_PROBABILITY),
        _simulate_case(rng, means=[0.09, 0.09, 0.09],
                       name="near alternative mean 0.09"),
        _simulate_case(rng, means=[0.12, 0.12, 0.12],
                       name="moderate alternative mean 0.12"),
    ]

    table = []
    for scenario in scenarios:
        is_null = bool(scenario["null_comparator_indices"])
        missed_case = scenario["target_miss_probability_design"] > 0
        for route, values in scenario["route_results"].items():
            table.append({
                "scenario": scenario["scenario"],
                "route": route,
                "measure": "false_release" if is_null else "joint_power",
                **values,
                "target_coverage": scenario["target_set_coverage_empirical"],
                "target_set_miss_count": scenario["target_set_miss_count"],
                "interpretation": (
                    "off-coverage diagnostic; release is allowed under the alpha_anchor union-bound part"
                    if missed_case else "synthetic IID score blocks; not a physical-chain calibration"
                ),
            })
    with (out / "calibration.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(table[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(table)

    fig, axes = plt.subplots(1, 2, figsize=(12.0, 5.1), constrained_layout=True)
    false_scenarios = [0, 1, 2, 3]
    labels = ["one null", "three nulls", "dependent A*, 100% cover", "dependent A*, 0.9% miss"]
    x = np.arange(len(labels))
    width = 0.36
    route_colors = {"adaptive": "#2c73a8", "fixed_support": "#b55d39"}
    for offset, route in ((-width / 2, "adaptive"), (width / 2, "fixed_support")):
        values = [scenarios[i]["route_results"][route] for i in false_scenarios]
        rates = np.asarray([row["joint_release_rate"] for row in values])
        lows = np.asarray([row["wilson95"][0] for row in values])
        highs = np.asarray([row["wilson95"][1] for row in values])
        axes[0].bar(x + offset, rates, width, yerr=[rates - lows, highs - rates],
                    color=route_colors[route], alpha=0.85, capsize=3, label=route)
    axes[0].axhline(ALPHA_SCORE, color="#48515c", linestyle="--",
                    label=r"pointwise $\alpha_{score}=.04$")
    axes[0].axhline(ALPHA_TOTAL, color="#236b45", linestyle=":",
                    label=r"total $\alpha_{score}+\alpha_{anchor}=.05$")
    axes[0].set_xticks(x, labels, rotation=18, ha="right")
    axes[0].set_ylabel("joint-release rate (Wilson 95% CI)")
    axes[0].set_title("False release under the fixed-target null")
    axes[0].legend(frameon=False, fontsize=8)
    axes[0].grid(axis="y", alpha=0.25)

    alt_indices = (4, 5)
    alt_labels = ["mean .09", "mean .12"]
    x_alt = np.arange(len(alt_labels))
    for offset, route in ((-width / 2, "adaptive"), (width / 2, "fixed_support")):
        values = [scenarios[i]["route_results"][route] for i in alt_indices]
        rates = np.asarray([row["joint_release_rate"] for row in values])
        lows = np.asarray([row["wilson95"][0] for row in values])
        highs = np.asarray([row["wilson95"][1] for row in values])
        axes[1].bar(x_alt + offset, rates, width, yerr=[rates - lows, highs - rates],
                    color=route_colors[route], alpha=0.85, capsize=3, label=route)
    axes[1].set_xticks(x_alt, alt_labels)
    axes[1].set_ylim(0, 1.02)
    axes[1].set_ylabel("joint-release rate (Wilson 95% CI)")
    axes[1].set_title("Power under two synthetic alternatives")
    axes[1].legend(frameon=False, fontsize=8)
    axes[1].grid(axis="y", alpha=0.25)
    fig.suptitle("Adaptive support reduces the bound radius; miss coverage still spends alpha_anchor")
    fig.savefig(out / "synthetic_null_power.png", dpi=180)
    plt.close(fig)

    summary = {
        "schema": "pion-adaptive-iut-iid-calibration-v1",
        "status": "SYNTHETIC_IID_CALIBRATION_ONLY",
        "settings": {
            "planned_blocks_per_replicate": N_BLOCKS,
            "replicates_per_scenario": N_REPLICATES,
            "seed": SEED,
            "m_star": M_STAR,
            "target_domain": list(DOMAIN),
            "score_scale_R": R,
            "gamma_ps_lower": 1.0,
            "alpha_score": ALPHA_SCORE,
            "alpha_anchor": ALPHA_ANCHOR,
            "alpha_total": ALPHA_TOTAL,
            "strict_threshold": THRESHOLD,
            "target_miss_probability_negative_control": MISS_PROBABILITY,
        },
        "score_design": {
            "positive_pair": {"reference": 3.0, "candidate": M_STAR, "score_at_m_star": 0.25},
            "negative_pair": {"reference": M_STAR, "candidate": 3.0, "score_at_m_star": -0.25},
            "probability_for_mean_mu": "p=2*mu+0.5",
            "iid_block_scores": True,
            "same_chain_dependency_simulated": False,
        },
        "scenarios": scenarios,
        "denominator_per_replication": {
            "planned_blocks": N_BLOCKS,
            "valid_blocks": N_BLOCKS,
            "failed_blocks": 0,
            "abstained_blocks": 0,
        },
        "physical_evidence_denominator": {
            "planned": 1,
            "valid": 0,
            "failed": 0,
            "abstained": 1,
            "reason": "IID synthetic score blocks only; no production chain, anchor, E-reference, or coverage receipt",
        },
        "certified": False,
        "physical_score": None,
        "pion_status": "NOT_READY/UNCERTIFIED",
        "sealed_inputs_opened": False,
    }
    (out / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    protocol = {
        **summary,
        "source_hashes": {name: _sha(path) for name, path in _SOURCES.items()},
        "artifact_names": ["README.md", "summary.json", "protocol.json", "calibration.csv", "synthetic_null_power.png"],
        "statistical_interpretation": [
            "For covered target intervals, a fixed true null comparator's pointwise test bounds joint release by alpha_score; target-set miss is added separately by the IUT union bound.",
            "The score-dependent target intervals in the full-coverage case always contain the fixed m_star and are selected from the score path; this tests the dependence allowance in the synthetic setup.",
            "The 0.9% miss scenario is an intentionally under-covering negative control, not a recipe; any release there is charged to alpha_anchor and does not invalidate the union bound when coverage miss is <= alpha_anchor.",
            "Monte Carlo Wilson intervals describe only the stated IID synthetic generators, not the physical Markov chain or any learned score procedure.",
            "The reducer's conditional theorem and these simulations do not validate gamma, schedule receipts, E-reference, anchor bias, or production source identity.",
        ],
    }
    (out / "protocol.json").write_text(
        json.dumps(protocol, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    readme = [
        "# Pion adaptive-support IUT synthetic calibration",
        "",
        "**Deterministic-seed IID simulation only.** Each replication has 10,000 planned independent bounded score blocks and three comparisons. At fixed `m*=1.55`, each block is `+0.25` with probability `p` and `−0.25` otherwise, so its mean is `mu=0.5*p−0.25`. Prediction pairs realizing these values lie in the fixed domain `[0.1,3.0]` with `R=2.9`. The Markov helper uses the IID planning bound `gamma_ps=1`, stationary initial law, `alpha_score=.04`, `alpha_anchor=.01`, and a strict `.05` release gate. Fixed-support and target-adaptive reducers are compared with the same block means and family-one IUT component logic.",
        "",
        "The null cases include one true null with two positive components, three true nulls, and a score-dependent target interval whose two possible intervals both contain the fixed `m*`. A separate negative control misses `m*` with designed probability `.009`; its on-coverage interval still depends on the first score. The two alternatives have means `.09` and `.12`. Wilson 95% intervals quantify Monte Carlo error for each displayed rate.",
        "",
        "![Synthetic false-release and power rates](synthetic_null_power.png)",
        "",
        "Text flow: `freeze two-point bounded score generator and fixed null m* -> sample IID planned blocks -> select a possibly score-dependent target interval -> compute fixed and adaptive endpoint IUT decisions -> report joint false release/power plus Wilson intervals -> separately count target-set coverage misses`. For covered random sets, the fixed true-null pointwise event controls joint release without requiring score/A* independence; missed-set probability is charged through `alpha_anchor`.",
        "",
        "The target-adaptive route improves power in the chosen near-alternative synthetic design by shrinking the concentration radius with `lambda(t)`. Its calibrated false-release and power rates are specific to this IID two-point distribution, alpha ledger, target construction, and sample size. This does not establish performance for correlated Markov score blocks, nonstationary starts, learned score maps, source/anchor/E-reference bias, or production data. A hash-shaped receipt is not authenticated by this simulation.",
        "",
        "The physical evidence denominator remains `planned/valid/failed/abstained = 1/0/0/1`; Pion remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed inputs closed. Before any adapter use, separately calibrate under verified chain dependence and frozen schedule receipts, then close the actual anchor, target-set, E-reference, and common-bias gates.",
        "",
        "Exact counts and Monte Carlo intervals are in `summary.json` and `calibration.csv`; input/source and artifact hashes are in `protocol.json` and `artifact_hashes.json`.",
    ]
    (out / "README.md").write_text("\n".join(readme) + "\n", encoding="utf-8")
    (out / "artifact_hashes.json").write_text(
        json.dumps({name: _sha(out / name) for name in protocol["artifact_names"]},
                   indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return summary


if __name__ == "__main__":
    print(json.dumps(build(), indent=2, sort_keys=True))
