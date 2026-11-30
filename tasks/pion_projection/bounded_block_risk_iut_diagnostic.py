"""Compare decision-only Pion IUT with the six-endpoint simultaneous route."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import platform
import sys
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from tasks.pion_projection.bounded_block_risk_endpoint_markov import (  # noqa: E402
    endpoint_uniform_markov_score_lcb,
)
from tasks.pion_projection.bounded_block_risk_iut import (  # noqa: E402
    iut_joint_markov_score_decision,
)
from tasks.pion_projection.bounded_block_risk_markov_varying import (  # noqa: E402
    time_varying_markov_radius_from_gap_bound,
)


TASK_DIR = Path(__file__).resolve().parent
DEFAULT_OUT = TASK_DIR / "bounded_block_risk_iut_20261130_v3"
SEED = 20261130
N_REPLICATES = 10_000
N_BLOCKS = 16_384
DOMAIN = (0.1, 3.0)
R_SCALE = 2.9
M_STAR = 1.55
TARGET_COVER = (1.545, 1.555)
TARGET_MISS = (1.8, 1.9)
ALPHA_SCORE = 0.04
ALPHA_ANCHOR = 0.01
ALPHA_TOTAL = 0.05
GAMMA_PS = 1.0
TV = 0.001
THRESHOLD = 0.05
PAIRS = ((3.0, M_STAR), (M_STAR, 3.0))
SOURCE_PATHS = (
    "tasks/pion_projection/bounded_block_risk_iut.py",
    "tasks/pion_projection/bounded_block_risk_endpoint_markov.py",
    "tasks/pion_projection/bounded_block_risk_markov_varying.py",
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _write_json(path: Path, value: Any) -> None:
    path.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")


def _wilson_interval(successes: int, total: int, z: float = 1.959963984540054) -> list[float]:
    if total <= 0:
        return [0.0, 1.0]
    p = successes / total
    denom = 1.0 + z * z / total
    center = (p + z * z / (2.0 * total)) / denom
    half = z * math.sqrt(p * (1.0 - p) / total + z * z / (4.0 * total * total)) / denom
    return [max(0.0, center - half), min(1.0, center + half)]


def _score_at(target: np.ndarray | float, high_count: np.ndarray | int) -> np.ndarray:
    high = ((target - PAIRS[0][0]) ** 2 - (target - PAIRS[0][1]) ** 2) / R_SCALE**2
    return (2.0 * np.asarray(high_count) / N_BLOCKS - 1.0) * high


def _simulate_scenario(name: str, p_high: tuple[float, float, float], rng: np.random.Generator):
    replicates = N_REPLICATES
    first_high = rng.random(replicates) < p_high[0]
    counts = np.empty((replicates, 3), dtype=np.int64)
    counts[:, 0] = first_high + rng.binomial(N_BLOCKS - 1, p_high[0], size=replicates)
    for j in (1, 2):
        counts[:, j] = rng.binomial(N_BLOCKS, p_high[j], size=replicates)

    # The anchor miss rate depends on the first score-chain state but has the
    # declared marginal alpha_anchor in each scenario.
    miss_if_high = 0.005
    miss_if_low = (ALPHA_ANCHOR - p_high[0] * miss_if_high) / (1.0 - p_high[0])
    if not 0.0 <= miss_if_low <= 1.0:
        raise ValueError("conditional anchor miss rates are not probabilities")
    anchor_miss = rng.random(replicates) < np.where(
        first_high, miss_if_high, miss_if_low,
    )
    target_lowers = np.where(anchor_miss, TARGET_MISS[0], TARGET_COVER[0])
    target_uppers = np.where(anchor_miss, TARGET_MISS[1], TARGET_COVER[1])

    # Under iid scores, gamma_ps=1. The fixed-support Markov radii are
    # deterministic and independent of m, so the exact endpoint oracle is
    # sample_mean(m) - radius - finite-plan TV shift.
    r_iut = time_varying_markov_radius_from_gap_bound(
        blocks=N_BLOCKS,
        gamma_ps_lower=GAMMA_PS,
        family=1,
        alpha_stationary=ALPHA_SCORE - TV,
    )["radius"]
    r_family = time_varying_markov_radius_from_gap_bound(
        blocks=N_BLOCKS,
        gamma_ps_lower=GAMMA_PS,
        family=6,
        alpha_stationary=ALPHA_SCORE - 6.0 * TV,
    )["radius"]

    iut_pass = np.ones(replicates, dtype=bool)
    family_pass = np.ones(replicates, dtype=bool)
    for j in range(3):
        lcb_iut = np.minimum(
            _score_at(target_lowers, counts[:, j]),
            _score_at(target_uppers, counts[:, j]),
        ) - r_iut - 2.0 * TV
        lcb_family = np.minimum(
            _score_at(target_lowers, counts[:, j]),
            _score_at(target_uppers, counts[:, j]),
        ) - r_family - 2.0 * TV
        iut_pass &= lcb_iut > THRESHOLD
        family_pass &= lcb_family > THRESHOLD

    rows = []
    for index in range(replicates):
        rows.append({
            "scenario": name,
            "replicate": index,
            "anchor_covered": int(not anchor_miss[index]),
            "target_lower": float(target_lowers[index]),
            "target_upper": float(target_uppers[index]),
            "score0_high_count": int(counts[index, 0]),
            "score1_high_count": int(counts[index, 1]),
            "score2_high_count": int(counts[index, 2]),
            "iut_joint_release": int(iut_pass[index]),
            "familywise_joint_release": int(family_pass[index]),
        })
    return rows


def _production_route_checks(seed: int) -> dict[str, Any]:
    rng = np.random.default_rng(seed)
    high = rng.binomial(1, 0.72, size=(N_BLOCKS, 3)).astype(bool)
    reference = np.where(high, PAIRS[0][0], PAIRS[1][0])
    candidate = np.where(high, PAIRS[0][1], PAIRS[1][1])
    valid = np.ones(N_BLOCKS, dtype=bool)
    route = dict(
        valid_blocks=valid,
        target_interval=list(TARGET_COVER),
        prediction_domain=list(DOMAIN),
        target_domain_policy="coverage_interval_subset_of_domain",
        score_scale_R=R_SCALE,
        gamma_ps_lower=GAMMA_PS,
        alpha_score=ALPHA_SCORE,
        alpha_anchor=ALPHA_ANCHOR,
        alpha_total=ALPHA_TOTAL,
        initial_law_mode="post_burn_in_tv",
        burn_in_blocks=8,
        initial_law_tv_bound=TV,
        anchor_score_shift_bound=0.0,
        gamma_ps_lower_receipt_sha256=hashlib.sha256(b"gamma").hexdigest(),
        dependence_evidence_receipt_sha256=hashlib.sha256(b"dependence").hexdigest(),
        block_chain_receipt_sha256=hashlib.sha256(b"blocks").hexdigest(),
        initial_law_receipt_sha256=hashlib.sha256(b"initial-law").hexdigest(),
        anchor_shift_receipt_sha256=hashlib.sha256(b"anchor-shift").hexdigest(),
        score_schedule_receipt_sha256=hashlib.sha256(b"schedule").hexdigest(),
        target_set_coverage_receipt_sha256=hashlib.sha256(b"target").hexdigest(),
        prediction_domain_receipt_sha256=hashlib.sha256(b"domain").hexdigest(),
    )
    iut = iut_joint_markov_score_decision(reference, candidate, **route)
    family = endpoint_uniform_markov_score_lcb(
        reference, candidate,
        valid_blocks=valid,
        target_interval=list(TARGET_COVER),
        prediction_domain=list(DOMAIN),
        target_domain_policy="coverage_interval_subset_of_domain",
        score_scale_R=R_SCALE,
        gamma_ps_lower=GAMMA_PS,
        alpha_score=ALPHA_SCORE,
        alpha_anchor=ALPHA_ANCHOR,
        alpha_total=ALPHA_TOTAL,
        initial_law_mode="post_burn_in_tv",
        burn_in_blocks=8,
        initial_law_tv_bound=TV,
        anchor_score_shift_bound=0.0,
        gamma_ps_lower_receipt_sha256=route["gamma_ps_lower_receipt_sha256"],
        dependence_evidence_receipt_sha256=route["dependence_evidence_receipt_sha256"],
        block_chain_receipt_sha256=route["block_chain_receipt_sha256"],
        initial_law_receipt_sha256=route["initial_law_receipt_sha256"],
        anchor_shift_receipt_sha256=route["anchor_shift_receipt_sha256"],
        score_schedule_receipt_sha256=route["score_schedule_receipt_sha256"],
        target_set_coverage_receipt_sha256=route["target_set_coverage_receipt_sha256"],
        prediction_domain_receipt_sha256=route["prediction_domain_receipt_sha256"],
    )
    oracle_iut_radius = time_varying_markov_radius_from_gap_bound(
        blocks=N_BLOCKS,
        gamma_ps_lower=GAMMA_PS,
        family=1,
        alpha_stationary=ALPHA_SCORE - TV,
    )["radius"]
    oracle_family_radius = time_varying_markov_radius_from_gap_bound(
        blocks=N_BLOCKS,
        gamma_ps_lower=GAMMA_PS,
        family=6,
        alpha_stationary=ALPHA_SCORE - 6.0 * TV,
    )["radius"]
    direct_iut = []
    direct_family = []
    for j in range(3):
        means = []
        for target in TARGET_COVER:
            raw = ((target - reference[:, j]) ** 2
                   - (target - candidate[:, j]) ** 2) / R_SCALE**2
            means.append(float(raw.mean()))
        direct_iut.append(min(means) - oracle_iut_radius - 2.0 * TV > THRESHOLD)
        direct_family.append(min(means) - oracle_family_radius - 2.0 * TV > THRESHOLD)
    return {
        "iut_status_matches_direct_oracle": (
            (iut["status"] == "CONDITIONAL_IUT_JOINT_PASS") == all(direct_iut)
        ),
        "family_status_matches_direct_oracle": (
            all(row["threshold_exceeded"] for row in family["comparisons"])
            == all(direct_family)
        ),
        "iut_release": iut["status"] == "CONDITIONAL_IUT_JOINT_PASS",
        "familywise_release": all(row["threshold_exceeded"] for row in family["comparisons"]),
        "iut_radius": oracle_iut_radius,
        "familywise_radius": oracle_family_radius,
        "iut_component_family_size": iut["score_family_size_per_pointwise_test"],
        "familywise_endpoint_family_size": family["simultaneous_endpoint_family_size"],
    }


def _plot(summary: dict[str, Any], out: Path) -> None:
    scenarios = summary["scenarios"]
    methods = ("iut_joint_release", "familywise_joint_release")
    method_labels = ("Decision-only IUT", "6-endpoint simultaneous bound")
    colors = ("#1d4ed8", "#64748b")
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6), sharey=True)
    panels = (
        ("boundary_null", "Type-I screen: one true component null"),
        ("joint_alternative", "Joint release when all three pass"),
    )
    for axis, (scenario_name, title) in zip(axes, panels):
        x = np.arange(2)
        rates = [scenarios[scenario_name][method]["rate"] for method in methods]
        intervals = [scenarios[scenario_name][method]["wilson_95"] for method in methods]
        lows = [rate - ci[0] for rate, ci in zip(rates, intervals)]
        highs = [ci[1] - rate for rate, ci in zip(rates, intervals)]
        bars = axis.bar(x, rates, width=0.58, color=colors)
        axis.errorbar(x, rates, yerr=[lows, highs], fmt="none", ecolor="#111827", capsize=3)
        for bar, rate, method in zip(bars, rates, methods):
            total = scenarios[scenario_name]["planned_replicates"]
            success = scenarios[scenario_name][method]["releases"]
            axis.annotate(f"{success}/{total}",
                          (bar.get_x() + bar.get_width()/2, rate),
                          xytext=(0, 5), textcoords="offset points",
                          ha="center", fontsize=8)
        axis.set_xticks(x, method_labels, rotation=8)
        axis.set_ylim(0.0, 1.04)
        axis.set_title(title)
        axis.grid(axis="y", alpha=0.25)
    axes[0].set_ylabel("Release fraction (95% Wilson interval)")
    fig.suptitle(
        "Synthetic IID score chain; dependent 99% target set; N=16,384, "
        "planned replicates=10,000 per scenario",
        fontsize=11,
    )
    fig.tight_layout()
    fig.savefig(out, dpi=170)
    plt.close(fig)


def build(output: Path = DEFAULT_OUT) -> dict[str, Any]:
    output.mkdir(parents=True, exist_ok=False)
    rng = np.random.default_rng(SEED)
    rows = []
    scenario_specs = {
        "boundary_null": (0.60, 0.90, 0.95),
        "joint_alternative": (0.72, 0.90, 0.95),
    }
    scenarios: dict[str, Any] = {}
    for name, p_high in scenario_specs.items():
        scenario_rows = _simulate_scenario(name, p_high, rng)
        rows.extend(scenario_rows)
        iut_releases = sum(row["iut_joint_release"] for row in scenario_rows)
        family_releases = sum(row["familywise_joint_release"] for row in scenario_rows)
        anchor_covered = sum(row["anchor_covered"] for row in scenario_rows)
        scenarios[name] = {
            "true_pointwise_score_means_at_m_star": [
                (2.0 * p - 1.0) * 0.25 for p in p_high
            ],
            "anchor_coverage": anchor_covered / N_REPLICATES,
            "anchor_covered_replicates": anchor_covered,
            "planned_replicates": N_REPLICATES,
            "iut_joint_release": {
                "releases": iut_releases,
                "rate": iut_releases / N_REPLICATES,
                "wilson_95": _wilson_interval(iut_releases, N_REPLICATES),
            },
            "familywise_joint_release": {
                "releases": family_releases,
                "rate": family_releases / N_REPLICATES,
                "wilson_95": _wilson_interval(family_releases, N_REPLICATES),
            },
        }
    # A single raw sample verifies that the public readers match the vectorized
    # endpoint oracle used in the Monte Carlo panel.
    route_checks = _production_route_checks(SEED + 1)
    if not (route_checks["iut_status_matches_direct_oracle"]
            and route_checks["family_status_matches_direct_oracle"]):
        raise AssertionError(f"production reader/oracle mismatch: {route_checks}")

    summary = {
        "schema": "pion-bounded-block-risk-iut-diagnostic-v1",
        "status": "SYNTHETIC_METHOD_DIAGNOSTIC_ONLY",
        "data_access": "synthetic iid Bernoulli score states only",
        "certified": False,
        "physical_score": None,
        "seed": SEED,
        "planned_replicates_per_scenario": N_REPLICATES,
        "planned_blocks_per_replicate": N_BLOCKS,
        "score_chain": "iid, exact gamma_ps=1",
        "true_m_star": M_STAR,
        "prediction_domain": list(DOMAIN),
        "score_scale_R": R_SCALE,
        "threshold": THRESHOLD,
        "alpha": {"score": ALPHA_SCORE, "anchor": ALPHA_ANCHOR, "total": ALPHA_TOTAL},
        "initial_tv": TV,
        "target_set": {
            "coverage_interval": list(TARGET_COVER),
            "miss_interval": list(TARGET_MISS),
            "conditional_miss_probability_when_first_score_high": 0.005,
            "marginal_miss_probability": ALPHA_ANCHOR,
            "depends_on_first_score_state": True,
        },
        "decision_semantics": {
            "iut": "joint pass/abstain; family size one at each fixed comparator/target point; no domain-wide confidence band",
            "familywise": "six endpoint bounds simultaneous over the fixed prediction domain",
            "iut_theory_bound": "alpha_score + alpha_anchor = 0.05 for a false joint release under a composite null",
        },
        "radii": {
            "iut_family_1": route_checks["iut_radius"],
            "six_endpoint_family_6": route_checks["familywise_radius"],
        },
        "production_route_checks": route_checks,
        "scenarios": scenarios,
        "denominators": {
            "planned_scenario_replicates": 2 * N_REPLICATES,
            "valid_replicates": 2 * N_REPLICATES,
            "failed_replicates": 0,
            "abstained_replicates": 0,
            "physical_measurements": 0,
        },
        "runtime": {"python": platform.python_version(), "numpy": np.__version__},
    }

    csv_path = output / "replicate_results.csv"
    with csv_path.open("w", newline="") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=list(rows[0]), lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)
    _write_json(output / "summary.json", summary)

    source_hashes = {
        path: _sha256(ROOT / path)
        for path in SOURCE_PATHS
    }
    source_hashes["tasks/pion_projection/bounded_block_risk_iut_diagnostic.py"] = _sha256(Path(__file__))
    protocol = {
        **summary,
        "source_hashes": source_hashes,
        "interpretation": [
            "A boundary-null false release is the Type-I stress case; it is one synthetic DGP, not a general coverage proof.",
            "The target-set miss probability is exactly 0.01 by construction and is dependent on the first score state.",
            "The familywise route retains its stronger whole-domain confidence-band semantics; its larger radius is not a defect when such bands are needed.",
            "The IUT releases only the predeclared joint decision and cannot report per-comparison simultaneous domain coverage.",
        ],
    }
    _write_json(output / "protocol.json", protocol)
    _plot(summary, output / "coverage_and_power.png")
    report = [
        "# Pion bounded-score decision-only IUT diagnostic",
        "",
        "**Synthetic method evidence only. No gauge configurations, propagators, sealed inputs, GPU, or QUDA were read. `physical_score=null`; this does not certify an anchor or score chain.**",
        "",
        "## Result",
        "",
        f"The screen used `{N_REPLICATES:,}` planned replicates in each scenario, `{N_BLOCKS:,}` IID score blocks per replicate, and a target set whose miss event depends on the first score state. The exact marginal anchor coverage is 0.99 by construction. Exact per-replicate outcomes and hashes are retained in `replicate_results.csv`, `summary.json`, and `protocol.json`.",
        "",
        "|Scenario|True score means at fixed m*|Anchor coverage|IUT releases|Six-endpoint releases|",
        "|---|---:|---:|---:|---:|",
    ]
    for name, values in scenarios.items():
        report.append(
            f"|{name}|{values['true_pointwise_score_means_at_m_star']}|"
            f"{values['anchor_covered_replicates']}/{N_REPLICATES}|"
            f"{values['iut_joint_release']['releases']}/{N_REPLICATES} "
            f"({values['iut_joint_release']['rate']:.4f}; Wilson95 "
            f"{values['iut_joint_release']['wilson_95']})|"
            f"{values['familywise_joint_release']['releases']}/{N_REPLICATES} "
            f"({values['familywise_joint_release']['rate']:.4f}; Wilson95 "
            f"{values['familywise_joint_release']['wilson_95']})|"
        )
    report.extend([
        "",
        "## Interpretation",
        "",
        "The boundary-null panel has comparator 0 exactly at the 0.05 threshold; the other comparisons are safely above it. The joint alternative moves comparator 0 to 0.11 while retaining the other two means. The random target interval is narrowly centered on `m*=1.55` when covered and shifts to `[1.8,1.9]` on a miss. Its conditional miss rates depend on the first comparator's first score state but average to exactly 1%.",
        "",
        "For the IUT, the fixed truth `m*` is a parameter. Under a composite null, at least one predeclared comparator `j0` has score at `m*` no greater than 0.05. On the event that the anchor interval covers `m*`, joint release implies that the fixed `(j0,m*)` pointwise test rejected. This bounds false joint release by `alpha_score`; anchor noncoverage adds `alpha_anchor`. The target-set selection may depend on the score path. The IUT does not make the individual lower bounds simultaneous over all `m` and must not be reported as a confidence band.",
        "",
        "The six-endpoint method preserves its stronger whole-domain simultaneous-LCB meaning and pays the family-size cost. The two outputs answer different questions. The plot reports both release fractions with 95% Wilson intervals and complete planned denominators.",
        "",
        "## Text flow",
        "",
        "`fixed comparison maps + one scored path -> random marginally covering A* -> two pointwise LCBs per comparator (family=1) -> affine minimum on A* -> all three exceed .05? -> joint pass/abstain`",
        "",
        "`same path -> six endpoint simultaneous family -> whole-domain LCB curves -> target-set minimum -> three comparisons pass? -> stronger band-based decision`",
        "",
        "Both routes remain conditional on real updater/gap/TV, anchor coverage, prediction support, candidate-blind reference, source authority, and independent review. The production denominator remains zero.",
        "",
    ])
    (output / "README.md").write_text("\n".join(report))
    payloads = ["README.md", "protocol.json", "summary.json", "replicate_results.csv", "coverage_and_power.png"]
    _write_json(output / "artifact_hashes.json", {
        name: _sha256(output / name) for name in payloads
    })
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    print(json.dumps(build(args.output), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
