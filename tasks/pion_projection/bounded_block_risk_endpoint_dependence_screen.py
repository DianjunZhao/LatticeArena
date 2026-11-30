"""Synthetic dependence screen for endpoint-uniform Pion risk bounds.

The target interval has an exactly specified marginal coverage probability,
but its coverage event depends on the first score-chain state. The screen
checks the production endpoint helper against a vectorized IID-chain oracle;
it is not a physical anchor or calibration receipt.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import platform
import shutil
import sys
import time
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
from tasks.pion_projection.bounded_block_risk_markov_coverage_screen import (  # noqa: E402
    _wilson,
)
from tasks.pion_projection.bounded_block_risk_markov_varying import (  # noqa: E402
    time_varying_markov_radius_from_gap_bound,
)


TASK_DIR = Path(__file__).resolve().parent
DEFAULT_OUT = TASK_DIR / "bounded_block_risk_endpoint_dependence_20261130_v1"
SEED = 20261130
N_REPLICATES = 10_000
N_BLOCKS = 16_384
DOMAIN = (0.1, 3.0)
SCALE_R = 2.9
CENTERS = np.asarray([0.5, 1.0, 1.55], dtype=float)
TARGET_AT_NULL = DOMAIN[0]
TARGET_COVER_INTERVAL = (0.1, 0.11)
TARGET_MISS_INTERVAL = (1.8, 1.9)
ALPHA_SCORE = 0.04
ALPHA_ANCHOR = 0.01
ALPHA_TOTAL = 0.05
GAMMA_PS = 1.0
THRESHOLD = 0.05
HIGH_STATE_MISS_PROBABILITY = 0.02
SOURCES = (
    "tasks/pion_projection/bounded_block_risk_endpoint_dependence_screen.py",
    "tasks/pion_projection/bounded_block_risk_endpoint_markov.py",
    "tasks/pion_projection/bounded_block_risk_markov_varying.py",
    "tasks/pion_projection/bounded_block_risk_setwise.py",
    "core/numerics.py",
)


def _json_write(path: Path, value: Any) -> None:
    path.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")


def _hash(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _conditional_miss_probability(*, first_score_high: bool) -> float:
    """Choose conditional rates with exactly 1% marginal target-set failure."""
    if first_score_high:
        return HIGH_STATE_MISS_PROBABILITY
    return (ALPHA_ANCHOR - 0.30 * HIGH_STATE_MISS_PROBABILITY) / 0.70


def _parameters() -> dict[str, np.ndarray]:
    lower_distance2 = ((CENTERS - DOMAIN[0]) / SCALE_R) ** 2
    upper_distance2 = ((DOMAIN[1] - CENTERS) / SCALE_R) ** 2
    high_state_probability = lower_distance2 + THRESHOLD
    if not (np.all(np.diff(high_state_probability) > 0.0)
            and np.all(high_state_probability < 1.0)):
        raise AssertionError("DGP probabilities must be ordered inside (0,1)")
    true_lower = high_state_probability - lower_distance2
    true_upper = 1.0 - upper_distance2 - high_state_probability
    return {
        "lower_distance2": lower_distance2,
        "upper_distance2": upper_distance2,
        "high_state_probability": high_state_probability,
        "true_lower": true_lower,
        "true_upper": true_upper,
    }


def _dependent_intervals(first_u: float, anchor_u: float,
                         parameters: dict[str, np.ndarray]) -> tuple[bool, tuple[float, float], bool]:
    high = first_u < float(parameters["high_state_probability"][-1])
    miss = anchor_u < _conditional_miss_probability(first_score_high=high)
    return miss, TARGET_MISS_INTERVAL if miss else TARGET_COVER_INTERVAL, high


def _interpolate(lower_lcb: np.ndarray, upper_lcb: np.ndarray,
                 target: float) -> np.ndarray:
    lam = (target - DOMAIN[0]) / (DOMAIN[1] - DOMAIN[0])
    return lower_lcb + lam * (upper_lcb - lower_lcb)


def _risk_minimum(lower_lcb: np.ndarray, upper_lcb: np.ndarray,
                  interval: tuple[float, float]) -> np.ndarray:
    values = np.vstack([
        _interpolate(lower_lcb, upper_lcb, interval[0]),
        _interpolate(lower_lcb, upper_lcb, interval[1]),
    ])
    return values.min(axis=0)


def _run(replicates: int, blocks: int, seed: int) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    if type(replicates) is not int or replicates < 1:
        raise ValueError("replicates must be a positive integer")
    if type(blocks) is not int or blocks < 2:
        raise ValueError("blocks must be an integer >= 2")

    parameters = _parameters()
    q = parameters["high_state_probability"]
    category_probabilities = np.asarray(
        [q[0], q[1] - q[0], q[2] - q[1], 1.0 - q[2]], dtype=float,
    )
    if np.any(category_probabilities < 0.0) or not math.isclose(
            float(category_probabilities.sum()), 1.0, abs_tol=2e-15):
        raise AssertionError("categorical score-state probabilities are invalid")

    radius = time_varying_markov_radius_from_gap_bound(
        blocks=blocks,
        gamma_ps_lower=GAMMA_PS,
        family=2 * len(CENTERS),
        alpha_stationary=ALPHA_SCORE,
    )["radius"]
    rng = np.random.default_rng(seed)
    rows: list[dict[str, Any]] = []
    endpoint_lcb_lower = np.empty((replicates, len(CENTERS)), dtype=float)
    endpoint_lcb_upper = np.empty_like(endpoint_lcb_lower)
    for index in range(replicates):
        first_u = float(rng.random())
        tail_counts = rng.multinomial(blocks - 1, category_probabilities)
        high_counts = np.cumsum(tail_counts)[:3].astype(np.int64)
        high_counts += (first_u < q).astype(np.int64)
        fractions = high_counts / blocks

        sample_lower = fractions - parameters["lower_distance2"]
        sample_upper = 1.0 - parameters["upper_distance2"] - fractions
        lcb_lower = sample_lower - radius
        lcb_upper = sample_upper - radius
        endpoint_lcb_lower[index] = lcb_lower
        endpoint_lcb_upper[index] = lcb_upper

        score_covered = bool(
            np.all(lcb_lower <= parameters["true_lower"] + 2e-14)
            and np.all(lcb_upper <= parameters["true_upper"] + 2e-14)
        )
        anchor_u_dependent = float(rng.random())
        dep_miss, dep_interval, first_high = _dependent_intervals(
            first_u, anchor_u_dependent, parameters,
        )
        ind_miss = bool(float(rng.random()) < ALPHA_ANCHOR)
        ind_interval = TARGET_MISS_INTERVAL if ind_miss else TARGET_COVER_INTERVAL

        dep_lcb = _risk_minimum(lcb_lower, lcb_upper, dep_interval)
        ind_lcb = _risk_minimum(lcb_lower, lcb_upper, ind_interval)
        dep_release = bool(np.all(dep_lcb > THRESHOLD))
        ind_release = bool(np.all(ind_lcb > THRESHOLD))
        dep_target_covered = not dep_miss
        ind_target_covered = not ind_miss
        row: dict[str, Any] = {
            "replicate": index,
            "planned_score_blocks": blocks,
            "valid_score_blocks": blocks,
            "failed_score_blocks": 0,
            "first_score_state_high": first_high,
            "dependent_target_interval_lower": dep_interval[0],
            "dependent_target_interval_upper": dep_interval[1],
            "dependent_target_covered": dep_target_covered,
            "dependent_target_missed": dep_miss,
            "dependent_score_family_covered": score_covered,
            "dependent_joint_covered": score_covered and dep_target_covered,
            "dependent_release": dep_release,
            "independent_target_interval_lower": ind_interval[0],
            "independent_target_interval_upper": ind_interval[1],
            "independent_target_covered": ind_target_covered,
            "independent_target_missed": ind_miss,
            "independent_score_family_covered": score_covered,
            "independent_joint_covered": score_covered and ind_target_covered,
            "independent_release": ind_release,
            "radius": radius,
        }
        for comparison, value in enumerate(dep_lcb):
            row[f"dependent_uniform_lcb_{comparison}"] = float(value)
        for comparison, value in enumerate(ind_lcb):
            row[f"independent_uniform_lcb_{comparison}"] = float(value)
        for comparison, value in enumerate(high_counts):
            row[f"high_state_count_{comparison}"] = int(value)
        rows.append(row)

    def stats(mask: np.ndarray) -> dict[str, Any]:
        successes = int(mask.sum())
        low, high = _wilson(successes, replicates)
        return {
            "successes": successes,
            "trials": replicates,
            "estimate": successes / replicates,
            "wilson_95": [low, high],
        }

    dependent_miss = np.asarray([row["dependent_target_missed"] for row in rows])
    first_high = np.asarray([row["first_score_state_high"] for row in rows])
    score_covered = np.asarray([row["dependent_score_family_covered"] for row in rows])
    dep_covered = np.asarray([row["dependent_target_covered"] for row in rows])
    ind_covered = np.asarray([row["independent_target_covered"] for row in rows])
    dep_joint = np.asarray([row["dependent_joint_covered"] for row in rows])
    ind_joint = np.asarray([row["independent_joint_covered"] for row in rows])
    dep_release = np.asarray([row["dependent_release"] for row in rows])
    ind_release = np.asarray([row["independent_release"] for row in rows])
    high_rate = float(first_high.mean())
    miss_high = float(dependent_miss[first_high].mean())
    miss_low = float(dependent_miss[~first_high].mean())
    target_miss_marginal = (
        0.30 * HIGH_STATE_MISS_PROBABILITY
        + 0.70 * _conditional_miss_probability(first_score_high=False)
    )
    dependence_correlation = None
    if (np.std(dependent_miss.astype(float)) > 0.0
            and np.std(first_high.astype(float)) > 0.0):
        dependence_correlation = float(np.corrcoef(
            dependent_miss.astype(float), first_high.astype(float),
        )[0, 1])
    summary = {
        "schema": "pion-endpoint-dependent-target-set-screen-v1",
        "status": "SYNTHETIC_DEPENDENCE_SCREEN_ONLY",
        "seed": seed,
        "replicates": replicates,
        "blocks_per_chain": blocks,
        "comparison_count": len(CENTERS),
        "endpoint_family_size": 2 * len(CENTERS),
        "gamma_ps_exact": 1.0,
        "score_chain": "IID Uniform(0,1) blocks, hence exact stationary gamma_ps=1",
        "target": TARGET_AT_NULL,
        "threshold": THRESHOLD,
        "prediction_domain": list(DOMAIN),
        "score_scale_R": SCALE_R,
        "alpha_score": ALPHA_SCORE,
        "alpha_anchor": ALPHA_ANCHOR,
        "alpha_total": ALPHA_TOTAL,
        "union_bound_joint_coverage_lower": 1.0 - ALPHA_SCORE - ALPHA_ANCHOR,
        "true_endpoint_means": {
            "lower": parameters["true_lower"].tolist(),
            "upper": parameters["true_upper"].tolist(),
        },
        "comparator_centers": CENTERS.tolist(),
        "high_state_probabilities": q.tolist(),
        "radius": radius,
        "target_interval_policy": {
            "covered_interval": list(TARGET_COVER_INTERVAL),
            "missed_interval": list(TARGET_MISS_INTERVAL),
            "dependent_miss_probability_if_first_score_high": HIGH_STATE_MISS_PROBABILITY,
            "dependent_miss_probability_if_first_score_low": _conditional_miss_probability(
                first_score_high=False,
            ),
            "dependent_marginal_miss_probability_exact": target_miss_marginal,
            "independent_miss_probability": ALPHA_ANCHOR,
            "coverage_is_analytic_generator_property_not_anchor_estimator_evidence": True,
        },
        "coverage": {
            "score_family": stats(score_covered),
            "dependent_target_set": stats(dep_covered),
            "dependent_joint": stats(dep_joint),
            "independent_target_set": stats(ind_covered),
            "independent_joint": stats(ind_joint),
            "dependent_false_release_at_true_boundary": stats(dep_release),
            "independent_false_release_at_true_boundary": stats(ind_release),
        },
        "dependence_diagnostic": {
            "first_score_high_probability_exact": 0.30,
            "first_score_high_empirical": high_rate,
            "target_miss_given_first_score_high_empirical": miss_high,
            "target_miss_given_first_score_low_empirical": miss_low,
            "target_miss_given_first_score_high_exact": HIGH_STATE_MISS_PROBABILITY,
            "target_miss_given_first_score_low_exact": _conditional_miss_probability(
                first_score_high=False,
            ),
            "dependent_target_miss_correlation_with_first_score_state": dependence_correlation,
        },
        "denominators": {
            "planned_replicates": replicates,
            "valid_replicates": replicates,
            "failed_replicates": 0,
            "abstained_replicates": 0,
            "planned_chain_states": replicates * blocks,
            "valid_chain_states": replicates * blocks,
            "failed_chain_states": 0,
            "abstained_chain_states": 0,
            "planned_comparison_scores": replicates * blocks * len(CENTERS),
            "valid_comparison_scores": replicates * blocks * len(CENTERS),
            "failed_comparison_scores": 0,
            "abstained_comparison_scores": 0,
            "physical_score_blocks": {
                "planned": 0, "valid": 0, "failed": 0, "abstained": 0,
            },
        },
        "production_helper_parity": None,
        "data_access": "synthetic categorical counts only; no physical or sealed inputs",
        "gpu_quda": False,
        "sealed_inputs_accessed": False,
        "certified": False,
        "confidence_coverage": None,
        "physical_score": None,
    }
    summary["plot_endpoint_lower_median"] = np.median(endpoint_lcb_lower, axis=0).tolist()
    summary["plot_endpoint_upper_median"] = np.median(endpoint_lcb_upper, axis=0).tolist()
    summary["score_event_misses"] = int((~score_covered).sum())
    return rows, summary


def _receipt_hash(label: str) -> str:
    return hashlib.sha256(f"synthetic-screen:{label}".encode()).hexdigest()


def _production_parity(*, blocks: int, seed: int) -> dict[str, Any]:
    parameters = _parameters()
    q = parameters["high_state_probability"]
    radius = time_varying_markov_radius_from_gap_bound(
        blocks=blocks,
        gamma_ps_lower=GAMMA_PS,
        family=2 * len(CENTERS),
        alpha_stationary=ALPHA_SCORE,
    )["radius"]
    rng = np.random.default_rng(seed)
    valid = np.ones(blocks, dtype=bool)
    max_bound_difference = 0.0
    checked = 0
    for _ in range(3):
        uniforms = rng.random(blocks)
        reference = np.where(uniforms[:, None] < q[None, :], DOMAIN[1], DOMAIN[0])
        candidate = np.broadcast_to(CENTERS, reference.shape).copy()
        anchor_u = float(rng.random())
        _, interval, _ = _dependent_intervals(float(uniforms[0]), anchor_u, parameters)
        result = endpoint_uniform_markov_score_lcb(
            reference,
            candidate,
            valid_blocks=valid,
            target_interval=interval,
            prediction_domain=DOMAIN,
            target_domain_policy="coverage_interval_subset_of_domain",
            score_scale_R=SCALE_R,
            gamma_ps_lower=GAMMA_PS,
            alpha_score=ALPHA_SCORE,
            alpha_anchor=ALPHA_ANCHOR,
            alpha_total=ALPHA_TOTAL,
            initial_law_mode="stationary",
            burn_in_blocks=0,
            initial_law_tv_bound=0.0,
            anchor_score_shift_bound=0.0,
            gamma_ps_lower_receipt_sha256=_receipt_hash("gamma"),
            dependence_evidence_receipt_sha256=_receipt_hash("dependence"),
            block_chain_receipt_sha256=_receipt_hash("chain"),
            initial_law_receipt_sha256=_receipt_hash("initial"),
            anchor_shift_receipt_sha256=_receipt_hash("anchor"),
            score_schedule_receipt_sha256=_receipt_hash("schedule"),
            target_set_coverage_receipt_sha256=_receipt_hash("target"),
            prediction_domain_receipt_sha256=_receipt_hash("domain"),
            threshold=THRESHOLD,
        )
        exact_high_counts = (uniforms[:, None] < q[None, :]).sum(axis=0)
        fractions = exact_high_counts / blocks
        expected_lower = fractions - parameters["lower_distance2"]
        expected_upper = 1.0 - parameters["upper_distance2"] - fractions
        expected_lcb_lower = expected_lower - radius
        expected_lcb_upper = expected_upper - radius
        for j, row in enumerate(result["comparisons"]):
            actual = row["endpoint_bounds"]
            for side, expected_mean, endpoint_index in (
                    ("lower", expected_lower[j], 0),
                    ("upper", expected_upper[j], 1)):
                max_bound_difference = max(
                    max_bound_difference,
                    abs(float(actual[endpoint_index]["sample_mean"])
                        - float(expected_mean)),
                )
                max_bound_difference = max(
                    max_bound_difference,
                    abs(float(actual[endpoint_index]["normalized_lower_bound"])
                        - float(expected_mean - actual[endpoint_index]["concentration_radius"])),
                )
            vectorized_interval_min = float(_risk_minimum(
                expected_lcb_lower, expected_lcb_upper, interval,
            )[j])
            max_bound_difference = max(
                max_bound_difference,
                abs(float(row["uniform_target_set_lower_bound"])
                    - vectorized_interval_min),
            )
        if result["status"] != "CONDITIONAL_ENDPOINT_UNIFORM_BOUND_ONLY":
            raise AssertionError("production endpoint helper did not return conditional bounds")
        if result["target_set_score_independence_required"] is not False:
            raise AssertionError("production helper unexpectedly requires target-set independence")
        if result["physical_score"] is not None or result["certified"] is not False:
            raise AssertionError("production helper must retain its non-certified status")
        checked += 1
    return {
        "replicates_checked": checked,
        "planned_blocks_per_check": blocks,
        "maximum_sample_mean_or_lcb_difference": max_bound_difference,
        "tolerance": 2e-14,
        "passed": max_bound_difference <= 2e-14,
    }


def _plot(summary: dict[str, Any], output: Path) -> None:
    fig, (ax_cov, ax_risk) = plt.subplots(1, 2, figsize=(13.2, 5.0))
    coverage = summary["coverage"]
    names = ["Score family", "Dependent A", "Joint, dependent", "Joint, independent"]
    values = [
        coverage["score_family"], coverage["dependent_target_set"],
        coverage["dependent_joint"], coverage["independent_joint"],
    ]
    x = np.arange(len(names))
    estimate = np.asarray([entry["estimate"] for entry in values])
    low = np.asarray([entry["wilson_95"][0] for entry in values])
    high = np.asarray([entry["wilson_95"][1] for entry in values])
    ax_cov.errorbar(x, estimate, yerr=np.vstack([estimate - low, high - estimate]),
                    fmt="o", capsize=4, color="#285f8f")
    ax_cov.axhline(1.0 - ALPHA_TOTAL, color="#b0443b", linestyle="--",
                   label="Union-bound lower limit 95%")
    ax_cov.set_xticks(x, names, rotation=18, ha="right")
    ax_cov.set_ylim(0.93, 1.002)
    ax_cov.set_ylabel("Empirical coverage (Wilson 95% MC interval)")
    ax_cov.set_title("Coverage with a data-dependent target set")
    ax_cov.grid(axis="y", alpha=0.25)
    ax_cov.legend(loc="lower left", frameon=False)

    m = np.linspace(*DOMAIN, 301)
    colors = ["#286090", "#2b8a68", "#a65a31"]
    med_lo = np.asarray(summary["plot_endpoint_lower_median"])
    med_hi = np.asarray(summary["plot_endpoint_upper_median"])
    params = _parameters()
    for j, color in enumerate(colors):
        theta = params["true_lower"][j] + (m - DOMAIN[0]) / SCALE_R * (
            params["true_upper"][j] - params["true_lower"][j]
        )
        lcb = med_lo[j] + (m - DOMAIN[0]) / SCALE_R * (med_hi[j] - med_lo[j])
        ax_risk.plot(m, theta, color=color, linewidth=1.8,
                     label=f"True mean, comparison {j + 1}")
        ax_risk.plot(m, lcb, color=color, linestyle="--", linewidth=1.4,
                     label=f"Median endpoint LCB, {j + 1}")
    ax_risk.axhline(THRESHOLD, color="black", linestyle=":", label="release threshold 0.05")
    ax_risk.axvspan(*TARGET_COVER_INTERVAL, color="#61a56b", alpha=0.22,
                    label="A covers true target")
    ax_risk.axvspan(*TARGET_MISS_INTERVAL, color="#c7655b", alpha=0.16,
                    label="A misses true target")
    ax_risk.annotate(
        "cover A [0.10, 0.11]", xy=(0.105, 0.025), xytext=(0.34, 0.015),
        arrowprops={"arrowstyle": "->", "color": "#47804e"},
        color="#35653b", fontsize=8,
    )
    ax_risk.annotate(
        "miss A [1.8, 1.9]", xy=(1.85, 0.025), xytext=(2.05, 0.05),
        arrowprops={"arrowstyle": "->", "color": "#a54e45"},
        color="#91423b", fontsize=8,
    )
    ax_risk.set_xlim(*DOMAIN)
    ax_risk.set_xlabel("Fixed-domain target m")
    ax_risk.set_ylabel("Normalized bounded-risk contrast")
    ax_risk.set_title("Endpoint interpolation over the fixed domain")
    ax_risk.grid(alpha=0.2)
    ax_risk.legend(fontsize=7.3, ncol=2, frameon=False, loc="upper left")

    fig.suptitle(
        "Synthetic screen: 99% marginal target coverage, dependent on score chain",
        fontsize=12,
    )
    fig.tight_layout()
    fig.savefig(output, dpi=180, bbox_inches="tight")
    plt.close(fig)


def _write_report(output: Path, rows: list[dict[str, Any]], summary: dict[str, Any],
                  *, seed: int, replicates: int, blocks: int) -> dict[str, Any]:
    if output.exists():
        raise FileExistsError(f"refusing to overwrite existing report directory: {output}")
    output.mkdir(parents=True)
    snapshot = output / "source_snapshot"
    for rel in SOURCES:
        source = ROOT / rel
        target = snapshot / rel
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, target)
    source_hashes = {rel: _hash(ROOT / rel) for rel in SOURCES}

    csv_path = output / "replicate_results.csv"
    if rows:
        with csv_path.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    # The multinomial screen uses an exact count sufficient statistic; these
    # short raw paths independently compare it with the production reader.
    summary["production_helper_parity"] = _production_parity(
        blocks=min(blocks, 2048), seed=seed + 17,
    )
    protocol = {
        "schema": "pion-endpoint-dependent-target-set-protocol-v1",
        "seed": seed,
        "replicates": replicates,
        "blocks_per_chain": blocks,
        "prediction_domain": list(DOMAIN),
        "score_scale_R": SCALE_R,
        "comparison_centers": CENTERS.tolist(),
        "target_at_null": TARGET_AT_NULL,
        "true_risk_at_target_by_comparison": [THRESHOLD] * len(CENTERS),
        "alpha_score": ALPHA_SCORE,
        "alpha_anchor": ALPHA_ANCHOR,
        "alpha_total": ALPHA_TOTAL,
        "family_size": 2 * len(CENTERS),
        "gamma_ps": GAMMA_PS,
        "initial_law": "exact stationary IID Uniform(0,1)",
        "target_interval": {
            "covers": list(TARGET_COVER_INTERVAL),
            "misses": list(TARGET_MISS_INTERVAL),
            "miss_probability_given_first_score_high": HIGH_STATE_MISS_PROBABILITY,
            "miss_probability_given_first_score_low": _conditional_miss_probability(
                first_score_high=False,
            ),
            "marginal_miss_probability": ALPHA_ANCHOR,
            "independent_control_miss_probability": ALPHA_ANCHOR,
        },
        "construction": (
            "Each score block is U~Uniform(0,1); comparison j uses reference 3 if U<q_j, "
            "else 0.1, and candidate center c_j. The dependent interval miss draw uses "
            "a conditional rate keyed to the first score block, preserving exact marginal 1% miss."
        ),
        "independent_control": "Same marginal interval rule with an independent Bernoulli(0.01) miss flag.",
        "source_hashes": source_hashes,
        "data_access": "synthetic categorical counts only",
        "sealed_inputs_accessed": False,
        "physical_status": "NOT_READY/UNCERTIFIED; physical_score=null",
    }
    _json_write(output / "protocol.json", protocol)
    _json_write(output / "summary.json", summary)
    _plot(summary, output / "coverage_and_dependence.png")

    parity = summary["production_helper_parity"]
    lines = [
        "# Pion endpoint LCB: dependent target-set screen",
        "",
        "**Synthetic method screen only.** The interval coverage probability is known by construction, but the interval generator is not an anchor estimator and supplies no physical anchor receipt. No lattice, production, GPU/QUDA, or sealed input was accessed. The result stays `NOT_READY/UNCERTIFIED`, `physical_score=null`.",
        "",
        "## Question and construction",
        "",
        "The fixed-domain endpoint method does not require score data and a random target interval to be independent. It requires (i) one simultaneous score event over both endpoints for all three comparisons and (ii) a separately valid marginal coverage statement for the target interval. For `alpha_score=0.04` and `alpha_anchor=0.01`, the union bound gives joint coverage at least `1-0.04-0.01=0.95`, without an independence assumption.",
        "",
        "Here each planned block is an IID `U~Uniform(0,1)` state (`gamma_ps=1`). Comparison `j` uses candidate center `c_j` and reference `3.0` when `U<q_j`, otherwise `0.1`; `q_j=((c_j-0.1)/2.9)^2+0.05`. Thus every true lower-domain risk contrast at `m*=0.1` equals the release boundary `0.05`. The random interval is `[0.1,0.11]` when it covers `m*`, or `[1.8,1.9]` when it misses. Its miss probability is 2% conditional on the first score state being high and 0.5714% otherwise, yielding exactly 1% marginal misses. An independent Bernoulli(1%) interval policy is included as a control.",
        "",
        "## Findings",
        "",
        f"- Replicates: `{replicates:,}`; planned blocks per chain: `{blocks:,}`; family size: `{summary['endpoint_family_size']}`; chain-state denominator planned/valid/failed/abstained: `{summary['denominators']['planned_chain_states']:,}/{summary['denominators']['valid_chain_states']:,}/0/0`; comparison-score evaluations: `{summary['denominators']['planned_comparison_scores']:,}/{summary['denominators']['valid_comparison_scores']:,}/0/0`.",
        f"- Simultaneous score-endpoint coverage: `{summary['coverage']['score_family']['successes']}/{replicates}` = `{summary['coverage']['score_family']['estimate']:.4f}`, Wilson 95% Monte Carlo interval `{summary['coverage']['score_family']['wilson_95']}`.",
        f"- Dependent target-set coverage: `{summary['coverage']['dependent_target_set']['successes']}/{replicates}` = `{summary['coverage']['dependent_target_set']['estimate']:.4f}`; joint score-plus-target coverage: `{summary['coverage']['dependent_joint']['successes']}/{replicates}` = `{summary['coverage']['dependent_joint']['estimate']:.4f}` with Wilson interval `{summary['coverage']['dependent_joint']['wilson_95']}`.",
        f"- Independent-target joint coverage: `{summary['coverage']['independent_joint']['successes']}/{replicates}` = `{summary['coverage']['independent_joint']['estimate']:.4f}` with Wilson interval `{summary['coverage']['independent_joint']['wilson_95']}`.",
        f"- Boundary false-release rate: dependent `{summary['coverage']['dependent_false_release_at_true_boundary']['successes']}/{replicates}` and independent `{summary['coverage']['independent_false_release_at_true_boundary']['successes']}/{replicates}`. These are Monte Carlo outcomes for this DGP, not a calibrated physical error rate.",
        f"- Target-set dependence check: miss rates conditional on the first score state were `{summary['dependence_diagnostic']['target_miss_given_first_score_high_empirical']:.4f}` (high) and `{summary['dependence_diagnostic']['target_miss_given_first_score_low_empirical']:.4f}` (low); designed rates are `{HIGH_STATE_MISS_PROBABILITY:.4f}` and `{_conditional_miss_probability(first_score_high=False):.6f}`. The exact marginal miss probability remains `{summary['target_interval_policy']['dependent_marginal_miss_probability_exact']:.4f}`.",
        f"- Production helper parity: `{parity['replicates_checked']}` short IID paths, max endpoint mean/LCB discrepancy `{parity['maximum_sample_mean_or_lcb_difference']:.3g}` (tolerance `{parity['tolerance']:.1g}`).",
        "",
        "![Coverage and endpoint-bound diagnostic](coverage_and_dependence.png)",
        "",
        "Text flow: `same score-chain path -> six fixed-domain endpoint LCB events -> data-dependent A formed from first score block -> check A's exact 99% marginal coverage -> combine the two events by union bound -> report conditional lower bounds or abstain`. The experiment illustrates that dependence is allowed when both marginal guarantees are valid. It does not validate an anchor CI procedure, Markov theorem assumptions for HMC, target correspondence, source authority, score support in production, or the Pion physical reference.",
        "",
        "Open physical gates remain: same-snapshot open calibration source; anchor scalar map/support and actual marginal coverage evidence; score-chain pseudo-gap and initial-law receipts; target correspondence to candidate-blind E reference; common-bias `C/R` bound; and independent review. No synthetic result closes those gates.",
    ]
    (output / "README.md").write_text("\n".join(lines) + "\n")

    payloads = [
        *(path for path in output.rglob("*") if path.is_file()
          and path.name != "artifact_hashes.json"),
    ]
    artifact_hashes = {
        str(path.relative_to(output)): _hash(path)
        for path in sorted(payloads)
    }
    _json_write(output / "artifact_hashes.json", {
        "schema": "pion-endpoint-dependent-target-set-artifact-hashes-v1",
        "payloads": artifact_hashes,
    })
    summary["source_hashes"] = source_hashes
    summary["artifact_hashes"] = {
        rel: digest for rel, digest in artifact_hashes.items()
        if rel != "summary.json"
    }
    summary["runtime"] = {
        "python": platform.python_version(),
        "numpy": np.__version__,
        "matplotlib": matplotlib.__version__,
    }
    _json_write(output / "summary.json", summary)
    # Re-hash the final summary in the manifest, preserving the manifest itself.
    artifact_hashes[str(Path("summary.json"))] = _hash(output / "summary.json")
    _json_write(output / "artifact_hashes.json", {
        "schema": "pion-endpoint-dependent-target-set-artifact-hashes-v1",
        "payloads": artifact_hashes,
    })
    return summary


def run(*, output: Path = DEFAULT_OUT, replicates: int = N_REPLICATES,
        blocks: int = N_BLOCKS, seed: int = SEED) -> dict[str, Any]:
    started = time.perf_counter()
    rows, summary = _run(replicates, blocks, seed)
    summary = _write_report(
        output, rows, summary, seed=seed, replicates=replicates, blocks=blocks,
    )
    summary["elapsed_seconds"] = time.perf_counter() - started
    _json_write(output / "summary.json", summary)
    manifest_path = output / "artifact_hashes.json"
    manifest = json.loads(manifest_path.read_text())
    manifest["payloads"]["summary.json"] = _hash(output / "summary.json")
    _json_write(manifest_path, manifest)
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--replicates", type=int, default=N_REPLICATES)
    parser.add_argument("--blocks", type=int, default=N_BLOCKS)
    parser.add_argument("--seed", type=int, default=SEED)
    args = parser.parse_args()
    summary = run(output=args.output, replicates=args.replicates,
                  blocks=args.blocks, seed=args.seed)
    print(json.dumps({
        "output": str(args.output),
        "coverage": summary["coverage"],
        "dependence_diagnostic": summary["dependence_diagnostic"],
        "production_helper_parity": summary["production_helper_parity"],
        "denominators": summary["denominators"],
    }, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
