"""Constructed CPU cases for Optimize bounded-risk decision-only IUT."""
from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path
from typing import Any

import numpy as np

from .bounded_block_risk import ARMS
from .bounded_block_risk_iut import bounded_block_risk_iut_decision


ROOT = Path(__file__).resolve().parents[2]
TASK_DIR = Path(__file__).resolve().parent
DEFAULT_OUT = TASK_DIR / "d06_bounded_block_risk_iut_20261130_v2"
N_BLOCKS = 16_384
EPSILON_NUM = 1.0e-12
NUMERICAL_RECEIPT = hashlib.sha256(b"synthetic score arithmetic bound").hexdigest()
SOURCE_PATHS = (
    "tasks/optimize_gaussian/bounded_block_risk.py",
    "tasks/optimize_gaussian/bounded_block_risk_markov.py",
    "tasks/optimize_gaussian/bounded_block_risk_iut.py",
    "tasks/optimize_gaussian/d06_bounded_block_risk_iut_diagnostic.py",
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _run_case(name: str, values: tuple[float, float, float], *,
              failure_arm: int | None = None, mismatch_ids: bool = False,
              epsilon_num: float = EPSILON_NUM,
              true_values: tuple[float, float, float] | None = None,
              tv_bound_after_burn_in: float = 0.001) -> dict[str, Any]:
    scores = np.tile(np.asarray(values, dtype=float), (N_BLOCKS, 1))
    failures = np.zeros_like(scores, dtype=bool)
    if failure_arm is not None:
        failures[0, failure_arm] = True
        scores[0, failure_arm] = 1.0
    ids = np.tile(np.arange(N_BLOCKS, dtype=np.int64)[:, None], (1, 3))
    if mismatch_ids:
        ids[:, 1] = ids[::-1, 1]
    result = bounded_block_risk_iut_decision(
        scores,
        block_ids_by_arm=ids,
        gamma_ps_lower=1.0,
        tv_bound_after_burn_in=tv_bound_after_burn_in,
        burn_in_blocks=8,
        epsilon_num=epsilon_num,
        numerical_error_receipt_sha256=NUMERICAL_RECEIPT,
        arm_failure_mask=failures,
    )
    return {
        "scenario": name,
        "status": result["status"],
        "positive_denominator_witness": result.get("positive_denominator_witness", {}).get("observed"),
        "slsqp_contrast_lcb": result.get("contrast_tests", {}).get(ARMS[1], {}).get("lower_bound"),
        "chebyshev_contrast_lcb": result.get("contrast_tests", {}).get(ARMS[2], {}).get("lower_bound"),
        "slsqp_nominal_lcb_before_error_margin": result.get("contrast_tests", {}).get(ARMS[1], {}).get("lower_bound_before_numerical_margin"),
        "chebyshev_nominal_lcb_before_error_margin": result.get("contrast_tests", {}).get(ARMS[2], {}).get("lower_bound_before_numerical_margin"),
        "score_evaluation_error_margin": result.get("contrast_tests", {}).get(ARMS[1], {}).get("score_evaluation_error_margin"),
        "slsqp_pass": result.get("contrast_tests", {}).get(ARMS[1], {}).get("pass"),
        "chebyshev_pass": result.get("contrast_tests", {}).get(ARMS[2], {}).get("pass"),
        "paired_denominator": result["paired_macroblock_denominator"],
        "algorithm_failure_counts": result["algorithm_failure_counts"],
        "alpha_stationary_per_true_null_component": result.get(
            "alpha_stationary_per_true_null_component"
        ),
        "false_joint_release_bound": result.get(
            "false_joint_release_bound_under_any_fixed_null_component"
        ),
        "ratio_interval": result["ratio_interval"],
        "epsilon_num": epsilon_num,
        "tv_bound_after_burn_in": tv_bound_after_burn_in,
        "observed_scores": list(values),
        "true_scores_for_constructed_error_control": None if true_values is None else list(true_values),
    }


def build(output: Path = DEFAULT_OUT) -> dict[str, Any]:
    output.mkdir(parents=True, exist_ok=False)
    cases = [
        _run_case("joint_pass", (0.10, 0.50, 0.60)),
        _run_case("zero_trainable_risk", (0.0, 0.50, 0.60)),
        _run_case("numerically_unresolved_risk", (EPSILON_NUM / 2.0, 0.50, 0.60)),
        _run_case("slsqp_contrast_null", (0.10, 0.0, 0.60)),
        _run_case("chebyshev_contrast_null", (0.10, 0.50, 0.0)),
        _run_case("trainable_failure_penalty", (0.10, 0.50, 0.60), failure_arm=0),
        _run_case("mismatched_block_ids", (0.10, 0.50, 0.60), mismatch_ids=True),
        _run_case(
            "per_arm_numerical_error_boundary_null",
            (0.35, 0.60, 0.60), epsilon_num=0.10,
            tv_bound_after_burn_in=0.0,
            true_values=(0.45, 0.50, 0.50),
        ),
    ]
    summary = {
        "schema": "optimize-d06-bounded-risk-iut-diagnostic-v2",
        "status": "SYNTHETIC_DETERMINISTIC_METHOD_DIAGNOSTIC_ONLY",
        "synthetic_cases": len(cases),
        "planned_scored_blocks_per_case": N_BLOCKS,
        "alpha_total": 0.05,
        "tv_assumption": 0.001,
        "alpha_stationary_per_fixed_null_component": 0.049,
        "event_logic": {
            "denominator": "any planned observed X_W > epsilon_num witnesses positive exact risk under a per-arm absolute numerical-error bound; stationary zero-risk null gives X_W=0 almost surely",
            "contrasts": "each fixed contrast gets alpha_total-TV; subtract (1+r_star)*epsilon_num plus a separate float64 margin; IUT does not divide across the two alternatives",
            "joint_bound": "alpha_total under each fixed null component after adding the one full-path TV cost",
            "scope": "joint pass/abstain only; no risk interval and no ratio interval",
        },
        "epsilon_num_default": EPSILON_NUM,
        "numerical_error_receipt_sha256": NUMERICAL_RECEIPT,
        "cases": cases,
        "denominators": {
            "planned_case_calls": len(cases),
            "valid_case_calls": len(cases),
            "failed_case_calls": 0,
            "abstained_case_calls": 0,
            "physical_measurements": 0,
        },
        "physical_score": None,
        "certified": False,
    }
    with (output / "scenario_results.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(cases[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(cases)
    (output / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    protocol = {
        **summary,
        "source_hashes": {relative: _sha256(ROOT / relative) for relative in SOURCE_PATHS},
        "interpretation": [
            "The score arrays are constructed constant cases, not Monte Carlo samples or solver results.",
            "A single contrast failure prevents joint release even when the other contrast passes.",
            "The denominator and contrast corrections are conditional on epsilon_num bounding each arm score's absolute error.",
            "Mismatched arm IDs abstain before contrast calculation; the actual source reader separately checks immutable snapshot identity.",
        ],
    }
    (output / "protocol.json").write_text(json.dumps(protocol, indent=2, sort_keys=True) + "\n")
    rows = [
        "# Optimize D06 bounded-risk decision-only IUT",
        "",
        "**Constructed CPU method diagnostic only. No gauge data, solver outputs, calibration split, GPU, or sealed IDs were read.**",
        "",
        "## Decision and evidence",
        "",
        "For `X_W in [0,1]`, `E[X_W]=0` implies `X_W=0` almost surely under the stationary law. A planned observed score above `epsilon_num` witnesses positive exact risk only when the receipt bounds each arm's absolute score error. For each fixed contrast `X_c-(10/9)X_W`, the lower bound subtracts `(1+10/9)*epsilon_num` and a separate float64 contrast/reduction margin after the one-sided Markov radius. The IUT does not divide alpha across SLSQP and Chebyshev. Under any one fixed null component, joint release implies rejection of that component; adding the single scored-path TV cost gives a false-joint-release bound of 0.05. The output has no risk interval or ratio interval; the existing three-event Markov route remains necessary for numerical intervals.",
        "",
        "|Scenario|IUT status|positive W witness|SLSQP LCB before margin|SLSQP final LCB|Chebyshev final LCB|paired P/V/F/A|",
        "|---|---|---:|---:|---:|---|",
    ]
    for row in cases:
        denom = row["paired_denominator"]
        rows.append(
            f"|{row['scenario']}|{row['status']}|{row['positive_denominator_witness']}|"
            f"{row['slsqp_nominal_lcb_before_error_margin']}|{row['slsqp_contrast_lcb']}|{row['chebyshev_contrast_lcb']}|"
            f"{denom['planned']}/{denom['valid']}/{denom['failed']}/{denom['abstained']}|"
        )
    rows.extend([
        "",
        "## Text flow",
        "",
        "`same macroblock IDs across W/SLSQP/Chebyshev -> planned failure gets X=1 -> X_W > epsilon_num witness? -> two fixed-contrast Markov LCBs (each alpha=0.049) -> both positive? -> joint pass/abstain`",
        "",
        "The eight rows are deterministic constructed fixtures; their block denominators are code-path checks, not independent observations or estimated coverage. The last row is a boundary-null arithmetic negative control: true scores `(0.45,0.50,0.50)` have zero contrasts, but observed scores `(0.35,0.60,0.60)` have positive nominal LCBs unless the per-arm numerical-error margin is applied. Mismatched IDs produce `ABSTAIN_PAIRED_BLOCK_ID_MISMATCH`; zero/near-zero denominator, either single comparator null, or a missing gap receipt prevents joint release. A failed W arm remains in the plan and receives score 1.",
        "",
        "The reducer is conditional on a reviewed score-error bound, exact paired macroblock IDs, a justified pseudo-gap, and initial-law TV receipt. None is established by this diagnostic. Optimize remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed data closed.",
        "",
    ])
    (output / "README.md").write_text("\n".join(rows))
    payloads = ("README.md", "protocol.json", "summary.json", "scenario_results.csv")
    (output / "artifact_hashes.json").write_text(json.dumps({
        name: _sha256(output / name) for name in payloads
    }, indent=2, sort_keys=True) + "\n")
    return summary


def main() -> None:
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    print(json.dumps(build(args.output), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
