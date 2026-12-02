"""Conditional bounded-Hoeffding calculations for independent complete-run clusters.

This planner checks the algebra and failure coding. It does not authenticate
that run IDs are independent, validate a source manifest, or calibrate an
anchor/reference bridge; every reported bound is conditional on those inputs.
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
from pathlib import Path
from typing import Any


SCHEMA = "pion-independent-run-hoeffding-diagnostic-v1"
SCORE_LOWER = -1.0
DEFAULT_ALPHA = 0.04
DEFAULT_SCORE_THRESHOLD = 0.05


def _finite_real(value: object, name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{name} must be a finite real number")
    result = float(value)
    if not math.isfinite(result):
        raise ValueError(f"{name} must be a finite real number")
    return result


def adaptive_upper_support(target: object) -> float:
    """Return M(t)=max(t^2,(1-t)^2) for the frozen score-map coordinate."""
    t = _finite_real(target, "target")
    if not 0.0 <= t <= 1.0:
        raise ValueError("target must lie in the score-map coordinate interval [0,1]")
    return max(t * t, (1.0 - t) ** 2)


def _weights(planned_blocks_per_run: object) -> tuple[list[int], list[float]]:
    if not isinstance(planned_blocks_per_run, (list, tuple)) or not planned_blocks_per_run:
        raise ValueError("planned_blocks_per_run must be a nonempty sequence")
    counts = []
    for count in planned_blocks_per_run:
        if type(count) is not int or count <= 0:
            raise ValueError("each run must have a positive exact planned block count")
        counts.append(count)
    total = sum(counts)
    return counts, [count / total for count in counts]


def weighted_hoeffding_radius(
    planned_blocks_per_run: object,
    *,
    score_upper: object,
    alpha: object = DEFAULT_ALPHA,
) -> dict[str, float | int]:
    """Compute the independent-run weighted Hoeffding radius.

    Each complete-run mean is in [SCORE_LOWER, score_upper]. If ``w_k`` is
    the planned-block fraction for run k, the radius is
    ``(M+1)*sqrt(log(1/alpha)*sum(w_k**2)/2)``.
    """
    upper = _finite_real(score_upper, "score_upper")
    tail = _finite_real(alpha, "alpha")
    if upper < SCORE_LOWER:
        raise ValueError("score_upper must not be below the fixed lower score bound -1")
    if not 0.0 < tail < 1.0:
        raise ValueError("alpha must lie strictly between zero and one")
    counts, weights = _weights(planned_blocks_per_run)
    sum_squares = math.fsum(weight * weight for weight in weights)
    return {
        "planned_runs": len(counts),
        "planned_blocks": sum(counts),
        "effective_independent_run_count": 1.0 / sum_squares,
        "sum_squared_weights": sum_squares,
        "score_range_width": upper - SCORE_LOWER,
        "alpha": tail,
        "radius": (upper - SCORE_LOWER) * math.sqrt(math.log(1.0 / tail) * sum_squares / 2.0),
    }


def required_equal_weight_runs(
    target: object,
    *,
    mean_lower_scenario: object,
    threshold: object = DEFAULT_SCORE_THRESHOLD,
    anchor_common_bias_upper: object = 0.0,
    alpha: object = DEFAULT_ALPHA,
) -> int | None:
    """Return an optimistic equal-run planning count, or None if margin <= 0.

    ``mean_lower_scenario`` is a scenario input, not an observed or certified
    lower bound. ``None`` means this assumed mean cannot clear the threshold
    even with infinitely many independent runs after the bias subtraction.
    """
    upper = adaptive_upper_support(target)
    mean = _finite_real(mean_lower_scenario, "mean_lower_scenario")
    gate = _finite_real(threshold, "threshold")
    bias = _finite_real(anchor_common_bias_upper, "anchor_common_bias_upper")
    tail = _finite_real(alpha, "alpha")
    if not SCORE_LOWER <= mean <= upper:
        raise ValueError("mean_lower_scenario must lie in the target-specific score range")
    if bias < 0.0:
        raise ValueError("anchor_common_bias_upper must be nonnegative")
    if not 0.0 < tail < 1.0:
        raise ValueError("alpha must lie strictly between zero and one")
    margin = mean - gate - bias
    if margin <= 0.0:
        return None
    real_count = ((upper - SCORE_LOWER) ** 2 * math.log(1.0 / tail)
                  / (2.0 * margin * margin))
    return max(1, math.ceil(real_count))


def _abstain(reason: str, *, planned_runs: int = 0,
             planned_blocks: int = 0) -> dict[str, Any]:
    return {
        "schema": SCHEMA,
        "status": "ABSTAIN_INDEPENDENT_RUN_INPUT",
        "conditional_bound": None,
        "conditional_threshold_passes": False,
        "run_denominators": {
            "unit": "independent_complete_run_cluster",
            "planned": planned_runs, "valid": 0, "failed": 0, "abstained": planned_runs,
        },
        "block_denominators": {
            "unit": "planned_scored_block",
            "planned": planned_blocks, "valid": 0, "failed": 0, "abstained": planned_blocks,
        },
        "reasons": [reason],
        "independence_authenticated": False,
        "anchor_bridge_authenticated": False,
        "certified": False,
        "physical_score": None,
    }


def analyze_independent_runs(
    run_records: object,
    *,
    target: object,
    alpha: object = DEFAULT_ALPHA,
    threshold: object = DEFAULT_SCORE_THRESHOLD,
    anchor_common_bias_upper: object = 0.0,
) -> dict[str, Any]:
    """Compute a conditional LCB from complete, explicitly enumerated runs.

    A block row is ``{"status":"valid","score":x}`` or
    ``{"status":"failed","score":null}``; a failure is inserted as the
    frozen lower score -1. An abstained/missing block cannot be silently coded
    as -1 and causes an abstention. The caller must supply all planned blocks.
    """
    if not isinstance(run_records, (list, tuple)) or not run_records:
        return _abstain("run_records must contain the complete planned run list")
    try:
        target_value = _finite_real(target, "target")
        score_upper = adaptive_upper_support(target_value)
        alpha_value = _finite_real(alpha, "alpha")
        threshold_value = _finite_real(threshold, "threshold")
        bias = _finite_real(anchor_common_bias_upper, "anchor_common_bias_upper")
    except ValueError as exc:
        return _abstain(str(exc), planned_runs=len(run_records))
    if not 0.0 < alpha_value < 1.0:
        return _abstain("alpha must lie strictly between zero and one", planned_runs=len(run_records))
    if bias < 0.0:
        return _abstain("anchor_common_bias_upper must be nonnegative", planned_runs=len(run_records))

    seen_ids: set[str] = set()
    planned_blocks = valid_blocks = failed_blocks = 0
    planned_per_run: list[int] = []
    run_means: list[float] = []
    for run_index, record in enumerate(run_records):
        if not isinstance(record, dict) or set(record) != {"run_id", "planned_blocks", "blocks"}:
            return _abstain(f"run {run_index} must contain exactly run_id, planned_blocks, and blocks",
                            planned_runs=len(run_records), planned_blocks=planned_blocks)
        run_id = record["run_id"]
        count = record["planned_blocks"]
        blocks = record["blocks"]
        if not isinstance(run_id, str) or not run_id.strip() or run_id in seen_ids:
            return _abstain(f"run {run_index} ID must be nonempty and unique",
                            planned_runs=len(run_records), planned_blocks=planned_blocks)
        seen_ids.add(run_id)
        if type(count) is not int or count <= 0 or not isinstance(blocks, list) or len(blocks) != count:
            return _abstain(f"run {run_id} block rows must cover its positive planned_blocks count",
                            planned_runs=len(run_records), planned_blocks=planned_blocks + (count if type(count) is int and count > 0 else 0))
        planned_blocks += count
        planned_per_run.append(count)
        block_scores = []
        for block_index, block in enumerate(blocks):
            if not isinstance(block, dict) or set(block) != {"status", "score"}:
                return _abstain(f"run {run_id} block {block_index} has an invalid row shape",
                                planned_runs=len(run_records), planned_blocks=planned_blocks)
            if block["status"] == "valid":
                try:
                    score = _finite_real(block["score"], f"run {run_id} block {block_index} score")
                except ValueError as exc:
                    return _abstain(str(exc), planned_runs=len(run_records), planned_blocks=planned_blocks)
                if score < SCORE_LOWER or score > score_upper:
                    return _abstain(f"run {run_id} block {block_index} lies outside [-1,M(t)]",
                                    planned_runs=len(run_records), planned_blocks=planned_blocks)
                valid_blocks += 1
                block_scores.append(score)
            elif block["status"] == "failed" and block["score"] is None:
                failed_blocks += 1
                block_scores.append(SCORE_LOWER)
            else:
                return _abstain(f"run {run_id} block {block_index} is missing or abstained; only explicit failures use -1",
                                planned_runs=len(run_records), planned_blocks=planned_blocks)
        run_means.append(math.fsum(block_scores) / count)

    counts, weights = _weights(planned_per_run)
    weighted_mean = math.fsum(weight * mean for weight, mean in zip(weights, run_means))
    radius = weighted_hoeffding_radius(
        counts, score_upper=score_upper, alpha=alpha_value,
    )["radius"]
    lower = weighted_mean - float(radius) - bias
    return {
        "schema": SCHEMA,
        "status": "CONDITIONAL_BOUND_COMPUTED",
        "target": target_value,
        "target_score_upper_bound_M": score_upper,
        "score_interval": [SCORE_LOWER, score_upper],
        "weights": weights,
        "run_means_with_failed_blocks_coded_minus_one": run_means,
        "weighted_run_mean": weighted_mean,
        "alpha": alpha_value,
        "hoeffding_radius": radius,
        "anchor_common_bias_upper_subtracted": bias,
        "conditional_lcb": lower,
        "threshold": threshold_value,
        "conditional_threshold_passes": lower >= threshold_value,
        "run_denominators": {
            "unit": "independent_complete_run_cluster",
            "planned": len(counts), "valid": len(counts), "failed": 0, "abstained": 0,
        },
        "block_denominators": {
            "unit": "planned_scored_block", "planned": planned_blocks,
            "valid": valid_blocks, "failed": failed_blocks, "abstained": 0,
        },
        "effective_independent_run_count": 1.0 / math.fsum(weight * weight for weight in weights),
        "assumptions": [
            "complete runs are mutually independent",
            "each planned block score lies in [-1,M(t)] after frozen failure coding",
            "anchor/reference/common-bias subtraction is a valid externally supplied bound",
        ],
        "independence_authenticated": False,
        "anchor_bridge_authenticated": False,
        "certified": False,
        "physical_score": None,
    }


def planning_grid() -> list[dict[str, Any]]:
    targets = [index / 8 for index in range(9)]
    scenarios = {
        "best_case_mean_equals_support": lambda upper: upper,
        "mean_75_percent_of_support": lambda upper: 0.75 * upper,
        "fixed_mean_0.15": lambda upper: 0.15,
    }
    rows = []
    for target in targets:
        upper = adaptive_upper_support(target)
        for scenario, mean_fn in scenarios.items():
            mean = mean_fn(upper)
            count = required_equal_weight_runs(
                target, mean_lower_scenario=mean,
            )
            rows.append({
                "target": target,
                "M_target": upper,
                "scenario": scenario,
                "assumed_mean_scenario": mean,
                "alpha": DEFAULT_ALPHA,
                "threshold": DEFAULT_SCORE_THRESHOLD,
                "anchor_common_bias_upper": 0.0,
                "required_equal_weight_independent_runs": count,
            })
    return rows


def write_diagnostic(output: str | Path) -> dict[str, Any]:
    out = Path(output)
    out.mkdir(parents=True, exist_ok=False)
    rows = planning_grid()
    summary = {
        "schema": SCHEMA,
        "classification": "theoretical_planning_calculation_only",
        "support": "score in [-1, M(t)], M(t)=max(t^2,(1-t)^2), t in [0,1]",
        "formula": "(1+M)*sqrt(log(1/alpha)*sum(w_k^2)/2)",
        "planning_formula_equal_weights": "ceil((1+M)^2*log(1/alpha)/(2*(mean-threshold-bias)^2))",
        "alpha": DEFAULT_ALPHA,
        "score_threshold": DEFAULT_SCORE_THRESHOLD,
        "anchor_common_bias_upper": 0.0,
        "grid_rows": len(rows),
        "scenarios": sorted({row["scenario"] for row in rows}),
        "source_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "midpoint_best_case_run_count": required_equal_weight_runs(
            0.5, mean_lower_scenario=adaptive_upper_support(0.5),
        ),
        "midpoint_best_case_with_bias_0.05_run_count": required_equal_weight_runs(
            0.5, mean_lower_scenario=adaptive_upper_support(0.5),
            anchor_common_bias_upper=0.05,
        ),
        "midpoint_fixed_mean_0.15_run_count": required_equal_weight_runs(
            0.5, mean_lower_scenario=0.15,
        ),
        "certified": False,
        "physical_score": None,
        "text_flow": (
            "target coordinate -> adaptive score support M(t) -> weighted independent-run Hoeffding radius "
            "or equal-run planning count -> subtract externally bounded anchor/common bias -> compare with "
            "0.05 threshold; independence and bridge remain unauthenticated"
        ),
    }
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    with (out / "planning_grid.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    targets_for_table = (0.0, 0.25, 0.5, 0.75, 1.0)
    lines = [
        "# Independent complete-run Hoeffding planning diagnostic",
        "",
        "This is a formula/planning artifact, not a production calibration. The calculation assumes mutually independent complete runs and scores in the frozen target-adaptive interval `[-1, M(t)]`. It does not authenticate run identity, independence, anchor coverage, or the common-bias bridge.",
        "",
        f"At `t=0.5`, `M=0.25`: best-case mean `0.25` needs {summary['midpoint_best_case_run_count']} equal-weight independent runs to put the Hoeffding radius below the `0.20` margin to threshold `0.05`. Adding a hypothetical `0.05` anchor/common-bias subtraction raises that to {summary['midpoint_best_case_with_bias_0.05_run_count']}; assuming mean `0.15` with zero bias needs {summary['midpoint_fixed_mean_0.15_run_count']}. These are conditional scenario counts, not data-derived recommendations.",
        "",
        "| target t | M(t) | best-case N | 0.75 M(t) mean N | fixed mean 0.15 N |",
        "|---:|---:|---:|---:|---:|",
    ]
    by_key = {(row["target"], row["scenario"]): row["required_equal_weight_independent_runs"]
              for row in rows}
    for target in targets_for_table:
        upper = adaptive_upper_support(target)
        vals = [by_key[(target, key)] for key in (
            "best_case_mean_equals_support", "mean_75_percent_of_support", "fixed_mean_0.15",
        )]
        lines.append(f"| {target:.2f} | {upper:.4g} | {vals[0]} | {vals[1]} | {vals[2]} |")
    lines.extend([
        "",
        "The full `t=0, 0.125, ..., 1` planning grid is in `planning_grid.csv`. `None` means the assumed score mean cannot clear the threshold even as the independent-run count tends to infinity.",
        "",
        "Text flow: `complete-run records -> encode each explicit failed block as -1 -> run means weighted by planned block count -> N_eff=1/sum(w_k^2) -> Hoeffding radius -> subtract independent anchor/common-bias bound -> compare with threshold`. Any missing or abstained block is not treated as a failure and makes the calculator abstain.",
        "",
    ])
    (out / "README.md").write_text("\n".join(lines))
    hashes = {
        name: hashlib.sha256((out / name).read_bytes()).hexdigest()
        for name in ("summary.json", "planning_grid.csv", "README.md")
    }
    (out / "artifact_hashes.json").write_text(json.dumps(hashes, indent=2) + "\n")
    return summary


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(write_diagnostic(args.output), indent=2))
