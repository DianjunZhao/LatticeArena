"""Independent-seed AR(1)+MBB pilot for invalid C-lane draws.

This is a screening diagnostic, not a calibration certificate. It compares
valid-only linear quantiles with worst-completion planned order statistics on
the same bootstrap draws and L={2,5,10} hull. A near-zero loop mean creates
natural log-invalid draws; independent injected failures probe the finite-draw
completion rule in otherwise well-conditioned panels.
"""
from __future__ import annotations

import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tasks.wilson_loop.c_lane_invalid_draw_completion import (
    worst_completion_order_interval,
)


TASK_DIR = Path(__file__).resolve().parent
ROOT = TASK_DIR.parents[1]
DEFAULT_OUT = TASK_DIR / "c_lane_invalid_completion_mbb_pilot_20261130_v1"
SCENARIOS = {
    "regular_gaussian_ar1": {
        "rho": 0.55,
        "means": [0.45, 0.55, 0.50, 0.60],
        "standard_deviations": [0.003, 0.003, 0.003, 0.003],
        "cross_feature_correlation": 0.20,
    },
    "near_zero_gaussian_ar1": {
        "rho": 0.80,
        "means": [0.015, 0.55, 0.50, 0.60],
        "standard_deviations": [0.040, 0.012, 0.012, 0.012],
        "cross_feature_correlation": 0.15,
    },
}
N_CONFIG = 64
BURN_IN = 500
OUTER_PANELS = 120
BOOTSTRAP_DRAWS = 10_000
BLOCK_LENGTHS = (2, 5, 10)
INJECTED_FAILURE_FRACTIONS = (0.0, 0.005, 0.01, 0.0125)
ALPHA = 0.025
INVALID_FRACTION_MAX = 0.01
HALFWIDTH_TARGET = 0.02
BASE_SEED = 20261130201
_SOURCE_PATHS = {
    "diagnostic": Path(__file__),
    "completion_helper": TASK_DIR / "c_lane_invalid_draw_completion.py",
    "tests": ROOT / "tests/test_wilson_c_lane_invalid_completion_mbb_pilot.py",
}


def _sha(payload: bytes) -> str:
    return sha256(payload).hexdigest()


def _write_json(path: Path, value: object) -> None:
    path.write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n",
                    encoding="utf-8")


def _write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        raise ValueError(f"refusing to write empty table: {path.name}")
    columns = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _wilson(successes: int, trials: int) -> tuple[float, float] | None:
    if trials <= 0:
        return None
    z = 1.959963984540054
    p = successes / trials
    denominator = 1.0 + z * z / trials
    center = (p + z * z / (2.0 * trials)) / denominator
    half = z * np.sqrt(p * (1.0 - p) / trials + z * z / (4.0 * trials**2)) / denominator
    return float(center - half), float(center + half)


def _draw_panel(scenario: dict[str, Any], seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    rho = float(scenario["rho"])
    means = np.asarray(scenario["means"], dtype=float)
    scales = np.asarray(scenario["standard_deviations"], dtype=float)
    correlation = np.full((4, 4), float(scenario["cross_feature_correlation"]))
    np.fill_diagonal(correlation, 1.0)
    covariance = correlation * np.outer(scales, scales)
    chol = np.linalg.cholesky(covariance)
    innovations = rng.normal(size=(BURN_IN + N_CONFIG, 4)) @ chol.T
    state = means.copy()
    output = np.empty((N_CONFIG, 4), dtype=float)
    innovation_scale = np.sqrt(1.0 - rho * rho)
    for step, innovation in enumerate(innovations):
        state = means + rho * (state - means) + innovation_scale * innovation
        if step >= BURN_IN:
            output[step - BURN_IN] = state
    return output


def _truth(means: object) -> float:
    values = np.asarray(means, dtype=float)
    if values.shape != (4,) or np.any(values <= 0.0) or not np.all(np.isfinite(values)):
        raise ValueError("truth means must be four positive finite loop means")
    return float(-np.log(values[0]) - np.log(values[1])
                 + np.log(values[2]) + np.log(values[3]))


def _bootstrap_estimates(data: np.ndarray, length: int, seed: int) -> np.ndarray:
    n = len(data)
    rng = np.random.default_rng(seed)
    blocks = int(np.ceil(n / length))
    starts = rng.integers(0, n, size=(BOOTSTRAP_DRAWS, blocks))
    offsets = np.arange(length, dtype=np.int64)
    indices = ((starts[..., None] + offsets) % n).reshape(BOOTSTRAP_DRAWS, -1)[:, :n]
    means = data[indices].mean(axis=1)
    valid = np.all(np.isfinite(means) & (means > 0.0), axis=1)
    estimates = np.full(BOOTSTRAP_DRAWS, np.nan, dtype=float)
    estimates[valid] = (-np.log(means[valid, 0]) - np.log(means[valid, 1])
                        + np.log(means[valid, 2]) + np.log(means[valid, 3]))
    return estimates


def _valid_only_interval(estimates: object) -> dict[str, Any]:
    values = np.asarray(estimates, dtype=float)
    finite = values[np.isfinite(values)]
    planned = int(values.size)
    invalid = planned - len(finite)
    lower = upper = halfwidth = None
    if len(finite):
        lower, upper = np.quantile(
            finite, [ALPHA / 2.0, 1.0 - ALPHA / 2.0], method="linear",
        )
        lower, upper = float(lower), float(upper)
        halfwidth = (upper - lower) / 2.0
    if lower is None:
        status = "ABSTAIN_NO_VALID_DRAWS"
    elif invalid / planned > INVALID_FRACTION_MAX:
        status = "ABSTAIN_INVALID_DRAW_FRACTION"
    elif halfwidth > HALFWIDTH_TARGET:
        status = "ABSTAIN_PRECISION_GATE"
    else:
        status = "CONDITIONAL_VALID_ONLY_LINEAR_INTERVAL"
    return {
        "status": status, "lower": lower, "upper": upper,
        "halfwidth": halfwidth, "planned_draws": planned,
        "valid_draws": int(len(finite)), "invalid_draws": int(invalid),
        "invalid_fraction": invalid / planned,
        "confidence_coverage": None,
    }


def _hull_interval(intervals: list[dict[str, Any]]) -> dict[str, Any]:
    if len(intervals) != len(BLOCK_LENGTHS):
        raise ValueError("MBB hull must contain every frozen block length")
    if any(item["lower"] is None or item["upper"] is None for item in intervals):
        return {"status": "ABSTAIN_MBB_HULL_UNBOUNDED", "lower": None,
                "upper": None, "halfwidth": None, "emits_interval": False}
    lower = min(float(item["lower"]) for item in intervals)
    upper = max(float(item["upper"]) for item in intervals)
    halfwidth = (upper - lower) / 2.0
    component_ok = all(item["status"] in {
        "CONDITIONAL_VALID_ONLY_LINEAR_INTERVAL",
        "CONDITIONAL_WORST_COMPLETION_ORDER_INTERVAL",
    } for item in intervals)
    if not component_ok:
        status = "ABSTAIN_MBB_COMPONENT_GATE"
    elif halfwidth > HALFWIDTH_TARGET:
        status = "ABSTAIN_MBB_HULL_PRECISION"
    else:
        status = "CONDITIONAL_MBB_HULL_INTERVAL"
    return {
        "status": status, "lower": lower, "upper": upper,
        "halfwidth": halfwidth,
        "emits_interval": status == "CONDITIONAL_MBB_HULL_INTERVAL",
    }


def _evaluate_interval(estimates: np.ndarray, method: str) -> dict[str, Any]:
    if method == "valid_only_linear":
        return _valid_only_interval(estimates)
    if method == "worst_completion":
        result = worst_completion_order_interval(
            estimates, alpha=ALPHA,
            invalid_fraction_max=INVALID_FRACTION_MAX,
            halfwidth_target=HALFWIDTH_TARGET,
        )
        return {
            "status": result["status"],
            "lower": result["lower_bound"],
            "upper": result["upper_bound"],
            "halfwidth": result["halfwidth"],
            "planned_draws": result["planned_draws"],
            "valid_draws": result["valid_draws"],
            "invalid_draws": result["invalid_draws"],
            "invalid_fraction": result["invalid_fraction"],
            "confidence_coverage": None,
        }
    raise ValueError(f"unknown interval method {method}")


def _inject_nested_failures(estimates: np.ndarray, seed: int) -> dict[float, tuple[np.ndarray, int]]:
    rng = np.random.default_rng(seed)
    finite_indices = np.flatnonzero(np.isfinite(estimates))
    order = rng.permutation(finite_indices)
    outputs = {}
    for fraction in INJECTED_FAILURE_FRACTIONS:
        count = int(round(BOOTSTRAP_DRAWS * fraction))
        selected = order[:min(count, len(order))]
        masked = estimates.copy()
        masked[selected] = np.nan
        outputs[fraction] = (masked, int(len(selected)))
    return outputs


def _panel_rows() -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    panel_rows: list[dict[str, Any]] = []
    block_rows: list[dict[str, Any]] = []
    methods = ("valid_only_linear", "worst_completion")
    for scenario_index, (scenario_name, scenario) in enumerate(SCENARIOS.items()):
        truth = _truth(scenario["means"])
        for panel in range(OUTER_PANELS):
            seed = BASE_SEED + scenario_index * 100_000 + panel
            data = _draw_panel(scenario, seed)
            sample_means = data.mean(axis=0)
            input_valid = bool(np.all(np.isfinite(sample_means)) and np.all(sample_means > 0.0))
            bootstrap_by_length: dict[int, np.ndarray] = {}
            injected_by_length: dict[int, dict[float, tuple[np.ndarray, int]]] = {}
            natural_invalid_by_length: dict[int, int] = {}
            if input_valid:
                for length in BLOCK_LENGTHS:
                    estimates = _bootstrap_estimates(
                        data, length,
                        BASE_SEED + 10_000_000 + scenario_index * 1_000_000
                        + panel * 100 + length,
                    )
                    bootstrap_by_length[length] = estimates
                    natural_invalid_by_length[length] = int(np.count_nonzero(~np.isfinite(estimates)))
                    injected_by_length[length] = _inject_nested_failures(
                        estimates,
                        BASE_SEED + 20_000_000 + scenario_index * 1_000_000
                        + panel * 100 + length,
                    )

            for fraction in INJECTED_FAILURE_FRACTIONS:
                for method in methods:
                    method_intervals: list[dict[str, Any]] = []
                    natural_invalid = injected_invalid = total_invalid = planned_inner = 0
                    if input_valid:
                        for length in BLOCK_LENGTHS:
                            masked, injected = injected_by_length[length][fraction]
                            interval = _evaluate_interval(masked, method)
                            method_intervals.append(interval)
                            planned_inner += interval["planned_draws"]
                            natural_invalid += natural_invalid_by_length[length]
                            injected_invalid += injected
                            total_invalid += interval["invalid_draws"]
                            block_rows.append({
                                "scenario": scenario_name,
                                "panel": panel,
                                "injected_failure_fraction": fraction,
                                "block_length": length,
                                "method": method,
                                "natural_log_invalid_draws": natural_invalid_by_length[length],
                                "injected_invalid_draws": injected,
                                "planned_draws": interval["planned_draws"],
                                "valid_draws": interval["valid_draws"],
                                "invalid_draws_total": interval["invalid_draws"],
                                "invalid_fraction_total": interval["invalid_fraction"],
                                "lower": interval["lower"],
                                "upper": interval["upper"],
                                "halfwidth": interval["halfwidth"],
                                "status": interval["status"],
                            })
                    hull = (_hull_interval(method_intervals) if input_valid else {
                        "status": "FAILED_NONPOSITIVE_PANEL_MEAN", "lower": None,
                        "upper": None, "halfwidth": None, "emits_interval": False,
                    })
                    covered = bool(
                        input_valid and hull["emits_interval"]
                        and hull["lower"] <= truth <= hull["upper"]
                    )
                    if not input_valid:
                        outer_valid, outer_failed, outer_abstained = 0, 1, 0
                    elif hull["emits_interval"]:
                        outer_valid, outer_failed, outer_abstained = 1, 0, 0
                    else:
                        outer_valid, outer_failed, outer_abstained = 0, 0, 1
                    panel_rows.append({
                        "scenario": scenario_name,
                        "panel": panel,
                        "method": method,
                        "injected_failure_fraction": fraction,
                        "outer_planned": 1,
                        "outer_valid": outer_valid,
                        "outer_failed": outer_failed,
                        "outer_abstained": outer_abstained,
                        "input_sample_means_positive": input_valid,
                        "true_creutz": truth,
                        "hull_lower": hull["lower"],
                        "hull_upper": hull["upper"],
                        "hull_halfwidth": hull["halfwidth"],
                        "hull_emitted": hull["emits_interval"],
                        "covered_if_emitted": covered,
                        "natural_log_invalid_draws_all_L": natural_invalid,
                        "injected_invalid_draws_all_L": injected_invalid,
                        "invalid_draws_total_all_L": total_invalid,
                        "inner_planned_draws_all_L": planned_inner,
                        "hull_status": hull["status"],
                    })
    return panel_rows, block_rows


def _summarize(panel_rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    summary = []
    for scenario in SCENARIOS:
        for fraction in INJECTED_FAILURE_FRACTIONS:
            for method in ("valid_only_linear", "worst_completion"):
                group = [row for row in panel_rows if row["scenario"] == scenario
                         and row["injected_failure_fraction"] == fraction
                         and row["method"] == method]
                planned = len(group)
                valid = sum(row["outer_valid"] for row in group)
                failed = sum(row["outer_failed"] for row in group)
                abstained = sum(row["outer_abstained"] for row in group)
                covered = sum(row["covered_if_emitted"] for row in group)
                coverage = covered / valid if valid else None
                interval = _wilson(covered, valid)
                widths = [float(row["hull_halfwidth"]) for row in group
                          if row["hull_emitted"]]
                input_valid_panels = planned - failed
                inner_planned = sum(row["inner_planned_draws_all_L"] for row in group)
                inner_invalid = sum(row["invalid_draws_total_all_L"] for row in group)
                summary.append({
                    "scenario": scenario,
                    "method": method,
                    "injected_failure_fraction": fraction,
                    "outer_planned": planned,
                    "outer_valid": valid,
                    "outer_failed": failed,
                    "outer_abstained": abstained,
                    "outer_coverage_conditional_on_emitted": coverage,
                    "coverage_wilson95_low": interval[0] if interval else None,
                    "coverage_wilson95_high": interval[1] if interval else None,
                    "emission_yield": valid / planned if planned else None,
                    "median_emitted_hull_halfwidth": float(np.median(widths)) if widths else None,
                    "inner_planned_draws": inner_planned,
                    "inner_invalid_draws": inner_invalid,
                    "inner_invalid_fraction": inner_invalid / inner_planned if inner_planned else None,
                    "input_valid_panels": input_valid_panels,
                    "alpha": ALPHA,
                    "invalid_fraction_gate": INVALID_FRACTION_MAX,
                    "halfwidth_gate": HALFWIDTH_TARGET,
                })
    return summary


def _plot(path: Path, rows: list[dict[str, Any]]) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 8.0), constrained_layout=True)
    colors = {"valid_only_linear": "#3569a8", "worst_completion": "#c2602f"}
    for scenario_index, scenario in enumerate(SCENARIOS):
        coverage_ax, yield_ax = axes[scenario_index]
        for method in ("valid_only_linear", "worst_completion"):
            subset = [row for row in rows if row["scenario"] == scenario
                      and row["method"] == method]
            subset.sort(key=lambda row: row["injected_failure_fraction"])
            x = np.asarray([100.0 * row["injected_failure_fraction"] for row in subset])
            coverage = np.asarray([
                np.nan if row["outer_coverage_conditional_on_emitted"] is None
                else row["outer_coverage_conditional_on_emitted"] for row in subset
            ])
            low = np.asarray([
                np.nan if row["coverage_wilson95_low"] is None else row["coverage_wilson95_low"]
                for row in subset
            ])
            high = np.asarray([
                np.nan if row["coverage_wilson95_high"] is None else row["coverage_wilson95_high"]
                for row in subset
            ])
            valid = np.isfinite(coverage)
            if np.any(valid):
                coverage_ax.errorbar(
                    x[valid], coverage[valid],
                    yerr=[coverage[valid] - low[valid], high[valid] - coverage[valid]],
                    marker="o", capsize=3, color=colors[method], label=method,
                )
            yields = np.asarray([row["emission_yield"] for row in subset], dtype=float)
            yield_ax.plot(x, yields, marker="o", color=colors[method], label=method)
        coverage_ax.axhline(1.0 - ALPHA, color="#333333", linestyle="--",
                            label="nominal 97.5%")
        coverage_ax.set_ylim(0.0, 1.02)
        coverage_ax.set_xlabel("independent injected draw failures (%)")
        coverage_ax.set_ylabel("coverage among emitted MBB hulls")
        coverage_ax.set_title(f"{scenario}: coverage (Wilson 95% MC interval)")
        yield_ax.axhline(1.0, color="#777777", linewidth=0.8, alpha=0.5)
        yield_ax.set_ylim(0.0, 1.02)
        yield_ax.set_xlabel("independent injected draw failures (%)")
        yield_ax.set_ylabel("fraction of planned panels emitting")
        yield_ax.set_title(f"{scenario}: emission yield")
        for ax in (coverage_ax, yield_ax):
            ax.grid(alpha=0.25)
            ax.legend(fontsize=8)
    fig.suptitle("C-lane MBB invalid-draw pilot: valid-only vs worst completion")
    fig.savefig(path, dpi=170)
    plt.close(fig)


def build(output: str | Path = DEFAULT_OUT) -> Path:
    out = Path(output)
    if out.exists():
        raise FileExistsError(f"refusing to overwrite existing pilot: {out}")
    out.mkdir(parents=True)
    protocol = {
        "schema": "wilson-c-lane-invalid-completion-mbb-pilot-v1",
        "status": "SYNTHETIC_SCREEN_NOT_A_CALIBRATION_CERTIFICATE",
        "seed": BASE_SEED,
        "outer_panels_per_scenario": OUTER_PANELS,
        "planned_outer_panels": OUTER_PANELS * len(SCENARIOS),
        "n_configurations": N_CONFIG,
        "burn_in": BURN_IN,
        "bootstrap_draws_per_evaluable_panel_and_length": BOOTSTRAP_DRAWS,
        "block_lengths": list(BLOCK_LENGTHS),
        "injected_failure_fractions": list(INJECTED_FAILURE_FRACTIONS),
        "alpha": ALPHA,
        "invalid_fraction_gate": INVALID_FRACTION_MAX,
        "halfwidth_gate": HALFWIDTH_TARGET,
        "dgp": SCENARIOS,
        "primary_comparison": "same MBB estimates, same nested injected-failure masks, valid-only linear quantiles vs planned order ranks with invalid=-infinity/+infinity",
        "outer_denominators": "each scenario/method/mask has 120 planned panels partitioned into valid emitted intervals, failed nonpositive sample means, and abstained gate failures",
        "scope": "CPU synthetic Markov AR(1) panels only; no Wilson raw loops, no sealed split, no GPU/QUDA",
    }
    _write_json(out / "protocol.json", protocol)
    panel_rows, block_rows = _panel_rows()
    summary = _summarize(panel_rows)
    _write_csv(out / "panel_results.csv", panel_rows)
    _write_csv(out / "blocklength_results.csv", block_rows)
    _write_csv(out / "scenario_summary.csv", summary)
    _write_json(out / "summary.json", {
        "status": "PILOT_SCREEN_ONLY_NOT_PRIMARY_CALIBRATION",
        "outer_denominator_per_scenario_method_failure_cell": {
            "planned": OUTER_PANELS,
            "partition_identity": "valid_emitted + failed_nonpositive_original_mean + abstained_gate_failure = planned",
            "note": "exact valid/failed/abstained counts are recorded for every scenario, injection rate, and method in scenario_summary.csv",
        },
        "scenario_summary": summary,
        "limitation": "120 panels per DGP and only two Gaussian AR(1) strata cannot establish nominal coverage; no broad tail, omitted-path, or production-chain calibration is claimed",
    })
    _plot(out / "coverage_and_yield.png", summary)
    source_hashes = {name: _sha(path.read_bytes()) for name, path in _SOURCE_PATHS.items()}
    _write_json(out / "source_hashes.json", source_hashes)
    readme = """# C-lane invalid-draw MBB pilot

This independent-seed CPU screen compares valid-only linear quantiles with the worst-completion order interval using the **same** circular MBB draws at frozen `L={2,5,10}`. It uses `B=10,000` draws, `alpha=0.025`, invalid-fraction gate `1%`, and half-width gate `0.02`. Nested injected failures are value-independent; the near-zero loop scenario also creates natural log-invalid bootstrap draws.

Run contract: **goal** compare invalid-draw handling under two synthetic Markov strata; **inputs** fixed-seed four-feature AR(1) panels and no Wilson data; **deliverable** per-L intervals, outer coverage/yield, denominator ledger, and figure; **done when** all scenario/method/failure cells satisfy `planned = valid + failed + abstained`, outputs are hashed, and the pilot remains explicitly non-certifying.

The left chart reports empirical coverage among emitted MBB hulls with Wilson 95% Monte Carlo intervals. The right chart reports the fraction of all planned outer panels that emitted an interval. In each outer panel, nonpositive original sample means count as failed; a source-valid panel that fails any component/hull gate counts as abstained. `panel_results.csv` records the outer `planned/valid/failed/abstained` partition for each scenario, failure rate, and method. `blocklength_results.csv` keeps each L and its inner planned/valid/invalid draw counts.

![Coverage and yield](coverage_and_yield.png)

Text flow: `independent AR(1) panel -> same circular MBB draws for L=2/5/10 -> nested independent failure masks -> valid-only quantile vs planned worst-completion ranks -> per-L invalid/precision gates -> L hull -> outer planned/valid/failed/abstained and coverage/yield`.

This is **not** a calibration certificate: it has only 120 panels per DGP, two Gaussian strata, and an injected failure mechanism in addition to natural log-invalid draws. It does not establish coverage for real Wilson loops, the updater, the `L={2,5,10}` family generally, or the frozen C primary reader. It cannot promote `physical_score`; C/F remain `NOT_READY/UNCERTIFIED`, sealed inputs stay closed, and no GPU/QUDA was used. The current primary reader and protocol are unchanged.

Reproduce from the repository root with `python -m tasks.wilson_loop.c_lane_invalid_completion_mbb_pilot`.
"""
    (out / "README.md").write_text(readme, encoding="utf-8")
    artifacts = {
        path.name: _sha(path.read_bytes()) for path in sorted(out.iterdir())
        if path.is_file() and path.name != "artifact_hashes.json"
    }
    _write_json(out / "artifact_hashes.json", artifacts)
    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    print(build(args.out))


if __name__ == "__main__":
    main()
