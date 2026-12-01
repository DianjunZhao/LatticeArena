"""Synthetic CPU diagnostic for D06 q-to-bounded-score error propagation."""
from __future__ import annotations

import hashlib
import json
import shutil
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np

from .bounded_block_risk import ARMS
from .d06_numeric_error_bound import build_q_to_score_error_bound


ROOT = Path(__file__).resolve().parents[2]
TASK = Path(__file__).resolve().parent
DEFAULT_OUT = TASK / "d06_numeric_error_bound_20261201_v1"
SOURCE_PATHS = {
    "tasks/optimize_gaussian/d06_numeric_error_bound.py": TASK / "d06_numeric_error_bound.py",
    "tasks/optimize_gaussian/d06_numeric_error_bound_diagnostic.py": TASK / "d06_numeric_error_bound_diagnostic.py",
    "tasks/optimize_gaussian/bounded_block_risk.py": TASK / "bounded_block_risk.py",
    "tasks/optimize_gaussian/bounded_block_risk_iut.py": TASK / "bounded_block_risk_iut.py",
    "tasks/optimize_gaussian/risk_statistics.py": TASK / "risk_statistics.py",
    "tasks/optimize_gaussian/contract.py": TASK / "contract.py",
}


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _jsonable(value: Any) -> Any:
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, dict):
        return {str(key): _jsonable(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable(item) for item in value]
    return value


def _scenario_inputs(q_values: object, *, ulps: int) -> dict[str, np.ndarray]:
    q = np.asarray(q_values, dtype=np.float64).reshape(1, len(ARMS), 4)
    a = np.broadcast_to(np.asarray([1.0, 0.5, 2.0])[None, :, None], q.shape).copy()
    f0 = np.broadcast_to(np.asarray([1.0, 2.0, 0.25, 0.5])[None, None, :], q.shape).copy()
    c = q * a * f0
    c_lo = c.copy()
    c_hi = c.copy()
    for _ in range(ulps):
        c_lo = np.nextafter(c_lo, -np.inf)
        c_hi = np.nextafter(c_hi, np.inf)
    c_bounds = np.stack((c_lo, c_hi), axis=-1)
    a_bounds = np.repeat(a[..., None], 2, axis=-1)
    f0_bounds = np.repeat(f0[..., None], 2, axis=-1)
    return {
        "c_bounds": c_bounds,
        "a_bounds": a_bounds,
        "f0_bounds": f0_bounds,
        "nominal_q": q,
    }


def _run_scenario(name: str, q_values: object, *, ulps: int,
                  failure_arms: tuple[int, ...] = ()) -> dict[str, Any]:
    inputs = _scenario_inputs(q_values, ulps=ulps)
    failures = np.zeros((1, len(ARMS)), dtype=bool)
    failures[0, list(failure_arms)] = True
    result = build_q_to_score_error_bound(
        **inputs, arm_failure_mask=failures,
    )
    if result["status"] != "CONDITIONAL_Q_TO_SCORE_ERROR_BOUND_DERIVED":
        raise AssertionError(f"unexpected abstention in {name}: {result['status']}")
    score = result["score_error_bound"]
    return {
        "name": name,
        "status": result["status"],
        "ulps_each_side_on_c": ulps,
        "failure_arms": [ARMS[index] for index in failure_arms],
        "epsilon_num": score["epsilon_num"],
        "epsilon_num_exact_fraction": score["epsilon_num_exact_fraction"],
        "global_lipschitz_plus_evaluation_error_upper": score[
            "global_lipschitz_plus_evaluation_error_upper"
        ],
        "denominators": score["denominators"],
        "worst_block_index": score["worst_block_index"],
        "worst_arm": score["worst_arm"],
        "input_hashes": score["input_hashes"],
        "source_hashes": score["source_hashes"],
        "inputs": {name: value.tolist() for name, value in inputs.items()},
        "failure_mask": failures.tolist(),
        "q_interval_bounds": result["q_interval_derivation"]["q_interval_bounds"].tolist(),
        "q_interval_exact_fractions": result["q_interval_derivation"][
            "q_interval_exact_fractions"
        ],
        "score_interval_rows": score["score_interval_rows"],
        "q_interval_enclosure_verified": False,
        "input_bytes_authenticated": False,
    }


def _plot(scenarios: list[dict[str, Any]], denominator_case: dict[str, Any], path: Path) -> None:
    names = [row["name"].replace("_", "\n") for row in scenarios]
    eps = np.asarray([row["epsilon_num"] for row in scenarios], dtype=float)
    lip = np.asarray([
        row["global_lipschitz_plus_evaluation_error_upper"] for row in scenarios
    ], dtype=float)
    floor = 1.0e-20
    x = np.arange(len(scenarios), dtype=float)
    width = 0.34
    fig, (ax, flow) = plt.subplots(
        1, 2, figsize=(13.2, 5.2), gridspec_kw={"width_ratios": [1.4, 1.0]},
    )
    ax.bar(x - width / 2, np.maximum(eps, floor), width,
           color="#247a65", label=r"direct exact-image $\epsilon_{num}$")
    ax.bar(x + width / 2, np.maximum(lip, floor), width,
           color="#4d78a8", alpha=0.85, label="2-Lipschitz + eval check")
    ax.set_yscale("log")
    ax.set_xticks(x, names)
    ax.set_ylabel("absolute per-arm/block score error cap")
    ax.set_title("Conditional bounds from synthetic operand boxes")
    ax.grid(axis="y", which="both", alpha=0.22)
    ax.legend(fontsize=8, loc="upper left")
    for index, value in enumerate(eps):
        ax.annotate("0" if value == 0 else f"{value:.1e}",
                    (x[index] - width / 2, max(value, floor)),
                    xytext=(0, 4), textcoords="offset points", ha="center", fontsize=8)
    ax.text(
        0.02, 0.02,
        "Zero bars are plotted at 1e-20 for log display only.",
        transform=ax.transAxes, fontsize=8, color="#444444",
    )
    flow.axis("off")
    flow.set_title("Text diagnostic: gate behavior", pad=10)
    flow.text(
        0.02, 0.83,
        "C, A, f0 endpoint boxes\n"
        "        ↓ exact dyadic corners\n"
        "q = C / (A f0), outward binary64\n"
        "        ↓ exact Fraction loss image\n"
        "ell(q) = min((q−1)², 1), average t=2…5\n"
        "        ↓ compare with stored binary64 score\n"
        "epsilon_num = max arm/block absolute error",
        va="top", fontsize=10, family="monospace", linespacing=1.5,
        bbox={"boxstyle": "round,pad=0.6", "facecolor": "#f4f6f8", "edgecolor": "#b8c2cc"},
    )
    flow.text(
        0.02, 0.22,
        "Denominator control: " + denominator_case["status"] + "\n"
        "A lower endpoint = 0 ⇒ whole batch abstains; epsilon_num = null.\n"
        "Synthetic boxes do not authenticate production operands.",
        va="top", fontsize=9, color="#7d2a2a",
        bbox={"boxstyle": "round,pad=0.5", "facecolor": "#fff5f3", "edgecolor": "#d9aaa3"},
    )
    fig.suptitle("D06 numerical-error propagation (CPU method diagnostic)", fontsize=14)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(path, dpi=180)
    plt.close(fig)


def build(output: str | Path = DEFAULT_OUT) -> dict[str, Any]:
    out = Path(output)
    out.mkdir(parents=True, exist_ok=False)
    smooth = [
        [1.05, 1.10, 0.95, 1.20],
        [1.03, 1.09, 0.98, 1.17],
        [1.08, 1.13, 0.93, 1.25],
    ]
    near_one = [
        [1.0 + 1e-12, 1.0 - 1e-12, 1.0 + 2e-12, 1.0 - 2e-12],
        [1.0 + 3e-12, 1.0 - 3e-12, 1.0 + 4e-12, 1.0 - 4e-12],
        [1.0 + 5e-12, 1.0 - 5e-12, 1.0 + 6e-12, 1.0 - 6e-12],
    ]
    clipped = [
        [2.5, 3.0, 2.25, 4.0],
        [2.125, 2.5, 3.5, 5.0],
        [2.75, 2.375, 4.5, 6.0],
    ]
    scenarios = [
        _run_scenario("smooth_interior", smooth, ulps=8),
        _run_scenario("near_one", near_one, ulps=32),
        _run_scenario("clipping_plateau", clipped, ulps=16),
        _run_scenario("failure_override", smooth, ulps=8, failure_arms=(0,)),
    ]

    denominator_inputs = _scenario_inputs(smooth, ulps=8)
    denominator_inputs["a_bounds"][0, 0, 0, 0] = 0.0
    denominator_result = build_q_to_score_error_bound(**denominator_inputs)
    denominator_case = {
        "name": "denominator_box_crosses_zero",
        "status": denominator_result["status"],
        "epsilon_num": denominator_result["epsilon_num"],
        "planned_ratio_entries": 12,
        "valid_ratio_entries": 0,
        "failed_ratio_entries": 0,
        "abstained_ratio_entries": 12,
        "a_bounds": denominator_inputs["a_bounds"].tolist(),
    }
    if denominator_case["status"] != "ABSTAIN_DENOMINATOR_BOX_NOT_STRICTLY_POSITIVE":
        raise AssertionError("denominator-crossing control did not abstain")

    for name, path in SOURCE_PATHS.items():
        snapshot = out / ("snapshot_" + Path(name).name)
        shutil.copyfile(path, snapshot)
    _plot(scenarios, denominator_case, out / "numeric_error_bound_diagnostic.png")

    denominator = {
        "scenario_calls": {
            "planned": len(scenarios) + 1,
            "valid": len(scenarios),
            "failed": 0,
            "abstained": 1,
            "unit": "one constructed method-diagnostic scenario",
        },
        "score_cells": {
            "planned": sum(row["denominators"]["planned_arm_block_scores"] for row in scenarios),
            "scored": sum(row["denominators"]["valid"] for row in scenarios),
            "failed_score_overrides": sum(row["denominators"]["failed_score_overrides"] for row in scenarios),
            "abstained": sum(row["denominators"]["abstained"] for row in scenarios),
            "unit": "one arm-by-macroblock bounded score; failed optimizer outcomes are valid scored outcomes fixed to 1",
        },
        "q_operand_cells": {
            "planned": len(scenarios) * 3 * 4,
            "valid": len(scenarios) * 3 * 4,
            "failed": 0,
            "abstained": 0,
            "unit": "one arm-by-time C/A/f0 operand box across non-abstaining scenarios",
        },
        "denominator_probe_ratio_entries": {
            "planned": denominator_case["planned_ratio_entries"],
            "valid": denominator_case["valid_ratio_entries"],
            "failed": denominator_case["failed_ratio_entries"],
            "abstained": denominator_case["abstained_ratio_entries"],
            "unit": "one q ratio operand box",
        },
        "physical_measurements": 0,
    }
    protocol = {
        "schema": "optimize-d06-numeric-error-bound-diagnostic-v1",
        "status": "SYNTHETIC_CONDITIONAL_CPU_DIAGNOSTIC_ONLY",
        "data_access": "constructed operand boxes only; no gauge data, solver output, GPU, or sealed IDs",
        "score_map": "ell(q)=min((q-1)^2,1); one block averages t=(2,3,4,5); algorithm failure score is exactly 1",
        "ratio_map": "q=C/(A*f0), matching risk_statistics.py and contract.py; operand boxes are synthetic",
        "formula": [
            "For A-,f0->0, D=[A-*f0-, A+*f0+] and q endpoints are extrema of the four exact Fraction corners C±/D±.",
            "For q interval [l,u], ell lower is 0 if l<=1<=u, else min(ell(l),ell(u)); ell upper is 1 if l<=0 or u>=2, else max(ell(l),ell(u)).",
            "Average exact per-time loss intervals within each planned block; epsilon_num is the maximum outward-rounded absolute distance from the stored binary64 score to its exact interval.",
            "The independent check uses ell's global 2-Lipschitz bound: 0.5*sum_t max(|q-l|,|u-q|) plus the observed score-evaluation error.",
        ],
        "scenarios": scenarios,
        "denominator_crossing_probe": denominator_case,
        "denominators": denominator,
        "source_hashes": {name: _sha256(path) for name, path in SOURCE_PATHS.items()},
        "premises_and_limits": [
            "The exact q and score image is valid only if each supplied C/A/f0 box encloses the exact operands used for the target observation.",
            "Independent boxes deliberately ignore operand correlations and can be conservative; no source bytes or interval-generation receipt is authenticated here.",
            "The nominal q matrix must be the exact matrix passed to bounded_block_scores; the source and map hashes identify code but do not prove runtime provenance.",
            "This epsilon_num covers the q-to-bounded-block-score map only; IUT contrast/reduction float64 margins and statistical coverage remain separate.",
            "The diagnostic does not construct or authorize a production numerical-error receipt; all physical scores remain null.",
        ],
        "physical_score": None,
        "certified": False,
    }
    (out / "protocol.json").write_text(json.dumps(protocol, indent=2, sort_keys=True) + "\n")
    (out / "scenario_results.csv").write_text(
        "scenario,status,epsilon_num,lipschitz_eval_upper,failed_score_overrides,abstained\n"
        + "".join(
            f"{row['name']},{row['status']},{row['epsilon_num']:.17g},"
            f"{row['global_lipschitz_plus_evaluation_error_upper']:.17g},"
            f"{row['denominators']['failed_score_overrides']},{row['denominators']['abstained']}\n"
            for row in scenarios
        )
        + f"{denominator_case['name']},{denominator_case['status']},,,0,{denominator_case['abstained_ratio_entries']}\n"
    )
    lines = [
        "# D06 q-to-bounded-score numerical error diagnostic",
        "",
        "**Synthetic CPU arithmetic diagnostic only.** No production measurements, gauge fields, optimizer outputs, GPU, or sealed IDs were read. `physical_score=null`; the boxes and receipts in this report do not authenticate production operands.",
        "",
        "## What the helper proves conditionally",
        "",
        "The current contracts define `q=C_theta(t)/(A_theta*f0(t))` and the bounded D06 block score as the average of `ell(q)=min((q-1)^2,1)` over `t=(2,3,4,5)`. For positive `A` and `f0` boxes, the ratio enclosure takes the exact rational extrema of the four corners `C±/(A± f0±)` and rounds endpoints outward to binary64. The loss image of each q interval is then bounded exactly with `Fraction`; clipping at 0 and 2 is handled explicitly. The code compares the stored binary64 score against the resulting block interval and takes the worst per-arm/per-block absolute error as `epsilon_num`.",
        "",
        "Independently, `ell` is globally 2-Lipschitz, so `0.5 * sum_t max(|q-l|, |u-q|)` plus the observed binary64 score-evaluation error is a looser cross-check. Every plotted direct bound is checked not to exceed that envelope. An optimizer failure remains in its assigned denominator with score exactly 1 and contributes zero arithmetic error for that override.",
        "",
        "## Scenario values",
        "",
        "|Scenario|Status|epsilon_num|2-Lipschitz + evaluation check|failed score overrides|planned/scored/failed override/abstained cells|",
        "|---|---|---:|---:|---:|---|",
    ]
    for row in scenarios:
        d = row["denominators"]
        lines.append(
            f"|{row['name']}|{row['status']}|{row['epsilon_num']:.6g}|"
            f"{row['global_lipschitz_plus_evaluation_error_upper']:.6g}|"
            f"{d['failed_score_overrides']}|{d['planned_arm_block_scores']}/{d['valid']}/{d['failed_score_overrides']}/{d['abstained']}|"
        )
    lines.extend([
        f"|{denominator_case['name']}|{denominator_case['status']}|null|n/a|0|"
        f"{denominator_case['planned_ratio_entries']}/{denominator_case['valid_ratio_entries']}/{denominator_case['failed_ratio_entries']}/{denominator_case['abstained_ratio_entries']} ratio boxes|",
        "",
        "![D06 numerical error bars and abstention flow](numeric_error_bound_diagnostic.png)",
        "",
        "The smooth and near-one cases probe sensitivity where the loss changes most; the clipping case stays above q=2 so its loss is identically one; the failure case checks the predeclared maximum-score override. If any operand denominator interval includes zero, the helper abstains for the whole submitted batch rather than reporting a partial maximum. The diagnostic has scenario-call planned/valid/failed/abstained = `5/4/0/1`; q-operand-box planned/valid/failed/abstained = `48/48/0/0`; score-cell planned/scored/failed-optimizer-outcome/abstained = `12/12/1/0`; physical measurement count = `0`.",
        "",
        "## Exact scope boundary",
        "",
        "The helper closes the conditional map `reviewed operand boxes -> outward q boxes -> exact bounded-loss image -> epsilon_num`; it does not prove the boxes contain the values produced by the evaluator. A production receipt still needs immutable raw `C`, `A`, and independent-reference `f0` bytes per configuration/time/arm, ratio and score-function source hashes, paired macroblock IDs, failure/recovery denominator, and an independently reviewed enclosure-generation method. The error margin for the IUT's later contrast/reduction arithmetic remains separate. If any `A` or `f0` lower bound is nonpositive, emit no epsilon and keep the IUT abstained. D06 and the full Optimize result remain `NOT_READY/UNCERTIFIED`, `physical_score=null`, sealed data closed.",
        "",
        "The code flow is: `immutable C/A/f0 bytes -> independently reviewed outward boxes -> this exact interval helper -> receipt bound to q/map/score/IUT sources and arm/block IDs -> IUT decision`; only the middle arithmetic segment is demonstrated by this synthetic report.",
        "",
    ])
    (out / "README.md").write_text("\n".join(lines))
    artifact_names = [
        "README.md", "protocol.json", "scenario_results.csv", "numeric_error_bound_diagnostic.png",
        *["snapshot_" + Path(name).name for name in SOURCE_PATHS],
    ]
    (out / "artifact_hashes.json").write_text(json.dumps({
        name: _sha256(out / name) for name in artifact_names
    }, indent=2, sort_keys=True) + "\n")
    return protocol


if __name__ == "__main__":
    result = build()
    print(json.dumps({
        "output": str(DEFAULT_OUT),
        "status": result["status"],
        "denominators": result["denominators"],
    }, indent=2))
