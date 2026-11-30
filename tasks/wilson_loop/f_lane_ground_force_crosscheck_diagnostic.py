"""Constructed CPU controls for the F ground-force cross-check algebra."""
from __future__ import annotations

import csv
import hashlib
import json
import math
from pathlib import Path
from typing import Any

import numpy as np

from .f_lane_ground_force_crosscheck import (
    CORNER_ORDER,
    TRACE_NORMALIZATION,
    finite_t_creutz_ground_force_crosscheck,
)


ROOT = Path(__file__).resolve().parents[2]
TASK_DIR = Path(__file__).resolve().parent
DEFAULT_OUT = TASK_DIR / "f_lane_ground_force_crosscheck_20261130_v2"
SIGNS = np.asarray([-1.0, 1.0, 1.0, -1.0])
U2, U3 = 0.31, 0.44
A2, A3 = 1.8, 1.4
TRUE_FORCE = U3 - U2
SOURCE_PATHS = (
    "tasks/wilson_loop/f_lane_ground_force_crosscheck.py",
    "tasks/wilson_loop/f_lane_ground_force_crosscheck_diagnostic.py",
    "tasks/wilson_loop/ground_state_bound.py",
)


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _ground_means(amplitude_time_shift: float = 0.0) -> np.ndarray:
    # Order W25,W26,W35,W36; optional shift changes only A0(R=2,T=6).
    return np.asarray([
        A2 * math.exp(-U2 * 5),
        A2 * (1.0 + amplitude_time_shift) * math.exp(-U2 * 6),
        A3 * math.exp(-U3 * 5),
        A3 * math.exp(-U3 * 6),
    ])


def _meta(**overrides) -> dict[str, Any]:
    path_hash = hashlib.sha256(b"synthetic paired saved path").hexdigest()
    values = {
        "corner_order": CORNER_ORDER,
        "kernel_ids": ("spatial_stout_rho0.10_n5",) * 4,
        "trace_normalization_ids": (TRACE_NORMALIZATION,) * 4,
        "path_sha256_by_corner": (path_hash,) * 4,
        "finite_t_estimator_ids": ("same_path_corner_means_v1",) * 4,
        "contamination_estimator_ids": ("same_path_corner_means_v1",) * 4,
        "nt_pairs_by_corner": ((16, 32),) * 4,
    }
    values.update(overrides)
    return values


def _call(means: np.ndarray, q: np.ndarray, u: np.ndarray,
          finite_t_interval: list[float] | None = None, **meta) -> dict[str, Any]:
    if finite_t_interval is not None:
        interval = finite_t_interval
    elif np.any(np.asarray(means) <= 0.0):
        interval = [0.0, 1.0]
    else:
        chi = float(np.dot(SIGNS, np.log(means)))
        interval = [chi - 0.001, chi + 0.001]
    return finite_t_creutz_ground_force_crosscheck(
        means,
        interval,
        q_upper=q,
        remainder_ratio_upper=u,
        **_meta(**meta),
    )


def build(output: Path = DEFAULT_OUT) -> dict[str, Any]:
    output.mkdir(parents=True, exist_ok=False)
    rho = np.asarray([0.0010, 0.0011, 0.0009, 0.0012])
    combined_remainder = np.asarray([0.00010, 0.00012, 0.00009, 0.00011])
    q_upper, u_upper = 2.0 * rho, 2.0 * combined_remainder
    ground = _ground_means()
    contaminated = ground * (1.0 + rho) / (1.0 - combined_remainder)
    positive = _call(contaminated, q_upper, u_upper)

    varied_amplitude = _ground_means(amplitude_time_shift=0.02)
    amplitude_case = _call(varied_amplitude, np.zeros(4), np.zeros(4))
    try:
        finite_t_creutz_ground_force_crosscheck(
            contaminated,
            [float(np.dot(SIGNS, np.log(contaminated))) - 0.001,
             float(np.dot(SIGNS, np.log(contaminated))) + 0.001],
            q_upper=q_upper,
            remainder_ratio_upper=u_upper,
            **_meta(corner_order=("W25", "W35", "W26", "W36")),
        )
        wrong_order_status = "UNEXPECTED_ACCEPT"
    except ValueError:
        wrong_order_status = "ABSTAIN_WRONG_STENCIL_ORDER"
    mixed_kernel = _call(
        contaminated, q_upper, u_upper,
        kernel_ids=("stout", "stout", "identity", "stout"),
    )
    nonpositive = contaminated.copy()
    nonpositive[0] = 0.0
    nonpositive_result = _call(nonpositive, q_upper, u_upper)
    near_zero = contaminated.copy()
    near_zero[0] = np.nextafter(0.0, 1.0)
    near_zero_result = _call(near_zero, q_upper, u_upper, finite_t_interval=[0.0, 0.01])

    correction = positive["signed_contamination_rectangle"]
    max_shift = positive["max_absolute_contamination_shift"]
    force_lower = 0.73
    tolerance = 0.10 * force_lower
    statistical = 0.05 * force_lower
    model = 0.01 * force_lower
    other = 0.01 * force_lower
    budget_slack = tolerance - statistical - model - other - max_shift
    amplitude_bias = amplitude_case["finite_t_creutz_value"] - TRUE_FORCE
    joint_fit_interval = [TRUE_FORCE - 0.002, TRUE_FORCE + 0.002]
    positive_joint_fit_overlap = not (
        positive["ground_force_interval"][1] < joint_fit_interval[0]
        or positive["ground_force_interval"][0] > joint_fit_interval[1]
    )
    amplitude_joint_fit_overlap = not (
        amplitude_case["ground_force_interval"][1] < joint_fit_interval[0]
        or amplitude_case["ground_force_interval"][0] > joint_fit_interval[1]
    )
    amplitude_crosscheck_excludes_truth = not (
        amplitude_case["ground_force_interval"][0] <= TRUE_FORCE
        <= amplitude_case["ground_force_interval"][1]
    )

    cases = [
        {
            "scenario": "positive_matched_spectrum",
            "status": positive["status"],
            "finite_t_chi": positive["finite_t_creutz_value"],
            "ground_force_interval": positive["ground_force_interval"],
            "illustrative_joint_fit_interval": joint_fit_interval,
            "crosscheck_overlaps_joint_fit": positive_joint_fit_overlap,
            "correction_rectangle": correction,
            "physical_case_denominator": "1/1/0/0",
        },
        {
            "scenario": "time_dependent_A0_negative_control",
            "status": "MODEL_ASSUMPTION_VIOLATION_EXPOSED",
            "finite_t_chi": amplitude_case["finite_t_creutz_value"],
            "ground_force_interval": amplitude_case["ground_force_interval"],
            "illustrative_joint_fit_interval": joint_fit_interval,
            "crosscheck_overlaps_joint_fit": amplitude_joint_fit_overlap,
            "bias_from_true_force": amplitude_bias,
            "crosscheck_excludes_true_force": amplitude_crosscheck_excludes_truth,
            "physical_case_denominator": "1/1/0/0",
        },
        {
            "scenario": "wrong_stencil_negative_control",
            "status": wrong_order_status,
            "physical_case_denominator": "1/0/0/1",
        },
        {
            "scenario": "mixed_kernel_negative_control",
            "status": mixed_kernel["status"],
            "physical_case_denominator": "1/0/0/1",
        },
        {
            "scenario": "nonpositive_corner_negative_control",
            "status": nonpositive_result["status"],
            "physical_case_denominator": "1/0/0/1",
        },
        {
            "scenario": "subnormal_corner_interval_consistency_negative_control",
            "status": near_zero_result["status"],
            "finite_t_point": near_zero_result["finite_t_creutz_value"],
            "supplied_finite_t_interval": [0.0, 0.01],
            "physical_case_denominator": "1/0/0/1",
        },
    ]
    summary = {
        "schema": "wilson-f-ground-force-crosscheck-diagnostic-v2",
        "status": "SYNTHETIC_METHOD_DIAGNOSTIC_ONLY",
        "true_ground_force": TRUE_FORCE,
        "corner_order": list(CORNER_ORDER),
        "signs": SIGNS.astype(int).tolist(),
        "formula": {
            "finite_t_minus_ground_force": "[-b25-b36, b26+b35]",
            "ground_force_interval": "[chi_L-(b26+b35), chi_U+(b25+b36)]",
            "b_i": "log(1+q_U,i)-log(1-u_U,i), where u_U bounds combined thermal/mixed H/D",
        },
        "coverage_budget_contract": {
            "ground_crosscheck_failure_probability": "at most alpha_finite_t_interval + alpha_contamination_event",
            "joint_fit_overlap": "descriptive only; using an intersection as confirmatory must also include alpha_joint_fit and preserve the preallocated F familywise budget",
            "statistical_independence_assumed": False,
            "alpha_values_supplied": False,
        },
        "cases": cases,
        "illustrative_budget_only": {
            "force_reference_lower": force_lower,
            "total_tolerance_fraction": 0.10,
            "statistical_fraction": 0.05,
            "model_fraction": 0.01,
            "other_contamination_fraction": 0.01,
            "max_signed_rectangle_shift": max_shift,
            "remaining_slack": budget_slack,
            "passes": budget_slack >= 0.0,
        },
        "scenario_denominator": {
            "planned": len(cases), "valid": 2, "failed": 0,
            "abstained": len(cases) - 2,
            "meaning": "deterministic constructed formula/control cases",
        },
        "physical_evidence_denominator": {
            "planned": 1, "valid": 0, "failed": 0, "abstained": 1,
            "reason": "no matched Nt matrices, contamination coverage, positive force receipt, or independent review",
        },
        "physical_score": None,
        "lane_status": "GROUND_STATE_FORCE_UNCERTIFIED",
    }
    with (output / "scenario_results.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=["scenario", "status", "crosscheck_overlaps_joint_fit", "physical_case_denominator"],
                                lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(cases)
    protocol = {
        **summary,
        "source_hashes": {relative: _sha(ROOT / relative) for relative in SOURCE_PATHS},
        "interpretation": [
            "The synthetic positive case verifies the signed rectangle by construction, not a spectral contamination receipt.",
            "A time-dependent ground-state amplitude violates exact cancellation and the resulting interval excludes the known toy truth.",
            "Kernel, corner order, trace normalization, saved path, estimator, or Nt mismatch must abstain.",
            "A subnormal positive corner with a finite-T interval that excludes its computed point must abstain; no arbitrary positive cutoff is introduced.",
            "The budget slack uses declared illustrative fractions and is not an accepted production tolerance decision.",
        ],
    }
    (output / "protocol.json").write_text(json.dumps(protocol, indent=2, sort_keys=True) + "\n")
    (output / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    report = [
        "# Wilson F-lane ground-state force cross-check",
        "",
        "**Constructed positive-spectrum CPU diagnostic only. No Wilson loops, matched `N_t=16/32` matrices, sealed inputs, GPU, or QUDA were read.**",
        "",
        f"Primary finite-T corner order is `{CORNER_ORDER}` with signs `(-,+,+,-)`, corresponding to `chi=log W35+log W26-log W36-log W25`. Under a common positive spectrum, `A0(R)` cancels and the exact ground-state Creutz stencil is `U0(3)-U0(2)={TRUE_FORCE:.6f}`.",
        "",
        "For each corner, `q_U` bounds the excited forward ratio and `0<=u<=u_U<1` bounds the combined thermal/mixed remainder `H/D` under one positive-trace matched-`N_t` event. The log contamination is bounded by `b=log(1+q_U)-log(1-u_U)`. The signed rectangle is `chi_T-f0 in [-b25-b36, b26+b35]`; hence a finite-T interval `[L,U]` gives the ground-state cross-check `[L-(b26+b35), U+(b25+b36)]`.",
        "",
        "|Scenario|Result|finite-T chi / diagnostic|ground-force interval / consequence|toy joint-fit interval|overlap|",
        "|---|---|---:|---|---|---|",
    ]
    report.extend([
        f"|positive matched spectrum|{positive['status']}|{positive['finite_t_creutz_value']:.6f}|{positive['ground_force_interval']}|{joint_fit_interval}|{positive_joint_fit_overlap}|",
        f"|time-dependent A0 negative control|{cases[1]['status']}|{amplitude_case['finite_t_creutz_value']:.6f}; bias={amplitude_bias:.6f}|{amplitude_case['ground_force_interval']}|{joint_fit_interval}|{amplitude_joint_fit_overlap}|",
        f"|wrong stencil|{wrong_order_status}|not evaluated|abstain before log propagation|not evaluated|False|",
        f"|mixed kernel|{mixed_kernel['status']}|not evaluated|abstain before interval propagation|not evaluated|False|",
        f"|nonpositive corner|{nonpositive_result['status']}|not evaluated|abstain before log|not evaluated|False|",
        f"|subnormal corner with inconsistent interval|{near_zero_result['status']}|not evaluated|supplied interval excludes point `{near_zero_result['finite_t_creutz_value']}`|not evaluated|False|",
        "",
        "Coverage accounting: if the finite-T Creutz interval has failure probability `alpha_T` and the same-event contamination rectangle has failure probability `alpha_contam`, the derived ground-force cross-check has failure probability at most `alpha_T + alpha_contam`. The displayed toy joint-fit overlap is descriptive only. A confirmatory intersection would also need `alpha_joint_fit` in the frozen F familywise allocation; the C lane's `.025` budget cannot be reused.",
        "",
        f"Illustrative joint-fit interval only: `{joint_fit_interval}` is a separately declared toy interval centered on the known toy truth `{TRUE_FORCE:.6f}`. The signed cross-check overlaps it for the matched-spectrum case (`{positive_joint_fit_overlap}`) and rejects it for the time-dependent-amplitude negative control (`{amplitude_joint_fit_overlap}`). This is an algebraic consistency display, not an independent fit or a statistical coverage claim.",
        "",
        f"Illustrative budget only: with `f_L={force_lower}`, total tolerance `10%`, statistical `5%`, model `1%`, and other contamination `1%`, the signed-correction envelope leaves slack `{budget_slack:.6f}`. These are constructed inputs, not the physical F-lane budget or a GO result.",
        "",
        "Text flow: `matched positive corners + fixed (-,+,+,-) stencil -> same kernel/trace/path/estimator and Nt=(16,32) check -> estimator-matched q_U/u_U -> signed contamination rectangle -> expand finite-T interval -> compare with independent joint-fit interval and force-budget remainder -> cross-check only; missing receipt => ABSTAIN`.",
        "",
        "The function only propagates caller-supplied intervals and compares metadata. SHA-shaped IDs do not prove the underlying raw bytes, simultaneous coverage, ground-state model, overlap, thermal bound, positive reference force, or review. The finite-T Creutz observable and ground-state static force remain separate estimands. Wilson C/F stay `NOT_READY/UNCERTIFIED`, F stays `GROUND_STATE_FORCE_UNCERTIFIED`, `physical_score=null`, and sealed inputs remain closed.",
        "",
    ])
    (output / "README.md").write_text("\n".join(report))
    payloads = ("README.md", "protocol.json", "summary.json", "scenario_results.csv")
    (output / "artifact_hashes.json").write_text(json.dumps({
        name: _sha(output / name) for name in payloads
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
