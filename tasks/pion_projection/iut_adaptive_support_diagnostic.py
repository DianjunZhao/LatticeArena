"""Synthetic diagram for the opt-in target-adaptive Pion IUT route."""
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

from tasks.pion_projection.bounded_block_risk_iut_adaptive_support import (
    iut_joint_markov_score_decision_adaptive_support,
)


TASK_DIR = Path(__file__).resolve().parent
ROOT = TASK_DIR.parents[1]
DEFAULT_OUT = TASK_DIR / "bounded_block_risk_iut_adaptive_support_20261201_v1"
DOMAIN = (0.1, 3.0)
SCALE_R = 2.9
N_BLOCKS = 4000
ALPHA_SCORE = 0.04
ALPHA_ANCHOR = 0.01
ALPHA_TOTAL = 0.05
GAMMA = 0.20
TV = 0.001
THRESHOLD = 0.05
TARGET_MIDPOINT = 1.55
_SOURCES = {
    "diagnostic": Path(__file__),
    "adaptive_iut": TASK_DIR / "bounded_block_risk_iut_adaptive_support.py",
    "fixed_iut": TASK_DIR / "bounded_block_risk_iut.py",
    "markov_route": TASK_DIR / "bounded_block_risk_markov_varying.py",
    "tests": ROOT / "tests/test_pion_iut_adaptive_support.py",
}


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _h(label: str) -> str:
    return hashlib.sha256(label.encode("utf-8")).hexdigest()


def _kwargs(*, valid: np.ndarray, target_interval: list[float]) -> dict[str, Any]:
    return {
        "valid_blocks": valid,
        "target_interval": target_interval,
        "prediction_domain": list(DOMAIN),
        "target_domain_policy": "coverage_interval_subset_of_domain",
        "score_scale_R": SCALE_R,
        "gamma_ps_lower": GAMMA,
        "alpha_score": ALPHA_SCORE,
        "alpha_anchor": ALPHA_ANCHOR,
        "alpha_total": ALPHA_TOTAL,
        "initial_law_mode": "post_burn_in_tv",
        "burn_in_blocks": 32,
        "initial_law_tv_bound": TV,
        "anchor_score_shift_bound": 0.0,
        "gamma_ps_lower_receipt_sha256": _h("toy-gap"),
        "dependence_evidence_receipt_sha256": _h("toy-dependence"),
        "block_chain_receipt_sha256": _h("toy-chain"),
        "initial_law_receipt_sha256": _h("toy-initial-law"),
        "anchor_shift_receipt_sha256": _h("toy-anchor-shift"),
        "score_schedule_receipt_sha256": _h("toy-base-score-schedule"),
        "target_set_coverage_receipt_sha256": _h("toy-target-set"),
        "prediction_domain_receipt_sha256": _h("toy-domain"),
        "threshold": THRESHOLD,
    }


def _run(reference: np.ndarray, candidate: np.ndarray, valid: np.ndarray,
         target_interval: list[float]) -> dict[str, Any]:
    return iut_joint_markov_score_decision_adaptive_support(
        reference,
        candidate,
        adaptive_score_map_receipt_sha256=_h(
            "synthetic-M-of-t-lambda-of-t-failure-minus-one-map-v1"
        ),
        **_kwargs(valid=valid, target_interval=target_interval),
    )


def _path(*, failures: int = 0) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    # Each comparison saturates the analytic best score M(t) at the midpoint.
    reference = np.full((N_BLOCKS, 3), DOMAIN[1], dtype=float)
    candidate = np.full((N_BLOCKS, 3), TARGET_MIDPOINT, dtype=float)
    valid = np.ones(N_BLOCKS, dtype=bool)
    if failures:
        valid[-failures:] = False
        reference[-failures:, :] = np.nan
        candidate[-failures:, :] = np.nan
    return reference, candidate, valid


def build(output: str | Path = DEFAULT_OUT) -> Path:
    out = Path(output)
    if out.exists():
        raise FileExistsError(f"refusing to overwrite existing Pion adaptive IUT report: {out}")
    out.mkdir(parents=True)

    reference, candidate, valid = _path()
    interval = [1.35, 1.75]
    interval_result = _run(reference, candidate, valid, interval)
    midpoint_result = _run(reference, candidate, valid,
                           [TARGET_MIDPOINT, TARGET_MIDPOINT])
    reference_fail, candidate_fail, valid_fail = _path(failures=40)
    failure_result = _run(reference_fail, candidate_fail, valid_fail,
                          [TARGET_MIDPOINT, TARGET_MIDPOINT])

    grid = []
    targets = np.linspace(DOMAIN[0], DOMAIN[1], 101)
    t_values = (targets - DOMAIN[0]) / (DOMAIN[1] - DOMAIN[0])
    m_values = np.maximum(t_values**2, (1.0 - t_values)**2)
    lambda_values = (1.0 + m_values) / 2.0
    raw_scores = (
        (targets[:, None, None] - reference[None, :, :]) ** 2
        - (targets[:, None, None] - candidate[None, :, :]) ** 2
    ) / SCALE_R**2
    raw_means = raw_scores.mean(axis=1)
    midpoint_row_for_profile = midpoint_result["comparisons"][0]["endpoint_bounds"][0]
    midpoint_lambda = midpoint_row_for_profile["affine_scale_lambda"]
    normalized_radius_and_tv = (
        midpoint_row_for_profile["adaptive_radius_in_original_score_units"]
        + midpoint_row_for_profile["adaptive_tv_mean_penalty_in_original_score_units"]
    ) / midpoint_lambda
    for index, target in enumerate(targets):
        for comparison in range(3):
            grid.append({
                "target": float(target),
                "t": float(t_values[index]),
                "M": float(m_values[index]),
                "lambda": float(lambda_values[index]),
                "comparison": comparison,
                "raw_planned_mean": float(raw_means[index, comparison]),
                "adaptive_lcb": float(
                    raw_means[index, comparison]
                    - lambda_values[index] * normalized_radius_and_tv
                ),
                "legacy_fixed_support_lcb": float(
                    raw_means[index, comparison] - normalized_radius_and_tv
                ),
            })
    with (out / "target_profile.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(grid[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(grid)

    fig, ax = plt.subplots(figsize=(9.0, 5.3), constrained_layout=True)
    first = [row for row in grid if row["comparison"] == 0]
    x = np.asarray([row["target"] for row in first])
    raw_mean = np.asarray([row["raw_planned_mean"] for row in first])
    adaptive = np.asarray([row["adaptive_lcb"] for row in first])
    legacy = np.asarray([row["legacy_fixed_support_lcb"] for row in first])
    ax.plot(x, raw_mean, color="#767676", linestyle=":", label="planned mean (valid scores; failures = -1)")
    ax.plot(x, legacy, color="#b55d39", label="fixed [-1,1] support LCB")
    ax.plot(x, adaptive, color="#2c73a8", linewidth=2,
            label="target-adaptive support LCB")
    ax.axhline(THRESHOLD, color="#236b45", linestyle="--",
               label=f"strict pass threshold = {THRESHOLD:.2f}")
    mid_row = min(first, key=lambda row: abs(row["target"] - TARGET_MIDPOINT))
    ax.scatter([TARGET_MIDPOINT], [mid_row["adaptive_lcb"]], color="#2c73a8", zorder=4)
    ax.annotate(f"midpoint adaptive LCB = {mid_row['adaptive_lcb']:.5f}",
                (TARGET_MIDPOINT, mid_row["adaptive_lcb"]),
                xytext=(10, -35), textcoords="offset points", fontsize=9)
    ax.set_xlabel("target mass m")
    ax.set_ylabel("pointwise lower bound (score units)")
    ax.set_title("Synthetic saturated-support path: adaptive route still misses midpoint gate")
    ax.grid(alpha=0.25)
    ax.legend(frameon=False, fontsize=8)
    fig.savefig(out / "adaptive_vs_fixed_support.png", dpi=180)
    plt.close(fig)

    midpoint_row = midpoint_result["comparisons"][0]["endpoint_bounds"][0]
    failed_midpoint_row = failure_result["comparisons"][0]["endpoint_bounds"][0]
    summary = {
        "schema": "pion-target-adaptive-iut-diagnostic-v1",
        "status": "SYNTHETIC_METHOD_DIAGNOSTIC_ONLY",
        "fixture": {
            "planned_blocks": N_BLOCKS,
            "reference_values": [DOMAIN[1], DOMAIN[1], DOMAIN[1]],
            "candidate_values": [TARGET_MIDPOINT] * 3,
            "valid_failure_case": "all planned blocks valid",
            "failure_negative_control": {"valid": int(valid_fail.sum()), "failed": int((~valid_fail).sum())},
            "domain": list(DOMAIN),
            "score_scale_R": SCALE_R,
        },
        "midpoint_best_case": {
            "target": TARGET_MIDPOINT,
            "M": midpoint_row["valid_score_support_bound_M"],
            "lambda": midpoint_row["affine_scale_lambda"],
            "raw_sample_mean": midpoint_row["raw_planned_sample_mean"],
            "legacy_fixed_support_lcb": midpoint_row["legacy_fixed_support_lcb"],
            "adaptive_lcb": midpoint_row["adaptive_lcb"],
            "strict_threshold": THRESHOLD,
            "adaptive_pass": midpoint_result["status"] == "CONDITIONAL_TARGET_ADAPTIVE_IUT_JOINT_PASS",
        },
        "one_percent_failure_negative_control": {
            "raw_sample_mean": failed_midpoint_row["raw_planned_sample_mean"],
            "adaptive_lcb": failed_midpoint_row["adaptive_lcb"],
            "status": failure_result["status"],
            "block_denominators": failure_result["block_denominators"],
        },
        "interval_case": {
            "target_interval": interval,
            "status": interval_result["status"],
            "endpoint_minima": [row["concave_envelope_minimum"] for row in interval_result["comparisons"]],
            "fixed_support_endpoint_minima": [row["legacy_fixed_support_envelope_minimum"] for row in interval_result["comparisons"]],
            "decision_denominators": interval_result["decision_denominators"],
        },
        "synthetic_scenarios": {
            "planned": 3,
            "valid": 3,
            "failed": 0,
            "abstained": 0,
            "meaning": "one interval, one midpoint, and one failure-control formula case; no random samples",
        },
        "physical_evidence_denominator": {
            "planned": 1,
            "valid": 0,
            "failed": 0,
            "abstained": 1,
            "reason": "synthetic predictions and hash-shaped receipts only; no chain, anchor, reference, or coverage bytes",
        },
        "default_route_changed": False,
        "evidence_adapter_changed": False,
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
        "formula": {
            "raw_valid_score_support": "[-M(t), M(t)] with M(t)=max(t^2,(1-t)^2)",
            "failed_planned_score": -1,
            "affine_rescaling": "z=(s+(1-M)/2)/lambda; lambda=(1+M)/2",
            "inverse_lcb": "L_s=mean(s)-lambda*(radius+2*TV)-anchor_shift",
            "concavity": "mean(s(t)) is affine; lambda(t) is convex; negative convex penalty gives a concave LCB whose interval minimum is at an endpoint",
        },
        "source_hashes": {name: _sha(path) for name, path in _SOURCES.items()},
        "artifact_names": ["README.md", "summary.json", "protocol.json", "target_profile.csv", "adaptive_vs_fixed_support.png"],
        "interpretation": [
            "The path saturates the analytic valid-score ceiling at the midpoint and is intentionally favorable to the candidate route.",
            "Even this best-case N=4000 midpoint LCB remains below the strict 0.05 threshold, consistent with the separate analytic support-feasibility screen.",
            "The random target interval decision uses the concave endpoint minimum; the plotted pointwise curve is descriptive and is not a simultaneous confidence band.",
            "The target-adaptive map is an opt-in CPU prototype only. It does not alter the fixed-support default or the evidence adapter.",
        ],
    }
    (out / "protocol.json").write_text(
        json.dumps(protocol, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    readme = [
        "# Pion target-adaptive support IUT diagnostic",
        "",
        "**Deterministic synthetic CPU method diagnostic.** It uses no physical chain, anchor/reference measurements, sealed input, GPU, or coverage experiment. The score route is opt-in and is not connected to the production evidence adapter.",
        "",
        "For normalized target `t=(m-L)/(U-L)`, valid scores satisfy `|s(m)|<=M(t)=max(t^2,(1-t)^2)` when the prediction domain is no wider than `R`. Planned failures remain at score `-1`. The map `z=(s+(1-M)/2)/lambda`, with `lambda=(1+M)/2`, embeds the entire planned support `[-1,M]` into `[-1,1]`. Transforming the family-one Markov LCB back to score units gives `L_s=mean(s)-lambda*(radius+2*TV)-C`, where the anchor/common-bias shift `C` stays unscaled.",
        "",
        f"The fixture uses `{N_BLOCKS}` planned blocks, three identical comparisons, `reference=3.0`, `candidate=1.55`, `gamma_ps={GAMMA}`, `alpha_score={ALPHA_SCORE}`, and `TV={TV}`. At `m=1.55`, every valid score reaches the best-case support ceiling `M=0.25`, but the adaptive LCB is `{midpoint_row['adaptive_lcb']:.8f}`, below the strict `{THRESHOLD:.2f}` gate; the fixed-support LCB is `{midpoint_row['legacy_fixed_support_lcb']:.8f}`. Adding 1% planned failures lowers the LCB further. This is consistent with the separate analytic stop bound and shows the rescaling does not by itself close the N=4000 midpoint power gap.",
        "",
        "![Target-adaptive and fixed-support lower bounds](adaptive_vs_fixed_support.png)",
        "",
        "Text flow: `freeze M(t), lambda(t), source map, and failure=-1 -> validate target-set coverage and target-domain policy -> evaluate family-one bound at interval endpoints -> map radius/TV back by lambda, keep anchor shift in raw units -> use concavity for interval minimum -> joint IUT pass/abstain only`. The target set may depend on the score chain under the existing pointwise IUT argument, provided its marginal coverage receipt and the fixed true-target null logic are valid.",
        "",
        "Tests verify the affine map, the exact placement of failed planned blocks, receipt syntax, domain abstention, and that a dense pointwise grid lies above the endpoint chord. The plotted curve is descriptive only and does not claim uniform confidence coverage.",
        "",
        "Next: obtain independent review of the score-map receipt contract and finite-plan estimand; if accepted, add a separate evidence-adapter route with target schedule/source hashes and blinded synthetic calibration under the frozen alpha ledger. Compare coverage and power with the existing fixed-support route. Never activate it based only on this best-case toy; source/anchor/reference/dependence receipts remain prerequisites. Pion stays `NOT_READY/UNCERTIFIED`, physical denominator `1/0/0/1`, and `physical_score=null`.",
        "",
        "See `protocol.json`, `summary.json`, `target_profile.csv`, and `artifact_hashes.json` for exact values and hashes.",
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
