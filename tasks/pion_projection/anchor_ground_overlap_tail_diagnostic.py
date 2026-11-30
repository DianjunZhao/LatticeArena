"""Synthetic checks for the PP ground-overlap and small-eigenvalue tail bridges.

Uses only an exact two-state spectrum and declared envelope parameters. It
does not read correlators, configurations, receipts, hidden splits, or GPU data.
"""
from __future__ import annotations

import argparse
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

from .anchor_spectral_interval import propagate_ground_mass_second_moment_interval


ROOT = Path(__file__).resolve().parents[2]
TASK_DIR = Path(__file__).resolve().parent
DEFAULT_OUT = TASK_DIR / "anchor_ground_overlap_tail_20261130_v1"
SOURCE_PATHS = (
    "tasks/pion_projection/anchor_spectral_interval.py",
    "tasks/pion_projection/anchor_ground_overlap_tail_diagnostic.py",
    "tasks/pion_projection/bounded_block_risk_contract_v1.json",
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _two_state_correlator(time: int, masses: tuple[float, float],
                          t4_weights: tuple[float, float]) -> float:
    return math.fsum(
        weight * math.cosh(mass * (8 - time)) / math.cosh(4.0 * mass)
        for mass, weight in zip(masses, t4_weights)
    )


def _anchor_cases() -> list[dict[str, Any]]:
    masses = (0.15, 0.90)
    true_weights = (0.70, 0.30)
    true_ground = masses[0]
    means = {
        time: _two_state_correlator(time, masses, true_weights)
        for time in range(2, 7)
    }
    intervals = {
        f"c{time}_mean_interval": (means[time], means[time])
        for time in range(2, 7)
    }
    rows = []
    for eta in (0.20, 0.35, 0.50, 0.60, 0.70, 0.75):
        result = propagate_ground_mass_second_moment_interval(
            **intervals, ground_weight_floor=eta, score_scale_R=2.9,
        )
        lower, upper = result["ground_mass_identified_interval"]
        premise_holds = eta <= true_weights[0]
        contains_truth = lower <= true_ground <= upper
        rows.append({
            "scenario": f"eta_floor_{eta:.2f}",
            "eta_floor": eta,
            "true_t4_ground_weight": true_weights[0],
            "ground_mass_lower": lower,
            "ground_mass_upper": upper,
            "identified_width_over_R": result["identified_set_diameter_over_R"],
            "known_toy_ground_mass": true_ground,
            "premise_holds_for_toy": premise_holds,
            "identified_set_contains_toy_truth": contains_truth,
            "status": (
                "CONDITIONAL_TOY_PREMISE_HOLDS" if premise_holds and contains_truth
                else "ABSTAIN_FALSE_ETA_PREMISE" if not premise_holds
                else "ABSTAIN_TOY_TRUTH_NOT_COVERED"
            ),
        })
    return rows


def _tail_cases() -> list[dict[str, Any]]:
    # Declared sensitivity envelope, not fitted from configurations.
    A, k, p, s0, K, R = 1.0, 1.0, 2.0, 1.0, 0.01, 2.9
    q = k * p
    clip_constant = (p - 1.0) ** (p - 1.0) / p**p
    rows = []
    for nu in (2.0, 2.01, 2.025, 2.05, 2.10, 2.25, 2.50, 3.0, 4.0, 6.0):
        if nu <= q:
            rows.append({
                "scenario": f"nu_{nu:.3f}", "nu": nu, "q_kp": q,
                "nu_minus_q": nu - q, "moment_upper": None,
                "clipping_bias_at_tau_10": None,
                "tau_needed_for_full_C_over_R_0.01": None,
                "status": "ABSTAIN_NO_FINITE_MOMENT_FROM_TAIL_ENVELOPE",
            })
            continue
        # P(sigma<=s)<=K*s**nu for 0<s<=s0. The first term covers sigma>s0;
        # the second is the layer-cake bound over the small-eigenvalue tail.
        moment = A**p * (
            s0 ** (-q)
            + K * nu / (nu - q) * s0 ** (nu - q)
        )
        clipping_bias = moment * 10.0 ** (1.0 - p) * clip_constant
        # Give clipping the entire C/R<=0.01 budget. Other bridges can only
        # increase the required threshold or reduce its allocated budget.
        target_bias = 0.01 * R
        tau_required = (moment * clip_constant / target_bias) ** (1.0 / (p - 1.0))
        rows.append({
            "scenario": f"nu_{nu:.3f}", "nu": nu, "q_kp": q,
            "nu_minus_q": nu - q, "moment_upper": moment,
            "clipping_bias_at_tau_10": clipping_bias,
            "tau_needed_for_full_C_over_R_0.01": tau_required,
            "status": "CONDITIONAL_FINITE_TAIL_MOMENT",
        })
    return rows


def _plot(path: Path, anchor_rows: list[dict], tail_rows: list[dict]) -> None:
    fig, (ax_anchor, ax_tail) = plt.subplots(1, 2, figsize=(12.2, 4.8))

    eta = [row["eta_floor"] for row in anchor_rows]
    lower = [row["ground_mass_lower"] for row in anchor_rows]
    width = [row["identified_width_over_R"] for row in anchor_rows]
    true_eta = anchor_rows[0]["true_t4_ground_weight"]
    true_mass = anchor_rows[0]["known_toy_ground_mass"]
    ax_anchor.plot(eta, lower, marker="o", color="#1f77b4",
                   label="conditional identified lower endpoint")
    ax_anchor.axhline(true_mass, color="#222222", linestyle="--",
                      label=f"known toy ground mass = {true_mass:.2f}")
    ax_anchor.axvline(true_eta, color="#b71c1c", linestyle=":",
                      label=f"toy ground weight = {true_eta:.2f}")
    ax_anchor.axvspan(true_eta, max(eta), color="#ef9a9a", alpha=0.20,
                      label="false eta premise for this toy")
    ax_anchor.set_xlabel("claimed lower floor eta")
    ax_anchor.set_ylabel("ground-mass identified-set lower endpoint")
    ax_anchor.set_title("Two-state PP anchor: eta is an external premise")
    ax_anchor.grid(True, alpha=0.25)
    ax_anchor.legend(fontsize=7.6, loc="upper left")
    ax_anchor.text(0.02, 0.03,
                   "At eta=0.70: width/R=" + f"{width[4]:.3f}",
                   transform=ax_anchor.transAxes, fontsize=8)

    finite = [row for row in tail_rows if row["moment_upper"] is not None]
    gap = np.asarray([row["nu_minus_q"] for row in finite], dtype=float)
    moment = np.asarray([row["moment_upper"] for row in finite], dtype=float)
    tau = np.asarray([row["tau_needed_for_full_C_over_R_0.01"] for row in finite], dtype=float)
    ax_tail.plot(gap, moment, marker="o", color="#6a3d9a", label="E|Y|^p upper")
    ax_tail.plot(gap, tau, marker="s", color="#ff7f00", label="tau for clipping bias <= 0.01 R")
    ax_tail.axvline(0.0, color="#b71c1c", linestyle="--")
    ax_tail.set_xscale("log")
    ax_tail.set_yscale("log")
    ax_tail.set_xlabel("tail exponent margin nu - k p")
    ax_tail.set_ylabel("conditional bound (log scale)")
    ax_tail.set_title("Moment and clipping bounds diverge as nu -> k p")
    ax_tail.grid(True, which="both", alpha=0.25)
    ax_tail.legend(fontsize=7.6, loc="upper right")
    ax_tail.text(0.03, 0.04, "nu <= kp: no finite moment bound from this envelope",
                 transform=ax_tail.transAxes, fontsize=7.8)

    fig.suptitle("Pion anchor overlap and small-eigenvalue tail bridges (synthetic inputs)",
                 fontsize=12)
    fig.tight_layout()
    fig.savefig(path, dpi=180)
    plt.close(fig)


def build(output: Path = DEFAULT_OUT) -> dict[str, Any]:
    if output.exists():
        raise FileExistsError(f"refusing to overwrite {output}")
    output.mkdir(parents=True)
    anchor_rows = _anchor_cases()
    tail_rows = _tail_cases()
    rows = [
        {"family": "ground_overlap", **row} for row in anchor_rows
    ] + [
        {"family": "tail_moment", **row} for row in tail_rows
    ]
    formula_counts = {
        "planned": len(rows),
        "valid": sum(row["status"] in {
            "CONDITIONAL_TOY_PREMISE_HOLDS", "CONDITIONAL_FINITE_TAIL_MOMENT",
        } for row in rows),
        "failed": 0,
        "abstained": sum(row["status"].startswith("ABSTAIN_") for row in rows),
    }
    summary = {
        "schema": "pion-anchor-overlap-tail-diagnostic-v1",
        "status": "SYNTHETIC_THEORY_BOUNDARY_DIAGNOSTIC_ONLY",
        "anchor_fixture": {
            "masses": [0.15, 0.90],
            "t4_spectral_weights": [0.70, 0.30],
            "times_used": [2, 3, 4, 5, 6],
            "score_scale_R": 2.9,
            "cases": anchor_rows,
        },
        "tail_envelope": {
            "A": 1.0, "k": 1.0, "p": 2.0, "s0": 1.0, "K": 0.01,
            "score_scale_R": 2.9,
            "clip_constant": 0.25,
            "cases": tail_rows,
        },
        "formula_scenario_denominator": formula_counts,
        "physical_evidence_denominator": {
            "planned": 1, "valid": 0, "failed": 0, "abstained": 1,
            "reason": "no physical anchor snapshot, eta receipt, spectral-tail receipt, dependence receipt, or target bridge",
        },
        "physical_score": None,
        "lane_status": "NOT_READY_UNCERTIFIED",
    }
    csv_path = output / "scenario_results.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n",
                                extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    source_hashes = {relative: _sha256(ROOT / relative) for relative in SOURCE_PATHS}
    protocol = {
        **summary,
        "source_hashes": source_hashes,
        "interpretation": [
            "The two-state spectrum is exact synthetic input and checks the t=4 weighted-moment bridge, not a measured pion spectrum.",
            "The eta=0.75 row intentionally violates the known toy ground-weight floor 0.70 and demonstrates that the helper cannot validate eta; its narrow interval excludes the toy truth under the false premise.",
            "The small-eigenvalue envelope constants are declared sensitivity inputs, not fitted constants or independent receipts.",
            "At nu<=kp, no finite pth-moment upper follows from the declared power-tail inequality alone; the diagnostic abstains.",
            "The clipping threshold assigns the entire C/R<=0.01 budget to clipping bias; map and target bridge terms need separate budget.",
        ],
    }
    (output / "protocol.json").write_text(json.dumps(protocol, indent=2, sort_keys=True) + "\n")
    (output / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    _plot(output / "overlap_tail_sensitivity.png", anchor_rows, tail_rows)

    readme = [
        "# Pion anchor overlap and small-eigenvalue tail bridge diagnostic",
        "",
        "**Synthetic analytic boundary check only. No correlator bytes, receipts, sealed split, propagator, GPU, or QUDA data were read.**",
        "",
        "## Positive-spectrum ground-overlap bridge",
        "",
        "The exact fixture uses a positive periodic two-state PP spectrum with masses `(0.15,0.90)` and `t=4` spectral weights `(0.70,0.30)`. From `C2...C6`, it forms `r=(C3+C5)/(2C4)`, `v=(C2+2C4+C6)/(4C4)`, then propagates the conditional bound `cosh(E0) >= r - sqrt((1-eta)/eta * (v-r^2))` under a supplied `w0>=eta` premise.",
        "",
        "|eta floor|identified mass interval|width/R|contains true m0|interpretation|",
        "|---:|---:|---:|:---:|---|",
    ]
    for row in anchor_rows:
        readme.append(
            f"|{row['eta_floor']:.3f}|[{row['ground_mass_lower']:.9f},{row['ground_mass_upper']:.9f}]|"
            f"{row['identified_width_over_R']:.6f}|{row['identified_set_contains_toy_truth']}|{row['status']}|"
        )
    readme.extend([
        "",
        "At the exact toy floor `eta=0.70`, the identified interval contains and nearly recovers `E0=0.15`; weaker floors leave the lower endpoint at zero for this mass mixture. The `eta=0.75` row is deliberately false for this toy. Its apparently tighter interval excludes the known ground mass, which demonstrates that the reader cannot certify the overlap receipt from correlator moments; `eta` must come from independent evidence.",
        "",
        "## Small-eigenvalue tail moment and clipping",
        "",
        "For the declared envelope `|Y|<=A sigma_min^(-k)`, `P(sigma_min<=s)<=K s^nu`, the script uses `A=1`, `k=1`, `p=2`, `s0=1`, `K=0.01`, so `q=kp=2`, and computes `M_p=A^p[s0^(-q)+K nu/(nu-q)s0^(nu-q)]` only when `nu>q`. It then applies the exact clipping bias constant `(p-1)^(p-1)/p^p=1/4`. The plotted `tau` gives the minimum threshold if clipping alone consumes the full illustrative `C/R<=0.01` budget at `R=2.9`; any other bias bridge requires additional budget. At `nu=2` the diagnostic abstains because this envelope gives no finite second moment.",
        "",
        "|nu|nu-kp|moment upper|clip bias upper at tau=10|tau for clipping-only C/R<=0.01|status|",
        "|---:|---:|---:|---:|---:|---|",
    ])
    for row in tail_rows:
        moment = "ABSTAIN" if row["moment_upper"] is None else f"{row['moment_upper']:.9g}"
        bias = "ABSTAIN" if row["clipping_bias_at_tau_10"] is None else f"{row['clipping_bias_at_tau_10']:.9g}"
        tau = "ABSTAIN" if row["tau_needed_for_full_C_over_R_0.01"] is None else f"{row['tau_needed_for_full_C_over_R_0.01']:.9g}"
        readme.append(
            f"|{row['nu']:.3f}|{row['nu_minus_q']:.3f}|{moment}|{bias}|{tau}|{row['status']}|"
        )
    readme.extend([
        "",
        "![Overlap and tail sensitivity](overlap_tail_sensitivity.png)",
        "",
        "## Text flow and denominators",
        "",
        "`same positive PP snapshot C2...C6 -> simultaneous r/v box -> independent eta receipt -> conditional ground-mass set -> independent E-chain target bridge -> common-bias ledger -> otherwise ABSTAIN`",
        "",
        "`independent sigma_min tail receipt -> require nu>kp -> finite M_p -> fixed tau -> clipping-bias upper -> allocate within C/R -> add map/target bridge terms`",
        "",
        f"Formula cells P/V/F/A=`{formula_counts['planned']}/{formula_counts['valid']}/{formula_counts['failed']}/{formula_counts['abstained']}`; physical-evidence denominator=`1/0/0/1`. The formulas and chart do not estimate `eta`, `A`, `k`, `p`, `K`, `nu`, `s0`, chain gap/TV, or the PP-even/A4P-odd bridge. Pion remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, sealed inputs closed.",
        "",
    ])
    (output / "README.md").write_text("\n".join(readme), encoding="utf-8")
    payloads = (
        "README.md", "protocol.json", "summary.json", "scenario_results.csv",
        "overlap_tail_sensitivity.png",
    )
    (output / "artifact_hashes.json").write_text(json.dumps({
        name: _sha256(output / name) for name in payloads
    }, indent=2, sort_keys=True) + "\n")
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    print(json.dumps(build(args.output), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
