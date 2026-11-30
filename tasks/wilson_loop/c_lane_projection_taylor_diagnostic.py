"""Constructed CPU interval-propagation checks for C-lane Creutz projection."""
from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path
from typing import Any

import numpy as np

from .c_lane_projection_taylor import (
    CORNER_ORDER,
    SIGNS,
    creutz_projection_taylor_interval,
)


ROOT = Path(__file__).resolve().parents[2]
TASK_DIR = Path(__file__).resolve().parent
DEFAULT_OUT = TASK_DIR / "c_lane_projection_taylor_20261130_v3"
PILOT = np.asarray([0.24, 0.19, 0.21, 0.17])
PATH_HASH = hashlib.sha256(b"synthetic same saved path").hexdigest()
U2_RECEIPT = hashlib.sha256(b"synthetic second-moment summary").hexdigest()
SOURCE_PATHS = (
    "tasks/wilson_loop/c_lane_projection_taylor.py",
    "tasks/wilson_loop/c_lane_projection_taylor_diagnostic.py",
    "tasks/wilson_loop/c_lane_markov_support_bound.py",
)


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _case(name: str, *, means: np.ndarray, pilot_independent: bool = True,
          projection_path: str = PATH_HASH, lower_override: float | None = None,
          pilot: np.ndarray = PILOT, use_moment_route: bool = False,
          inconsistent_moments: bool = False) -> dict[str, Any]:
    with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
        g = SIGNS / pilot
    projected = float(np.dot(g, means)) if np.isfinite(g).all() else 0.0
    radius = 0.0015
    boxes = np.column_stack((means - 0.004, means + 0.004))
    if lower_override is not None:
        boxes[0, 0] = lower_override
    kwargs = {
        "pilot": pilot,
        "loop_mean_bounds": boxes,
        "projected_mean_interval": None if use_moment_route else [projected - radius, projected + radius],
        "projected_second_moment_upper": None if use_moment_route else 0.018,
        "mean_path_sha256": PATH_HASH,
        "projection_path_sha256": projection_path,
        "second_moment_path_sha256": PATH_HASH,
        "second_moment_receipt_sha256": U2_RECEIPT,
        "pilot_independent_from_scored_path": pilot_independent,
        "alpha_lane": 0.025,
        "initial_law_tv_bound": 0.001,
    }
    if use_moment_route:
        kwargs.update({
            "projected_sample_mean": projected,
            "projected_second_moment_sample_mean": (
                0.0 if inconsistent_moments else projected * projected
            ),
            "projected_blocks": 1_000_000,
            "gamma_ps_lower": 1.0,
        })
    result = creutz_projection_taylor_interval(**kwargs)
    return {
        "scenario": name,
        "status": result["status"],
        "log_box_interval": result["log_box_interval"],
        "projection_taylor_interval": result["projection_taylor_interval"],
        "intersection_interval": result["intersection_interval"],
        "remainder_interval": result.get("remainder_interval"),
        "summary_event_input_denominator": result["summary_event_input_denominator"],
        "physical_evidence_denominator": result.get("physical_evidence_denominator"),
        "alpha_per_event": result["six_event_alpha_ledger"]["two_sided_total_alpha_per_event"],
        "projected_second_moment_upper": result.get("projected_second_moment_upper"),
        "projection_moment_summary": result.get("projection_moment_summary"),
    }


def build(output: Path = DEFAULT_OUT) -> dict[str, Any]:
    output.mkdir(parents=True, exist_ok=False)
    means = np.asarray([0.238, 0.194, 0.213, 0.169])
    common_mode = 1.1 * np.asarray([0.20, 0.15, 0.17, 0.18])
    cases = [
        _case("positive_mean_box_same_path", means=means),
        _case("common_mode_amplitude_shift", means=common_mode),
        _case("pilot_selected_on_score_path", means=means, pilot_independent=False),
        _case("projection_uses_different_saved_ids", means=means,
              projection_path=hashlib.sha256(b"different path").hexdigest()),
        _case("nonpositive_loop_mean_lower_bound", means=means, lower_override=0.0),
        _case("subnormal_pilot_numeric_range", means=means,
              pilot=np.full(4, np.nextafter(0.0, 1.0))),
        _case(
            "same_path_u2_variance_event",
            means=1.1 * np.asarray([0.20, 0.15, 0.17, 0.18]),
            pilot=np.asarray([0.20, 0.15, 0.17, 0.18]),
            use_moment_route=True,
        ),
        _case(
            "inconsistent_projected_moments",
            means=np.asarray([0.238, 0.194, 0.213, 0.169]),
            pilot=np.asarray([0.20, 0.15, 0.17, 0.18]),
            use_moment_route=True,
            inconsistent_moments=True,
        ),
    ]
    summary = {
        "schema": "wilson-c-creutz-projection-taylor-diagnostic-v3",
        "status": "SYNTHETIC_INTERVAL_AND_MARKOV_RADIUS_DIAGNOSTIC_ONLY",
        "corner_order": list(CORNER_ORDER),
        "signs": SIGNS.astype(int).tolist(),
        "pilot": PILOT.tolist(),
        "alpha_lane": 0.025,
        "initial_path_tv_assumption": 0.001,
        "six_event_alpha_ledger": {
            "events": ["W25 mean", "W26 mean", "W35 mean", "W36 mean",
                       "signed projection mean", "projection second moment upper"],
            "per_event_two_sided_total_alpha": 0.004,
            "one_tail_if_needed": 0.002,
            "coverage_verified": False,
        },
        "cases": cases,
        "scenario_denominator": {
            "planned": len(cases),
            "valid": 3,
            "failed": 0,
            "abstained": len(cases) - 3,
            "meaning": "constructed interval propagation/control fixtures, not independent measurements",
        },
        "physical_evidence_denominator": {
            "planned": 1, "valid": 0, "failed": 0, "abstained": 1,
            "reason": "no raw C-loop path, validated projection/U2 coverage, or independent reviewer",
        },
        "physical_score": None,
        "lane_status": "NOT_READY_UNCERTIFIED",
    }
    with (output / "scenario_results.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=["scenario", "status", "alpha_per_event"],
                                lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(cases)
    protocol = {
        **summary,
        "source_hashes": {relative: _sha(ROOT / relative) for relative in SOURCE_PATHS},
        "method_boundary": [
            "Legacy fixtures propagate supplied mean and projection intervals; the same-path moment fixture derives the projection interval from sample moments and the corrected Bernstein inequality.",
            "On a separate sixth event, Var_pi(f)<=E_pi(f^2)<=U2; monotonicity of the Bernstein radius allows plugging U2 into the projection radius without independence between these events.",
            "The U2 event uses support bounds and an assumed pseudo-gap; this synthetic report does not establish real-chain coverage or source authenticity.",
            "The existing finite-T Creutz primary, L={2,5,10} MBB coverage calibration, and .02 precision gate remain unchanged.",
        ],
    }
    (output / "protocol.json").write_text(json.dumps(protocol, indent=2, sort_keys=True) + "\n")
    (output / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    report = [
        "# Wilson C-lane paired log-projection/Taylor interval diagnostic",
        "",
        "**Constructed interval algebra and conditional Markov-radius diagnostic only. No Wilson loop files, sealed inputs, GPU, or QUDA were read.**",
        "",
        "Corner order is `W25,W26,W35,W36` with `s=(-,+,+,-)`. A positive pilot `p` is fixed independently of the scored path and `g_i=s_i/p_i`, so `g dot p=0`. For `r_i=(mu_i-p_i)/p_i-log(mu_i/p_i)`, convexity gives `0<=r_i<=d_i`, where each `d_i` is the maximum at the two supplied mean-box endpoints. Thus the projection interval plus `[-sum_(s=+) d_i, sum_(s=-) d_i]` yields a Taylor interval. The helper intersects it with the ordinary monotone log-box interval.",
        "",
        "|Scenario|Status|log-box|projection + Taylor|intersection|summary inputs P/V/F/A|",
        "|---|---|---|---|---|---|",
    ]
    for case in cases:
        d = case["summary_event_input_denominator"]
        report.append(
            f"|{case['scenario']}|{case['status']}|{case['log_box_interval']}|"
            f"{case['projection_taylor_interval']}|{case['intersection_interval']}|"
            f"{d['planned']}/{d['valid']}/{d['failed']}/{d['abstained']}|"
        )
    report.extend([
        "",
        "## Text flow",
        "",
        "`same saved path -> four positive Markov mean boxes + signed projection interval + U2 event -> fixed independent pilot -> d_i Taylor remainders -> log-box ∩ projection interval -> compare with MBB hull; missing/misaligned receipt => ABSTAIN`",
        "",
        "The equal six-event ledger is `alpha_C=0.025`, one full-path `TV=0.001`, stationary alpha `0.024`, or `0.004` two-sided total per event (`0.002` per tail if needed). On the sixth U2 event, `Var_pi(f)<=E_pi(f^2)<=U2`; the corrected Bernstein radius increases monotonically with its variance bound, so this event can tighten the projection interval even when both summaries use the same path. The report's assumed `gamma_ps=1` and million-block moment row are constructed inputs, not coverage evidence. Hash-shaped labels do not authenticate bytes.",
        "",
        "The subnormal-pilot negative control returns `ABSTAIN_PILOT_NUMERIC_RANGE`, before any NaN/Inf interval can be reported. A second-moment sample below the squared sample mean returns `ABSTAIN_PROJECTED_MOMENT_INCONSISTENT`; impossible moment inputs cannot enter the event-inclusion route. The candidate cannot replace the finite-T Creutz primary, MBB `L={2,5,10}` coverage calibration, or the `0.02` precision gate. C remains `NOT_READY/UNCERTIFIED`, physical denominator `1/0/0/1`, and `physical_score=null`.",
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
