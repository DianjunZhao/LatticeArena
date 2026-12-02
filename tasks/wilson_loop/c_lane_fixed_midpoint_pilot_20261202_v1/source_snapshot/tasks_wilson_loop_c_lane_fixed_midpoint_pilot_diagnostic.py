"""Compare the fixed support-midpoint C pilot with a synthetic reference pilot."""
from __future__ import annotations

import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path
import sys
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

TASK_DIR = Path(__file__).resolve().parent
REPO_ROOT = TASK_DIR.parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from tasks.wilson_loop.c_lane_projection_taylor import (
    FIXED_MIDPOINT_PILOT,
    SIGNS,
    creutz_projection_taylor_interval,
    creutz_projection_taylor_interval_fixed_midpoint_pilot,
)


DEFAULT_OUT = TASK_DIR / "c_lane_fixed_midpoint_pilot_20261202_v1"
SAME_PATH_HASH = sha256(b"synthetic C path with fixed paired corner order").hexdigest()
U2_RECEIPT_HASH = sha256(b"synthetic U2 summary receipt").hexdigest()
MEANS = np.asarray([0.238, 0.194, 0.213, 0.169], dtype=float)
MEAN_HALF_WIDTH = 0.004
PROJECTION_HALF_WIDTH = 0.0015
U2_UPPER = 0.018
REFERENCE_PILOT = np.asarray([0.24, 0.19, 0.21, 0.17], dtype=float)
SOURCE_PATHS = {
    "tasks/wilson_loop/c_lane_fixed_midpoint_pilot_diagnostic.py": Path(__file__),
    "tasks/wilson_loop/c_lane_projection_taylor.py": TASK_DIR / "c_lane_projection_taylor.py",
    "tasks/wilson_loop/c_lane_projection_taylor_diagnostic.py": TASK_DIR / "c_lane_projection_taylor_diagnostic.py",
    "tasks/wilson_loop/c_lane_markov_support_bound.py": TASK_DIR / "c_lane_markov_support_bound.py",
}


def _json_bytes(value: dict[str, Any]) -> bytes:
    return (json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()


def _sha(payload: bytes) -> str:
    return sha256(payload).hexdigest()


def _evaluate(pilot: np.ndarray, *, fixed: bool) -> dict[str, Any]:
    g = SIGNS / pilot
    projected = float(np.dot(g, MEANS))
    kwargs = {
        "loop_mean_bounds": np.column_stack((MEANS - MEAN_HALF_WIDTH,
                                              MEANS + MEAN_HALF_WIDTH)),
        "projected_mean_interval": [projected - PROJECTION_HALF_WIDTH,
                                    projected + PROJECTION_HALF_WIDTH],
        "projected_second_moment_upper": U2_UPPER,
        "mean_path_sha256": SAME_PATH_HASH,
        "projection_path_sha256": SAME_PATH_HASH,
        "second_moment_path_sha256": SAME_PATH_HASH,
        "second_moment_receipt_sha256": U2_RECEIPT_HASH,
        "alpha_lane": 0.025,
        "initial_law_tv_bound": 0.001,
    }
    if fixed:
        result = creutz_projection_taylor_interval_fixed_midpoint_pilot(**kwargs)
    else:
        result = creutz_projection_taylor_interval(
            pilot=pilot,
            pilot_independent_from_scored_path=True,
            **kwargs,
        )
    interval = result["intersection_interval"]
    return {
        "pilot_strategy": result.get("pilot_policy", "synthetic_external_pilot_fixture"),
        "pilot": result["pilot"],
        "g_projection": result["g_projection"],
        "projected_center": projected,
        "status": result["status"],
        "log_box_interval": result["log_box_interval"],
        "projection_taylor_interval": result["projection_taylor_interval"],
        "intersection_interval": interval,
        "intersection_width": None if interval is None else interval[1] - interval[0],
        "remainder_interval": result["remainder_interval"],
        "summary_event_input_denominator": result["summary_event_input_denominator"],
        "physical_evidence_denominator": result["physical_evidence_denominator"],
        "pilot_observations_used": result.get("pilot_observations_used", 1),
        "g_dot_p_interval": result["g_dot_p_interval"],
        "six_event_alpha_ledger": result["six_event_alpha_ledger"],
    }


def _plot(path: Path, rows: list[dict[str, Any]]) -> None:
    labels = ["fixed p=(1/4,…,1/4)", "synthetic reference pilot"]
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.8), layout="constrained")
    colors = ("#277da1", "#8c5da8")
    for index, row in enumerate(rows):
        lower, upper = row["intersection_interval"]
        axes[0].plot([lower, upper], [index, index], color=colors[index], linewidth=7,
                     solid_capstyle="round")
        axes[0].plot(0.5 * (lower + upper), index, "o", color="black", markersize=5)
        axes[1].bar(index, row["intersection_width"], color=colors[index], width=0.62)
    axes[0].set(yticks=[0, 1], yticklabels=labels, xlabel="intersection interval for finite-T Creutz log",
                title="Conditional interval under shared toy events")
    axes[0].axvline(0.0, color="black", linewidth=0.7)
    axes[0].grid(axis="x", alpha=0.2)
    axes[1].set(xticks=[0, 1], xticklabels=labels, ylabel="interval width",
                title="Width cost of the deterministic pilot")
    axes[1].grid(axis="y", alpha=0.2)
    fig.suptitle("C-lane fixed midpoint pilot — synthetic interval inputs")
    fig.savefig(path, dpi=170, bbox_inches="tight")
    plt.close(fig)


def _write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    fields = ["pilot_strategy", "pilot", "g_projection", "status", "log_box_interval",
              "projection_taylor_interval", "intersection_interval", "intersection_width",
              "remainder_interval", "pilot_observations_used", "summary_event_input_denominator"]
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: json.dumps(row[key], separators=(",", ":"))
                             if isinstance(row[key], (list, dict)) else row[key]
                             for key in fields})


def build(output: str | Path = DEFAULT_OUT) -> dict[str, Any]:
    out = Path(output)
    if out.exists():
        raise FileExistsError(f"refusing to overwrite existing report: {out}")
    source_bytes = {name: path.read_bytes() for name, path in SOURCE_PATHS.items()}
    source_hashes = {name: _sha(payload) for name, payload in source_bytes.items()}
    rows = [
        _evaluate(np.asarray(FIXED_MIDPOINT_PILOT, dtype=float), fixed=True),
        _evaluate(REFERENCE_PILOT, fixed=False),
    ]
    if any(row["status"] != "CONDITIONAL_PROJECTION_LOGBOX_INTERSECTION" for row in rows):
        raise ArithmeticError("synthetic pilot comparison did not return both conditional intervals")
    out.mkdir(parents=True)
    _write_csv(out / "pilot_comparison.csv", rows)
    summary = {
        "schema": "wilson-c-fixed-midpoint-pilot-summary-v1",
        "classification": "SYNTHETIC_FIXED_PILOT_INTERVAL_COMPARISON_NOT_COVERAGE",
        "corner_order": ["W25", "W26", "W35", "W36"],
        "signs": SIGNS.astype(int).tolist(),
        "fixed_midpoint_pilot": list(FIXED_MIDPOINT_PILOT),
        "loop_support": [-0.5, 1.0],
        "synthetic_loop_mean_centers": MEANS.tolist(),
        "synthetic_loop_mean_halfwidth": MEAN_HALF_WIDTH,
        "synthetic_projection_halfwidth": PROJECTION_HALF_WIDTH,
        "synthetic_U2_upper": U2_UPPER,
        "cases": rows,
        "scenario_denominator": {"planned": 2, "valid": 2, "failed": 0, "abstained": 0},
        "physical_evidence_denominator": {"planned": 1, "valid": 0, "failed": 0, "abstained": 1},
        "assumptions": [
            "pilot p_i=1/4 is fixed as the midpoint of [-1/2,1] before loop bytes are accessed",
            "mean boxes, signed-projection intervals and U2 upper are constructed synthetic inputs",
            "the reference pilot is included only to compare interval widths with the existing diagnostic convention",
            "no Wilson loops, chain, MBB calibration, sealed input, GPU or QUDA was read",
        ],
        "source_hashes": source_hashes,
        "physical_score": None,
        "lane_status": "NOT_READY_UNCERTIFIED",
    }
    (out / "summary.json").write_bytes(_json_bytes(summary))
    protocol = {
        "schema": "wilson-c-fixed-midpoint-pilot-protocol-v1",
        **summary,
        "six_event_alpha_allocation": "alpha_lane=0.025, initial_path_TV=0.001, stationary_alpha=0.024, six equal two-sided events",
        "construction": "fixed p=(1/4,1/4,1/4,1/4) because each normalized loop mean support is [-1/2,1]; g=s/p and g dot p=0",
        "source_hashes": source_hashes,
    }
    (out / "protocol.json").write_bytes(_json_bytes(protocol))
    source_dir = out / "source_snapshot"
    source_dir.mkdir()
    for name, payload in source_bytes.items():
        (source_dir / name.replace("/", "_")).write_bytes(payload)
    (out / "source_hashes.json").write_bytes(_json_bytes({"sources": source_hashes}))
    _plot(out / "pilot_interval_width.png", rows)
    readme = [
        "# Wilson C-lane fixed midpoint pilot diagnostic",
        "",
        "**Classification:** synthetic interval-input comparison only. No Wilson loop bytes, gauge configurations, sealed inputs, GPU or QUDA were read. `physical_score=null`.",
        "",
        "## Decision and formula",
        "",
        "For each normalized SU(3) loop corner, the exact support is `[-1/2,1]`. The predeclared midpoint is therefore `p_i=1/4` for all four corners. With `s=(-1,+1,+1,-1)` and `g_i=s_i/p_i`, `g dot p=0`; no pilot configurations or pilot loop measurements are needed. The existing six-event ledger remains: four loop means, the signed projection mean, and its second-moment upper event.",
        "",
        "![Two conditional intervals and their widths under the shared synthetic summary inputs](pilot_interval_width.png)",
        "",
        "The second row uses the previously used synthetic reference pilot `(0.24,0.19,0.21,0.17)` only to compare widths. Both rows reuse the same synthetic loop-mean boxes, synthetic projected-mean half-width `0.0015`, and illustrative `U2=0.018`; those are not calibrated event receipts. If the fixed midpoint gives a wider interval, the user pays a precision cost for avoiding a separately sampled pilot. The figure is not an empirical method ranking.",
        "",
        "## Text flow and boundary",
        "",
        "```text",
        "protocol fixes p=(1/4)^4 from support before data access -> same-path loop means + signed projection + U2 events",
        " -> Taylor remainder and log-box intersection -> compare interval width with any prior pilot convention",
        " -> source/coverage/dependence receipt missing => conditional diagnostic only, NOT_READY/UNCERTIFIED",
        "```",
        "",
        "This removes the need for an independent pilot sample from the Taylor cross-check. It does not remove the six-event Markov coverage obligations, the paired MBB coverage calibration, the finite-T Creutz primary, or the `0.02` precision gate. Production C remains `NOT_READY/UNCERTIFIED`, physical evidence denominator `1/0/0/1`, and `physical_score=null`.",
        "",
        "Reproduce with `python tasks/wilson_loop/c_lane_fixed_midpoint_pilot_diagnostic.py`.",
    ]
    (out / "README.md").write_text("\n".join(readme) + "\n", encoding="utf-8")
    artifacts = sorted(path for path in out.rglob("*") if path.is_file()
                       and path.name != "artifact_hashes.json")
    hashes = {str(path.relative_to(out)): _sha(path.read_bytes()) for path in artifacts}
    (out / "artifact_hashes.json").write_bytes(_json_bytes({"artifacts": hashes}))
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    summary = build(args.output)
    print(json.dumps({"status": summary["classification"],
                      "output": str(args.output), "cases": len(summary["cases"]),
                      "physical_score": None}, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
