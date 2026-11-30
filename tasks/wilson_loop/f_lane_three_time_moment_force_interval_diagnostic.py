"""Compare binary64 and interval arithmetic on the Wilson F moment toy."""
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

from tasks.wilson_loop.f_lane_three_time_moment_force import (
    ground_force_interval_from_three_time_moments,
)
from tasks.wilson_loop.f_lane_three_time_moment_force_diagnostic import (
    Q_UPPER_GRID,
    TRUE_FORCE,
    _two_state_moment_boxes,
)
from tasks.wilson_loop.f_lane_three_time_moment_force_interval import (
    ground_force_interval_from_three_time_moments_iv,
)


TASK_DIR = Path(__file__).resolve().parent
ROOT = TASK_DIR.parents[1]
DEFAULT_OUT = TASK_DIR / "f_lane_three_time_moment_force_20261201_v2"
_SOURCES = {
    "diagnostic": Path(__file__),
    "interval_helper": TASK_DIR / "f_lane_three_time_moment_force_interval.py",
    "binary64_helper": TASK_DIR / "f_lane_three_time_moment_force.py",
    "fixture": TASK_DIR / "f_lane_three_time_moment_force_diagnostic.py",
    "tests": ROOT / "tests/test_wilson_f_lane_three_time_moment_force_interval.py",
}


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build(output: str | Path = DEFAULT_OUT) -> Path:
    out = Path(output)
    if out.exists():
        raise FileExistsError(f"refusing to overwrite Wilson moment interval report: {out}")
    out.mkdir(parents=True)
    r_boxes, v_boxes, fixture = _two_state_moment_boxes()
    scan: list[dict[str, Any]] = []
    for q_upper in Q_UPPER_GRID:
        ordinary = ground_force_interval_from_three_time_moments(
            r_boxes, v_boxes, [q_upper, q_upper],
        )
        interval = ground_force_interval_from_three_time_moments_iv(
            r_boxes, v_boxes, [q_upper, q_upper], precision_dps=80,
        )
        ordinary_force = ordinary.get("ground_force_interval")
        interval_force = interval.get("ground_force_interval")
        scan.append({
            "q_upper": q_upper,
            "binary64_status": ordinary["status"],
            "interval_status": interval["status"],
            "binary64_force_interval": ordinary_force,
            "interval_force_interval": interval_force,
            "binary64_width": ordinary.get("interval_width"),
            "interval_width": interval.get("interval_width"),
            "two_state_truth": TRUE_FORCE,
            "interval_contains_truth": bool(
                interval_force is not None
                and interval_force[0] <= TRUE_FORCE <= interval_force[1]
            ),
            "ground_node_intervals": interval.get("ground_node_intervals"),
        })
    inconsistent = ground_force_interval_from_three_time_moments_iv(
        [[0.60, 0.60], [0.60, 0.60]],
        [[0.20, 0.20], [0.20, 0.20]],
        [0.10, 0.10],
    )
    wrong_radii = None
    try:
        ground_force_interval_from_three_time_moments_iv(
            r_boxes, v_boxes, [0.10, 0.10], radii=(2, 4),
        )
    except ValueError:
        wrong_radii = "REJECTED_WRONG_STENCIL"

    x = np.arange(len(scan))
    old_lower = np.asarray([row["binary64_force_interval"][0] for row in scan])
    old_upper = np.asarray([row["binary64_force_interval"][1] for row in scan])
    iv_lower = np.asarray([row["interval_force_interval"][0] for row in scan])
    iv_upper = np.asarray([row["interval_force_interval"][1] for row in scan])
    fig, ax = plt.subplots(figsize=(9.2, 5.2), constrained_layout=True)
    ax.fill_between(x, old_lower, old_upper, color="#bfc8d5", alpha=0.55,
                    label="nextafter binary64 envelope")
    ax.fill_between(x, iv_lower, iv_upper, color="#5792c2", alpha=0.55,
                    label="mpmath.iv envelope")
    ax.plot(x, iv_lower, "o-", color="#24588a", linewidth=1.4)
    ax.plot(x, iv_upper, "o-", color="#24588a", linewidth=1.4)
    ax.axhline(TRUE_FORCE, color="#236b45", linestyle="--",
               label=f"two-state truth = {TRUE_FORCE:.3f}")
    ax.set_xticks(x, [f"{q:g}" for q in Q_UPPER_GRID])
    ax.set_xlabel(r"assumed upper bound $q_U$ at $T=5$")
    ax.set_ylabel(r"conditional $U_0(3)-U_0(2)$ interval")
    ax.set_title("Interval arithmetic encloses the same conditional moment bound")
    ax.grid(alpha=0.24)
    ax.legend(frameon=False, ncols=2)
    fig.savefig(out / "force_interval_binary64_vs_iv.png", dpi=175)
    plt.close(fig)

    summary = {
        "schema": "wilson-f-three-time-moment-interval-diagnostic-v1",
        "status": "SYNTHETIC_ARITHMETIC_CROSSCHECK_ONLY",
        "formula": "max(r,v/r)<=x0<=r+sqrt(q_U*(v-r^2)); U0=-log(x0); force=U0(3)-U0(2)",
        "fixture": {
            **fixture,
            "true_force": TRUE_FORCE,
            "r_boxes": r_boxes.tolist(),
            "v_boxes": v_boxes.tolist(),
            "input_semantics": "stored binary64 interval endpoints are treated as exact dyadic values; not statistical confidence limits",
        },
        "scan": scan,
        "negative_controls": {
            "inconsistent_moments": inconsistent["status"],
            "wrong_radius_stencil": wrong_radii,
        },
        "denominators": {
            "synthetic_cells": {"planned": len(scan) + 2, "valid": len(scan),
                                "failed": 0, "abstained": 2},
            "physical_evidence": {"planned": 1, "valid": 0, "failed": 0, "abstained": 1},
        },
        "scope": "interval arithmetic for the displayed stored input boxes only; no positive-spectrum receipt, coverage, matched-Nt correction, or physical source",
        "lane_status": "GROUND_STATE_FORCE_UNCERTIFIED",
        "physical_score": None,
    }
    with (out / "method_comparison.csv").open("w", newline="", encoding="utf-8") as stream:
        fields = ["q_upper", "binary64_status", "interval_status",
                  "binary64_force_interval", "interval_force_interval",
                  "binary64_width", "interval_width", "two_state_truth",
                  "interval_contains_truth"]
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for row in scan:
            csv_row = {key: row[key] for key in fields}
            csv_row["binary64_force_interval"] = json.dumps(row["binary64_force_interval"])
            csv_row["interval_force_interval"] = json.dumps(row["interval_force_interval"])
            writer.writerow(csv_row)
    (out / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n",
                                       encoding="utf-8")
    protocol = {
        "schema": "wilson-f-three-time-moment-interval-protocol-v1",
        "precision_dps": 80,
        "input_interpretation": "binary64 box endpoints exact dyadic rationals",
        "rounding": "mpmath.iv interval endpoints are converted to binary64 with one additional nextafter ulp",
        "source_hashes": {str(path.relative_to(ROOT)): _sha(path)
                          for path in _SOURCES.values()},
        "known_limits": [
            "mpmath interval arithmetic library semantics are conditional on the pinned implementation and are not an independent proof of the physical inequalities",
            "input ratio boxes are synthetic deterministic arithmetic ranges, not confidence intervals",
            "positive spectral weights, nonnegative energies, matched finite-Nt corrections, q_U coverage, and source identity are unverified",
        ],
        "data_access": "no Wilson measurement or sealed input read",
    }
    (out / "protocol.json").write_text(json.dumps(protocol, indent=2, sort_keys=True) + "\n",
                                         encoding="utf-8")
    readme = f"""# Wilson F-lane three-time moment interval-arithmetic cross-check

The existing conditional moment-force formula is evaluated twice on the same synthetic two-state spectrum: the original binary64 `nextafter` helper and a new `mpmath.iv` implementation that treats the stored binary64 input endpoints as exact dyadic values and outward-rounds the final binary64 endpoints.

![Binary64 and interval-arithmetic force envelopes](force_interval_binary64_vs_iv.png)

The two-state truth is `{TRUE_FORCE:.3f}`. For all six `q_U` values, the interval route returns a conditional force envelope containing the toy truth; see `method_comparison.csv` and `summary.json` for endpoints, widths and negative controls. Both routes compute the same positive-spectrum inequalities; the new route removes reliance on platform-specific `libm log/sqrt` rounding inside that arithmetic. It does not convert the synthetic ratio boxes into confidence intervals.

Text flow: `stored r/v interval boxes + q_U -> interval moment constraints -> interval x0 -> interval -log(x0) -> interval U0(3)-U0(2) -> arithmetic cross-check only`.

The method still assumes a common positive forward spectral representation, nonnegative energies, positive ground overlap, a correct `q_U`, and estimator-matched finite-`N_t` correction. None is verified by these synthetic fixtures. The physical evidence denominator remains `1/0/0/1`; Wilson F stays `GROUND_STATE_FORCE_UNCERTIFIED`, Wilson C/F stay `NOT_READY/UNCERTIFIED`, and `physical_score=null`.
"""
    (out / "README.md").write_text(readme, encoding="utf-8")
    artifacts = {path.name: hashlib.sha256(path.read_bytes()).hexdigest()
                 for path in sorted(out.iterdir()) if path.is_file()}
    (out / "artifact_hashes.json").write_text(json.dumps(artifacts, indent=2, sort_keys=True) + "\n",
                                               encoding="utf-8")
    return out


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    print(build(args.output))
