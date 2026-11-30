"""Build a text/plot package for the synthetic F-lane moment cross-check."""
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

from .f_lane_three_time_moment_force import (
    ground_force_interval_from_three_time_moments,
)


ROOT = Path(__file__).resolve().parents[2]
TASK_DIR = Path(__file__).resolve().parent
DEFAULT_OUT = TASK_DIR / "f_lane_three_time_moment_force_20261201_v1"
SOURCE_PATHS = (
    "tasks/wilson_loop/f_lane_three_time_moment_force.py",
    "tasks/wilson_loop/f_lane_three_time_moment_force_diagnostic.py",
    "tests/test_wilson_f_lane_three_time_moment_force.py",
)
E0 = np.asarray([0.35, 0.46])
GAP = np.asarray([0.70, 0.80])
Q_TRUE = 0.05
Q_UPPER_GRID = (0.05, 0.10, 0.25, 1.0, 4.0, 20.0)
RATIO_HALF_WIDTH = 1.0e-7
TRUE_FORCE = float(E0[1] - E0[0])


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _two_state_moment_boxes() -> tuple[np.ndarray, np.ndarray, dict[str, Any]]:
    """Construct C5,C6,C7 from a positive two-state spectrum at R=2,3."""
    r_values = []
    v_values = []
    details = []
    for radius_index in range(2):
        e0 = float(E0[radius_index])
        gap = float(GAP[radius_index])
        e1 = e0 + gap
        # At T=5, excited/ground forward contribution is exactly Q_TRUE.
        a0 = 1.0
        a1 = Q_TRUE * float(np.exp(gap * 5.0))
        correlator = {
            time: a0 * np.exp(-e0 * time) + a1 * np.exp(-e1 * time)
            for time in (5, 6, 7)
        }
        r = float(correlator[6] / correlator[5])
        v = float(correlator[7] / correlator[5])
        r_values.append(r)
        v_values.append(v)
        details.append({
            "radius": radius_index + 2,
            "ground_energy": e0,
            "excited_energy": e1,
            "excited_to_ground_forward_ratio_at_T5": Q_TRUE,
            "amplitudes": [a0, a1],
            "C5_C6_C7": [float(correlator[t]) for t in (5, 6, 7)],
            "r_C6_over_C5": r,
            "v_C7_over_C5": v,
        })
    r_values = np.asarray(r_values)
    v_values = np.asarray(v_values)
    r_boxes = np.column_stack((r_values - RATIO_HALF_WIDTH,
                               r_values + RATIO_HALF_WIDTH))
    v_boxes = np.column_stack((v_values - RATIO_HALF_WIDTH,
                               v_values + RATIO_HALF_WIDTH))
    return r_boxes, v_boxes, {"radius_fixtures": details}


def _run(q_upper: float, r_boxes: np.ndarray, v_boxes: np.ndarray) -> dict[str, Any]:
    return ground_force_interval_from_three_time_moments(
        r_boxes, v_boxes, [q_upper, q_upper]
    )


def build(output: Path = DEFAULT_OUT) -> dict[str, Any]:
    output.mkdir(parents=True, exist_ok=False)
    r_boxes, v_boxes, fixture = _two_state_moment_boxes()
    scan = []
    for q_upper in Q_UPPER_GRID:
        result = _run(q_upper, r_boxes, v_boxes)
        interval = result.get("ground_force_interval")
        scan.append({
            "q_upper": q_upper,
            "status": result["status"],
            "ground_force_lower": None if interval is None else interval[0],
            "ground_force_upper": None if interval is None else interval[1],
            "interval_width": result.get("interval_width"),
            "contains_two_state_truth": bool(
                interval is not None and interval[0] <= TRUE_FORCE <= interval[1]
            ),
            "ground_node_intervals": result.get("ground_node_intervals"),
        })

    inconsistent = ground_force_interval_from_three_time_moments(
        [[0.60, 0.60], [0.60, 0.60]],
        [[0.20, 0.20], [0.20, 0.20]],
        [0.10, 0.10],
    )
    try:
        ground_force_interval_from_three_time_moments(
            r_boxes, v_boxes, [0.10, 0.10], radii=(2, 4)
        )
        wrong_radii = "UNEXPECTED_ACCEPT"
    except ValueError:
        wrong_radii = "ABSTAIN_WRONG_STENCIL_RADII"

    fig, ax = plt.subplots(figsize=(8.5, 5.1), constrained_layout=True)
    x = np.arange(len(scan))
    lower = np.asarray([row["ground_force_lower"] for row in scan], dtype=float)
    upper = np.asarray([row["ground_force_upper"] for row in scan], dtype=float)
    ax.fill_between(x, lower, upper, color="#7ca7d8", alpha=0.42,
                    label="conditional force interval")
    ax.plot(x, lower, "o-", color="#24588a", label="lower endpoint")
    ax.plot(x, upper, "o-", color="#c15b31", label="upper endpoint")
    ax.axhline(TRUE_FORCE, color="#236b45", linestyle="--", linewidth=1.6,
               label=f"two-state truth = {TRUE_FORCE:.3f}")
    ax.set_xticks(x, [f"{q:g}" for q in Q_UPPER_GRID])
    ax.set_xlabel(r"assumed upper bound $q_U$ on excited/ground weight at $T=5$")
    ax.set_ylabel(r"$U_0(3)-U_0(2)$ (lattice units)")
    ax.set_title("Looser overlap bound widens the conditional force envelope")
    ax.grid(alpha=0.25)
    ax.legend(frameon=False, ncols=2)
    fig.savefig(output / "force_interval_vs_q_upper.png", dpi=180)
    plt.close(fig)

    summary = {
        "schema": "wilson-f-three-time-moment-force-diagnostic-v1",
        "status": "SYNTHETIC_METHOD_DIAGNOSTIC_ONLY",
        "formula": {
            "moments": "r=C6f/C5f=E_w[x], v=C7f/C5f=E_w[x^2], x=exp(-U_n), w_n proportional to A_n exp(-5 U_n)",
            "ground_weight": "eta >= 1/(1+q_U)",
            "node_bounds": "max(r, v/r) <= x0 <= r + sqrt((1-eta)/eta * (v-r^2))",
            "energy": "U0=-log(x0); force interval is [L_U3-U2, U_U3-L_U2] for radii (2,3)",
        },
        "synthetic_fixture": {
            **fixture,
            "q_true_at_T5": Q_TRUE,
            "ground_energies_R2_R3": E0.tolist(),
            "true_ground_force": TRUE_FORCE,
            "ratio_box_half_width": RATIO_HALF_WIDTH,
            "ratio_boxes": {
                "r_C6_over_C5": r_boxes.tolist(),
                "v_C7_over_C5": v_boxes.tolist(),
            },
            "interpretation": "The ratio boxes are deterministic +/- epsilon arithmetic fixtures; they are not confidence intervals or finite-Nt-corrected measurements.",
        },
        "q_upper_scan": scan,
        "negative_controls": [
            {
                "scenario": "first_second_moment_inconsistent",
                "status": inconsistent["status"],
                "denominator": "1/0/0/1",
            },
            {
                "scenario": "wrong_radius_stencil",
                "status": wrong_radii,
                "denominator": "1/0/0/1",
            },
        ],
        "scenario_denominator": {
            "planned": len(scan) + 2,
            "valid": sum(row["status"] == "CONDITIONAL_POSITIVE_SPECTRUM_FORCE_INTERVAL" for row in scan),
            "failed": 0,
            "abstained": 2,
            "meaning": "deterministic spectrum/metadata controls only",
        },
        "physical_evidence_denominator": {
            "planned": 1,
            "valid": 0,
            "failed": 0,
            "abstained": 1,
            "reason": "no raw positive Wilson trace, matched Nt correction, simultaneous r/v coverage, q_U receipt, or independent review",
        },
        "lane_status": "GROUND_STATE_FORCE_UNCERTIFIED",
        "physical_score": None,
        "data_access": "No Wilson files, sealed inputs, GPU, or QUDA were read.",
    }
    with (output / "q_upper_scan.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(
            stream,
            fieldnames=("q_upper", "status", "ground_force_lower", "ground_force_upper",
                        "interval_width", "contains_two_state_truth"),
            lineterminator="\n",
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(scan)
    (output / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    protocol = {
        **summary,
        "source_hashes": {relative: _sha(ROOT / relative) for relative in SOURCE_PATHS},
        "floating_point_note": (
            "The helper pads binary64 operations with nextafter; Python/libm elementary-function rounding is platform-dependent, "
            "so this artifact is a numerical cross-check and not a formal real-arithmetic interval certificate."
        ),
        "what_this_does_not_establish": [
            "positive transfer-matrix spectral representation or nonnegative energies for the requested production observable",
            "same-estimator matched Nt=16/32 thermal correction or q_U coverage",
            "joint coverage of all four moments at R=2,3 or independent coverage calibration",
            "force precision, reference-force positivity, GPU/QUDA production, or a physical score",
        ],
    }
    (output / "protocol.json").write_text(
        json.dumps(protocol, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    readme = [
        "# Wilson F-lane three-time spectral-moment force cross-check",
        "",
        "**Synthetic deterministic CPU diagnostic only.** No raw Wilson loops, matched `N_t=16/32` data, sealed inputs, GPU, or QUDA were read. The displayed ratio boxes are hand-constructed `±1e-7` arithmetic boxes, not statistical confidence intervals and not finite-`N_t` corrected measurements.",
        "",
        "For a positive forward trace `C(T)=sum_n A_n exp(-U_n T)`, define `x_n=exp(-U_n)` and normalize weights at `T=5`. Then `r=C6/C5=E_w[x]`, `v=C7/C5=E_w[x^2]`. If `q_U` bounds the excited-to-ground forward contribution ratio at `T=5`, the ground weight is at least `eta=1/(1+q_U)`. Positivity and the fact that `x_0=max_n x_n` imply `max(r,v/r) <= x_0`; the variance decomposition gives `x_0 <= r + sqrt((1-eta)/eta * (v-r^2))`. Transforming with `U_0=-log(x_0)` yields per-radius energy intervals and then the conservative discrete force interval `U_0(3)-U_0(2)`.",
        "",
        f"The constructed two-state fixture has ground energies `{E0[0]:.2f}` and `{E0[1]:.2f}` at radii 2 and 3, true force `{TRUE_FORCE:.3f}`, and excited-to-ground forward ratio `{Q_TRUE:.2f}` at `T=5`. The plot shows that increasing `q_U` widens the conditional interval; the true force remains inside all six intervals. This verifies arithmetic behavior on this fixture only, not statistical coverage.",
        "",
        "![Conditional force intervals as q_U widens](force_interval_vs_q_upper.png)",
        "",
        "Text flow: `positive C5,C6,C7 at R=2,3 -> simultaneous r/v boxes + same-event q_U -> conditional x0 bounds -> -log energy boxes -> signed R3-R2 force interval -> compare with primary joint-fit result under its own error budget`. Missing any of positive-spectrum evidence, estimator-matched finite-`N_t` correction, joint `r/v` coverage, or `q_U` receipt means `ABSTAIN`; the interval cannot replace the primary joint fit or its calibration.",
        "",
        "The helper uses binary64 `nextafter` padding. Python/libm `log` and `sqrt` are not universally guaranteed correctly rounded, so the output is not a formal arbitrary-precision interval proof. It assumes its input box endpoints already enclose the true ratios.",
        "",
        "The physical evidence denominator remains `planned/valid/failed/abstained = 1/0/0/1`; F remains `GROUND_STATE_FORCE_UNCERTIFIED`, Wilson C/F remain `NOT_READY/UNCERTIFIED`, and `physical_score=null`.",
        "",
        "Next work when authentic source receipts are available: bind raw positive `C5,C6,C7` arrays and IDs; apply the estimator-matched `N_t=16/32` correction; establish simultaneous coverage for both `r/v` boxes at both radii and `q_U` under the frozen F-family alpha ledger; run this reducer as a cross-check beside the unchanged primary nonlinear joint fit; show force interval width, precision-budget remainder, and complete planned/valid/failed/abstained counts. If any shared premise fails, retain `ABSTAIN`.",
        "",
        "See `protocol.json`, `summary.json`, and `q_upper_scan.csv` for machine-readable values and hashes.",
    ]
    (output / "README.md").write_text("\n".join(readme) + "\n", encoding="utf-8")
    artifact_names = (
        "README.md", "protocol.json", "summary.json", "q_upper_scan.csv",
        "force_interval_vs_q_upper.png",
    )
    (output / "artifact_hashes.json").write_text(
        json.dumps({name: _sha(output / name) for name in artifact_names},
                   indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return summary


if __name__ == "__main__":
    print(json.dumps(build(), indent=2, sort_keys=True))
