"""Build a synthetic CPU comparison of three- and four-time F-lane bounds."""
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

from .f_lane_four_time_moment_force import (
    ground_force_interval_from_four_time_moments_iv,
)
from .f_lane_three_time_moment_force_diagnostic import (
    E0,
    GAP,
    Q_TRUE,
    Q_UPPER_GRID,
)


ROOT = Path(__file__).resolve().parents[2]
TASK_DIR = Path(__file__).resolve().parent
DEFAULT_OUT = TASK_DIR / "f_lane_four_time_moment_force_20261201_v1"
RATIO_HALF_WIDTH = 1.0e-7
TRUE_FORCE = float(E0[1] - E0[0])
SOURCE_PATHS = (
    "tasks/wilson_loop/f_lane_four_time_moment_force.py",
    "tasks/wilson_loop/f_lane_four_time_moment_force_diagnostic.py",
    "tasks/wilson_loop/f_lane_three_time_moment_force.py",
    "tasks/wilson_loop/f_lane_three_time_moment_force_interval.py",
    "tasks/wilson_loop/f_lane_three_time_moment_force_diagnostic.py",
    "tests/test_wilson_f_lane_four_time_moment_force.py",
)


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _positive_spectrum_moments(
    ground_energies: object,
    gaps: object,
    excited_ratios_at_t5: object,
) -> tuple[np.ndarray, dict[str, Any]]:
    ground = np.asarray(ground_energies, dtype=np.float64)
    gap_values = np.asarray(gaps, dtype=np.float64)
    ratios = np.asarray(excited_ratios_at_t5, dtype=np.float64)
    if ground.shape != (2,) or gap_values.ndim != 2 or gap_values.shape[0] != 2:
        raise ValueError("fixture must have two radii and one or more excited-state gaps")
    if ratios.shape != gap_values.shape or np.any(ground <= 0.0) or np.any(gap_values <= 0.0):
        raise ValueError("fixture energies/gaps/ratios have invalid shapes or signs")
    if not np.isfinite(ground).all() or not np.isfinite(gap_values).all():
        raise ValueError("fixture energies must be finite")
    if not np.isfinite(ratios).all() or np.any(ratios < 0.0):
        raise ValueError("fixture T=5 excited-to-ground ratios must be finite and nonnegative")

    rows: list[list[list[float]]] = []
    details = []
    for radius_index in range(2):
        e0 = float(ground[radius_index])
        excited_energies = e0 + gap_values[radius_index]
        amplitude = np.concatenate((
            np.asarray([1.0]),
            ratios[radius_index] * np.exp(gap_values[radius_index] * 5.0),
        ))
        state_energies = np.concatenate((np.asarray([e0]), excited_energies))
        correlators = {
            time: float(np.sum(amplitude * np.exp(-state_energies * time)))
            for time in (4, 5, 6, 7)
        }
        values = [correlators[time] / correlators[4] for time in (5, 6, 7)]
        rows.append([[value - RATIO_HALF_WIDTH, value + RATIO_HALF_WIDTH]
                     for value in values])
        details.append({
            "radius": radius_index + 2,
            "ground_energy": e0,
            "excited_energies": excited_energies.tolist(),
            "excited_to_ground_ratios_at_t5": ratios[radius_index].tolist(),
            "C4_C5_C6_C7": [correlators[time] for time in (4, 5, 6, 7)],
            "m1_m2_m3": values,
        })
    return np.asarray(rows, dtype=np.float64), {"radius_fixtures": details}


def _build_two_state_moments() -> tuple[np.ndarray, dict[str, Any]]:
    return _positive_spectrum_moments(
        E0,
        GAP[:, None],
        np.full((2, 1), Q_TRUE, dtype=np.float64),
    )


def build(output: str | Path = DEFAULT_OUT) -> dict[str, Any]:
    out = Path(output)
    if out.exists():
        raise FileExistsError(f"refusing to overwrite four-time moment report: {out}")
    out.mkdir(parents=True)
    moments, two_state_fixture = _build_two_state_moments()
    scan = []
    for q_upper in Q_UPPER_GRID:
        result = ground_force_interval_from_four_time_moments_iv(
            moments, [q_upper, q_upper], precision_dps=80,
        )
        interval = result.get("ground_force_interval")
        baseline_interval = result.get("three_time_force_interval")
        scan.append({
            "q_upper_at_t5": q_upper,
            "status": result["status"],
            "three_time_force_interval": baseline_interval,
            "four_time_force_interval": interval,
            "three_time_width": None if baseline_interval is None else baseline_interval[1] - baseline_interval[0],
            "four_time_width": result.get("interval_width"),
            "contains_two_state_truth": bool(
                interval is not None and interval[0] <= TRUE_FORCE <= interval[1]
            ),
            "ground_node_intervals": result.get("ground_node_intervals"),
            "three_time_ground_node_intervals": result.get("three_time_ground_node_intervals"),
            "rayleigh_bounds": result.get("rayleigh_bounds"),
        })

    three_state_moments, three_state_fixture = _positive_spectrum_moments(
        E0,
        np.asarray([[0.45, 1.0], [0.55, 1.15]], dtype=np.float64),
        np.asarray([[3.0, 1.0], [3.0, 1.0]], dtype=np.float64),
    )
    weak_overlap = ground_force_interval_from_four_time_moments_iv(
        three_state_moments, [4.0, 4.0], precision_dps=80,
    )
    weak_overlap_force = weak_overlap.get("ground_force_interval")

    rank_one = ground_force_interval_from_four_time_moments_iv(
        np.asarray([[[0.5, 0.5], [0.25, 0.25], [0.125, 0.125]],
                    [[0.5, 0.5], [0.25, 0.25], [0.125, 0.125]]]),
        [0.0, 0.0], precision_dps=80,
    )
    rank_one_statuses = [row["status"] for row in rank_one.get("rayleigh_bounds", [])]

    try:
        ground_force_interval_from_four_time_moments_iv(
            moments, [0.1, 0.1], time_extents=(5, 6, 7, 8),
        )
        wrong_stencil = "UNEXPECTED_ACCEPT"
    except ValueError:
        wrong_stencil = "REJECTED_WRONG_TIME_STENCIL"
    malformed = ground_force_interval_from_four_time_moments_iv(
        [[[0.7, 0.7], [0.8, 0.8], [0.4, 0.4]],
         [[0.7, 0.7], [0.8, 0.8], [0.4, 0.4]]],
        [0.1, 0.1],
    )

    x = np.arange(len(scan))
    old_width = np.asarray([row["three_time_width"] for row in scan], dtype=float)
    new_width = np.asarray([row["four_time_width"] for row in scan], dtype=float)
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.7), constrained_layout=True)
    axes[0].plot(x, old_width, "o--", color="#75869b", label="T=5,6,7 bound")
    axes[0].plot(x, new_width, "o-", color="#216a9b", label="T=4,5,6,7 Hausdorff bound")
    axes[0].set_xticks(x, [f"{q:g}" for q in Q_UPPER_GRID])
    axes[0].set_xlabel(r"assumed $q_U$ at $T=5$")
    axes[0].set_ylabel("conditional force interval width")
    axes[0].set_title("Four-time moments tighten the lower node edge")
    axes[0].grid(alpha=0.25)
    axes[0].legend(frameon=False)

    new_nodes = scan[0]["ground_node_intervals"]
    base_nodes = scan[0]["three_time_ground_node_intervals"]
    radii = np.asarray([2, 3])
    axes[1].errorbar(radii - 0.05,
                     [row[0] for row in new_nodes],
                     yerr=[[row[0] - row[0] for row in new_nodes],
                           [row[1] - row[0] for row in new_nodes]],
                     fmt="o", capsize=4, color="#216a9b", label="four-time x0 interval")
    axes[1].scatter(radii + 0.05, [row[0] for row in base_nodes], marker="x", s=60,
                    color="#75869b", label="three-time lower x0")
    axes[1].scatter(radii - 0.05, [np.exp(-E0[i]) for i in range(2)],
                    marker="_", s=160, color="#b24a31", label="two-state true x0")
    axes[1].set_xticks(radii, ["R=2", "R=3"])
    axes[1].set_ylabel(r"ground node $x_0=e^{-U_0}$")
    axes[1].set_title(r"At the tightest $q_U$ setting")
    axes[1].grid(axis="y", alpha=0.25)
    axes[1].legend(frameon=False, fontsize=8)
    fig.suptitle("Synthetic positive-spectrum F-lane moment cross-check")
    fig.savefig(out / "three_vs_four_time_force_bounds.png", dpi=180)
    plt.close(fig)

    valid = sum(row["status"] == "CONDITIONAL_POSITIVE_SPECTRUM_FORCE_INTERVAL" for row in scan)
    weak_truth = weak_overlap_force is not None and weak_overlap_force[0] <= TRUE_FORCE <= weak_overlap_force[1]
    summary = {
        "schema": "wilson-f-four-time-moment-force-diagnostic-v1",
        "status": "SYNTHETIC_METHOD_DIAGNOSTIC_ONLY",
        "formula": {
            "moments": "m_j=C(4+j)/C4=E_T4[X^j], j=0..3, X=exp(-U_n)",
            "pencil": "M0=[[1,m1],[m1,m2]], M1=[[m1,m2],[m2,m3]], x0 >= z^T M1 z/(z^T M0 z) for every fixed z",
            "four_time_lower": "use a centre-selected fixed z, then interval-evaluate its Rayleigh quotient over the full moment box",
            "upper_and_force": "retain existing T=5 q_U three-time upper x0 bound; U0=-log(x0); F0=U0(R=3)-U0(R=2)",
        },
        "two_state_fixture": {
            **two_state_fixture,
            "true_force_R3_minus_R2": TRUE_FORCE,
            "q_true_at_t5": Q_TRUE,
            "ratio_box_half_width": RATIO_HALF_WIDTH,
            "input_semantics": "deterministic +/- boxes around analytic synthetic C4..C7 ratios, not statistical intervals or matched-Nt-corrected data",
        },
        "q_upper_scan": scan,
        "three_state_weak_overlap_control": {
            **three_state_fixture,
            "status": weak_overlap["status"],
            "force_interval": weak_overlap_force,
            "contains_truth": bool(weak_truth),
            "q_upper_at_t5": [4.0, 4.0],
        },
        "negative_controls": {
            "rank_one_single_state_rayleigh_fallback": {
                "status": rank_one["status"],
                "rayleigh_statuses": rank_one_statuses,
                "denominator": "1/1/0/0 if the baseline remains valid; centre-matrix singularity must use the fallback",
            },
            "wrong_time_stencil": wrong_stencil,
            "out_of_order_moments": malformed["status"],
        },
        "denominators": {
            "synthetic_cases": {
                "planned": len(scan) + 4,
                "valid": (valid + int(weak_truth)
                          + int(rank_one["status"] == "CONDITIONAL_POSITIVE_SPECTRUM_FORCE_INTERVAL")),
                "failed": 0,
                "abstained": (len(scan) + 4 - valid - int(weak_truth)
                              - int(rank_one["status"] == "CONDITIONAL_POSITIVE_SPECTRUM_FORCE_INTERVAL")),
            },
            "physical_evidence": {"planned": 1, "valid": 0, "failed": 0, "abstained": 1},
        },
        "lane_status": "GROUND_STATE_FORCE_UNCERTIFIED",
        "physical_score": None,
        "data_access": "No Wilson measurement, sealed input, GPU or QUDA was read.",
    }
    with (out / "comparison.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=(
            "q_upper_at_t5", "three_time_width", "four_time_width",
            "contains_two_state_truth", "status",
        ), lineterminator="\n")
        writer.writeheader()
        for row in scan:
            writer.writerow({key: row[key] for key in writer.fieldnames})
    (out / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n",
                                       encoding="utf-8")
    protocol = {
        "schema": "wilson-f-four-time-moment-force-protocol-v1",
        "precision_dps": 80,
        "input_interpretation": "stored binary64 endpoints are exact dyadic values for mpmath.iv arithmetic",
        "source_hashes": {path: _sha(ROOT / path) for path in SOURCE_PATHS},
        "assumptions_not_established": [
            "positive transfer-matrix spectral weights and nonnegative energies for the production observable",
            "matched Nt=16/32 thermal and mixed correction on the same estimator",
            "joint coverage of all C4..C7 moment boxes and q_U at both radii",
            "independent positive reference-force lower bound and frozen force error budget",
        ],
        "what_this_diagnostic_tests": [
            "fixed-vector Rayleigh inequality on positive two-state and weak-overlap three-state toys",
            "interval enclosure of the Rayleigh quotient over deterministic input boxes",
            "safe fallback when centre moment matrix is rank deficient",
        ],
        "data_access": "No measurement files, sealed inputs, GPU or QUDA were read.",
    }
    (out / "protocol.json").write_text(json.dumps(protocol, indent=2, sort_keys=True) + "\n",
                                         encoding="utf-8")
    readme = f"""# Wilson F-lane four-time positive-moment force cross-check

**Synthetic CPU diagnostic only.** This adds a necessary spectral moment inequality to the existing T=5,6,7 overlap-bound cross-check. It does not change the F primary estimand (ground-state static force), the C finite-T Creutz estimand, or the production decision contract.

For a common positive forward spectral trace `C(T)=sum_n A_n exp(-U_n T)`, set `X=exp(-U_n)` and use positive T=4 weights. Then `m_j=C(4+j)/C4=E[X^j]`, with `m0=1`. For every fixed vector `z=(a,b)`,

```text
0 <= E[(x0-X)(a+bX)^2] = z^T (x0 M0-M1) z
M0 = [[1,m1],[m1,m2]],   M1 = [[m1,m2],[m2,m3]]
therefore x0 >= z^T M1 z / (z^T M0 z),   x0=exp(-U0).
```

The vector is selected from the centre of each synthetic box, but the numerator and denominator are then outward-evaluated over the **entire** stored binary64 box with `mpmath.iv`. This keeps vector selection from being mistaken for evidence. If the denominator lower bound is not positive or the candidate is not informative, the helper falls back to the existing three-time lower node bound. The existing T=5 `q_U` inequality still supplies the upper node bound; energies and `U0(R=3)-U0(R=2)` follow through `-log`.

![Three-time and four-time conditional force bounds](three_vs_four_time_force_bounds.png)

Across the six `q_U` values, compare old/new force widths in `comparison.csv`. The two-state truth is `{TRUE_FORCE:.3f}`. A weak-overlap three-state case, a rank-one single-state fallback, a wrong-time stencil, and an out-of-order moment control are also recorded. These deterministic fixtures check algebra and interval propagation only; they are not confidence intervals or coverage calibration.

Text flow: `same positive C4..C7 -> m1,m2,m3 box -> centre proposes fixed z -> interval bound on zᵀM1z/zᵀM0z -> max with T5 three-time lower; retain T5 q_U upper -> -log energy boxes -> signed R3-R2 force interval`. Production use additionally requires the same estimator's matched `Nt=16/32` correction, source/configuration IDs, simultaneous four-moment and `q_U` coverage, positive reference-force lower bound, contamination/precision budget, and independent review. Missing any prerequisite means `ABSTAIN`.

The physical evidence denominator remains `1/0/0/1`; F is `GROUND_STATE_FORCE_UNCERTIFIED`, Wilson C/F remain `NOT_READY/UNCERTIFIED`, and `physical_score=null`.
"""
    (out / "README.md").write_text(readme, encoding="utf-8")
    artifacts = {path.name: _sha(path) for path in sorted(out.iterdir()) if path.is_file()}
    (out / "artifact_hashes.json").write_text(json.dumps(artifacts, indent=2, sort_keys=True) + "\n",
                                               encoding="utf-8")
    return summary


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    print(json.dumps(build(args.output), indent=2, sort_keys=True))
