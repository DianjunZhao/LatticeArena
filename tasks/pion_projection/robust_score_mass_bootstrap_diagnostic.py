"""Frozen synthetic panel check for the complete v1 variance-plus-departure risk."""
from __future__ import annotations

import csv
import hashlib
import json
from decimal import Decimal
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tasks.pion_projection.common import protocol
from tasks.pion_projection.robust_score_mass_bootstrap_interval import (
    complete_bootstrap_variance_interval,
    complete_risk_ratio_interval,
    enclose_complete_risk_ratio,
)
from tasks.pion_projection.statistics import (
    ReferenceFit,
    bootstrap_indices,
    inverse_covariance,
    risk,
    shape,
)


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / "tasks/pion_projection/robust_score_mass_bootstrap_cpu_20261203_v1"
MASS_DOMAIN = ("0.38", "0.42")
METHODS = ("natural", "taylor2")
ARTIFACTS = ("README.md", "summary.json", "risk_ratio_mass_cells.csv",
             "complete_risk_mass_profile.png")
SOURCE_PATHS = (
    "tasks/pion_projection/protocol.json",
    "tasks/pion_projection/statistics.py",
    "tasks/pion_projection/robust_score_mass_interval.py",
    "tasks/pion_projection/robust_score_mass_taylor.py",
    "tasks/pion_projection/robust_score_mass_bootstrap_interval.py",
    "tasks/pion_projection/robust_score_mass_bootstrap_diagnostic.py",
    "tests/test_pion_robust_score_mass_bootstrap.py",
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _array_hash(array: np.ndarray) -> str:
    data = np.ascontiguousarray(array)
    return hashlib.sha256(data.view(np.uint8)).hexdigest()


def build_synthetic_panel(seed: int = 20261203) -> dict[str, Any]:
    """Generate one paired 8-block, 3-channel periodic two-state panel."""
    p = protocol()
    nt = p["geometry"][3]
    times = np.arange(nt)
    ground = shape(0.40, times, nt)
    excited = shape(0.90, times, nt)
    nblocks = 8
    ratios = (0.020, 0.005, 0.050)  # reference, local, comparator
    rng = np.random.default_rng(seed)
    amplitudes = np.exp(rng.normal(0.0, 0.025, nblocks))
    excited_jitter = rng.normal(0.0, 0.001, nblocks)
    temporal_correlation = 0.45 ** np.abs(times[:, None] - times[None, :])
    common_noise = rng.multivariate_normal(np.zeros(nt), temporal_correlation, size=nblocks)
    channel_noise = rng.multivariate_normal(
        np.zeros(nt), temporal_correlation, size=(nblocks, len(ratios)),
    )
    data = np.empty((nblocks, len(ratios), nt), dtype=np.float64)
    for block in range(nblocks):
        for channel, ratio in enumerate(ratios):
            overlap = ratio + excited_jitter[block]
            data[block, channel] = (
                amplitudes[block] * ground
                + amplitudes[block] * overlap * excited
                + 1.5e-4 * (common_noise[block] + 0.35 * channel_noise[block, channel])
            )

    index = bootstrap_indices(nblocks, 12, seed + 1)
    config = {
        "geometry": list(p["geometry"]),
        "amplitude_window": list(p["amplitude_window"]),
        "score_window": list(p["score_window"]),
        "covariance_shrinkage": p["covariance_shrinkage"],
        "amplitude_z_min": 0.0,
        "mass_bounds": [0.1, 3.0],
        "reference_basis": [0],
    }
    reference = ReferenceFit(data, config, p["amplitude_window"])
    reference_fit, bootstrap_masses = reference.bootstrap(index)

    arms = {}
    for label, channel in (("local", 1), ("candidate", 2)):
        arm_data = data[:, channel:channel + 1, :].copy()
        values = arm_data[:, 0, :]
        means = values.mean(axis=0)
        bootstrap_means = values[index].mean(axis=1)
        late = config["amplitude_window"]
        inverse = inverse_covariance(values[:, late], config["covariance_shrinkage"])
        arms[label] = {
            "data_blocks": arm_data,
            "weights": np.asarray([1.0]),
            "mean": means,
            "bootstrap_means": bootstrap_means,
            "inverse": inverse,
            "bootstrap_masses": bootstrap_masses.copy(),
            "config": config,
        }
        arms[label]["bootstrap_variance"] = complete_bootstrap_variance_interval(
            bootstrap_means=bootstrap_means,
            inverse=inverse,
            bootstrap_masses=bootstrap_masses,
            temporal=nt,
            amplitude_times=tuple(config["amplitude_window"]),
            score_times=tuple(config["score_window"]),
        )
    return {
        "seed": seed,
        "data": data,
        "index": index,
        "bootstrap_masses": bootstrap_masses,
        "reference_fit": reference_fit,
        "arms": arms,
        "config": config,
        "protocol": p,
    }


def _interval_arm(arm: dict[str, Any]) -> dict[str, Any]:
    return {key: arm[key] for key in (
        "mean", "bootstrap_means", "inverse", "bootstrap_masses", "bootstrap_variance",
    )}


def _point_risk(panel: dict[str, Any], label: str, mass: float) -> dict[str, Any]:
    arm = panel["arms"][label]
    return risk(
        arm["data_blocks"], arm["weights"], mass, panel["bootstrap_masses"],
        panel["index"], panel["config"], require_valid=False,
        late_inverse=arm["inverse"],
    )


def _cells(result: dict[str, Any], case_id: str, method: str) -> list[dict[str, str]]:
    unresolved = {(row[0], row[1]): row[2] for row in result["unresolved_mass_intervals"]}
    rows = []
    represented = set()
    for index, cell in enumerate(result["cell_enclosures"]):
        lo, hi = cell["mass_interval"]
        represented.add((lo, hi))
        reason = unresolved.get((lo, hi), "")
        rows.append({
            "case_id": case_id, "method": method, "cell_index": str(index),
            "mass_lower": lo, "mass_upper": hi,
            "risk_ratio_lower": cell["risk_ratio"][0],
            "risk_ratio_upper": cell["risk_ratio"][1],
            "status": "UNRESOLVED" if reason else "ENCLOSED", "reason": reason,
        })
    for (lo, hi), reason in unresolved.items():
        if (lo, hi) not in represented:
            rows.append({"case_id": case_id, "method": method, "cell_index": "",
                         "mass_lower": lo, "mass_upper": hi,
                         "risk_ratio_lower": "", "risk_ratio_upper": "",
                         "status": "ABSTAINED", "reason": reason})
    return rows


def _plot(path: Path, methods: dict[str, dict[str, Any]], point_checks: list[dict[str, Any]]) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8))
    colors = {"natural": "#4778a8", "taylor2": "#c56c45"}
    unresolved_label_added = False
    for method, result in methods.items():
        for i, cell in enumerate(result["cell_enclosures"]):
            left, right = map(float, cell["mass_interval"])
            lo, hi = map(float, cell["risk_ratio"])
            axes[0].vlines((left + right) / 2, lo, hi, color=colors[method], alpha=0.65,
                           linewidth=1.0, label=method if i == 0 else None)
        outer = result["global_risk_ratio_outer_enclosure"]
        if outer:
            axes[0].axhspan(float(outer[0]), float(outer[1]), color=colors[method], alpha=0.08)
        for unresolved in result["unresolved_mass_intervals"]:
            left, right = map(float, unresolved[:2])
            axes[0].axvspan(
                left, right, facecolor=colors[method], edgecolor=colors[method],
                hatch="///", alpha=0.10,
                label="unresolved mass cells (hatched)" if not unresolved_label_added else None,
            )
            unresolved_label_added = True
    axes[0].axhline(1, color="#9B2C2C", linestyle="--", linewidth=1)
    axes[0].set_xlim(float(MASS_DOMAIN[0]), float(MASS_DOMAIN[1]))
    axes[0].set_xlabel("central reference mass m")
    axes[0].set_ylabel("risk(local; m) / risk(candidate; m)")
    axes[0].set_title("All mass-cell enclosures")
    axes[0].set_yscale("log")
    axes[0].set_ylim(1e-8, 1e8)
    axes[0].grid(alpha=0.2)
    axes[0].legend(frameon=False)

    xs = [row["mass"] for row in point_checks]
    ys = [100 * row["ratio"] for row in point_checks]
    axes[1].plot(xs, ys, "o-", color="#2D3748", markersize=4,
                 label="statistics.risk() point ratios")
    axes[1].axhline(100, color="#9B2C2C", linestyle="--", linewidth=1, label="equal risk")
    for method, result in methods.items():
        outer = result["global_risk_ratio_outer_enclosure"]
        if outer:
            axes[1].axhspan(100 * float(outer[0]), 100 * float(outer[1]),
                            color=colors[method], alpha=0.12, label=f"{method} full outer")
    axes[1].set_xlabel("central reference mass m")
    axes[1].set_ylabel("100 × risk ratio")
    axes[1].set_title("Point-value implementation cross-check")
    axes[1].set_yscale("log")
    axes[1].set_ylim(1e-5, 1e9)
    axes[1].grid(alpha=0.2)
    axes[1].legend(frameon=False, fontsize=8)
    fig.suptitle("Complete synthetic risk: bootstrap variance + departure")
    fig.tight_layout()
    fig.savefig(path, dpi=180)
    plt.close(fig)


def run(output: Path = DEFAULT_OUT, *, max_cells: int = 64,
        target_width: str = "0.10") -> dict[str, Any]:
    if output.exists():
        raise FileExistsError(f"refusing to overwrite bootstrap risk report: {output}")
    panel = build_synthetic_panel()
    local, candidate = map(_interval_arm, (panel["arms"]["local"], panel["arms"]["candidate"]))
    methods = {
        method: enclose_complete_risk_ratio(
            local=local, candidate=candidate, mass_domain=MASS_DOMAIN,
            method=method, target_ratio_width=target_width, max_cells=max_cells,
        )
        for method in METHODS
    }

    point_checks = []
    for mass in np.linspace(float(MASS_DOMAIN[0]), float(MASS_DOMAIN[1]), 9):
        local_value = _point_risk(panel, "local", float(mass))["risk"]
        candidate_value = _point_risk(panel, "candidate", float(mass))["risk"]
        point_checks.append({"mass": float(mass), "local_risk": local_value,
                             "candidate_risk": candidate_value,
                             "ratio": local_value / candidate_value})

    # Point calculations use NumPy float64. Record the discrepancy explicitly;
    # this is an audit tolerance, not a proof of the production arithmetic.
    point_tolerances = []
    for row in point_checks:
        m = Decimal.from_float(row["mass"])
        interval = complete_risk_ratio_interval(
            (m, m), local=local, candidate=candidate, method="taylor2",
        )
        distance = max(Decimal(0), interval[0] - Decimal.from_float(row["ratio"]),
                       Decimal.from_float(row["ratio"]) - interval[1])
        point_tolerances.append(str(distance))

    rows = []
    for method, result in methods.items():
        rows.extend(_cells(result, "paired_synthetic_bootstrap", method))
    output.mkdir(parents=True, exist_ok=False)
    csv_path = output / "risk_ratio_mass_cells.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        fields = ("case_id", "method", "cell_index", "mass_lower", "mass_upper",
                  "risk_ratio_lower", "risk_ratio_upper", "status", "reason")
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    _plot(output / "complete_risk_mass_profile.png", methods, point_checks)

    planned = len(METHODS)
    valid = sum(result["outer_enclosure_complete"] for result in methods.values())
    summary = {
        "schema": "pion-complete-variance-departure-continuous-mass-v1",
        "classification": "SYNTHETIC_FROZEN_BOOTSTRAP_PANEL_METHOD_DIAGNOSTIC",
        "certified": False,
        "certified_arithmetic": True,
        "physical_score": None,
        "mass_domain": list(MASS_DOMAIN),
        "seed": panel["seed"],
        "block_count": len(panel["data"]),
        "channel_count": panel["data"].shape[1],
        "bootstrap_draw_count": len(panel["index"]),
        "bootstrap_masses": panel["bootstrap_masses"].tolist(),
        "bootstrap_index_sha256": _array_hash(panel["index"]),
        "synthetic_panel_sha256": _array_hash(panel["data"]),
        "reference_fit": panel["reference_fit"],
        "windows": {"amplitude": panel["config"]["amplitude_window"],
                    "score": panel["config"]["score_window"],
                    "temporal_extent": panel["config"]["geometry"][3]},
        "arms": {
            label: {"weights": arm["weights"].tolist(),
                    "mean_sha256": _array_hash(arm["mean"]),
                    "bootstrap_means_sha256": _array_hash(arm["bootstrap_means"]),
                    "late_inverse_sha256": _array_hash(arm["inverse"]),
                    "bootstrap_variance_interval": [str(x) for x in arm["bootstrap_variance"]]}
            for label, arm in panel["arms"].items()
        },
        "methods": methods,
        "point_checks": point_checks,
        "point_ratio_interval_distance_max": max(map(float, point_tolerances)),
        "point_ratio_check_rule": "Each statistics.risk() point ratio must be within the recorded absolute distance of the 64-dps outward interval; NumPy binary64 residuals are not claimed as rigorously enclosed.",
        "scenario_denominator": {"planned": planned, "valid": valid, "failed": 0,
                                 "abstained": planned - valid,
                                 "unit": "method with a full bounded risk-ratio outer enclosure"},
        "cell_denominator": {"planned": len(rows),
                             "valid": sum(row["status"] == "ENCLOSED" for row in rows),
                             "failed": 0,
                             "abstained": sum(row["status"] != "ENCLOSED" for row in rows),
                             "unit": "closed or retained unresolved mass cell"},
        "text_flow": (
            "fixed synthetic 8-block/12-resample panel -> one shared bootstrap index matrix and fitted bootstrap masses -> "
            "statistics.risk variance + departure definition -> outward natural/Taylor2 mass cells -> "
            "point-value float cross-check with explicit tolerance -> image/CSV and retained abstentions -> physical_score=null"
        ),
        "limitations": [
            "synthetic data only; no production, validation, held-out, gap, or sealed data was opened",
            "the bootstrap panel is not an independent source of Markov coverage and its mass family has no coverage receipt",
            "a small point mismatch tolerance checks formula alignment but does not certify NumPy/GPU rounding",
            "the helper assumes the frozen late-time inverse covariance and bootstrap masses are the declared inputs",
        ],
        "source_sha256": {name: _sha256(ROOT / name) for name in SOURCE_PATHS},
    }
    (output / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    readme = [
        "# Continuous mass enclosure of complete synthetic Pion risk", "",
        "This CPU diagnostic extends the preceding noiseless departure-only interval to the exact `statistics.risk()` formula: bootstrap sample variance of `q_b(t)` plus mean squared central departure `\u27e8(q(t)-1)^2\u27e9`. It uses a fixed synthetic panel, the same bootstrap index matrix for local/candidate arms, fixed bootstrap mass estimates, and frozen arm-specific late-time inverse covariances.", "",
        "![Complete variance-plus-departure risk profile](complete_risk_mass_profile.png)", "",
        "The left panel shows every retained cell interval for both methods over the same mass domain; hatched regions are unresolved boxes with no finite ratio interval. The right panel overlays nine direct `statistics.risk()` float64 point ratios and the ratio-one line. Point checks are compared with the 64-digit interval using the explicitly reported maximum absolute distance; this confirms formula alignment within tolerance but is not an outward proof for NumPy arithmetic.", "",
        "| Method | Status | Leaves | Unresolved cells | Outer risk-ratio interval |", "|---|---|---:|---:|---|",
    ]
    for method in METHODS:
        result = methods[method]
        readme.append(
            f"| `{method}` | `{result['status']}` | {result['cell_count']} | "
            f"{result['unresolved_count']} | `{result['global_risk_ratio_outer_enclosure']}` |"
        )
    readme += [
        "",
        f"Scenario denominator: `{planned}/{valid}/0/{planned-valid}` planned/valid/failed/abstained. Cell denominator: `{len(rows)}/{summary['cell_denominator']['valid']}/0/{summary['cell_denominator']['abstained']}` planned/valid/failed/abstained. Every unresolved cell and reason is in `risk_ratio_mass_cells.csv`.", "",
        "Text flow: `8 fixed synthetic blocks -> 12 paired resamples -> reference-fit bootstrap masses -> complete variance + departure risk from statistics.risk() -> natural and second-order outward interval cells -> float point cross-check -> explicit status denominator`. The reference mass domain is a diagnostic interval only; it was not calibrated as a confidence set.", "",
        "No physical Pion score is produced. There is no chain-dependence, anchor/reference joint-coverage, source lineage, production GPU, or sealed-data evidence in this artifact. Status remains `NOT_READY/UNCERTIFIED`, `physical_score=null`; no real PP/A4P or gauge/propagator files were read.", "",
    ]
    (output / "README.md").write_text("\n".join(readme), encoding="utf-8")
    artifacts = {name: _sha256(output / name) for name in ARTIFACTS}
    (output / "SHA256SUMS").write_text(
        "".join(f"{digest}  {name}\n" for name, digest in artifacts.items()),
        encoding="utf-8",
    )
    summary["artifact_sha256"] = artifacts
    return summary


def main() -> int:
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--max-cells", type=int, default=64)
    parser.add_argument("--target-width", default="0.10")
    args = parser.parse_args()
    result = run(args.output, max_cells=args.max_cells, target_width=args.target_width)
    print(json.dumps({
        "output": str(args.output),
        "denominator": result["scenario_denominator"],
        "cell_denominator": result["cell_denominator"],
        "point_ratio_interval_distance_max": result["point_ratio_interval_distance_max"],
        "methods": {name: {key: result["methods"][name][key] for key in (
            "status", "cell_count", "unresolved_count", "global_risk_ratio_outer_enclosure",
        )} for name in METHODS},
        "physical_score": None,
    }, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
