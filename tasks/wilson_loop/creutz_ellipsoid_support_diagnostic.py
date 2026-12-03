"""Synthetic visualization for exact joint ellipsoid Creutz bounds."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from tasks.wilson_loop.creutz_ground_state_bridge import (
    creutz_ground_state_log_residual_bound,
    exact_ellipsoid_creutz_stencil_extrema,
)


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / "tasks/wilson_loop/creutz_ellipsoid_support_20261203_v1"


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(output: Path = DEFAULT_OUT) -> dict[str, Any]:
    output.mkdir(parents=True, exist_ok=True)
    epsilons = [0.02] * 4
    marginal = creutz_ground_state_log_residual_bound(epsilons)
    isotropic_shape = [
        [Fraction(1, 10_000) if row == column else Fraction(0)
         for column in range(4)]
        for row in range(4)
    ]
    isotropic = exact_ellipsoid_creutz_stencil_extrema([0] * 4, isotropic_shape)
    common_mode_shape = [
        [Fraction(1, 400) for _ in range(4)] for _ in range(4)
    ]
    common_mode = exact_ellipsoid_creutz_stencil_extrema([0] * 4, common_mode_shape)
    incompatible = exact_ellipsoid_creutz_stencil_extrema(
        [1, 0, 0, 0], [[0] * 4 for _ in range(4)],
        intersect_intervals=[marginal["signed_force_bias_interval"]],
    )

    cases = {
        "marginal_log_box": {
            "interval": marginal["signed_force_bias_interval"],
            "meaning": "four independent epsilon intervals, no joint restriction",
        },
        "isotropic_shape": {
            "interval": isotropic["ellipsoid_outer_interval_float"],
            "meaning": "Q=I/10000, support radius sqrt(c^T Q c)=0.02",
        },
        "common_mode_rank_one": {
            "interval": common_mode["ellipsoid_outer_interval_float"],
            "meaning": "Q=11^T/400, common-mode residual cancels under (+,-,-,+)",
        },
        "incompatible_outer": {
            "status": incompatible["status"],
            "ellipsoid_interval": incompatible["ellipsoid_outer_interval_float"],
            "marginal_interval": marginal["signed_force_bias_interval"],
        },
    }

    fig, ax = plt.subplots(figsize=(8.5, 4.8), constrained_layout=True)
    rows = [
        ("rank-one common mode", common_mode["ellipsoid_outer_interval_float"], "#059669"),
        ("isotropic ellipsoid", isotropic["ellipsoid_outer_interval_float"], "#2563eb"),
        ("marginal log box", marginal["signed_force_bias_interval"], "#64748b"),
    ]
    for y, (label, interval, color) in enumerate(rows):
        if interval[0] == interval[1]:
            ax.plot(interval[0], y, marker="D", color=color, markersize=8)
        else:
            ax.plot(interval, [y, y], color=color, linewidth=9, solid_capstyle="round")
            ax.plot(interval, [y, y], "|", color="white", markersize=13, markeredgewidth=2)
        ax.text(0.99, y + 0.12, f"[{interval[0]:.4g}, {interval[1]:.4g}]",
                transform=ax.get_yaxis_transform(), ha="right", va="bottom",
                fontsize=9, color=color)
    ax.axvline(0.0, color="#111827", linewidth=1, alpha=0.6)
    ax.set_yticks(range(len(rows)), [row[0] for row in rows])
    ax.set_xlabel("signed finite-T Creutz bias projection  (+, -, -, +)")
    ax.set_title("Exact conditional support under box and ellipsoid constraints")
    ax.grid(axis="x", alpha=0.22)
    ax.set_xlim(-0.1, 0.1)
    ax.set_ylim(-0.45, 2.45)
    figure = output / "ellipsoid_support.png"
    fig.savefig(figure, dpi=170)
    plt.close(fig)

    summary = {
        "schema": "wilson-creutz-ellipsoid-support-diagnostic-v1",
        "status": "CONDITIONAL_NOT_CERTIFIED",
        "physical_score": None,
        "uses_production_or_sealed_data": False,
        "epsilon_binary64": epsilons,
        "marginal_signed_interval": marginal["signed_force_bias_interval"],
        "isotropic_shape_exact": [[str(value) for value in row]
                                   for row in isotropic_shape],
        "isotropic_result": isotropic,
        "common_mode_shape_exact": [[str(value) for value in row]
                                     for row in common_mode_shape],
        "common_mode_result": common_mode,
        "incompatible_result": incompatible,
        "cases": cases,
        "text_flow": (
            "four marginal log bounds -> exact rational ellipsoid shape Q -> "
            "PSD check by all 15 principal minors -> support radius sqrt(c^T Q c) "
            "with integer-square-root outward bracket -> intersect objective outer "
            "intervals -> incompatible objective enclosures abstain -> no coverage "
            "or production claim"
        ),
        "source_sha256": {
            "creutz_ground_state_bridge.py": _sha256(
                ROOT / "tasks/wilson_loop/creutz_ground_state_bridge.py"),
            "test_wilson_creutz_ground_state_bridge.py": _sha256(
                ROOT / "tests/test_wilson_creutz_ground_state_bridge.py"),
            "creutz_ellipsoid_support_diagnostic.py": _sha256(Path(__file__)),
        },
    }
    summary_path = output / "summary.json"
    summary_path.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n",
                            encoding="utf-8")
    report = output / "README.md"
    report.write_text(
        "# Conditional ellipsoid support for the finite-T Creutz stencil\n\n"
        "This CPU-only synthetic diagnostic tests a possible joint-residual "
        "receipt. It does not read Wilson loops or sealed data, and it does not "
        "establish source identity or simultaneous coverage. The primary C-lane "
        "estimand remains the finite-T Creutz estimator; the F lane remains the "
        "ground-state static force. Both stay `NOT_READY/UNCERTIFIED` and "
        "`physical_score=null`.\n\n"
        "For `delta = mu + Q^(1/2) z`, `||z||_2 <= 1`, and "
        "`c=(+1,-1,-1,+1)`, the support is `c.mu +/- sqrt(c^T Q c)`. `Q` is "
        "an exact rational shape matrix, not a covariance matrix; any confidence "
        "radius multiplier must already be included in Q. All 15 principal "
        "minors are checked exactly, allowing singular positive-semidefinite "
        "shapes. The square root uses an integer-square-root rational bracket, "
        "then endpoint conversion is outward.\n\n"
        "The isotropic fixture narrows the signed projection relative to the "
        "four-cell marginal box. A rank-one common-mode fixture projects to "
        "zero because the Creutz stencil annihilates that direction. A point "
        "ellipsoid centered outside the marginal projection returns "
        "`ABSTAIN_DISJOINT_OBJECTIVE_OUTERS`. Intersecting objective intervals "
        "does not prove the underlying sets intersect; the report therefore "
        "marks intersection feasibility and coverage as unassessed.\n\n"
        "![Conditional ellipsoid support intervals](ellipsoid_support.png)\n\n"
        "Text flow: `marginal log bounds -> rational Q -> exact PSD check -> "
        "support function -> outward square-root bracket -> objective interval "
        "intersection -> conditional result or abstain`. Before a future "
        "producer uses this method, its receipt must bind the four loop/source "
        "identities, normalization, shape convention, confidence multiplier, "
        "simultaneous coverage or alpha allocation, and immutable hash.\n",
        encoding="utf-8",
    )
    artifact_paths = [report, summary_path, figure]
    (output / "artifact_hashes.json").write_text(json.dumps(
        {path.name: _sha256(path) for path in artifact_paths}, indent=2, sort_keys=True,
    ) + "\n", encoding="utf-8")
    return summary


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True))
