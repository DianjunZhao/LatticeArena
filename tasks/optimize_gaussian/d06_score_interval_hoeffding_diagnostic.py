"""Synthetic D06 propagation diagnostic from score intervals to risk contrast."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tasks.optimize_gaussian.bounded_block_risk import (
    ARMS,
    bounded_block_risk_interval_hoeffding_decision,
)


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / "tasks/optimize_gaussian/d06_score_interval_hoeffding_20261203_v1"


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(output: Path = DEFAULT_OUT) -> dict[str, Any]:
    output.mkdir(parents=True, exist_ok=True)
    n_blocks = 2048
    phase = np.arange(n_blocks, dtype=np.float64) * (2.0 * np.pi / n_blocks)
    nominal = np.stack((
        0.08 + 0.006 * np.sin(phase),
        0.19 + 0.010 * np.cos(phase),
        0.18 + 0.009 * np.sin(2.0 * phase + 0.3),
    ), axis=1)
    half_widths = [0.0, 0.0025, 0.005, 0.0075, 0.01, 0.0125, 0.015, 0.02]
    scenarios: list[dict[str, Any]] = []
    for half_width in half_widths:
        intervals = np.stack((
            np.maximum(0.0, nominal - half_width),
            np.minimum(1.0, nominal + half_width),
        ), axis=-1)
        decision = bounded_block_risk_interval_hoeffding_decision(intervals)
        scenarios.append({
            "score_interval_half_width": half_width,
            "status": decision["status"],
            "planned_blocks": decision["planned_blocks"],
            "valid_blocks": decision["valid_blocks"],
            "abstained_blocks": decision["abstained_blocks"],
            "trainable_w_lcb": decision["trainable_w"]["positive_lower_bound_outward"],
            "contrast_lcb": {
                arm: row["contrast_lower_bound_outward"]
                for arm, row in decision["comparisons"].items()
            },
            "contrast_pass": {
                arm: row["threshold_pass"]
                for arm, row in decision["comparisons"].items()
            },
            "score_interval_hash": decision["input_score_intervals_sha256"],
        })

    fig, ax = plt.subplots(figsize=(8.6, 5.2), constrained_layout=True)
    x = np.asarray([row["score_interval_half_width"] for row in scenarios])
    ax.plot(x, [row["contrast_lcb"][ARMS[1]] for row in scenarios],
            marker="o", linewidth=2.3, color="#2563eb", label="same-budget SLSQP contrast LCB")
    ax.plot(x, [row["contrast_lcb"][ARMS[2]] for row in scenarios],
            marker="s", linewidth=2.3, color="#059669", label="degree-4 Chebyshev contrast LCB")
    ax.plot(x, [row["trainable_w_lcb"] for row in scenarios],
            marker="^", linewidth=2.0, color="#a16207", label="trainable-W positive-risk LCB")
    ax.axhline(0.0, color="#111827", linewidth=1.2)
    ax.set_xlabel("uniform half-width of each per-block score enclosure")
    ax.set_ylabel("outward lower bound (risk units)")
    ax.set_title("D06 familywise decision after score-interval propagation")
    ax.grid(alpha=0.25)
    ax.legend(frameon=False, loc="lower left")
    figure = output / "score_interval_risk_lcb.png"
    fig.savefig(figure, dpi=170)
    plt.close(fig)

    table = [
        "| score half-width | trainable W LCB | SLSQP contrast LCB | Chebyshev contrast LCB | status |",
        "|---:|---:|---:|---:|---|",
    ]
    for row in scenarios:
        table.append(
            f"| {row['score_interval_half_width']:.4g} "
            f"| {row['trainable_w_lcb']:.6f} "
            f"| {row['contrast_lcb'][ARMS[1]]:.6f} "
            f"| {row['contrast_lcb'][ARMS[2]]:.6f} "
            f"| `{row['status']}` |"
        )

    summary = {
        "schema": "optimize-d06-score-interval-hoeffding-diagnostic-v1",
        "status": "CONDITIONAL_METHOD_DIAGNOSTIC",
        "physical_score": None,
        "uses_production_or_sealed_data": False,
        "planned_macroblocks_per_setting": n_blocks,
        "nominal_score_panel": {
            "trainable_w_mean": float(nominal[:, 0].mean()),
            "same_budget_slsqp_mean": float(nominal[:, 1].mean()),
            "degree4_chebyshev_mean": float(nominal[:, 2].mean()),
            "construction": "deterministic sine/cosine panel; no random draws",
        },
        "risk_star_exact": "10/9",
        "alpha_total_exact": "1/20",
        "alpha_per_bound_exact": "1/60",
        "hoeffding_log_inverse_delta_upper": "5, because log(60)<5",
        "scenarios": scenarios,
        "text_flow": (
            "D06 numeric C/A/f0 boxes -> exact q intervals -> clipped block-score "
            "interval rows -> paired contrast lower sample means and positive-W "
            "denominator lower mean -> exact Hoeffding radius upper using "
            "sqrt(5/(2n)) -> familywise release only when both contrasts and "
            "denominator lower bounds are positive"
        ),
        "source_sha256": {
            "bounded_block_risk.py": _sha256(ROOT / "tasks/optimize_gaussian/bounded_block_risk.py"),
            "d06_numeric_error_bound.py": _sha256(ROOT / "tasks/optimize_gaussian/d06_numeric_error_bound.py"),
            "test_optimize_d06_bounded_block_risk.py": _sha256(ROOT / "tests/test_optimize_d06_bounded_block_risk.py"),
            "d06_score_interval_hoeffding_diagnostic.py": _sha256(Path(__file__)),
        },
    }
    summary_path = output / "summary.json"
    summary_path.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n",
                            encoding="utf-8")
    report = output / "README.md"
    report.write_text(
        "# D06 score-interval propagation to bounded block risk\n\n"
        "This is a deterministic synthetic method diagnostic, with 2,048 paired "
        "macroblocks and no gauge, correlator, sealed, or production input. The "
        "accepted estimand remains the mean block score `E[X_arm]`, where each "
        "block score is the four-time average of `min((q-1)^2,1)`. D06 retains "
        "both paired contrasts against same-budget SLSQP and degree-4 Chebyshev, "
        "with `r_star=10/9`, plus a positive lower bound for trainable-W risk.\n\n"
        "For every contrast, an interval row `[l_c,u_c]` and trainable-W row "
        "`[l_W,u_W]` imply the paired observation lower bound "
        "`l_c-(10/9)u_W`. Its fixed support is `[-10/9,1]`, with width `19/9`. "
        "The denominator uses `l_W` and support `[0,1]`. Three one-sided events "
        "each receive `alpha=1/60`; `log(60)<5`, so the implementation uses "
        "the conservative radius `width*sqrt(5/(2n))`. The square root is "
        "bracketed outward with integer arithmetic. A release requires both "
        "contrast lower bounds and the trainable-W denominator lower bound "
        "to be positive. The interval reader also accepts the exact "
        "`score_interval_rows` payload emitted by `d06_numeric_error_bound.py`.\n\n"
        + "\n".join(table) + "\n\n"
        "![D06 lower bounds as per-block numeric score uncertainty grows](score_interval_risk_lcb.png)\n\n"
        "Text flow: `C/A/f0 boxes -> q intervals -> clipped score intervals -> "
        "paired contrast and denominator boxes -> exact outward Hoeffding bound "
        "-> familywise pass, no release, or abstain`. At zero-width score boxes "
        "this fixed panel passes; as numerical enclosures widen, contrast LCBs "
        "cross zero and release is withheld. This does not compare `epsilon_num` "
        "directly with `r_star`; it maps the uncertainty into the chosen D06 "
        "contrast and denominator units.\n\n"
        "The statistical premise remains independent macroblocks and fixed "
        "candidate arms. Numeric score intervals must outwardly contain each "
        "true block score; if their coverage is probabilistic, its alpha must "
        "be charged in a joint ledger. No source receipt, dependency proof, or "
        "numeric input boxes were supplied here. Thus this method can consume "
        "future source-bound `C/A/f0` boxes but does not create them. Status "
        "remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed "
        "data stays closed.\n",
        encoding="utf-8",
    )
    artifact_paths = [report, summary_path, figure]
    (output / "artifact_hashes.json").write_text(json.dumps(
        {path.name: _sha256(path) for path in artifact_paths}, indent=2, sort_keys=True,
    ) + "\n", encoding="utf-8")
    return summary


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True))
