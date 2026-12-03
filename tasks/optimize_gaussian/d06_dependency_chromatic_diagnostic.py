"""Synthetic sensitivity of D06 bounded-risk bounds to graph dependence."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tasks.optimize_gaussian.bounded_block_risk import (
    bounded_block_risk_interval_hoeffding_decision,
)


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / "tasks/optimize_gaussian/d06_dependency_chromatic_20261204_v1"
ARMS = ("trainable_w", "same_budget_slsqp", "degree4_chebyshev")


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(output: Path = DEFAULT_OUT) -> dict[str, Any]:
    output.mkdir(parents=True, exist_ok=False)
    n_blocks = 10_000
    score_intervals = np.empty((n_blocks, 3, 2), dtype=object)
    score_intervals[:, 0, :] = [Fraction(8, 100), Fraction(8, 100)]
    score_intervals[:, 1, :] = [Fraction(18, 100), Fraction(18, 100)]
    score_intervals[:, 2, :] = [Fraction(20, 100), Fraction(20, 100)]
    chromatic_bounds = [1, 2, 4, 6, 8, 9, 12, 16, 32]
    decisions = [
        bounded_block_risk_interval_hoeffding_decision(
            score_intervals,
            dependency_chromatic_number_upper_bound=chromatic,
        )
        for chromatic in chromatic_bounds
    ]
    rows: list[dict[str, Any]] = []
    for chromatic, decision in zip(chromatic_bounds, decisions):
        comparisons = decision["comparisons"]
        rows.append({
            "chromatic_number_upper_bound": chromatic,
            "status": decision["status"],
            "same_budget_slsqp_contrast_lcb": comparisons[
                "same_budget_slsqp"]["contrast_lower_bound_outward"],
            "degree4_chebyshev_contrast_lcb": comparisons[
                "degree4_chebyshev"]["contrast_lower_bound_outward"],
            "trainable_w_denominator_lcb": decision[
                "trainable_w"]["positive_lower_bound_outward"],
            "familywise_release": all(
                item["threshold_pass"] for item in comparisons.values()
            ) and decision["trainable_w"]["denominator_proved_positive"],
            "graph_receipt_verified": decision["dependency_graph_receipt_status"]
            != "NOT_VERIFIED_BY_HELPER",
        })

    fig, (contrast_ax, denominator_ax) = plt.subplots(
        1, 2, figsize=(10.2, 4.7), sharex=True, constrained_layout=True,
    )
    x = np.asarray(chromatic_bounds, dtype=float)
    contrast_ax.plot(
        x, [row["same_budget_slsqp_contrast_lcb"] for row in rows],
        marker="o", label="same-budget SLSQP", color="#2563eb",
    )
    contrast_ax.plot(
        x, [row["degree4_chebyshev_contrast_lcb"] for row in rows],
        marker="s", label="degree-4 Chebyshev", color="#d97706",
    )
    contrast_ax.axhline(0.0, color="#111827", linewidth=1.1)
    contrast_ax.set_xscale("log", base=2)
    contrast_ax.set_xticks(chromatic_bounds, [str(value) for value in chromatic_bounds])
    contrast_ax.set_ylabel("paired contrast lower bound")
    contrast_ax.set_title("Both D06 contrasts")
    contrast_ax.grid(alpha=0.22)
    contrast_ax.legend(frameon=False, fontsize=8)

    denominator_ax.plot(
        x, [row["trainable_w_denominator_lcb"] for row in rows],
        marker="D", color="#059669",
    )
    denominator_ax.axhline(0.0, color="#111827", linewidth=1.1)
    denominator_ax.set_xscale("log", base=2)
    denominator_ax.set_xticks(chromatic_bounds, [str(value) for value in chromatic_bounds])
    denominator_ax.set_ylabel("trainable-W risk lower bound")
    denominator_ax.set_title("Positive denominator gate")
    denominator_ax.grid(alpha=0.22)
    for axis in (contrast_ax, denominator_ax):
        axis.set_xlabel("assumed graph chromatic-number upper bound κ")
    fig.suptitle("Synthetic D06 sensitivity to graph dependence")
    figure = output / "chromatic_bound_sensitivity.png"
    fig.savefig(figure, dpi=170)
    plt.close(fig)

    summary: dict[str, Any] = {
        "schema": "optimize-d06-dependency-chromatic-diagnostic-v1",
        "status": "CONDITIONAL_NOT_CERTIFIED",
        "physical_score": None,
        "uses_production_or_sealed_data": False,
        "planned_blocks": n_blocks,
        "arms": list(ARMS),
        "constant_score_intervals_exact": {
            arm: [str(score_intervals[0, index, 0]),
                  str(score_intervals[0, index, 1])]
            for index, arm in enumerate(ARMS)
        },
        "input_score_intervals_sha256": decisions[0]["input_score_intervals_sha256"],
        "alpha_total_exact": "1/20",
        "alpha_per_bound_exact": "1/60",
        "bound_event_count": 3,
        "chromatic_number_upper_bounds": chromatic_bounds,
        "dependency_graph_receipt_verified": False,
        "rows": rows,
        "interpretation": (
            "This is a conditional sensitivity sweep. It does not estimate or "
            "authenticate the actual macroblock dependency graph."
        ),
        "text_flow": (
            "same fixed synthetic paired score intervals -> alpha=1/60 for each "
            "of two contrasts and positive denominator -> Janson graph-Hoeffding "
            "radius with supplied kappa upper bound -> plot both contrast LCBs "
            "and denominator LCB -> no source-bound graph receipt, so no physical release"
        ),
        "source_sha256": {
            "bounded_block_risk.py": _sha256(
                ROOT / "tasks/optimize_gaussian/bounded_block_risk.py"),
            "test_optimize_d06_bounded_block_risk.py": _sha256(
                ROOT / "tests/test_optimize_d06_bounded_block_risk.py"),
            "d06_dependency_chromatic_diagnostic.py": _sha256(Path(__file__)),
        },
    }
    (output / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    (output / "README.md").write_text(
        "# D06 paired-risk sensitivity to graph dependence\n\n"
        "This deterministic CPU diagnostic holds one synthetic paired score panel "
        "fixed and varies only the assumed graph chromatic-number upper bound. It "
        "does not read production blocks or sealed data, and it does not estimate "
        "the real dependence structure. Every result is conditional; "
        "`physical_score=null`.\n\n"
        "For a dependency graph with fractional chromatic number `χ*`, Janson's "
        "bounded-sum inequality gives a one-sided Hoeffding radius "
        "`width*sqrt(χ* log(1/α)/(2n))`. A proper coloring with at most `κ` "
        "jointly independent color classes gives the valid upper bound `χ*≤χ≤κ`; "
        "we replace `log(60)` by the exact upper bound 5 for each of three "
        "one-sided events. The code therefore uses outward rational "
        "`width*sqrt(5κ/(2n))` radii for both paired contrasts and the positive "
        "trainable-W denominator. See [Janson (2004), Theorem 2.1](https://www2.math.uu.se/~svantejs/papers/sj150.pdf).\n\n"
        "The panel has 10,000 planned macroblocks and fixed point intervals "
        "`W=0.08`, `SLSQP=0.18`, `Chebyshev=0.20`. With `κ=1`, both comparisons "
        "and the denominator pass the array-only conditional gate. At `κ=6`, "
        "both comparison lower bounds remain positive; at `κ=8`, the SLSQP "
        "contrast lower bound is negative so the familywise release is removed, "
        "while the trainable-W denominator remains positive. At `κ=32`, the "
        "denominator lower bound also fails. These transitions illustrate how "
        "unverified dependence assumptions can change a result; they do not "
        "supply an actual `κ`.\n\n"
        "![D06 contrast and denominator bounds versus chromatic upper bound](chromatic_bound_sensitivity.png)\n\n"
        "Text flow: `same synthetic paired panel -> vary only κ -> three-event "
        "familywise graph-Hoeffding bound -> compare two contrast LCBs and the "
        "positive denominator -> keep source/coverage status unverified`. The "
        "producer must bind the graph to the full planned ordered block IDs and "
        "the vector of all three arm scores, provide an auditable proper coloring "
        "or other certified `κ` upper bound, and preserve failed blocks. The optional "
        "receipt reader checks ordered unique block IDs, score and failure-mask hashes, "
        "canonical arm order, canonical edges, proper coloring, and a canonical receipt "
        "hash. This is structural integrity only: the source hash is not authenticated, "
        "and the helper does not establish that the graph is scientifically valid or "
        "that color classes are jointly independent. This sweep supplies no receipt.\n",
        encoding="utf-8",
    )
    artifacts = [output / "README.md", output / "summary.json", figure]
    (output / "artifact_hashes.json").write_text(
        json.dumps({path.name: _sha256(path) for path in artifacts},
                   indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return summary


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True))
