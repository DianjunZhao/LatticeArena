"""TV-grid sensitivity report for continuous two-state Markov persistence."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

from .robust_score_markov import (
    markov_mean_interval,
    markov_mean_interval_over_continuous_rho_tv_grid,
    markov_positive_count_distribution,
)


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / "tasks/pion_projection/continuous_rho_tv_grid_20261203_v1"
SOURCE_FILES = (
    "tasks/pion_projection/robust_score_markov.py",
    "tasks/pion_projection/continuous_rho_tv_grid_diagnostic.py",
    "tests/test_pion_continuous_rho_tv_grid.py",
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _intervals(n: int, rho_lower: float, rho_upper: float, alpha: float,
               *, max_rho_knots: int) -> list[dict]:
    return [
        markov_mean_interval_over_continuous_rho_tv_grid(
            k, n, rho_lower, rho_upper, alpha=alpha,
            target_tv_fraction=0.5, theta_abs_bound=1.0,
            max_rho_knots=max_rho_knots,
        )
        for k in range(n + 1)
    ]


def _coverage(intervals: list[dict], theta: float, rho: float, n: int) -> float:
    distribution = markov_positive_count_distribution(n, theta, rho)
    return float(sum(
        distribution[k]
        for k, result in enumerate(intervals)
        if result["interval"][0] - 1e-10 <= theta <= result["interval"][1] + 1e-10
    ))


def build(output_dir: Path = DEFAULT_OUT) -> dict:
    if output_dir.exists():
        raise FileExistsError(f"refusing to overwrite diagnostic: {output_dir}")

    n_toy, theta, rho_true, alpha = 8, 0.2, 0.37, 0.10
    grid_intervals = _intervals(n_toy, 0.0, 0.9, alpha, max_rho_knots=512)
    if any(row["status"] != "CONDITIONAL_CONTINUOUS_RHO_TV_GRID"
           for row in grid_intervals):
        raise AssertionError("small synthetic TV-grid fixture unexpectedly abstained")
    true_distribution = markov_positive_count_distribution(n_toy, theta, rho_true)
    known_rho_intervals = [
        markov_mean_interval(k, n_toy, rho_true, alpha=alpha)
        for k in range(n_toy + 1)
    ]
    grid_widths = np.asarray([
        row["interval"][1] - row["interval"][0] for row in grid_intervals
    ])
    known_widths = np.asarray([hi - lo for lo, hi in known_rho_intervals])
    grid_coverage = _coverage(grid_intervals, theta, rho_true, n_toy)
    known_coverage = float(sum(
        true_distribution[k]
        for k, (lo, hi) in enumerate(known_rho_intervals)
        if lo - 1e-10 <= theta <= hi + 1e-10
    ))
    representative = grid_intervals[0]
    knot_budget_rows = []
    for n_blocks in (8, 16, 64, 128):
        planned = markov_mean_interval_over_continuous_rho_tv_grid(
            0, n_blocks, 0.0, 0.9, alpha=0.04 / 3,
            target_tv_fraction=0.5, theta_abs_bound=1.0,
            max_rho_knots=512,
        )
        knot_budget_rows.append({
            "n_blocks": n_blocks,
            "required_knots": planned.get("required_rho_knots",
                                            planned.get("rho_knot_count")),
            "reader_status": planned["status"],
            "max_rho_knots": planned["max_rho_knots"],
        })

    output_dir.mkdir(parents=True, exist_ok=False)
    _plot(output_dir / "continuous_rho_tv_tradeoff.png", grid_widths,
          known_widths, grid_coverage, known_coverage, knot_budget_rows,
          alpha=alpha)
    summary = {
        "classification": "SYNTHETIC_CONTINUOUS_RHO_TV_GRID_METHOD_DIAGNOSTIC",
        "estimand": "E[L_local-L_candidate] for block losses in [0,1]",
        "physical_score": None,
        "synthetic_fixture": {
            "n_blocks": n_toy,
            "theta": theta,
            "rho_true": rho_true,
            "rho_interval": [0.0, 0.9],
            "alpha": alpha,
            "grid_knot_count": representative["rho_knot_count"],
            "row_tv_slope_bound": representative["row_tv_slope_bound"],
            "maximum_grid_gap": representative["maximum_grid_gap"],
            "path_tv_bound": representative["tv_bound"],
            "alpha_at_grid_knots": representative["alpha_grid"],
            "continuous_rho_theoretical_lower_bound": (
                representative["theoretical_coverage_lower_bound"]
            ),
            "exact_law_coverage_at_off_grid_rho": grid_coverage,
            "known_rho_exact_law_coverage": known_coverage,
            "weighted_median_grid_hull_width": _weighted_median(
                grid_widths, true_distribution,
            ),
            "weighted_median_known_rho_width": _weighted_median(
                known_widths, true_distribution,
            ),
            "numerical_status": "FLOAT64_ENDPOINTS_NOT_OUTWARD_ROUNDED",
        },
        "n64_resource_screen": knot_budget_rows,
        "theorem": {
            "row_transition_tv": "<= c*|rho-rho_grid|, c=(1+|theta|)/2",
            "path_tv": "<= 1-(1-c*h)^(n-1), h=maximum nearest-grid distance",
            "alpha_split": "alpha_grid=alpha-path_tv; grid interval hull noncoverage <= alpha_grid+path_tv",
            "scope": "the true rho must lie in the declared interval; two-state stationary Markov law assumed",
        },
        "denominators": {
            "synthetic_count_values": {"planned": n_toy + 1, "valid": n_toy + 1,
                                       "failed": 0, "abstained": 0},
            "physical_score_cases": {"planned": 1, "valid": 0,
                                     "failed": 0, "abstained": 1},
        },
        "source_hashes": {name: _sha256(ROOT / name) for name in SOURCE_FILES},
        "text_flow": [
            "declare continuous rho interval before observing the score",
            "choose grid radius from a preallocated TV-error share",
            "subtract path-TV bound from alpha at each knot",
            "take hull of all knot-specific confidence intervals",
            "grid over budget or alpha exhausted -> return full theta range and abstain",
        ],
    }
    (output_dir / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    readme = f"""# Continuous-rho TV-grid diagnostic

The model is a stationary two-state Markov chain with mean `theta` and
persistence `rho`. If two transition rows use the same stationary initial
law, their total variation distance is at most
`c |rho-rho_j|`, where `c=(1+|theta|)/2`. Sequential maximal coupling gives
the length-`n` path bound `d=1-(1-c h)^(n-1)` for nearest grid radius `h`.

At every frozen rho knot, invert the equal-tail count test at
`alpha_grid=alpha-d`, then take the interval hull. Under the declared model,
the nearest knot interval misses the true theta with probability at most
`alpha_grid+d=alpha`; the hull cannot be narrower. If `d>=alpha` or the
required grid exceeds the configured knot budget, this implementation returns
`[-1,1]` with an explicit abstention status.

The off-grid `rho={rho_true}` toy uses `n={n_toy}` and `alpha={alpha}`. Exact
count-law coverage is `{grid_coverage:.4f}` for the TV hull and
`{known_coverage:.4f}` when rho is known. Weighted median interval widths are
`{summary['synthetic_fixture']['weighted_median_grid_hull_width']:.4f}` and
`{summary['synthetic_fixture']['weighted_median_known_rho_width']:.4f}`. The
toy demonstrates the width cost and off-grid mechanism only; endpoint
inversion is float64 without outward rounding.

![Continuous rho TV grid coverage and width tradeoff](continuous_rho_tv_tradeoff.png)

The right-panel resource screen uses the Pion per-cell `alpha=0.04/3` and a
512-knot limit. The `n=64` configuration therefore abstains instead of
pretending the naive dense grid is practical. A production-scale method needs
an exact polynomial/Bernstein supremum or another proved continuous-rho
envelope. No physical chain dependence law is authenticated here: Pion remains
`NOT_READY/UNCERTIFIED`, `physical_score=null`, sealed inputs closed.
"""
    (output_dir / "README.md").write_text(readme, encoding="utf-8")
    artifact_hashes = {
        name: _sha256(output_dir / name)
        for name in ("README.md", "summary.json", "continuous_rho_tv_tradeoff.png")
    }
    (output_dir / "artifact_hashes.json").write_text(
        json.dumps(artifact_hashes, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    return summary


def _weighted_median(values: np.ndarray, weights: np.ndarray) -> float:
    order = np.argsort(values)
    cumulative = np.cumsum(weights[order])
    return float(values[order[min(int(np.searchsorted(cumulative, 0.5)), len(order) - 1)]])


def _plot(path: Path, grid_widths: np.ndarray, known_widths: np.ndarray,
          grid_coverage: float, known_coverage: float,
          knot_budget_rows: list[dict], *, alpha: float) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.8),
                             gridspec_kw={"width_ratios": [1.0, 0.75, 1.25]})
    x = np.arange(len(grid_widths))
    axes[0].plot(x, known_widths, "o-", label="rho known", color="#bd5b4e")
    axes[0].plot(x, grid_widths, "o-", label="continuous-rho TV hull",
                 color="#287b88")
    axes[0].set_xlabel("observed positive-state count K")
    axes[0].set_ylabel("theta interval width")
    axes[0].set_title("Coverage cost of rho uncertainty")
    axes[0].legend(fontsize=8)
    axes[0].grid(alpha=0.2)

    axes[1].bar([0, 1], [known_coverage, grid_coverage],
                color=["#bd5b4e", "#287b88"])
    axes[1].axhline(1.0 - alpha, color="#333333", linestyle="--",
                    label=f"nominal {1-alpha:.2f}")
    axes[1].set_ylim(0, 1.04)
    axes[1].set_xticks([0, 1], ["known rho", "TV hull"])
    axes[1].set_ylabel("exact-law coverage")
    axes[1].set_title("Off-grid rho = 0.37")
    axes[1].legend(fontsize=8)
    axes[1].grid(axis="y", alpha=0.2)

    ns = [row["n_blocks"] for row in knot_budget_rows]
    knots = [row["required_knots"] for row in knot_budget_rows]
    axes[2].plot(ns, knots, "o-", color="#684c9b")
    axes[2].axhline(knot_budget_rows[0]["max_rho_knots"], color="#bd5b4e",
                    linestyle="--", label="reader knot cap = 512")
    for row in knot_budget_rows:
        axes[2].annotate(f"{row['required_knots']:,}\n{row['reader_status'].replace('ABSTAIN_', '')}",
                         (row["n_blocks"], row["required_knots"]),
                         xytext=(5, 6), textcoords="offset points", fontsize=7)
    axes[2].set_yscale("log")
    axes[2].set_xlabel("planned Markov blocks n")
    axes[2].set_ylabel("rho knots required for TV share alpha/2")
    axes[2].set_title("Naive TV grid hits resource abstention")
    axes[2].legend(fontsize=8)
    axes[2].grid(True, which="both", alpha=0.2)
    fig.suptitle("Pion bounded block-risk: continuous-rho TV grid", fontsize=13)
    fig.tight_layout()
    fig.savefig(path, dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    result = build()
    print(json.dumps(result, indent=2, sort_keys=True))
