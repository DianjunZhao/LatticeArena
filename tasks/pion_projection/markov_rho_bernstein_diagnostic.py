"""Exact Bernstein-supremum diagnostic for continuous-rho count tails."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path
from time import perf_counter

import numpy as np

from .markov_rho_bernstein import continuous_rho_tail_supremum_bound
from .robust_score_markov import markov_positive_count_distribution


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / "tasks/pion_projection/markov_rho_bernstein_20261203_v3"
SOURCE_FILES = (
    "tasks/pion_projection/markov_rho_bernstein.py",
    "tasks/pion_projection/markov_rho_bernstein_diagnostic.py",
    "tasks/pion_projection/robust_score_markov.py",
    "tests/test_pion_markov_rho_bernstein.py",
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build(output_dir: Path = DEFAULT_OUT) -> dict:
    if output_dir.exists():
        raise FileExistsError(f"refusing to overwrite diagnostic: {output_dir}")
    theta_exact = Fraction(1, 5)
    theta = float(theta_exact)
    rho_interval = (Fraction(0), Fraction(9, 10))
    rho_interval_float = tuple(map(float, rho_interval))
    rho_interval_label = "[0, 9/10]"
    tolerance = Fraction(1, 10_000)
    rows = []
    for n_blocks in (8, 16, 32, 64):
        threshold = (n_blocks + 1) // 2
        started = perf_counter()
        bound = continuous_rho_tail_supremum_bound(
            n_blocks, theta_exact, rho_interval, tail="upper",
            count_threshold=threshold, tolerance=tolerance,
            max_subdivisions=256,
        )
        elapsed = perf_counter() - started
        dense_rhos = np.linspace(*rho_interval_float, 201)
        dense_values = [
            float(markov_positive_count_distribution(n_blocks, theta, float(rho))[threshold:].sum())
            for rho in dense_rhos
        ]
        dense_sup = max(dense_values)
        if bound["supremum_lower_bound"] > dense_sup + 1e-10:
            raise AssertionError("certified lower bound exceeds dense-grid reference")
        if bound["supremum_upper_bound"] + 1e-10 < dense_sup:
            raise AssertionError("Bernstein upper bound failed to enclose dense-grid reference")
        rows.append({
            "n_blocks": n_blocks,
            "count_threshold": threshold,
            "bound": bound,
            "dense_grid_points": len(dense_rhos),
            "dense_grid_maximum": dense_sup,
            "dense_grid_is_not_proof": True,
            "wall_seconds": elapsed,
        })

    output_dir.mkdir(parents=True, exist_ok=False)
    _plot(output_dir / "continuous_rho_supremum_bounds.png", rows)
    summary = {
        "classification": "SYNTHETIC_CONTINUOUS_RHO_BERNSTEIN_METHOD_DIAGNOSTIC",
        "estimand": "fixed-theta upper-tail probability of a stationary two-state Markov count",
        "physical_score": None,
        "fixed_parameters": {
            "theta": theta,
            "rho_interval": list(rho_interval_float),
            "tail": "upper",
            "count_threshold_rule": "ceil(n/2)",
            "subdivision_tolerance": str(tolerance),
            "subdivision_budget": 256,
        },
        "all_scenarios_converged": all(
            row["bound"]["status"] == "CONDITIONAL_BERNSTEIN_SUP_BOUND"
            for row in rows
        ),
        "dense_grid_is_not_proof": True,
        "scenarios": rows,
        "theorem": {
            "recursion": "exact rational Bernstein coefficients of the finite-n count-tail polynomial on the declared rho interval",
            "cell_enclosure": "each cell polynomial is between its minimum and maximum Bernstein coefficients",
            "global_supremum": "maximum midpoint value is a lower bound; maximum leaf coefficient is a valid upper bound",
            "rounding": "exact Fraction endpoints are converted to outward-rounded float bounds",
            "scope": "fixed theta; stationary two-state refresh chain; rho lies in [0,0.9]; no claim for v1 score or physical dependence law",
        },
        "method_boundary": [
            "This replaces a dense rho grid for the fixed-theta count-tail supremum primitive.",
            "It does not yet integrate the supremum into inversion of both theta confidence endpoints.",
            "If the subdivision budget is exhausted, the valid outer bound remains available with ABSTAIN_SUBDIVISION_BUDGET.",
            "Dense 201-point rho scans are descriptive cross-checks only, not continuum certificates.",
        ],
        "denominators": {
            "synthetic_scenarios": {"planned": len(rows), "valid": sum(
                row["bound"]["status"] == "CONDITIONAL_BERNSTEIN_SUP_BOUND" for row in rows
            ), "failed": 0, "abstained": sum(
                row["bound"]["status"] != "CONDITIONAL_BERNSTEIN_SUP_BOUND" for row in rows
            )},
            "physical_score_cases": {"planned": 1, "valid": 0, "failed": 0, "abstained": 1},
        },
        "source_hashes": {name: _sha256(ROOT / name) for name in SOURCE_FILES},
        "text_flow": [
            "freeze n, theta, count tail, rho interval and subdivision budget",
            "construct exact rational Bernstein coefficients over the whole rho interval",
            "bound each remaining cell with its Bernstein coefficient hull",
            "subdivide the cell with the largest upper bound until tolerance or budget",
            "return outward float endpoints; budget stop retains a valid bound and explicit abstention",
        ],
    }
    (output_dir / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    readme = f"""# Continuous-rho exact Bernstein bound

The dynamic program tracks the joint probability of the positive-state count and
the final Markov state. The transition is

`P(X[t+1]=y | X[t]=x) = rho * 1(x=y) + (1-rho) * pi_theta(y)`.

For fixed `theta`, each count-tail probability is a degree `n-1` polynomial in
`rho`. Its Bernstein coefficients are constructed with exact rational
arithmetic on the full interval `{rho_interval_label}`. On every subdivision cell,
the polynomial lies between the smallest and largest Bernstein coefficients.
The largest exact midpoint evaluation is a lower bound on the supremum; the
largest leaf coefficient is an upper bound. The reported float endpoints are
rounded outward. A subdivision-budget stop preserves the outer bound and is
reported as `ABSTAIN_SUBDIVISION_BUDGET`.

The diagnostic uses fixed `theta={theta}` and upper-tail thresholds `ceil(n/2)`
for n=8,16,32,64. For n=64, the exact coefficient recursion took
{rows[-1]['wall_seconds']:.3f} s on this CPU run and used
{rows[-1]['bound']['subdivisions']} subdivisions at tolerance `1e-4`. The
201-point scan is plotted only as a numeric cross-check; it is not the
continuum proof.

![Exact Bernstein bounds and dense rho scans](continuous_rho_supremum_bounds.png)

This supplies a continuous-rho supremum primitive for a fixed theta. It does
not yet integrate certified nuisance suprema into inversion of both theta
confidence endpoints, and it does not establish the physical chain's Markov
law or dependence interval. Pion remains `NOT_READY/UNCERTIFIED`,
`physical_score=null`, sealed inputs closed.
"""
    (output_dir / "README.md").write_text(readme, encoding="utf-8")
    artifact_hashes = {
        name: _sha256(output_dir / name)
        for name in ("README.md", "summary.json", "continuous_rho_supremum_bounds.png")
    }
    (output_dir / "artifact_hashes.json").write_text(
        json.dumps(artifact_hashes, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    return summary


def _plot(path: Path, rows: list[dict]) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    ns = [row["n_blocks"] for row in rows]
    lower = [row["bound"]["supremum_lower_bound"] for row in rows]
    upper = [row["bound"]["supremum_upper_bound"] for row in rows]
    dense = [row["dense_grid_maximum"] for row in rows]
    widths = [row["bound"]["width"] for row in rows]
    seconds = [row["wall_seconds"] for row in rows]
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.5))
    axes[0].fill_between(ns, lower, upper, color="#86b7bb", alpha=0.55,
                         label="certified supremum interval")
    axes[0].plot(ns, lower, "o-", color="#287b88", label="Bernstein lower bound")
    axes[0].plot(ns, upper, "o-", color="#bd5b4e", label="Bernstein upper bound")
    axes[0].plot(ns, dense, "x--", color="#684c9b", label="201-point scan (descriptive)")
    axes[0].set_xlabel("Markov block count n")
    axes[0].set_ylabel("sup over rho in [0, 0.9] of P(K >= ceil(n/2))")
    axes[0].set_title("Continuum bound contains dense-grid checks")
    axes[0].legend(fontsize=7)
    axes[0].grid(alpha=0.2)

    axes[1].plot(ns, widths, "o-", color="#287b88", label="bound width")
    axes[1].set_xlabel("Markov block count n")
    axes[1].set_ylabel("certified supremum interval width")
    axes[1].set_title("Tightness and CPU cost")
    axes[1].grid(alpha=0.2)
    axis_seconds = axes[1].twinx()
    axis_seconds.plot(ns, seconds, "s--", color="#bd5b4e", label="wall seconds")
    axis_seconds.set_ylabel("wall seconds (diagnostic CPU)")
    handles, labels = axes[1].get_legend_handles_labels()
    right_handles, right_labels = axis_seconds.get_legend_handles_labels()
    axes[1].legend(handles + right_handles, labels + right_labels, fontsize=8)
    fig.suptitle("Pion bounded block-risk: exact continuous-rho tail bound", fontsize=12)
    fig.tight_layout()
    fig.savefig(path, dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    print(json.dumps(build(), indent=2, sort_keys=True))
