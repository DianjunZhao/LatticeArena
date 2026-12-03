"""Profile exact continuous-rho Bernstein work at n=64 without physical data."""
from __future__ import annotations

import gc
import hashlib
import json
import resource
import time
import tracemalloc
from fractions import Fraction
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from .markov_rho_bernstein import (
    count_distribution_bernstein_coefficients,
    evaluate_bernstein,
)
from .markov_rho_bernstein_interval import continuous_rho_bernstein_mean_interval
from .robust_score_markov import markov_mean_interval_over_continuous_rho_tv_grid


ROOT = Path(__file__).resolve().parents[2]
TASK_DIR = Path(__file__).resolve().parent
DEFAULT_OUT = TASK_DIR / "continuous_rho_bernstein_resource_20261203_v3"
N = 64
THETA = Fraction(1, 5)
RHO_INTERVAL = (Fraction(0), Fraction(9, 10))
ALPHA = Fraction(1, 75)  # .04/3, the existing per-risk-cell allocation.
SOURCE_FILES = (
    "tasks/pion_projection/markov_rho_bernstein.py",
    "tasks/pion_projection/markov_rho_bernstein_interval.py",
    "tasks/pion_projection/robust_score_markov.py",
    "tasks/pion_projection/markov_rho_bernstein_resource_diagnostic.py",
)


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _all_tail_coefficients(distribution):
    lower = []
    upper = []
    degree_plus_one = len(distribution[0])
    for threshold in range(len(distribution)):
        lower.append(tuple(
            sum((distribution[k][index] for k in range(threshold + 1)), Fraction(0))
            for index in range(degree_plus_one)
        ))
        upper.append(tuple(
            sum((distribution[k][index] for k in range(threshold, len(distribution))), Fraction(0))
            for index in range(degree_plus_one)
        ))
    return lower, upper


def _supremum_hull(coefficients):
    midpoint = evaluate_bernstein(coefficients, Fraction(1, 2))
    endpoint_values = (coefficients[0], coefficients[-1], midpoint)
    return max(endpoint_values), max(coefficients)


def _plot(path: Path, rows: list[dict], interval_row: dict, tv_row: dict) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(15.6, 4.8),
                             gridspec_kw={"width_ratios": [1.25, 0.9, 1.1]})
    ks = [row["K"] for row in rows]
    axes[0].plot(ks, [row["lower_tail_supremum_hull_width"] for row in rows],
                 label="P(Kcount <= k)", color="#256e8a")
    axes[0].plot(ks, [row["upper_tail_supremum_hull_width"] for row in rows],
                 label="P(Kcount >= k)", color="#bd5b4e")
    axes[0].set_xlabel("positive-state count threshold k")
    axes[0].set_ylabel("no-split supremum bracket width")
    axes[0].set_title("All 65 thresholds from one exact DP")
    axes[0].grid(alpha=0.2)
    axes[0].legend(fontsize=8)

    labels = ["all-k\ncoefficients", "K=32\ninterval"]
    durations = [rows[0]["all_k_dp_elapsed_seconds"], interval_row["elapsed_seconds"]]
    axes[1].bar(labels, durations, color=["#287b88", "#684c9b"])
    for x, value in enumerate(durations):
        axes[1].text(x, value, f"{value:.2f} s", ha="center", va="bottom", fontsize=8)
    axes[1].set_ylabel("wall time")
    axes[1].set_title("CPU profile, same n=64 law")
    axes[1].grid(axis="y", alpha=0.2)

    exact_width = interval_row["interval_width"]
    tv_width = tv_row["interval"][1] - tv_row["interval"][0]
    axes[2].bar(["Bernstein\nK=32", "TV grid\nK=32"], [exact_width, tv_width],
                color=["#287b88", "#bd5b4e"])
    axes[2].set_ylim(0, 2.15)
    axes[2].set_ylabel("returned theta interval width")
    axes[2].set_title("Width under the 512-knot cap")
    axes[2].text(0, exact_width, f"{exact_width:.3f}", ha="center", va="bottom", fontsize=8)
    axes[2].text(1, tv_width, f"{tv_width:.1f}\n{tv_row['status']}", ha="center", va="bottom", fontsize=8)
    fig.suptitle("Pion continuous-rho resource boundary (synthetic theory only)", fontsize=13)
    fig.tight_layout()
    fig.savefig(path, dpi=170)
    plt.close(fig)


def build(output_dir: Path = DEFAULT_OUT) -> dict:
    if output_dir.exists():
        raise FileExistsError(f"refusing to overwrite diagnostic: {output_dir}")

    gc.collect()
    tracemalloc.start()
    start = time.perf_counter()
    distribution = count_distribution_bernstein_coefficients(N, THETA, RHO_INTERVAL)
    lower, upper = _all_tail_coefficients(distribution)
    dp_seconds = time.perf_counter() - start
    _, dp_peak_bytes = tracemalloc.get_traced_memory()
    tracemalloc.stop()

    if len(distribution) != N + 1 or any(len(row) != N for row in distribution):
        raise AssertionError("all-count polynomial table has the wrong dimensions")
    coefficient_mass_identity = all(
        sum((distribution[k][index] for k in range(N + 1)), Fraction(0)) == 1
        for index in range(N)
    )
    if not coefficient_mass_identity:
        raise AssertionError("count probabilities do not sum to one coefficientwise")

    rows = []
    for k in range(N + 1):
        lower_lo, lower_hi = _supremum_hull(lower[k])
        upper_lo, upper_hi = _supremum_hull(upper[k])
        rows.append({
            "K": k,
            "lower_tail_supremum_lower": str(lower_lo),
            "lower_tail_supremum_upper": str(lower_hi),
            "lower_tail_supremum_hull_width": float(lower_hi - lower_lo),
            "upper_tail_supremum_lower": str(upper_lo),
            "upper_tail_supremum_upper": str(upper_hi),
            "upper_tail_supremum_hull_width": float(upper_hi - upper_lo),
            "all_k_dp_elapsed_seconds": dp_seconds,
            "all_k_dp_tracemalloc_peak_bytes": dp_peak_bytes,
        })

    del distribution, lower, upper
    gc.collect()
    start = time.perf_counter()
    interval = continuous_rho_bernstein_mean_interval(
        32, N, RHO_INTERVAL, alpha=ALPHA,
        theta_tolerance=Fraction(1, 100), rho_tolerance=Fraction(1, 10_000),
        max_theta_iterations=32, max_rho_subdivisions=64,
    )
    interval_seconds = time.perf_counter() - start
    interval_row = {
        "K": 32,
        "status": interval["status"],
        "interval": interval["interval"],
        "interval_width": interval["interval"][1] - interval["interval"][0],
        "elapsed_seconds": interval_seconds,
        "theta_tolerance": interval["theta_tolerance"],
        "rho_tolerance": interval["rho_tolerance"],
        "max_theta_iterations": 32,
        "max_rho_subdivisions_per_call": 64,
        "tail_calls": [interval[name]["supremum_calls"] for name in ("lower_root", "upper_root")],
        "total_subdivisions": [
            sum(call["subdivisions"] for call in interval[name]["call_trace"])
            for name in ("lower_root", "upper_root")
        ],
        "unresolved_cell_visits": [
            sum(call["remaining_cells"] for call in interval[name]["call_trace"])
            for name in ("lower_root", "upper_root")
        ],
    }

    tv = markov_mean_interval_over_continuous_rho_tv_grid(
        32, N, 0.0, 0.9, alpha=float(ALPHA), target_tv_fraction=0.5,
        theta_abs_bound=1.0, max_rho_knots=512,
    )
    summary = {
        "classification": "SYNTHETIC_N64_CONTINUOUS_RHO_RESOURCE_DIAGNOSTIC",
        "physical_score": None,
        "model": "stationary two-state refresh chain; theta=1/5; rho in [0,9/10]",
        "all_count_polynomial_profile": {
            "planned_count_thresholds": N + 1,
            "valid_count_thresholds": len(rows),
            "failed": 0,
            "abstained": 0,
            "one_exact_dp_for_all_k": True,
            "polynomial_degree": N - 1,
            "coefficientwise_probability_mass_identity": coefficient_mass_identity,
            "elapsed_seconds": dp_seconds,
            "tracemalloc_peak_bytes": dp_peak_bytes,
            "claim_scope": "all-K tail coefficient hulls only; not 65 inverted confidence intervals",
        },
        "single_interval_profile": interval_row,
        "tv_grid_comparison": {
            "status": tv["status"],
            "interval": tv["interval"],
            "interval_width": tv["interval"][1] - tv["interval"][0],
            "required_rho_knots": tv.get("required_rho_knots"),
            "max_rho_knots": tv.get("max_rho_knots"),
            "numerical_status": tv.get("numerical_status"),
        },
        "process_peak_rss_raw": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "process_peak_rss_unit": "bytes on macOS; KiB on Linux (platform ru_maxrss convention)",
        "scenario_denominators": {
            "all_k_polynomial_thresholds": {"planned": N + 1, "valid": len(rows), "failed": 0, "abstained": 0},
            "continuous_rho_interval_k32": {"planned": 1, "valid": int(interval["status"].startswith("CONDITIONAL_")),
                                             "failed": 0, "abstained": int(not interval["status"].startswith("CONDITIONAL_"))},
            "tv_grid_interval_k32": {"planned": 1, "valid": int(tv["status"].startswith("CONDITIONAL_")),
                                      "failed": 0, "abstained": int(not tv["status"].startswith("CONDITIONAL_"))},
            "physical_measurements": {"planned": 0, "valid": 0, "failed": 0, "abstained": 0},
        },
        "source_hashes": {name: _sha(ROOT / name) for name in SOURCE_FILES},
        "theorem_boundary": [
            "The exact DP profiles mathematical Bernstein coefficients under the declared stationary refresh model.",
            "No physical PP/A4P data, dependence receipt, or sealed split is used.",
            "All 65 count thresholds are profiled at one fixed theta; only K=32 receives full root inversion.",
            "The TV-grid returns the full interval when its required knot count exceeds the 512-knot cap.",
        ],
    }
    output_dir.mkdir(parents=True, exist_ok=False)
    csv_path = output_dir / "all_k_supremum_hulls.csv"
    with csv_path.open("w", encoding="utf-8", newline="") as stream:
        import csv
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    summary_path = output_dir / "summary.json"
    summary_path.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    _plot(output_dir / "resource_and_width_profile.png", rows, interval_row, summary["tv_grid_comparison"])
    readme = f"""# Pion continuous-rho `n=64` resource profile

**Synthetic model diagnostic only.** The run uses the stationary two-state refresh model with `theta=1/5`, `rho in [0,9/10]`, and the existing per-risk-cell `alpha=0.04/3`. It reads no gauge, propagator, PP/A4P, validation, or sealed bytes; `physical_score=null`.

## What was measured

- One exact refresh-mask dynamic program produced degree-63 Bernstein coefficient vectors for all 65 positive-count values `K=0..64` in `{dp_seconds:.3f} s`. Every coefficient sums to one across counts. The coefficientwise Bernstein hull width for each lower and upper count tail is in `all_k_supremum_hulls.csv` and the left panel.
- Full continuous-rho root inversion was measured only for the central count `K=32`: status `{interval_row['status']}`, interval `{interval_row['interval']}`, width `{interval_row['interval_width']:.6f}`, `{interval_seconds:.3f} s`, `{interval_row['tail_calls']}` tail-bound calls, and `{interval_row['total_subdivisions']}` subdivisions across the two roots. Its declared budgets are 32 theta iterations and 64 rho subdivisions per tail call.
- The TV-grid method at the same `n`, `K`, `rho` interval and alpha requires `{tv.get('required_rho_knots')}` knots versus its cap of `{tv.get('max_rho_knots')}`; it returns `{tv['status']}` and the full `[-1,1]` interval. Thus its width is 2.0 on this resource cap. It is a distinct conservative route, not a failed physical measurement.

The middle panel contrasts the all-K coefficient pass with one K interval inversion. The right panel compares the returned central-K widths. The all-K pass profiles count-tail polynomial construction and no-split supremum hulls; it does **not** claim that 65 root inversions completed. That distinction is deliberate: the expensive part is repeated bound/root work, not just generating the count law.

## Reproducibility and limits

The runner saves all 65 threshold hulls, one summary, the figure, source hashes and artifact hashes. `process_peak_rss_raw` uses the host `resource.ru_maxrss` convention (bytes on macOS, KiB on Linux); `tracemalloc_peak_bytes` covers Python allocations during the all-K dynamic program. The exact result remains conditional on the declared stationary refresh model and continuous-rho interval. It does not establish actual chain persistence, block independence, coverage for the physical data, or performance of the full 65-interval job.

Text flow: `fixed synthetic refresh model -> one exact all-count Bernstein DP -> all 65 no-split tail hulls -> K=32 full interval inversion -> TV-grid 512-knot resource gate -> compare width/cost, keep physical gate abstained`.
"""
    (output_dir / "README.md").write_text(readme, encoding="utf-8")
    artifact_hashes = {
        path.name: _sha(path)
        for path in sorted(output_dir.iterdir())
        if path.is_file() and path.name != "artifact_hashes.json"
    }
    (output_dir / "artifact_hashes.json").write_text(
        json.dumps({"schema": "latticearena-artifact-hashes-v1", "files": artifact_hashes},
                   indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    summary["artifact_hashes"] = artifact_hashes
    return summary


def main() -> int:
    result = build()
    print(json.dumps(result, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
