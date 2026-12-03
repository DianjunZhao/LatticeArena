"""Profile the complete n=64 continuous-rho interval family with exact symmetry."""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
import csv
from fractions import Fraction
import hashlib
import json
import math
import multiprocessing as mp
import os
from pathlib import Path
import resource
import time
from typing import Any

from .markov_rho_bernstein_interval import (
    _outward_lower,
    _outward_upper,
    continuous_rho_bernstein_mean_interval,
)

ROOT = Path(__file__).resolve().parents[2]
TASK_DIR = Path(__file__).resolve().parent
DEFAULT_OUT = TASK_DIR / "continuous_rho_bernstein_all_k_20261203_v1"
N = 64
RHO_INTERVAL = (Fraction(0), Fraction(9, 10))
ALPHA = Fraction(1, 75)
THETA_TOLERANCE = Fraction(1, 100)
RHO_TOLERANCE = Fraction(1, 10_000)
MAX_THETA_ITERATIONS = 32
MAX_RHO_SUBDIVISIONS = 64
WORKERS = min(4, os.cpu_count() or 1)
SOURCE_FILES = (
    "tasks/pion_projection/markov_rho_bernstein.py",
    "tasks/pion_projection/markov_rho_bernstein_interval.py",
    "tasks/pion_projection/markov_rho_bernstein_all_k_diagnostic.py",
)


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _root_summary(result: dict[str, Any], name: str) -> dict[str, Any]:
    root = result[name]
    calls = root["call_trace"]
    return {
        "status": root["status"],
        "bracket_exact": root["bracket_exact"],
        "iterations": root["iterations"],
        "supremum_calls": root["supremum_calls"],
        "rho_subdivisions": sum(call["subdivisions"] for call in calls),
        "max_remaining_cells": max(
            (call["remaining_cells"] for call in calls), default=0,
        ),
    }


def _solve_one(positive_count: int) -> dict[str, Any]:
    started = time.perf_counter()
    try:
        result = continuous_rho_bernstein_mean_interval(
            positive_count,
            N,
            RHO_INTERVAL,
            alpha=ALPHA,
            theta_tolerance=THETA_TOLERANCE,
            rho_tolerance=RHO_TOLERANCE,
            max_theta_iterations=MAX_THETA_ITERATIONS,
            max_rho_subdivisions=MAX_RHO_SUBDIVISIONS,
        )
        return {
            "positive_count": positive_count,
            "source_count": positive_count,
            "method": "EXACT_BERNSTEIN_ROOT_INVERSION",
            "status": result["status"],
            "interval": result["interval"],
            "lower_root": _root_summary(result, "lower_root"),
            "upper_root": _root_summary(result, "upper_root"),
            "elapsed_seconds": time.perf_counter() - started,
            "error": None,
        }
    except Exception as exc:  # Keep unexpected failures in the planned denominator.
        return {
            "positive_count": positive_count,
            "source_count": positive_count,
            "method": "EXACT_BERNSTEIN_ROOT_INVERSION",
            "status": "FAIL_EXCEPTION",
            "interval": [-1.0, 1.0],
            "lower_root": None,
            "upper_root": None,
            "elapsed_seconds": time.perf_counter() - started,
            "error": f"{type(exc).__name__}: {exc}",
        }


def _reflect_root(root: dict[str, Any]) -> dict[str, Any]:
    reflected = dict(root)
    bracket = root["bracket_exact"]
    reflected["bracket_exact"] = (
        None if bracket is None
        else [str(-Fraction(bracket[1])), str(-Fraction(bracket[0]))]
    )
    return reflected


def _reflect_interval_row(source: dict[str, Any], positive_count: int) -> dict[str, Any]:
    """Reflect K -> n-K and theta -> -theta using exact count-law symmetry."""
    row = dict(source)
    row["positive_count"] = positive_count
    row["source_count"] = source["positive_count"]
    row["method"] = "EXACT_SIGN_SYMMETRY"
    row["elapsed_seconds"] = 0.0
    if source["status"] == "CONDITIONAL_CONTINUOUS_RHO_BERNSTEIN_INTERVAL":
        source_lower = Fraction(source["lower_root"]["bracket_exact"][0])
        source_upper = Fraction(source["upper_root"]["bracket_exact"][1])
        row["interval"] = [
            _outward_lower(-source_upper),
            _outward_upper(-source_lower),
        ]
    else:
        row["interval"] = [-1.0, 1.0]
    row["lower_root"] = _reflect_root(source["upper_root"])
    row["upper_root"] = _reflect_root(source["lower_root"])
    return row


def _plot(output: Path, rows: list[dict[str, Any]], summary: dict[str, Any]) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(12.4, 4.8), constrained_layout=True)
    counts = [row["positive_count"] for row in rows]
    lower = [row["interval"][0] for row in rows]
    upper = [row["interval"][1] for row in rows]
    colors = [
        "#337a89" if row["status"] == "CONDITIONAL_CONTINUOUS_RHO_BERNSTEIN_INTERVAL"
        else "#d99247" if row["status"].startswith("ABSTAIN")
        else "#b85c5c"
        for row in rows
    ]
    axes[0].vlines(counts, lower, upper, color=colors, linewidth=2.0)
    axes[0].scatter(counts, lower, color=colors, s=13, zorder=3)
    axes[0].scatter(counts, upper, color=colors, s=13, zorder=3)
    axes[0].axhline(0, color="#555555", linewidth=0.8, alpha=0.5)
    axes[0].set(xlabel="positive count K", ylabel="theta confidence interval",
                title="All 65 K values; abstentions shown as [-1, 1]")
    axes[0].set_ylim(-1.04, 1.04)
    axes[0].grid(alpha=0.2)
    axes[0].text(
        0.02, 0.03,
        f"valid {summary['interval_denominators']['valid']}/65; "
        f"abstain {summary['interval_denominators']['abstained']}/65\n"
        f"computed directly 33; exact mirrors 32",
        transform=axes[0].transAxes, fontsize=8, va="bottom",
        bbox={"facecolor": "white", "alpha": 0.8, "edgecolor": "none"},
    )

    computed = [row for row in rows if row["method"] == "EXACT_BERNSTEIN_ROOT_INVERSION"]
    axes[1].bar(
        [row["positive_count"] for row in computed],
        [row["elapsed_seconds"] for row in computed],
        color=["#337a89" if row["status"].startswith("CONDITIONAL") else "#d99247"
               for row in computed],
        width=0.82,
    )
    axes[1].set(xlabel="directly inverted K (0–32)", ylabel="wall time (s)",
                title=f"Exact inversions on {summary['workers']} CPU workers")
    axes[1].grid(axis="y", alpha=0.2)
    axes[1].text(
        0.02, 0.97,
        f"median {summary['direct_solver_runtime_seconds']['median']:.2f} s / K\n"
        f"sum of worker times {summary['direct_solver_runtime_seconds']['sum']:.1f} s",
        transform=axes[1].transAxes, fontsize=8, va="top",
        bbox={"facecolor": "white", "alpha": 0.8, "edgecolor": "none"},
    )
    fig.suptitle("Synthetic stationary refresh model; rho in [0, 0.9]; physical_score=null")
    fig.savefig(output, dpi=180)
    plt.close(fig)


def build(output_dir: Path = DEFAULT_OUT, workers: int = WORKERS) -> dict[str, Any]:
    if isinstance(workers, bool) or not isinstance(workers, int) or workers < 1:
        raise ValueError("workers must be a positive integer")
    started = time.perf_counter()
    source_counts = list(range(N // 2 + 1))
    context = mp.get_context("spawn")
    with ProcessPoolExecutor(max_workers=workers, mp_context=context) as executor:
        source_rows = list(executor.map(_solve_one, source_counts, chunksize=1))
    by_count = {row["positive_count"]: row for row in source_rows}
    rows = list(source_rows)
    rows.extend(_reflect_interval_row(by_count[N - k], k) for k in range(N // 2 + 1, N + 1))
    rows.sort(key=lambda row: row["positive_count"])

    valid = sum(row["status"] == "CONDITIONAL_CONTINUOUS_RHO_BERNSTEIN_INTERVAL" for row in rows)
    failed = sum(row["status"].startswith("FAIL") for row in rows)
    abstained = len(rows) - valid - failed
    direct_valid = sum(row["status"] == "CONDITIONAL_CONTINUOUS_RHO_BERNSTEIN_INTERVAL" for row in source_rows)
    direct_failed = sum(row["status"].startswith("FAIL") for row in source_rows)
    direct_abstained = len(source_rows) - direct_valid - direct_failed
    runtimes = sorted(row["elapsed_seconds"] for row in source_rows)
    median_runtime = (runtimes[len(runtimes)//2] if len(runtimes) % 2
                      else (runtimes[len(runtimes)//2-1] + runtimes[len(runtimes)//2]) / 2)
    summary = {
        "classification": "SYNTHETIC_N64_CONTINUOUS_RHO_ALL_K_INTERVAL_DIAGNOSTIC",
        "physical_score": None,
        "model": "stationary two-state refresh chain; theta in [-1,1]; rho in [0,9/10]",
        "parameters": {
            "n": N,
            "rho_interval": [str(value) for value in RHO_INTERVAL],
            "alpha": str(ALPHA),
            "tail_alpha_each": str(ALPHA / 2),
            "theta_tolerance": str(THETA_TOLERANCE),
            "rho_tolerance": str(RHO_TOLERANCE),
            "max_theta_iterations": MAX_THETA_ITERATIONS,
            "max_rho_subdivisions_per_tail_call": MAX_RHO_SUBDIVISIONS,
        },
        "symmetry_identity": "P_{-theta,rho}(K=k)=P_{theta,rho}(K=n-k); exact-law nuisance-supremum intervals therefore obey C(n-k)=[-upper(C(k)),-lower(C(k))]",
        "direct_inversions": {"planned": 33, "valid": direct_valid,
                              "failed": direct_failed, "abstained": direct_abstained},
        "symmetry_derived_rows": {"planned": 32,
                                  "valid": sum(row["status"].startswith("CONDITIONAL") for row in rows[33:]),
                                  "failed": sum(row["status"].startswith("FAIL") for row in rows[33:]),
                                  "abstained": sum(row["status"].startswith("ABSTAIN") for row in rows[33:])},
        "interval_denominators": {"planned": N + 1, "valid": valid,
                                  "failed": failed, "abstained": abstained},
        "workers": workers,
        "wall_elapsed_seconds": time.perf_counter() - started,
        "direct_solver_runtime_seconds": {
            "sum": sum(runtimes), "median": median_runtime,
            "max": max(runtimes, default=0),
        },
        "parent_process_peak_rss_raw": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "parent_process_peak_rss_unit": "bytes on macOS; KiB on Linux (platform ru_maxrss convention)",
        "memory_measurement_scope": "resource.getrusage(RUSAGE_SELF) covers only the parent process; spawned worker RSS is not aggregated",
        "rows": rows,
        "source_hashes": {name: _sha(ROOT / name) for name in SOURCE_FILES},
        "theorem_boundary": [
            "All 65 count values use the full exact-Bernstein inversion result or its exact sign-reflection; both are the same conditional procedure.",
            "Any root/subdivision budget abstention remains the full [-1,1] interval and is counted in the denominator.",
            "The symmetry reduction uses the same frozen rho interval and equal two-sided tail alpha; it does not use physical data.",
            "The recorded ru_maxrss is the parent process only; it is not a peak-over-workers memory estimate.",
            "This does not calibrate the true chain dependence or authorize opening sealed PP/A4P data.",
        ],
    }

    output_dir.mkdir(parents=True, exist_ok=False)
    csv_path = output_dir / "all_k_intervals.csv"
    fieldnames = [
        "positive_count", "source_count", "method", "status", "lower", "upper",
        "lower_root_status", "lower_root_bracket_exact", "lower_root_iterations",
        "lower_root_calls", "lower_root_rho_subdivisions", "upper_root_status",
        "upper_root_bracket_exact", "upper_root_iterations", "upper_root_calls",
        "upper_root_rho_subdivisions", "elapsed_seconds", "error",
    ]
    with csv_path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            out = {key: row.get(key) for key in ("positive_count", "source_count", "method", "status", "elapsed_seconds", "error")}
            out["lower"], out["upper"] = row["interval"]
            for side in ("lower", "upper"):
                root = row.get(f"{side}_root") or {}
                out[f"{side}_root_status"] = root.get("status")
                out[f"{side}_root_bracket_exact"] = json.dumps(root.get("bracket_exact"), separators=(",", ":"))
                out[f"{side}_root_iterations"] = root.get("iterations")
                out[f"{side}_root_calls"] = root.get("supremum_calls")
                out[f"{side}_root_rho_subdivisions"] = root.get("rho_subdivisions")
            writer.writerow(out)
    (output_dir / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    _plot(output_dir / "all_k_intervals.png", rows, summary)
    readme = f"""# Pion `n=64` continuous-rho all-count interval profile

**Synthetic model diagnostic only.** The protocol uses the stationary two-state refresh chain, `rho in [0, 0.9]`, `alpha=1/75`, and reads no gauge, propagator, PP/A4P, validation, or sealed bytes. `physical_score=null`.

## What was computed

The all-K inversion has the exact count/sign symmetry

```text
P_(−theta,rho)(K=k) = P_(theta,rho)(K=n−k)
C_(n−k) = [−upper(C_k), −lower(C_k)].
```

We therefore ran the full rational theta/rho root solver for `K=0..32` ({workers} parallel workers) and derived `K=33..64` by this exact reflection. The CSV records all 65 returned intervals, exact root brackets where available, per-root call/subdivision counts, and whether each row was directly solved or reflected. The summary keeps the planned/valid/failed/abstained denominators separate for direct inversions, symmetry rows, and the complete interval family. Budget abstentions retain `[-1,1]`.

This profile uses theta width `{THETA_TOLERANCE}`, rho-Bernstein width `{RHO_TOLERANCE}`, at most `{MAX_THETA_ITERATIONS}` theta iterations, and at most `{MAX_RHO_SUBDIVISIONS}` rho splits per tail evaluation. It is a resource and method result under the declared refresh model, not a physical dependence receipt. Coverage conditional on solver success is not claimed; the procedure includes abstention intervals.

The recorded `ru_maxrss` is for the parent process only. Spawned worker RSS is not aggregated, so this value is not the total job peak.

## Diagnostics

The left panel shows every K interval and visually marks budget abstentions. The right panel reports wall time for each directly inverted K; the other half is obtained by exact sign symmetry. Text flow: `freeze n/rho/alpha -> solve K<=n/2 with exact continuous-rho Bernstein tails -> reflect K>n/2 -> retain full interval on abstention -> report all 65 denominators`.

Source and artifact hashes are recorded in `summary.json` and `artifact_hashes.json`. This does not establish the physical chain's dependence, block independence, reference/anchor coverage, or permission to open sealed data.
"""
    (output_dir / "README.md").write_text(readme, encoding="utf-8")
    artifacts = {
        path.name: _sha(path)
        for path in sorted(output_dir.iterdir())
        if path.is_file() and path.name != "artifact_hashes.json"
    }
    (output_dir / "artifact_hashes.json").write_text(
        json.dumps({"schema": "latticearena-artifact-hashes-v1", "files": artifacts}, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return summary


def main() -> int:
    result = build()
    print(json.dumps({key: result[key] for key in (
        "classification", "physical_score", "interval_denominators",
        "direct_inversions", "symmetry_derived_rows", "workers",
        "wall_elapsed_seconds", "direct_solver_runtime_seconds",
    )}, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
