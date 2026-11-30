"""Synthetic finite-draw censoring illustration; not a coverage calibration."""
from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tasks.wilson_loop.c_lane_invalid_draw_completion import (
    worst_completion_order_interval,
)


SEED = 20261130
PLANNED = 10_000
INVALID_COUNTS = (0, 50, 100, 125)
SIGMA = 0.008
ALPHA = 0.025


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    output = Path(__file__).with_name("c_lane_invalid_draw_completion_20261130_v1")
    output.mkdir(exist_ok=False)
    rng = np.random.default_rng(SEED)
    estimates = rng.normal(0.0, SIGMA, size=PLANNED)
    invalid_order = rng.permutation(PLANNED)
    rows = []
    intervals = []
    q = [ALPHA / 2.0, 1.0 - ALPHA / 2.0]
    for invalid_count in INVALID_COUNTS:
        invalid_indices = invalid_order[:invalid_count]
        sample = estimates.copy()
        sample[invalid_indices] = np.nan
        valid = sample[np.isfinite(sample)]
        valid_only_lower, valid_only_upper = np.quantile(valid, q, method="linear")
        completed = worst_completion_order_interval(sample, alpha=ALPHA)
        row = {
            "planned_draws": PLANNED,
            "valid_draws": int(valid.size),
            "invalid_draws": invalid_count,
            "invalid_fraction": invalid_count / PLANNED,
            "valid_only_linear_lower": float(valid_only_lower),
            "valid_only_linear_upper": float(valid_only_upper),
            "valid_only_linear_halfwidth": float((valid_only_upper - valid_only_lower) / 2.0),
            "worst_completion_lower": completed["lower_bound"],
            "worst_completion_upper": completed["upper_bound"],
            "worst_completion_halfwidth": completed["halfwidth"],
            "lower_rank": completed["lower_order_rank"],
            "upper_rank": completed["upper_order_rank"],
            "completion_status": completed["status"],
        }
        rows.append(row)
        intervals.append(row)

    csv_path = output / "summary.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=list(rows[0]), lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)

    finite_values = [
        value
        for row in rows
        for key in ("valid_only_linear_lower", "valid_only_linear_upper",
                    "worst_completion_lower", "worst_completion_upper")
        if (value := row[key]) is not None
    ]
    span = max(abs(value) for value in finite_values)
    x_min, x_max = -1.15 * span, 1.15 * span
    fig, ax = plt.subplots(figsize=(10.5, 5.8), constrained_layout=True)
    y_positions = np.arange(len(rows))
    offset = 0.13
    for index, row in enumerate(rows):
        ax.plot(
            [row["valid_only_linear_lower"], row["valid_only_linear_upper"]],
            [index - offset, index - offset], color="#4776a8", linewidth=3,
            label="valid-only linear percentile" if index == 0 else None,
        )
        lower = row["worst_completion_lower"]
        upper = row["worst_completion_upper"]
        if lower is not None:
            ax.plot(
                [lower, upper], [index + offset, index + offset], color="#d17436",
                linewidth=3, linestyle="--",
                label="worst-completion order statistic" if index == 0 else None,
            )
        else:
            ax.scatter([x_min], [index + offset], marker="<", color="#d17436", s=75)
            ax.text(x_min, index + offset + 0.08, "−∞", color="#9c4c1c", ha="left")
            if upper is not None:
                ax.scatter([upper], [index + offset], marker=">", color="#d17436", s=55)
        ax.axvline(0.0, color="black", linewidth=0.8, alpha=0.4)
    labels = [f"{100*r['invalid_fraction']:.2f}% invalid ({r['invalid_draws']}/10,000)" for r in rows]
    ax.set_yticks(y_positions, labels)
    ax.invert_yaxis()
    ax.set_xlim(x_min, x_max)
    ax.set_xlabel("Synthetic Creutz-estimate units (toy scale)")
    ax.set_title("Invalid-draw completion widens the finite-sample order interval")
    ax.grid(axis="x", alpha=0.2)
    ax.legend(loc="lower right")
    fig.text(
        0.01, 0.005,
        "Seeded N(0, 0.008²) values; illustration of finite-draw censoring only. No bootstrap, Markov chain, or coverage claim.",
        fontsize=8,
    )
    figure_path = output / "invalid_completion_intervals.png"
    fig.savefig(figure_path, dpi=180)
    plt.close(fig)

    protocol = {
        "schema": "wilson-c-lane-invalid-draw-completion-screen-v1",
        "seed": SEED,
        "planned_draws_per_scenario": PLANNED,
        "toy_estimates": "one shared seeded iid Normal(0, 0.008^2) vector; nested random invalid masks",
        "invalid_counts": list(INVALID_COUNTS),
        "alpha": ALPHA,
        "invalid_fraction_gate": 0.01,
        "halfwidth_gate": 0.02,
        "valid_only_method": "NumPy linear quantile among finite draws",
        "candidate_method": "planned-count empirical inverse-CDF ranks with lower invalid=-infinity and upper invalid=+infinity",
        "interpretation": "finite-draw censoring illustration only; dependence-aware moving-block bootstrap coverage is not calibrated",
    }
    protocol_path = output / "protocol.json"
    protocol_path.write_text(json.dumps(protocol, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    source_hashes = {
        "diagnostic_script": _sha256(Path(__file__)),
        "interval_helper": _sha256(Path(__file__).with_name("c_lane_invalid_draw_completion.py")),
    }
    (output / "source_hashes.json").write_text(
        json.dumps(source_hashes, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    readme = [
        "# C-lane invalid-draw completion screen",
        "",
        "This fixed synthetic screen compares the current valid-only linear percentile calculation with a worst-completion inverse-CDF order interval. The intervals share one seeded iid Normal toy vector and use nested invalid masks. It checks how keeping invalid draws in the planned quantile ranks changes the interval; it does **not** simulate a gauge ensemble, moving-block bootstrap dependence, or coverage.",
        "",
        "| Invalid | Valid-only interval | Worst-completion interval | Planned denominator |",
        "|---:|---:|---:|---:|",
    ]
    for row in rows:
        valid_only = f"[{row['valid_only_linear_lower']:.6g}, {row['valid_only_linear_upper']:.6g}]"
        if row["worst_completion_lower"] is None:
            robust = f"[-∞, {row['worst_completion_upper']:.6g}]"
        elif row["worst_completion_upper"] is None:
            robust = f"[{row['worst_completion_lower']:.6g}, +∞]"
        else:
            robust = f"[{row['worst_completion_lower']:.6g}, {row['worst_completion_upper']:.6g}]"
        readme.append(
            f"| {row['invalid_draws']}/{PLANNED} ({100*row['invalid_fraction']:.2f}%) | {valid_only} | {robust} | planned={PLANNED}, valid={row['valid_draws']}, failed={row['invalid_draws']}, abstained={int(row['completion_status'].startswith('ABSTAIN'))} |"
        )
    readme += [
        "",
        "![Valid-only and worst-completion intervals](invalid_completion_intervals.png)",
        "",
        "Text flow: `B planned slots -> m invalid / v valid -> lower rank ceil(B alpha/2) with m leading -infinities -> upper rank ceil(B(1-alpha/2)) with m trailing +infinities -> invalid-fraction and halfwidth gates -> independent MBB coverage remains required`. At 1% invalid the selected valid ranks move from the tails of the valid-only sample to ranks 25 and 9,875 of 9,900 valid values. At 1.25%, the lower endpoint is unbounded and the existing 1% gate also fails.",
        "",
        "The candidate helper remains separate from the frozen primary C protocol until an independent reviewer approves it and a disjoint calibration study evaluates dependence-aware coverage, invalid-draw handling, and the `L={2,5,10}` block-length hull. C remains `NOT_READY/UNCERTIFIED`; no production bytes or sealed split were accessed.",
    ]
    readme_path = output / "README.md"
    readme_path.write_text("\n".join(readme) + "\n", encoding="utf-8")
    artifacts = [csv_path, figure_path, protocol_path, readme_path]
    artifact_hashes = {path.name: _sha256(path) for path in artifacts}
    (output / "artifact_hashes.json").write_text(
        json.dumps(artifact_hashes, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )


if __name__ == "__main__":
    main()
