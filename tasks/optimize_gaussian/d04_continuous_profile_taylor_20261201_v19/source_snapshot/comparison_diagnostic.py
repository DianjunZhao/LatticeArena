"""Compare two rigorous projector-gap bounds on the D04 synthetic local box."""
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
from matplotlib.patches import Rectangle

from tasks.optimize_gaussian.d04_continuous_profile_interval import (
    continuous_profile_box_lower_bound,
    synthetic_profile_region,
)


TASK_DIR = Path(__file__).resolve().parent
ROOT = TASK_DIR.parents[1]
DEFAULT_OUT = TASK_DIR / "d04_continuous_profile_gap_bound_20261201_v2"
BOX_CENTER = (0.60, 0.90)
BOX_WIDTHS = (0.003, 0.0025, 0.002, 0.0015, 0.00125, 0.001)
MODES = ("legacy_symmetric_2x", "equal_rank_wedin_1x")
COARSE_M0_EDGES = (0.4005, 0.5, 0.6, 0.7, 0.8)
COARSE_M1_EDGES = tuple([0.4805 + 0.1 * index for index in range(13)] + [1.8])
_SOURCES = {
    "diagnostic": Path(__file__),
    "interval_bound": TASK_DIR / "d04_continuous_profile_interval.py",
    "hotelling": TASK_DIR / "d04_matrix_normal_hotelling.py",
    "raw_reader": TASK_DIR / "d04_raw_reference.py",
    "tests": ROOT / "tests/test_optimize_d04_continuous_profile_gap_bound.py",
}


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _scan() -> tuple[dict[str, Any], list[dict[str, Any]]]:
    region, _ = synthetic_profile_region()
    rows: list[dict[str, Any]] = []
    for width in BOX_WIDTHS:
        half = width / 2.0
        box = (
            BOX_CENTER[0] - half, BOX_CENTER[0] + half,
            BOX_CENTER[1] - half, BOX_CENTER[1] + half,
        )
        for mode in MODES:
            rows.append({
                "width": width,
                "mode": mode,
                **continuous_profile_box_lower_bound(
                    region, box, precision_dps=60, projector_gap_mode=mode,
                ),
            })
    legacy = {row["width"]: row for row in rows if row["mode"] == MODES[0]}
    wedin = {row["width"]: row for row in rows if row["mode"] == MODES[1]}
    newly_excluded = [
        width for width in BOX_WIDTHS
        if wedin[width]["status"] == "BOX_CERTIFIED_OUTSIDE_STORED_HOTELLING_ELLIPSOID"
        and legacy[width]["status"] != "BOX_CERTIFIED_OUTSIDE_STORED_HOTELLING_ELLIPSOID"
    ]
    best_width = max(newly_excluded) if newly_excluded else None
    coarse_rows: list[dict[str, Any]] = []
    for m0_lo, m0_hi in zip(COARSE_M0_EDGES[:-1], COARSE_M0_EDGES[1:]):
        for m1_lo, m1_hi in zip(COARSE_M1_EDGES[:-1], COARSE_M1_EDGES[1:]):
            if m1_hi <= m0_lo + 0.08:
                continue
            box = (m0_lo, m0_hi, m1_lo, m1_hi)
            coarse_rows.append({
                "box": list(box),
                **continuous_profile_box_lower_bound(
                    region, box, precision_dps=50,
                    projector_gap_mode="equal_rank_wedin_1x",
                ),
            })
    coarse_excluded = sum(
        row["status"] == "BOX_CERTIFIED_OUTSIDE_STORED_HOTELLING_ELLIPSOID"
        for row in coarse_rows
    )
    summary = {
        "synthetic_region": {
            "n_rows": region.n_rows,
            "n_features": region.n_features,
            "alpha": region.alpha,
            "stored_hotelling_cutoff": float(region.quadratic_cutoff),
        },
        "local_box_center": list(BOX_CENTER),
        "box_widths": list(BOX_WIDTHS),
        "projector_modes": list(MODES),
        "rows": rows,
        "comparison": {
            "largest_newly_excluded_width": best_width,
            "legacy_exclusion_widths": [
                width for width in BOX_WIDTHS
                if legacy[width]["status"] == "BOX_CERTIFIED_OUTSIDE_STORED_HOTELLING_ELLIPSOID"
            ],
            "equal_rank_wedin_exclusion_widths": [
                width for width in BOX_WIDTHS
                if wedin[width]["status"] == "BOX_CERTIFIED_OUTSIDE_STORED_HOTELLING_ELLIPSOID"
            ],
        },
        "coarse_tail_grid": {
            "domain": [COARSE_M0_EDGES[0], COARSE_M0_EDGES[-1],
                       COARSE_M1_EDGES[0], COARSE_M1_EDGES[-1]],
            "box_count": len(coarse_rows),
            "excluded_count": coarse_excluded,
            "unresolved_count": len(coarse_rows) - coarse_excluded,
            "boxes": coarse_rows,
        },
        "global_profile_status": "LOCAL_BOX_BOUND_TIGHTENED_CONTINUOUS_UPPER_ENDPOINT_UNRESOLVED",
        "denominators": {
            "local_box_mode_evaluations": {
                "planned": len(rows), "valid": len(rows), "failed": 0, "abstained": 0,
            },
            "coarse_tail_box_disposition": {
                "planned": len(coarse_rows), "valid": coarse_excluded, "failed": 0,
                "abstained": len(coarse_rows) - coarse_excluded,
            },
            "global_mass_domain_coverage": {
                "planned": 1, "valid": 0, "failed": 0, "abstained": 1,
            },
            "physical_reference": {
                "planned": 0, "valid": 0, "failed": 0, "abstained": 0,
            },
        },
        "scope": (
            "outward arithmetic comparison of two projector perturbation bounds on six local synthetic boxes; "
            "known-R matrix-normal and model assumptions remain conditional"
        ),
    }
    return summary, rows


def build(output: str | Path = DEFAULT_OUT) -> Path:
    out = Path(output)
    if out.exists():
        raise FileExistsError(f"refusing to overwrite D04 projector-gap report: {out}")
    out.mkdir(parents=True)
    summary, rows = _scan()
    fields = [
        "width", "mode", "status", "quadratic_lower", "cutoff_upper",
        "delta_design_frobenius_upper", "center_design_sigma_min_lower",
        "projector_difference_upper", "center_residual_norm_lower",
        "center_vector_norm_upper", "full_rank_certified_for_box",
        "precision_dps", "box",
    ]
    with (out / "gap_bounds.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({
                key: json.dumps(row.get(key), separators=(",", ":")) if key == "box"
                else row.get(key)
                for key in fields
            })
    coarse_fields = [
        "box", "status", "quadratic_lower", "cutoff_upper",
        "delta_design_frobenius_upper", "center_design_sigma_min_lower",
        "projector_difference_upper", "full_rank_certified_for_box",
    ]
    with (out / "coarse_tail_boxes.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=coarse_fields, lineterminator="\n")
        writer.writeheader()
        for row in summary["coarse_tail_grid"]["boxes"]:
            writer.writerow({
                key: json.dumps(row.get(key), separators=(",", ":")) if key == "box"
                else row.get(key)
                for key in coarse_fields
            })

    by_mode = {
        mode: {row["width"]: row for row in rows if row["mode"] == mode}
        for mode in MODES
    }
    widths = np.asarray(BOX_WIDTHS, dtype=float)
    cutoff = summary["synthetic_region"]["stored_hotelling_cutoff"]
    fig, axes = plt.subplots(1, 2, figsize=(11.7, 4.8), constrained_layout=True)
    colors = {MODES[0]: "#6e7f91", MODES[1]: "#2c73a8"}
    labels = {
        MODES[0]: "legacy symmetric 2δ bound",
        MODES[1]: "equal-rank projector gap δ bound",
    }
    for mode in MODES:
        rows_by_width = by_mode[mode]
        q_values = [rows_by_width[width]["quadratic_lower"] for width in BOX_WIDTHS]
        gap_values = [rows_by_width[width]["projector_difference_upper"] for width in BOX_WIDTHS]
        axes[0].plot(widths, q_values, "o-", color=colors[mode], label=labels[mode])
        axes[1].plot(widths, gap_values, "o-", color=colors[mode], label=labels[mode])
    axes[0].axhline(cutoff, color="#b5483f", linestyle="--", label="Hotelling cutoff")
    axes[0].set_xscale("log")
    axes[0].set_yscale("symlog", linthresh=1.0)
    axes[0].set_xlabel("square mass-box width")
    axes[0].set_ylabel("certified lower bound on profiled Q")
    axes[0].set_title("Tighter gap bound enlarges one excluded local box")
    axes[0].grid(alpha=0.22)
    axes[0].legend(fontsize=8)
    axes[1].axhline(1.0, color="#b5483f", linestyle=":", label="projector norm cap")
    axes[1].set_xscale("log")
    axes[1].set_xlabel("square mass-box width")
    axes[1].set_ylabel(r"upper bound on $\|P-P_0\|_2$")
    axes[1].set_title("Equal-rank projector gap removes a factor of two")
    axes[1].grid(alpha=0.22)
    axes[1].legend(fontsize=8)
    fig.suptitle("D04 local interval-box bound comparison (synthetic, conditional)", fontsize=12)
    fig.savefig(out / "projector_gap_comparison.png", dpi=170)
    plt.close(fig)

    coarse_rows = summary["coarse_tail_grid"]["boxes"]
    fig, ax = plt.subplots(figsize=(7.2, 5.4), constrained_layout=True)
    for row in coarse_rows:
        m0_lo, m0_hi, m1_lo, m1_hi = row["box"]
        ax.add_patch(Rectangle(
            (m0_lo, m1_lo), m0_hi - m0_lo, m1_hi - m1_lo,
            facecolor="#e8b96f", edgecolor="white", linewidth=0.55, alpha=0.85,
        ))
    xs = np.linspace(COARSE_M0_EDGES[0], COARSE_M0_EDGES[-1], 100)
    ax.plot(xs, xs + 0.08, color="#34495e", linestyle="--", linewidth=1.2,
            label=r"ordered-domain edge $m_1=m_0+0.08$")
    ax.set_xlim(COARSE_M0_EDGES[0], COARSE_M0_EDGES[-1])
    ax.set_ylim(COARSE_M1_EDGES[0], COARSE_M1_EDGES[-1])
    ax.set_xlabel(r"ground mass $m_0$")
    ax.set_ylabel(r"excited mass $m_1$")
    ax.set_title(
        f"Coarse high-mass tail cover: {len(coarse_rows)} evaluated, "
        f"{summary['coarse_tail_grid']['unresolved_count']} unresolved"
    )
    ax.grid(alpha=0.18)
    ax.legend(fontsize=8)
    fig.savefig(out / "coarse_tail_grid.png", dpi=170)
    plt.close(fig)

    protocol = {
        "schema": "d04-continuous-profile-projector-gap-v1",
        "synthetic_source": "same fixed seed/model as d04_hotelling_known_r_diagnostic._profile_mass_diagnostic",
        "box_center": list(BOX_CENTER),
        "square_box_widths": list(BOX_WIDTHS),
        "coarse_tail_grid_edges": {
            "m0": list(COARSE_M0_EDGES),
            "m1": list(COARSE_M1_EDGES),
        },
        "modes": {
            "legacy_symmetric_2x": "historical upper bound min(1, 2 delta/(sigma0-delta)); preserved for prior artifact reproduction",
            "equal_rank_wedin_1x": "equal-column-rank orthoprojector gap <= delta/(sigma0-delta), with delta >= ||E||2 and Weyl lower sigma0-delta",
        },
        "claim_boundary": "six local rectangles only; no global continuous mass projection or physical reference",
    }
    (out / "protocol.json").write_text(json.dumps(protocol, indent=2, sort_keys=True) + "\n",
                                         encoding="utf-8")
    (out / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n",
                                       encoding="utf-8")
    sources = {name: {"path": str(path.relative_to(ROOT)), "sha256": _sha(path)}
               for name, path in _SOURCES.items()}
    (out / "source_hashes.json").write_text(json.dumps(sources, indent=2, sort_keys=True) + "\n",
                                             encoding="utf-8")
    newly_excluded = summary["comparison"]["largest_newly_excluded_width"]
    coarse_count = len(summary["coarse_tail_grid"]["boxes"])
    coarse_unresolved = summary["coarse_tail_grid"]["unresolved_count"]
    if newly_excluded is None:
        sentence = "No tested box became newly excludable with the equal-rank bound."
    else:
        row = by_mode[MODES[1]][newly_excluded]
        sentence = (
            f"The equal-rank bound excludes a width-{newly_excluded:g} box with "
            f"Q_lower={row['quadratic_lower']:.9f} > cutoff_upper={row['cutoff_upper']:.9f}; "
            "the legacy factor-two bound leaves that same box unresolved."
        )
    readme = f"""# D04 equal-rank projector-gap interval-box comparison

![Local D04 projector-gap comparison](projector_gap_comparison.png)

For the center whitened design `A0` and any design `A=A0+E` in a box, the interval calculation gives `||E||2 <= ||E||F <= delta` and a lower bound `sigma0` on `sigma_min(A0)`. If `delta < sigma0`, Weyl gives `sigma_min(A) >= sigma0-delta`. Then

```text
||(I-P0) P_A||2 <= ||(I-P0) A||2 / sigma_min(A)
                <= ||E||2 / (sigma0-delta)
                <= delta / (sigma0-delta).
```

Both design matrices have eight columns. For equal-rank subspaces, the spectral norm `||P_A-P0||2` equals the largest sine of their principal angles, so the directed gap above also bounds the symmetric projector difference. This proves the `equal_rank_wedin_1x` mode from the emitted interval quantities. The older `legacy_symmetric_2x` path remains the default and reproduces prior reports.

{sentence}

At width `0.003` both methods remain unresolved; the interval lower bound first crosses the cutoff at width `0.0015` for the new route. The scan covers six rectangles centered at `(m0,m1)=({BOX_CENTER[0]:.2f},{BOX_CENTER[1]:.2f})`; local P/V/F/A=`{summary['denominators']['local_box_mode_evaluations']['planned']}/{summary['denominators']['local_box_mode_evaluations']['valid']}/0/0` mode evaluations. Text flow: `mass rectangle -> interval design perturbation delta -> center sigma_min lower -> equal-rank subspace-gap bound -> lower Q -> compare exact-F cutoff upper -> local exclusion or unresolved`.

![Coarse high-mass tail box cover](coarse_tail_grid.png)

A separate `0.1`-scale cover of `[m0=0.4005,0.8] × [m1=0.4805,1.8]`, dropping only boxes wholly below `m1=m0+0.08`, evaluated `{coarse_count}` coarse rectangles. All `{coarse_unresolved}` remain unresolved under the interval envelope (their lower-Q bounds are zero); `coarse_tail_boxes.csv` records every rectangle. This is not a recursive cover and unresolved boxes are not accepted points. Box-disposition P/V/F/A=`{summary['denominators']['coarse_tail_box_disposition']['planned']}/{summary['denominators']['coarse_tail_box_disposition']['valid']}/0/{summary['denominators']['coarse_tail_box_disposition']['abstained']}`.

This is a tighter **local arithmetic bound**, not a completed branch-and-bound over `m0∈[0,.8]`, `m1∈[m0+.08,1.8]`. The whole-domain denominator is planned/valid/failed/abstained=`1/0/0/1`; the continuous upper endpoint remains unresolved. The same synthetic known-`R`, matrix-normal, support, and model premises remain conditional; no E-reference or physical source is present. D04 therefore remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, with sealed inputs closed.
"""
    (out / "README.md").write_text(readme, encoding="utf-8")
    artifacts = {path.name: hashlib.sha256(path.read_bytes()).hexdigest()
                 for path in sorted(out.iterdir()) if path.is_file()}
    (out / "artifact_hashes.json").write_text(json.dumps(artifacts, indent=2, sort_keys=True) + "\n",
                                               encoding="utf-8")
    return out


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    print(build(args.output))
