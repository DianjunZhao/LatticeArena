"""Small-box interval screen for the continuous D04 mass profile."""
from __future__ import annotations

import csv
import hashlib
import json
import math
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tasks.optimize_gaussian import d04_raw_reference as reader
from tasks.optimize_gaussian.d04_continuous_profile_interval import (
    continuous_profile_box_lower_bound,
    synthetic_profile_region,
)


TASK_DIR = Path(__file__).resolve().parent
ROOT = TASK_DIR.parents[1]
DEFAULT_OUT = TASK_DIR / "d04_continuous_profile_box_20261201_v1"
BOX_WIDTHS = (0.01, 0.003, 0.001)
BOX_CENTER = (0.60, 0.90)
_SOURCES = {
    "diagnostic": Path(__file__),
    "interval_bound": TASK_DIR / "d04_continuous_profile_interval.py",
    "hotelling": TASK_DIR / "d04_matrix_normal_hotelling.py",
    "raw_reader": TASK_DIR / "d04_raw_reference.py",
    "tests": ROOT / "tests/test_optimize_d04_continuous_profile_boxes.py",
}


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _scan() -> tuple[dict[str, Any], list[dict[str, Any]]]:
    region, _ = synthetic_profile_region()
    cutoff = float(region.quadratic_cutoff)
    rows = []
    for width in BOX_WIDTHS:
        half = width / 2.0
        box = (
            BOX_CENTER[0] - half, BOX_CENTER[0] + half,
            BOX_CENTER[1] - half, BOX_CENTER[1] + half,
        )
        result = continuous_profile_box_lower_bound(
            region, box, precision_dps=60,
        )
        rows.append({"width": width, **result})
    narrow = min(rows, key=lambda row: row["width"])
    summary = {
        "synthetic_region": {
            "n_rows": region.n_rows,
            "n_features": region.n_features,
            "alpha": region.alpha,
            "stored_hotelling_cutoff": cutoff,
        },
        "local_box_center": list(BOX_CENTER),
        "box_scan": rows,
        "local_exclusion": {
            "status": narrow["status"],
            "m0_interval": narrow["box"][:2],
            "m1_interval": narrow["box"][2:],
            "quadratic_lower": narrow["quadratic_lower"],
            "cutoff_upper": narrow.get("cutoff_upper", cutoff),
        },
        "global_profile_status": "LOCAL_CELL_EXCLUSION_ONLY_CONTINUOUS_UPPER_ENDPOINT_UNRESOLVED",
        "interpretation": (
            "The small cell around (m0,m1)=(0.60,0.90) is excluded, while the wider tested boxes cannot be excluded. "
            "No covering branch-and-bound over the entire ordered mass domain was completed; do not infer a global upper endpoint."
        ),
        "denominators": {
            "tested_boxes": {"planned": len(rows), "valid": len(rows), "failed": 0, "abstained": 0},
            "global_mass_domain_boxes": {"planned": None, "valid": 0, "failed": 0, "abstained": 1},
            "physical_reference": {"planned": 0, "valid": 0, "failed": 0, "abstained": 0},
        },
        "scope": "arithmetic enclosure of local synthetic boxes only; matrix-normal and known-R assumptions remain conditional",
    }
    return summary, rows


def build(output: str | Path = DEFAULT_OUT) -> Path:
    out = Path(output)
    if out.exists():
        raise FileExistsError(f"refusing to overwrite D04 interval-box report: {out}")
    out.mkdir(parents=True)
    summary, rows = _scan()
    narrow = min(rows, key=lambda row: row["width"])
    with (out / "box_bounds.csv").open("w", newline="", encoding="utf-8") as stream:
        fields = [
            "width", "status", "quadratic_lower", "cutoff_upper",
            "delta_design_frobenius_upper", "center_design_sigma_min_lower",
            "projector_difference_upper", "center_residual_norm_lower",
            "center_vector_norm_upper", "metric_relative_error_frobenius_upper",
            "full_rank_certified_for_box", "precision_dps", "box",
        ]
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: json.dumps(row[key], separators=(",", ":"))
                             if key == "box" else row.get(key) for key in fields})

    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.8), constrained_layout=True)
    widths = np.asarray([row["width"] for row in rows])
    lower_q = np.asarray([row["quadratic_lower"] for row in rows])
    axes[0].plot(widths, lower_q, "o-", color="#2c73a8", linewidth=2,
                 label="certified lower bound for this box")
    axes[0].axhline(summary["synthetic_region"]["stored_hotelling_cutoff"],
                    color="#b5483f", linestyle="--", label="Hotelling cutoff")
    axes[0].set_xscale("log")
    axes[0].set_xlabel("square mass-box width")
    axes[0].set_ylabel("lower bound on profiled Q")
    axes[0].set_title("Local interval exclusion gets useful only for a small box")
    axes[0].grid(alpha=0.22)
    axes[0].legend(fontsize=8)
    for row in rows:
        axes[0].annotate(row["status"].replace("BOX_CERTIFIED_OUTSIDE_STORED_HOTELLING_ELLIPSOID", "excluded")
                         .replace("UNRESOLVED_BOX_NOT_EXCLUDED", "unresolved"),
                         (row["width"], row["quadratic_lower"]),
                         xytext=(4, 7), textcoords="offset points", fontsize=7)

    axes[1].axvspan(0.001, 0.4005, color="#68a77b", alpha=0.28,
                    label="accepted finite-grid hull (historical)")
    axes[1].axvspan(0.5995, 0.6005, color="#b5483f", alpha=0.28,
                    label="one certified-excluded local m0 cell")
    axes[1].set_xlim(0.0, 0.8)
    axes[1].set_ylim(0, 1)
    axes[1].set_yticks([])
    axes[1].set_xlabel(r"ground mass $m_0$")
    axes[1].set_title("A local exclusion does not bound the full tail")
    axes[1].grid(axis="x", alpha=0.22)
    axes[1].legend(loc="upper left", fontsize=8)
    fig.suptitle("D04 continuous profile: conditional synthetic interval-box pilot", fontsize=12)
    fig.savefig(out / "continuous_profile_box_pilot.png", dpi=170)
    plt.close(fig)

    protocol = {
        "schema": "d04-continuous-profile-box-pilot-v1",
        "synthetic_source": "same fixed seed/model as d04_hotelling_known_r_diagnostic._profile_mass_diagnostic",
        "box_center": list(BOX_CENTER),
        "square_box_widths": list(BOX_WIDTHS),
        "mass_model": "two-state periodic PP-even and A4P-odd, 27 features, 8 unconstrained linear amplitudes",
        "bound_steps": [
            "interval-enclose exponential design on a mass rectangle",
            "whiten with a fixed binary64 transform and enclose its metric distortion",
            "bound design-column perturbation and center residual distance using an interval Gram inverse",
            "compare lower Q bound with an outward Hotelling cutoff upper bound",
        ],
        "claim_boundary": "only local cell exclusion; no global covering or physical reference",
    }
    (out / "protocol.json").write_text(json.dumps(protocol, indent=2, sort_keys=True) + "\n",
                                         encoding="utf-8")
    (out / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n",
                                       encoding="utf-8")
    sources = {name: {"path": str(path.relative_to(ROOT)), "sha256": _sha(path)}
               for name, path in _SOURCES.items()}
    (out / "source_hashes.json").write_text(json.dumps(sources, indent=2, sort_keys=True) + "\n",
                                             encoding="utf-8")
    readme = f"""# D04 continuous mass-profile interval-box pilot

This report extends the finite-grid synthetic D04 profile by rigorously enclosing a small number of continuous mass rectangles. It is not a global confidence-set calculation.

![Interval-box lower bounds and local mass exclusion](continuous_profile_box_pilot.png)

The exact stored synthetic Hotelling cutoff is `{summary['synthetic_region']['stored_hotelling_cutoff']:.14f}`. Rectangles are centered at `(m0,m1)=({BOX_CENTER[0]:.2f},{BOX_CENTER[1]:.2f})`; their side widths are `{', '.join(map(str, BOX_WIDTHS))}`. For width `0.001`, the interval lower bound on profiled `Q` is `{narrow['quadratic_lower']:.9f}`, above the outward cutoff upper `{narrow.get('cutoff_upper', summary['synthetic_region']['stored_hotelling_cutoff']):.9f}`, so that single rectangle is excluded from the stored ellipsoid. The wider boxes remain unresolved when their perturbation bounds are too loose.

Text flow: `continuous (m0,m1) box -> interval exponentials -> fixed-transform metric and design-column perturbation bounds -> interval center residual -> Q lower bound -> compare with cutoff upper -> exclude one box or retain it unresolved`.

The method does not cover every feasible pair in `m0∈[0,0.8]`, `m1∈[m0+0.08,1.8]`. A finite-grid hull and one excluded local rectangle do not imply a continuous upper endpoint; the report marks the global mass-domain denominator as `planned=null, valid=0, failed=0, abstained=1`. The result is conditional on the fixed known-`R` matrix-normal ellipsoid and the exact model convention; it is not an E-chain reference or physical mass interval.

Next CPU step: improve the enclosure enough for adaptive branch-and-bound over the full triangular mass domain, track every discarded/retained box with hashes, and stop with an explicit unresolved-box count if the node budget is reached. Until all feasible boxes are either excluded or covered by an accepted witness/inner bound, keep the global profile `UNCERTIFIED`.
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
