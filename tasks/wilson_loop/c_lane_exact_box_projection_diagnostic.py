"""Compare direct active-face Creutz extrema with the Taylor shadow route."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

from .c_lane_exact_box_projection import creutz_log_extrema_over_box_projection
from .c_lane_projection_taylor import creutz_projection_taylor_interval


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / "tasks/wilson_loop/c_lane_exact_box_projection_20261203_v1"
SOURCE_FILES = (
    "tasks/wilson_loop/c_lane_exact_box_projection.py",
    "tasks/wilson_loop/c_lane_exact_box_projection_diagnostic.py",
    "tasks/wilson_loop/c_lane_projection_taylor.py",
    "tests/test_wilson_c_lane_exact_box_projection.py",
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build(output_dir: Path = DEFAULT_OUT, *, grid_points_per_axis: int = 9,
          precision_dps: int = 100) -> dict:
    if output_dir.exists():
        raise FileExistsError(f"refusing to overwrite C exact-projection report: {output_dir}")
    if isinstance(grid_points_per_axis, bool) or not isinstance(grid_points_per_axis, int) or grid_points_per_axis < 3:
        raise ValueError("grid_points_per_axis must be an integer >= 3")
    if isinstance(precision_dps, bool) or not isinstance(precision_dps, int) or precision_dps < 50:
        raise ValueError("precision_dps must be an integer >= 50")

    pilot = np.full(4, 0.25)
    signs = np.asarray([-1.0, 1.0, 1.0, -1.0])
    g = signs / pilot
    boxes = np.asarray([[0.24, 0.29], [0.18, 0.25],
                        [0.20, 0.27], [0.17, 0.23]], dtype=float)
    midpoint = boxes.mean(axis=1)
    projection_center = float(g @ midpoint)
    projected_interval = [projection_center - 0.015, projection_center + 0.015]
    path_hash = "a" * 64
    legacy = creutz_projection_taylor_interval(
        pilot=pilot,
        loop_mean_bounds=boxes,
        projected_mean_interval=projected_interval,
        projected_second_moment_upper=0.018,
        mean_path_sha256=path_hash,
        projection_path_sha256=path_hash,
        second_moment_path_sha256=path_hash,
        second_moment_receipt_sha256="b" * 64,
        pilot_independent_from_scored_path=True,
        alpha_lane=0.025,
        initial_law_tv_bound=0.001,
        precision_dps=precision_dps,
    )
    exact = creutz_log_extrema_over_box_projection(
        loop_mean_bounds=boxes,
        g_projection=g,
        projected_mean_interval=projected_interval,
        precision_dps=precision_dps,
    )
    if legacy["intersection_interval"] is None or exact["interval"] is None:
        raise AssertionError("synthetic box/projection fixture unexpectedly abstained")

    grid_axes = [np.linspace(lo, hi, grid_points_per_axis)
                 for lo, hi in boxes]
    mesh = np.stack(np.meshgrid(*grid_axes, indexing="ij"), axis=-1).reshape(-1, 4)
    projected = mesh @ g
    feasible = ((projected >= projected_interval[0])
                & (projected <= projected_interval[1]))
    values = np.log(mesh[feasible]) @ signs
    if values.size == 0:
        raise AssertionError("dense grid found no feasible points")
    grid_contained = bool(
        values.min() >= exact["interval"][0] - 1e-12
        and values.max() <= exact["interval"][1] + 1e-12
    )
    if not grid_contained:
        raise AssertionError("active-face interval failed to enclose feasible grid values")

    empty = creutz_log_extrema_over_box_projection(
        loop_mean_bounds=boxes,
        g_projection=g,
        projected_mean_interval=[projection_center + 10.0, projection_center + 11.0],
        precision_dps=precision_dps,
    )
    nonpositive_boxes = boxes.copy()
    nonpositive_boxes[0, 0] = 0.0
    nonpositive = creutz_log_extrema_over_box_projection(
        loop_mean_bounds=nonpositive_boxes,
        g_projection=g,
        projected_mean_interval=projected_interval,
        precision_dps=precision_dps,
    )

    widths = {
        "log_box": legacy["log_box_interval"][1] - legacy["log_box_interval"][0],
        "projection_taylor": legacy["projection_taylor_interval"][1]
        - legacy["projection_taylor_interval"][0],
        "old_intersection": legacy["intersection_interval"][1]
        - legacy["intersection_interval"][0],
        "exact_box_projection": exact["interval"][1] - exact["interval"][0],
    }
    output_dir.mkdir(parents=True, exist_ok=False)
    _plot(output_dir / "exact_projection_vs_taylor.png", legacy, exact,
          values, projected[feasible], widths)
    summary = {
        "classification": "SYNTHETIC_C_LANE_EXACT_BOX_PROJECTION_DIAGNOSTIC",
        "estimand": "finite-T Creutz chi(R=2,T=5)",
        "physical_score": None,
        "corner_order": ["W25", "W26", "W35", "W36"],
        "signs": [-1, 1, 1, -1],
        "pilot": pilot.tolist(),
        "g_projection": g.tolist(),
        "loop_mean_bounds": boxes.tolist(),
        "projected_mean_interval": projected_interval,
        "legacy_taylor_route": {
            "status": legacy["status"],
            "log_box_interval": legacy["log_box_interval"],
            "projection_taylor_interval": legacy["projection_taylor_interval"],
            "intersection_interval": legacy["intersection_interval"],
            "six_event_ledger": legacy["six_event_alpha_ledger"],
        },
        "exact_box_projection_route": exact,
        "interval_widths": widths,
        "exact_over_old_intersection_width": widths["exact_box_projection"] / widths["old_intersection"],
        "dense_grid_crosscheck": {
            "grid_points_per_axis": grid_points_per_axis,
            "planned": int(mesh.shape[0]),
            "inside_projection_slab": int(feasible.sum()),
            "all_feasible_grid_objectives_enclosed": grid_contained,
            "observed_grid_min": float(values.min()),
            "observed_grid_max": float(values.max()),
        },
        "negative_controls": {
            "empty_projection_slab_status": empty["status"],
            "nonpositive_mean_status": nonpositive["status"],
        },
        "denominators": {
            "synthetic_extremum_cases": {"planned": 1, "valid": 1,
                                          "failed": 0, "abstained": 0},
            "physical_measurement_cases": {"planned": 1, "valid": 0,
                                            "failed": 0, "abstained": 1},
        },
        "text_flow": [
            "four positive loop-mean boxes plus same-path g dot mu interval",
            "exact Fraction feasibility over box vertices and all active slab faces",
            "KKT free coordinates satisfy mu_i=(sign_i/g_i) z",
            "outward interval logs of all feasible extremizer candidates",
            "compare direct range with Taylor remainder and log-box intersection",
            "coverage and source receipts remain external; keep MBB primary unchanged",
        ],
        "limitations": [
            "synthetic boxes and placeholder hashes do not establish event coverage",
            "the result is a shadow reducer and is not integrated into the C production reader",
            "the dense grid is only an implementation cross-check; the active-face argument supplies the extremum candidates",
            "frozen paired-MBB interval and .02 primary precision gate remain unchanged",
        ],
        "source_hashes": {name: _sha256(ROOT / name) for name in SOURCE_FILES},
    }
    (output_dir / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    readme = f"""# C lane exact box/projection extrema

For positive corner means `mu_i`, the finite-T Creutz quantity is
`chi(mu)=sum_i s_i log(mu_i)`, with signs `(-,+,+,-)`. The synthetic event
set is the positive box `{boxes.tolist()}` intersected with
`g dot mu in [{projected_interval[0]:.8f},{projected_interval[1]:.8f}]`.

The objective gradient is `s_i/mu_i`, never zero. If the projection slab is
inactive at an extremum, every coordinate must therefore be at a box endpoint,
so the extremum is among the feasible box vertices. On an active slab face,
KKT stationarity gives `mu_i=(s_i/g_i) z` for all free coordinates. The
remaining scalar `z` is rational in the exact dyadic inputs when
`sum_free s_i != 0`; when that sum is zero, feasibility requires a balanced
slab remainder and the objective is constant along the free ray. The helper
enumerates all `3^4` lower/upper/free faces and both slab boundaries using
`Fraction`, then outward-encloses candidate logarithms with `mpmath.iv`.

The exact direct interval is
`[{exact['interval'][0]:.8f},{exact['interval'][1]:.8f}]` (width
`{widths['exact_box_projection']:.8f}`), compared with the old log-box plus
Taylor-projection intersection width `{widths['old_intersection']:.8f}`.
The `{grid_points_per_axis}^4` dense-grid cross-check found
`{int(feasible.sum())}` feasible grid points; all grid objectives lie inside
the interval. Empty-slab and nonpositive-mean negative controls return
`{empty['status']}` and `{nonpositive['status']}`.

![Exact box/projection interval versus Taylor route](exact_projection_vs_taylor.png)

Text flow: `same-path four mean boxes + g projection interval -> active-face
extremizers -> exact rational feasibility + outward logs -> compare Taylor
intersection -> preserve six-event alpha and MBB primary`. This calculation
does not create statistical coverage. The result remains a shadow reducer;
without real same-path source, dependence and coverage receipts, C remains
`NOT_READY/UNCERTIFIED`, `physical_score=null`, sealed inputs closed.
"""
    (output_dir / "README.md").write_text(readme, encoding="utf-8")
    artifact_hashes = {
        name: _sha256(output_dir / name)
        for name in ("README.md", "summary.json", "exact_projection_vs_taylor.png")
    }
    (output_dir / "artifact_hashes.json").write_text(
        json.dumps(artifact_hashes, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    return summary


def _plot(path: Path, legacy: dict, exact: dict, values: np.ndarray,
          projected: np.ndarray, widths: dict[str, float]) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyBboxPatch

    fig, axes = plt.subplots(1, 3, figsize=(15.4, 4.8),
                             gridspec_kw={"width_ratios": [1.1, 1.1, 1.2]})
    intervals = [
        ("log-box", legacy["log_box_interval"], "#a8afb6"),
        ("Taylor projection", legacy["projection_taylor_interval"], "#d69b54"),
        ("old intersection", legacy["intersection_interval"], "#bd5b4e"),
        ("exact box + slab", exact["interval"], "#287b88"),
    ]
    for row, (name, interval, color) in enumerate(intervals):
        axes[0].plot(interval, [row, row], linewidth=7, solid_capstyle="butt",
                     color=color, label=name)
        axes[0].plot(interval, [row, row], "|", color="black", markersize=11)
    axes[0].set_yticks(np.arange(len(intervals)), [item[0] for item in intervals])
    axes[0].set_xlabel(r"Creutz $\chi$")
    axes[0].set_title("Same boxes and projection event")
    axes[0].grid(axis="x", alpha=0.2)

    scatter = axes[1].scatter(projected, values, c=values, cmap="viridis",
                              s=9, alpha=0.55)
    axes[1].axvline(min(projected), color="#555", linestyle=":")
    axes[1].axvline(max(projected), color="#555", linestyle=":")
    axes[1].axhline(exact["interval"][0], color="#287b88", linestyle="--")
    axes[1].axhline(exact["interval"][1], color="#287b88", linestyle="--")
    axes[1].set_xlabel(r"$g\cdot\mu$ on feasible grid")
    axes[1].set_ylabel(r"$\chi(\mu)$")
    axes[1].set_title("Dense grid is a cross-check")
    fig.colorbar(scatter, ax=axes[1], fraction=0.046, pad=0.04, label=r"$\chi$")
    axes[1].grid(alpha=0.2)

    axes[2].set_xlim(0, 1)
    axes[2].set_ylim(0, 1)
    axes[2].axis("off")
    axes[2].set_title("Exact active-face logic")
    flow = [
        (0.08, 0.75, "box vertices if slab inactive"),
        (0.08, 0.51, "active slab + KKT: mu_i=(s_i/g_i) z"),
        (0.08, 0.27, "Fraction feasibility -> outward log extrema"),
    ]
    for i, (x, y, label) in enumerate(flow):
        axes[2].add_patch(FancyBboxPatch(
            (x, y), 0.84, 0.14, boxstyle="round,pad=0.015",
            facecolor="#edf4f6", edgecolor="#526777",
        ))
        axes[2].text(0.5, y + 0.07, label, ha="center", va="center", fontsize=8)
        if i < len(flow) - 1:
            axes[2].annotate("", xy=(0.5, y - 0.075), xytext=(0.5, y),
                             arrowprops={"arrowstyle": "->", "lw": 1.2})
    axes[2].text(0.5, 0.07, "coverage receipts external; MBB primary unchanged",
                 ha="center", color="#9b302b", fontsize=8)
    fig.suptitle("Wilson C lane: exact Creutz range on box ∩ projection slab", fontsize=13)
    fig.tight_layout()
    fig.savefig(path, dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    print(json.dumps(build(), indent=2, sort_keys=True))
