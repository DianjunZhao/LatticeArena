"""Budgeted Taylor-tangent interval branch-and-bound for the D04 toy profile."""
from __future__ import annotations

import argparse
import csv
import hashlib
import heapq
import json
import math
import shutil
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Polygon

from tasks.optimize_gaussian import d04_raw_reference as reader
from tasks.optimize_gaussian.d04_continuous_profile_interval import (
    continuous_profile_box_lower_bound,
    synthetic_profile_region,
)


TASK_DIR = Path(__file__).resolve().parent
ROOT = TASK_DIR.parents[1]
DEFAULT_OUT = TASK_DIR / "d04_continuous_profile_taylor_20261201_v1"
M0_DOMAIN = (0.0, 0.8)
M1_DOMAIN = (0.0, 1.8)
MASS_GAP = 0.08
_SOURCES = {
    "diagnostic": Path(__file__),
    "interval_bound": TASK_DIR / "d04_continuous_profile_interval.py",
    "hotelling": TASK_DIR / "d04_matrix_normal_hotelling.py",
    "raw_reader": TASK_DIR / "d04_raw_reference.py",
    "comparison_diagnostic": TASK_DIR / "d04_continuous_profile_gap_bound_diagnostic.py",
    "tests": ROOT / "tests/test_optimize_d04_continuous_profile_gap_bound.py",
}


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _clip(poly: list[tuple[float, float]], value) -> list[tuple[float, float]]:
    """Clip a polygon to value(x,y)>=0 using linear edge intersections."""
    if not poly:
        return []
    output: list[tuple[float, float]] = []
    previous = poly[-1]
    previous_value = value(*previous)
    for current in poly:
        current_value = value(*current)
        previous_inside = previous_value >= 0.0
        current_inside = current_value >= 0.0
        if previous_inside != current_inside:
            fraction = previous_value / (previous_value - current_value)
            output.append((
                previous[0] + fraction * (current[0] - previous[0]),
                previous[1] + fraction * (current[1] - previous[1]),
            ))
        if current_inside:
            output.append(current)
        previous, previous_value = current, current_value
    return output


def _feasible_polygon(box: tuple[float, float, float, float]) -> list[tuple[float, float]]:
    x0, x1, y0, y1 = box
    rectangle = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
    return _clip(rectangle, lambda x, y: y - x - MASS_GAP)


def _polygon_area(poly: list[tuple[float, float]]) -> float:
    if len(poly) < 3:
        return 0.0
    return 0.5 * abs(sum(
        poly[index][0] * poly[(index + 1) % len(poly)][1]
        - poly[(index + 1) % len(poly)][0] * poly[index][1]
        for index in range(len(poly))
    ))


def _feasible_area(box: tuple[float, float, float, float]) -> float:
    return _polygon_area(_feasible_polygon(box))


def _feasible_centroid(box: tuple[float, float, float, float]):
    """Return the area centroid of a nonempty box/domain intersection."""
    poly = _feasible_polygon(box)
    cross_terms = [
        poly[index][0] * poly[(index + 1) % len(poly)][1]
        - poly[(index + 1) % len(poly)][0] * poly[index][1]
        for index in range(len(poly))
    ]
    signed_area_twice = sum(cross_terms)
    if abs(signed_area_twice) <= 1e-30:
        return None
    x = sum((poly[index][0] + poly[(index + 1) % len(poly)][0]) * cross_terms[index]
            for index in range(len(poly))) / (3.0 * signed_area_twice)
    y = sum((poly[index][1] + poly[(index + 1) % len(poly)][1]) * cross_terms[index]
            for index in range(len(poly))) / (3.0 * signed_area_twice)
    return float(x), float(y)


def _center_profile_q(region, box, whitener, whitened_mean):
    """Heuristic scheduling score only; never used in interval disposition."""
    point = _feasible_centroid(box)
    if point is None:
        return None
    try:
        design, _ = reader._design(np.asarray(point), nstates=2, tmin=2)
        whitened_design = whitener @ design
        amplitude, *_ = np.linalg.lstsq(whitened_design, whitened_mean, rcond=None)
        return float(region.statistic(design @ amplitude))
    except (ArithmeticError, ValueError, np.linalg.LinAlgError):
        return None


def _box_from_edges(x0: float, x1: float, y0: float, y1: float):
    return (float(x0), float(x1), float(y0), float(y1))


def _split(box: tuple[float, float, float, float]):
    x0, x1, y0, y1 = box
    x_scaled = (x1 - x0) / (M0_DOMAIN[1] - M0_DOMAIN[0])
    y_scaled = (y1 - y0) / (M1_DOMAIN[1] - M1_DOMAIN[0])
    axis = "m0" if x_scaled >= y_scaled else "m1"
    if axis == "m0":
        middle = (x0 + x1) / 2.0
        return axis, [
            _box_from_edges(x0, middle, y0, y1),
            _box_from_edges(middle, x1, y0, y1),
        ]
    middle = (y0 + y1) / 2.0
    return axis, [
        _box_from_edges(x0, x1, y0, middle),
        _box_from_edges(x0, x1, middle, y1),
    ]


def _evaluate(
    region: Any,
    box: tuple[float, float, float, float],
    precision_dps: int,
    column_scale_mode: str,
):
    try:
        result = continuous_profile_box_lower_bound(
            region, box, precision_dps=precision_dps,
            projector_gap_mode="taylor_tangent_wedin_1x",
            column_scale_mode=column_scale_mode,
        )
        return {
            "status": result["status"],
            "quadratic_lower": float(result.get("quadratic_lower", 0.0)),
            "cutoff_upper": float(result.get("cutoff_upper", region.quadratic_cutoff)),
            "projector_difference_upper": result.get("projector_difference_upper"),
            "delta_design_interval_frobenius_upper": result.get(
                "delta_design_interval_frobenius_upper"),
            "delta_design_taylor_frobenius_upper": result.get(
                "delta_design_taylor_frobenius_upper"),
            "delta_projected_taylor_frobenius_upper": result.get(
                "delta_projected_taylor_frobenius_upper"),
            "residual_lower_projector_rotation": result.get(
                "residual_lower_projector_rotation"),
            "residual_lower_fixed_center_complement": result.get(
                "residual_lower_fixed_center_complement"),
            "residual_lower_coefficient_stability": result.get(
                "residual_lower_coefficient_stability"),
            "residual_lower_combined": result.get("residual_lower_combined"),
            "coefficient_norm_upper_from_normal_equations": result.get(
                "coefficient_norm_upper_from_normal_equations"),
            "coefficient_stability_radius_upper": result.get(
                "coefficient_stability_radius_upper"),
            "normal_equation_contraction_upper": result.get(
                "normal_equation_contraction_upper"),
            "precision_dps": precision_dps,
            "error": None,
        }
    except Exception as exc:  # diagnostics retain a failed node as unresolved
        return {
            "status": "EVALUATION_ERROR",
            "quadratic_lower": 0.0,
            "cutoff_upper": float(region.quadratic_cutoff),
            "projector_difference_upper": None,
            "delta_design_interval_frobenius_upper": None,
            "delta_design_taylor_frobenius_upper": None,
            "delta_projected_taylor_frobenius_upper": None,
            "precision_dps": precision_dps,
            "error": f"{type(exc).__name__}: {exc}",
        }


def _source_snapshot(out: Path) -> dict[str, dict[str, str]]:
    snapshot = out / "source_snapshot"
    snapshot.mkdir()
    manifest = {}
    for name, source in _SOURCES.items():
        target = snapshot / f"{name}{source.suffix}"
        shutil.copyfile(source, target)
        manifest[name] = {
            "path": str(source.relative_to(ROOT)),
            "sha256": _sha(source),
            "snapshot": str(target.relative_to(out)),
        }
    return manifest


def build(
    output: str | Path = DEFAULT_OUT,
    *,
    node_budget: int = 260,
    initial_m0_bins: int = 8,
    initial_m1_bins: int = 12,
    precision_dps: int = 45,
    column_scale_mode: str = "identity",
) -> Path:
    """Create a no-clobber, budgeted cover; unresolved nodes remain in the cover."""
    if isinstance(node_budget, bool) or not isinstance(node_budget, int) or node_budget < 1:
        raise ValueError("node_budget must be a positive integer")
    if min(initial_m0_bins, initial_m1_bins) < 1:
        raise ValueError("initial grid dimensions must be positive")
    if column_scale_mode not in {"identity", "center_unit_norm"}:
        raise ValueError("unsupported column_scale_mode")
    out = Path(output)
    if out.exists():
        raise FileExistsError(f"refusing to overwrite D04 Taylor report: {out}")
    out.mkdir(parents=True)

    region, _ = synthetic_profile_region()
    x_edges = np.linspace(*M0_DOMAIN, initial_m0_bins + 1)
    y_edges = np.linspace(*M1_DOMAIN, initial_m1_bins + 1)
    root_boxes = []
    empty_intersections = 0
    for x0, x1 in zip(x_edges[:-1], x_edges[1:]):
        for y0, y1 in zip(y_edges[:-1], y_edges[1:]):
            box = _box_from_edges(x0, x1, y0, y1)
            if _feasible_area(box) <= 0.0:
                empty_intersections += 1
            else:
                root_boxes.append(box)
    if len(root_boxes) > node_budget:
        raise ValueError("node_budget must cover all nonempty root boxes")

    nodes: list[dict[str, Any]] = []
    leaves: dict[int, dict[str, Any]] = {}
    queue: list[tuple[float, float, float, int, int]] = []
    next_id = 0
    lower = np.linalg.cholesky(np.asarray(region.feature_scatter, dtype=float))
    whitener = np.linalg.solve(lower, np.eye(region.n_features))
    whitened_mean = whitener @ np.asarray(region.mean, dtype=float)

    def evaluate_node(box, parent_id, depth, split_axis=None):
        nonlocal next_id
        node_id = next_id
        next_id += 1
        result = _evaluate(region, box, precision_dps, column_scale_mode)
        record = {
            "node_id": node_id,
            "parent_id": parent_id,
            "depth": depth,
            "box": list(box),
            "feasible_area": _feasible_area(box),
            "center_profile_q_heuristic": _center_profile_q(
                region, box, whitener, whitened_mean,
            ),
            "split_axis": split_axis,
            "children": [],
            **result,
        }
        nodes.append(record)
        leaves[node_id] = record
        if result["status"] == "BOX_CERTIFIED_OUTSIDE_STORED_HOTELLING_ELLIPSOID":
            record["disposition"] = "excluded"
        else:
            record["disposition"] = "unresolved"
            # Scheduling only: high m0 first, then high pointwise Q, then area.
            center_q = record["center_profile_q_heuristic"]
            heapq.heappush(queue, (
                -box[1], -center_q if center_q is not None else math.inf,
                -record["feasible_area"], node_id, depth,
            ))
        return node_id

    for box in root_boxes:
        evaluate_node(box, None, 0)

    stop_reason = "NODE_BUDGET_REACHED"
    while queue and len(nodes) + 2 <= node_budget:
        _neg_m0_hi, _neg_center_q, _neg_area, node_id, depth = heapq.heappop(queue)
        parent = leaves.get(node_id)
        if parent is None:
            continue
        box = tuple(parent["box"])
        split_axis, children = _split(box)
        nonempty = [child for child in children if _feasible_area(child) > 0.0]
        if not nonempty:
            parent["disposition"] = "unresolved"
            continue
        if len(nodes) + len(nonempty) > node_budget:
            heapq.heappush(queue, (
                _neg_m0_hi, _neg_center_q, _neg_area, node_id, depth,
            ))
            break
        del leaves[node_id]
        parent["disposition"] = "subdivided"
        for child in nonempty:
            child_id = evaluate_node(child, node_id, depth + 1, split_axis)
            parent["children"].append(child_id)

    if not queue:
        stop_reason = "ALL_CERTIFIABLE_OR_NUMERICALLY_ABSTAINED_LEAVES_RESOLVED"
    leaf_rows = sorted(leaves.values(), key=lambda row: (row["box"][0], row["box"][2]))
    excluded = [row for row in leaf_rows if row["disposition"] == "excluded"]
    unresolved = [row for row in leaf_rows if row["disposition"] == "unresolved"]
    evaluation_errors = [row for row in unresolved if row["status"] == "EVALUATION_ERROR"]
    excluded_area = sum(row["feasible_area"] for row in excluded)
    unresolved_area = sum(row["feasible_area"] for row in unresolved)
    domain_area = ((M1_DOMAIN[1] - MASS_GAP) * (M0_DOMAIN[1] - M0_DOMAIN[0])
                   - 0.5 * (M0_DOMAIN[1] - M0_DOMAIN[0]) ** 2)
    leaf_area = excluded_area + unresolved_area
    area_error = abs(leaf_area - domain_area)

    summary = {
        "schema": "d04-continuous-profile-taylor-bnb-v1",
        "synthetic_region": {
            "n_rows": region.n_rows,
            "n_features": region.n_features,
            "alpha": region.alpha,
            "stored_hotelling_cutoff": float(region.quadratic_cutoff),
        },
        "mass_domain": {
            "m0": list(M0_DOMAIN),
            "m1": list(M1_DOMAIN),
            "constraint": f"m1 >= m0 + {MASS_GAP}",
            "feasible_area": domain_area,
        },
        "method": {
            "bound_mode": "taylor_tangent_wedin_1x",
            "priority": (
                "largest m0 upper endpoint first, then largest direct profile Q at the "
                "feasible-polygon centroid, then largest feasible area; point Q affects scheduling only"
            ),
            "split": "bisect the side with the larger width normalized by its full-domain span",
            "precision_dps": precision_dps,
            "column_scale_mode": column_scale_mode,
            "node_budget": node_budget,
            "initial_root_grid": [initial_m0_bins, initial_m1_bins],
            "empty_or_zero_area_root_cells": empty_intersections,
        },
        "nodes": {
            "evaluated": len(nodes),
            "root_boxes": len(root_boxes),
            "subdivisions": sum(bool(row["children"]) for row in nodes),
            "leaves": len(leaf_rows),
            "excluded": len(excluded),
            "unresolved": len(unresolved),
            "evaluation_errors": len(evaluation_errors),
            "stop_reason": stop_reason,
        },
        "feasible_area_disposition": {
            "domain_area": domain_area,
            "excluded_area": excluded_area,
            "unresolved_area": unresolved_area,
            "excluded_fraction": excluded_area / domain_area,
            "unresolved_fraction": unresolved_area / domain_area,
            "partition_area_absolute_error": area_error,
        },
        "denominators": {
            "node_evaluations": {
                "planned_maximum": node_budget,
                "valid": len(nodes) - len(evaluation_errors),
                "failed": len(evaluation_errors),
                "abstained": 0,
                "unused_budget": node_budget - len(nodes),
            },
            "leaf_boxes": {
                "planned": len(leaf_rows),
                "excluded": len(excluded),
                "unresolved_or_abstained": len(unresolved),
            },
            "global_projection_certificate": {
                "planned": 1,
                "valid": int(not unresolved and area_error < 1e-10),
                "failed": 0,
                "abstained": int(bool(unresolved) or area_error >= 1e-10),
            },
            "physical_reference": {"planned": 0, "valid": 0, "failed": 0, "abstained": 0},
        },
        "global_profile_status": (
            "CONTINUOUS_DOMAIN_COVERED_WITH_UNRESOLVED_BOXES"
            if unresolved else "CONTINUOUS_DOMAIN_EXCLUDED_BY_INTERVAL_BOUNDS"
        ),
        "scope": (
            "conditional directed-interval exclusion diagnostics for one fixed synthetic known-R Hotelling region; "
            "unresolved leaves are not accepted points, and this is not a physical D04 reference"
        ),
    }

    node_fields = [
        "node_id", "parent_id", "depth", "box", "feasible_area", "split_axis",
        "center_profile_q_heuristic", "children", "status", "disposition",
        "quadratic_lower", "cutoff_upper",
        "projector_difference_upper", "delta_design_interval_frobenius_upper",
        "delta_design_taylor_frobenius_upper", "delta_projected_taylor_frobenius_upper",
        "residual_lower_projector_rotation", "residual_lower_fixed_center_complement",
        "residual_lower_coefficient_stability", "residual_lower_combined",
        "coefficient_norm_upper_from_normal_equations", "coefficient_stability_radius_upper",
        "normal_equation_contraction_upper",
        "precision_dps", "error",
    ]
    with (out / "nodes.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=node_fields, lineterminator="\n")
        writer.writeheader()
        for row in nodes:
            writer.writerow({
                key: json.dumps(row.get(key), separators=(",", ":"))
                if key in {"box", "children"} else row.get(key)
                for key in node_fields
            })
    with (out / "leaf_boxes.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=node_fields, lineterminator="\n")
        writer.writeheader()
        for row in leaf_rows:
            writer.writerow({
                key: json.dumps(row.get(key), separators=(",", ":"))
                if key in {"box", "children"} else row.get(key)
                for key in node_fields
            })

    colors = {"excluded": "#4a9b72", "unresolved": "#e2ad4b"}
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 5.2), constrained_layout=True)
    for row in leaf_rows:
        poly = _feasible_polygon(tuple(row["box"]))
        if len(poly) >= 3:
            axes[0].add_patch(Polygon(
                poly, closed=True, facecolor=colors[row["disposition"]],
                edgecolor="white", linewidth=0.3, alpha=0.88,
            ))
    xs = np.linspace(M0_DOMAIN[0], M0_DOMAIN[1], 200)
    axes[0].plot(xs, xs + MASS_GAP, "k--", lw=1.0,
                 label=rf"$m_1=m_0+{MASS_GAP}$")
    axes[0].set_xlim(*M0_DOMAIN)
    axes[0].set_ylim(M1_DOMAIN[0], M1_DOMAIN[1])
    axes[0].set_xlabel(r"ground mass $m_0$")
    axes[0].set_ylabel(r"excited mass $m_1$")
    axes[0].set_title(
        f"Adaptive box cover: {len(leaf_rows)} leaves, "
        f"{len(excluded)} excluded, {len(unresolved)} unresolved"
    )
    axes[0].grid(alpha=0.18)
    axes[0].legend(fontsize=8)

    strips = np.linspace(*M0_DOMAIN, 17)
    centers = 0.5 * (strips[:-1] + strips[1:])
    fractions = {"excluded": [], "unresolved": []}
    for left, right in zip(strips[:-1], strips[1:]):
        total = 0.0
        areas = {"excluded": 0.0, "unresolved": 0.0}
        for row in leaf_rows:
            x0, x1, y0, y1 = row["box"]
            clipped = (max(x0, left), min(x1, right), y0, y1)
            if clipped[0] < clipped[1]:
                area = _feasible_area(clipped)
                total += area
                areas[row["disposition"]] += area
        for key in fractions:
            fractions[key].append(areas[key] / total if total else math.nan)
    axes[1].bar(centers, fractions["excluded"], width=np.diff(strips),
                color=colors["excluded"], label="certified outside")
    axes[1].bar(centers, fractions["unresolved"], width=np.diff(strips),
                bottom=fractions["excluded"], color=colors["unresolved"],
                label="unresolved / possible")
    axes[1].set_ylim(0, 1)
    axes[1].set_xlabel(r"ground-mass strip $m_0$")
    axes[1].set_ylabel("fraction of feasible area")
    axes[1].set_title("Projection coverage by mass strip")
    axes[1].grid(axis="y", alpha=0.2)
    axes[1].legend(fontsize=8)
    fig.suptitle(
        f"D04 Taylor-tangent interval B&B ({column_scale_mode}, synthetic, conditional)",
        fontsize=12,
    )
    fig.savefig(out / "taylor_bnb_coverage.png", dpi=180)
    plt.close(fig)

    protocol = {
        "schema": "d04-continuous-profile-taylor-bnb-v1",
        "synthetic_source": "d04_continuous_profile_interval.synthetic_profile_region",
        "domain": summary["mass_domain"],
        "node_budget": node_budget,
        "initial_root_grid": [initial_m0_bins, initial_m1_bins],
        "precision_dps": precision_dps,
        "column_scale_mode": column_scale_mode,
        "column_scaling": (
            "per-box fixed diagonal D_j=1/||A0[:,j]||2, applied to each design column; "
            "exact column span is invariant and binary64 scales are interval inputs"
            if column_scale_mode == "center_unit_norm" else "identity diagonal"
        ),
        "bound": "center Taylor expansion; exact-dyadic binary64 parameters; interval first/second derivatives; tangent-projected first derivative; Weyl sigma lower bound; equal-rank projector gap; fixed-center-complement residual bound; contractive normal-equation coefficient perturbation ball when ||G0^-1|| ||G-G0||<1; maximum of valid residual lower bounds; exact-F cutoff upper bound",
        "split_priority": summary["method"]["priority"],
        "boundary_rule": "closed child boxes overlap on split faces; zero-area diagonal cells are omitted only when an adjacent closed feasible box covers their boundary points",
        "claim_boundary": "area partition and interval exclusion are conditional on the stored synthetic known-R Hotelling region; unresolved leaves are not accepted points; no physical reference conclusion",
    }
    (out / "protocol.json").write_text(json.dumps(protocol, indent=2, sort_keys=True) + "\n",
                                         encoding="utf-8")
    (out / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n",
                                       encoding="utf-8")
    source_manifest = _source_snapshot(out)
    (out / "source_hashes.json").write_text(json.dumps(source_manifest, indent=2, sort_keys=True) + "\n",
                                             encoding="utf-8")
    readme = f"""# D04 Taylor-tangent interval branch-and-bound diagnostic

![Adaptive D04 mass-domain interval cover](taylor_bnb_coverage.png)

The input is the existing fixed-seed synthetic known-row-covariance Hotelling region. The covered parameter domain is `m0 in [0,0.8]`, `m1 in [0,1.8]`, with `m1 >= m0 + 0.08`; the exact feasible area is `{domain_area:.12g}`. Column scaling mode is `{column_scale_mode}`: when enabled, each column is multiplied by the inverse center 2-norm for that box. This right diagonal scaling preserves the exact column space, and the binary64 scales are included as exact interval inputs. This work changes only the continuous arithmetic envelope. It does not use production or sealed inputs.

For each closed mass box, the code bounds the full design perturbation with the smaller of the interval-entry and center-Taylor Frobenius bounds. The Taylor remainder uses interval bounds on second derivatives. For the column-space projector, the first derivative is projected onto the center design's orthogonal complement; Weyl's inequality bounds the smallest singular value of every design in the box. Residual lower bounds include projector rotation, a fixed-center-complement coefficient-norm bound, and a normal-equation coefficient perturbation ball when the interval contraction factor is below one. The largest valid lower bound is retained. The coefficient-stability route solves the perturbation equation for `c-c0` using the center inverse bound and `||G-G0||`/`||b-b0||` intervals, then bounds the resulting residual change. Directed interval arithmetic finally compares the resulting lower bound on profiled `Q` with an upper bound on the stored exact-F Hotelling cutoff. A box is colored green only when the lower bound exceeds the cutoff; amber means unresolved and is retained as potentially compatible, not accepted.

The run evaluated `{len(nodes)}` nodes from `{len(root_boxes)}` root rectangles, leaving `{len(leaf_rows)}` leaves: `{len(excluded)}` excluded and `{len(unresolved)}` unresolved. Feasible-area partition error is `{area_error:.3g}`. The algorithm prioritizes high-`m0` leaves, then higher direct profile `Q` at each feasible-polygon centroid, then larger area; that pointwise value only schedules work and is never used to certify a box. It bisects the dimension with the larger domain-normalized width. Node P/V/F/A=`{node_budget}/{len(nodes) - len(evaluation_errors)}/{len(evaluation_errors)}/0`; unused budget is `{node_budget - len(nodes)}`. Full node history and the final leaf partition are in `nodes.csv` and `leaf_boxes.csv`.

Text flow: `triangular mass domain -> closed rectangular cover -> interval/Taylor bound per box -> certified outside? yes: exclude; otherwise retain and bisect while budget remains -> unresolved leaves stay in the cover -> global upper endpoint only if no unresolved feasible area remains`. Current global projection gate is `{summary['global_profile_status']}`; global certificate P/V/F/A=`1/{summary['denominators']['global_projection_certificate']['valid']}/0/{summary['denominators']['global_projection_certificate']['abstained']}`.

This is a finite-budget diagnostic for one synthetic known-`R`, matrix-normal region. The arithmetic certificate is conditional on the stored mean/scatter/cutoff and the stated two-state model/support domain. It does not establish the matrix-normal or known-`R` assumptions for an independent E-chain, does not establish an Optimize physical reference, and is not a physical confidence interval. Unresolved area is not promoted to accepted mass values. D04/D06/D11 remain `NOT_READY/UNCERTIFIED`, `physical_score=null`, with sealed inputs closed.
"""
    (out / "README.md").write_text(readme, encoding="utf-8")
    artifacts = {
        str(path.relative_to(out)): _sha(path)
        for path in sorted(out.rglob("*")) if path.is_file()
    }
    (out / "artifact_hashes.json").write_text(json.dumps(artifacts, indent=2, sort_keys=True) + "\n",
                                               encoding="utf-8")
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--node-budget", type=int, default=260)
    parser.add_argument("--initial-m0-bins", type=int, default=8)
    parser.add_argument("--initial-m1-bins", type=int, default=12)
    parser.add_argument("--precision-dps", type=int, default=45)
    parser.add_argument("--column-scale-mode", choices=("identity", "center_unit_norm"),
                        default="identity")
    args = parser.parse_args()
    print(build(args.output, node_budget=args.node_budget,
                initial_m0_bins=args.initial_m0_bins,
                initial_m1_bins=args.initial_m1_bins,
                precision_dps=args.precision_dps,
                column_scale_mode=args.column_scale_mode))
