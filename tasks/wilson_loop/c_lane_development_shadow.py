"""Retrospective method shadow on the pinned, already-open D0--99 C dataset.

The script reads only the three-file development transaction accepted by
``c_lane_open_development_diagnostic.load_transaction``. Its six-event
percentile bounds are descriptive MBB constructions, not coverage-certified
Markov bounds. It cannot certify a physical measurement or read sealed splits.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import shutil
import sys
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mpmath
import numpy as np

from core.source_integrity import capture_source_snapshot
from . import c_lane_interval_branch_bound as branch_bound_module
from . import c_lane_open_development_diagnostic as primary_module
from . import c_lane_projection_taylor as taylor_module
from .c_lane_exact_box_projection import creutz_log_extrema_over_box_projection
from .c_lane_interval_branch_bound import interval_branch_bound_creutz_extrema
from .c_lane_projection_taylor import creutz_projection_taylor_interval_fixed_midpoint_pilot


TASK_DIR = Path(__file__).resolve().parent
DEFAULT_OUTPUT = TASK_DIR / "c_lane_development_shadow_20261203_v1"
FROZEN_PRIMARY_DIR = TASK_DIR / "c_lane_open_development_diagnostic_20261125_v1"
SOURCE_ROLES = {
    "development_npz": "development.npz",
    "development_provenance": "development_provenance.json",
    "development_commit": "development.commit.json",
}
EXPECTED_INPUT_HASHES = {
    "development_npz": primary_module.EXPECTED_NPZ_SHA256,
    "development_provenance": primary_module.EXPECTED_PROVENANCE_SHA256,
    "development_commit": "0ff2766e4550d0a687d051f44376af5528cb047b05c556912b50ad5c9833951a",
}
CORNER_INDEX = ((1, 1), (1, 2), (2, 1), (2, 2))
METHOD_ORDER = ("frozen_mbb_primary", "six_event_taylor", "active_face_kkt",
                "natural_bnb", "affine_bnb")
EVENT_COUNT = 6
ALPHA_LANE = primary_module.ALPHA_LANE
PER_EVENT_ALPHA = ALPHA_LANE / EVENT_COUNT
TOLERANCE = 0.03
SUBDIVISION_BUDGET = 20_000


def _sha_bytes(payload: bytes) -> str:
    return hashlib.sha256(payload).hexdigest()


def _sha_file(path: Path) -> str:
    return _sha_bytes(path.read_bytes())


def six_event_percentile_bounds(
    per_configuration_corners: object,
    bootstrap_indices: object,
    *,
    alpha_lane: float = ALPHA_LANE,
) -> dict[str, Any]:
    """Construct six simultaneous *empirical* MBB event summaries.

    Corner order is ``(W25,W26,W35,W36)``. Events are the four means, the
    fixed-midpoint signed projection ``g dot W``, and its second moment.
    Event-wise tails are alpha_lane/12 and the U2 upper tail is alpha_lane/6.
    """
    values = np.asarray(per_configuration_corners)
    indices = np.asarray(bootstrap_indices)
    if (values.dtype.kind not in "iuf" or np.iscomplexobj(values)
            or values.ndim != 2 or values.shape[1] != 4 or values.shape[0] < 1
            or not np.isfinite(values).all()):
        raise ValueError("per_configuration_corners must be finite real shape (n,4)")
    if np.any(values < -0.5) or np.any(values > 1.0):
        raise ValueError("corner values must lie within normalized SU(3) trace support")
    if (indices.dtype.kind not in "iu" or indices.ndim != 2
            or indices.shape[0] < 1 or indices.shape[1] != values.shape[0]
            or np.any(indices < 0) or np.any(indices >= values.shape[0])):
        raise ValueError("bootstrap_indices must be integer shape (draws,n) in range")
    if (isinstance(alpha_lane, (bool, np.bool_))
            or not isinstance(alpha_lane, (int, float, np.number))
            or not math.isfinite(float(alpha_lane)) or not 0.0 < float(alpha_lane) < 1.0):
        raise ValueError("alpha_lane must be finite and in (0,1)")

    alpha = float(alpha_lane)
    per_event = alpha / EVENT_COUNT
    lower_q, upper_q = per_event / 2.0, 1.0 - per_event / 2.0
    means = values[indices].mean(axis=1, dtype=np.float64)
    g = taylor_module.SIGNS / np.asarray(taylor_module.FIXED_MIDPOINT_PILOT)
    score = values @ g
    projected_means = means @ g
    second_moment_means = (score[indices] ** 2).mean(axis=1, dtype=np.float64)
    corner_intervals = [
        [float(np.quantile(means[:, i], lower_q, method="linear")),
         float(np.quantile(means[:, i], upper_q, method="linear"))]
        for i in range(4)
    ]
    projection_interval = [
        float(np.quantile(projected_means, lower_q, method="linear")),
        float(np.quantile(projected_means, upper_q, method="linear")),
    ]
    u2_upper = float(np.quantile(second_moment_means, 1.0 - per_event,
                                 method="linear"))
    if not np.isfinite(corner_intervals).all() or not np.isfinite(projection_interval).all():
        raise ArithmeticError("bootstrap event quantile is nonfinite")
    return {
        "event_count": EVENT_COUNT,
        "alpha_lane": alpha,
        "alpha_per_event": per_event,
        "two_sided_event_tail_probability": per_event / 2.0,
        "projection_upper_tail_probability": per_event,
        "quantile_method": "numpy.quantile(method='linear')",
        "lower_quantile": lower_q,
        "upper_quantile": upper_q,
        "u2_upper_quantile": 1.0 - per_event,
        "corner_order": list(taylor_module.CORNER_ORDER),
        "loop_mean_bounds": corner_intervals,
        "projected_mean_interval": projection_interval,
        "projected_second_moment_upper": u2_upper,
        "planned_bootstrap_draws": int(len(indices)),
        "coverage_verified": False,
        "construction": "same-index circular MBB percentile summaries; retrospective only",
    }


def _corners(loops: np.ndarray) -> np.ndarray:
    return np.column_stack([loops[:, r, t] for r, t in CORNER_INDEX]).astype(
        np.float64, copy=False,
    )


def _interval_from_result(result: dict[str, Any], key: str = "interval"):
    value = result.get(key)
    if value is None or len(value) != 2:
        return None
    lower, upper = map(float, value)
    if not math.isfinite(lower) or not math.isfinite(upper) or lower > upper:
        return None
    return [lower, upper]


def _method_record(status: str, interval: list[float] | None, **extra) -> dict[str, Any]:
    width = None if interval is None else interval[1] - interval[0]
    return {
        "status": status,
        "interval": interval,
        "width": width,
        "halfwidth": None if width is None else width / 2.0,
        **extra,
    }


def _verify_frozen_primary_archive(
    data_hashes: dict[str, Any],
    recomputed_rows: list[dict[str, Any]],
    recomputed_point: float | None,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Bind the primary display to the existing archived D0--99 summary."""
    manifest_path = FROZEN_PRIMARY_DIR / "manifest.json"
    summary_path = FROZEN_PRIMARY_DIR / "summary.json"
    manifest_bytes = manifest_path.read_bytes()
    summary_bytes = summary_path.read_bytes()
    manifest = json.loads(manifest_bytes)
    summary = json.loads(summary_bytes)
    summary_sha = _sha_bytes(summary_bytes)
    expected_summary = manifest.get("files", {}).get(
        "c_lane_open_development_diagnostic_20261125_v1/summary.json")
    if expected_summary != summary_sha:
        raise ValueError("archived primary summary differs from its pinned manifest digest")
    frozen_hashes = summary.get("data_hashes", {})
    for name in ("development_npz_sha256", "development_provenance_sha256",
                 "development_commit_sha256", "loops_array_sha256"):
        if frozen_hashes.get(name) != data_hashes.get(name):
            raise ValueError(f"archived primary summary has a different input hash: {name}")
    frozen_rows = summary.get("block_intervals")
    if not isinstance(frozen_rows, list) or len(frozen_rows) != len(recomputed_rows):
        raise ValueError("archived primary summary has an unexpected block interval set")
    by_length = {int(row["block_length"]): row for row in frozen_rows}
    discrepancies = []
    for row in recomputed_rows:
        archived = by_length.get(int(row["block_length"]))
        if archived is None or archived.get("valid_draws") != row.get("valid_draws") \
                or archived.get("planned_draws") != row.get("planned_draws"):
            raise ValueError("recomputed MBB denominator differs from the frozen primary archive")
        discrepancy = max(
            abs(float(archived["lower"]) - float(row["lower"])),
            abs(float(archived["upper"]) - float(row["upper"])),
        )
        discrepancies.append(discrepancy)
        if discrepancy > 2e-12:
            raise ValueError("current MBB recomputation differs from the frozen archive")
    point_discrepancy = (None if recomputed_point is None else
                         abs(float(summary["point_estimate"]) - float(recomputed_point)))
    if point_discrepancy is not None and point_discrepancy > 2e-12:
        raise ValueError("current primary point estimate differs from the frozen archive")
    return summary, {
        "summary_sha256": summary_sha,
        "manifest_sha256": _sha_bytes(manifest_bytes),
        "max_endpoint_recompute_difference": max(discrepancies, default=0.0),
        "point_recompute_difference": point_discrepancy,
        "recompute_tolerance": 2e-12,
        "input_hashes_match": True,
    }


def _comparison_for_block_length(
    corners: np.ndarray,
    loop_hash: str,
    block_length: int,
    primary_row: dict[str, Any],
    recomputed_primary_row: dict[str, Any],
) -> tuple[dict[str, Any], dict[str, Any]]:
    indices = primary_module.circular_block_indices(
        len(corners), block_length, primary_module.N_DRAWS,
        primary_module.SEED_BASE + block_length,
    )
    event_bounds = six_event_percentile_bounds(corners, indices)
    receipt_description = {
        "kind": "local_analysis_commitment_only_not_independent_coverage_receipt",
        "loop_array_sha256": loop_hash,
        "block_length": block_length,
        "seed": primary_module.SEED_BASE + block_length,
        "planned_draws": primary_module.N_DRAWS,
        "event_bounds": event_bounds,
    }
    receipt_hash = _sha_bytes(json.dumps(
        receipt_description, sort_keys=True, separators=(",", ":"),
        allow_nan=False,
    ).encode())
    Taylor = creutz_projection_taylor_interval_fixed_midpoint_pilot(
        loop_mean_bounds=event_bounds["loop_mean_bounds"],
        projected_mean_interval=event_bounds["projected_mean_interval"],
        projected_second_moment_upper=event_bounds["projected_second_moment_upper"],
        mean_path_sha256=loop_hash,
        projection_path_sha256=loop_hash,
        second_moment_path_sha256=loop_hash,
        second_moment_receipt_sha256=receipt_hash,
        alpha_lane=ALPHA_LANE,
        initial_law_tv_bound=0.0,
        precision_dps=100,
    )
    taylor_interval = _interval_from_result(Taylor, "intersection_interval")
    methods: dict[str, Any] = {
        "six_event_taylor": _method_record(Taylor["status"], taylor_interval,
                                            log_box_interval=Taylor.get("log_box_interval"),
                                            projection_taylor_interval=Taylor.get("projection_taylor_interval"),
                                            remainder_interval=Taylor.get("remainder_interval"),
                                            u2_upper=event_bounds["projected_second_moment_upper"],
                                            analysis_commitment_sha256=receipt_hash,
                                            coverage_verified=False),
        "frozen_mbb_primary": _method_record(
            "RETROSPECTIVE_PRIMARY_REPRODUCTION" if primary_row.get("lower") is not None
            else "ABSTAIN_PRIMARY_INTERVAL_MISSING",
            ([float(primary_row["lower"]), float(primary_row["upper"])]
             if primary_row.get("lower") is not None else None),
            valid_draws=primary_row["valid_draws"],
            planned_draws=primary_row["planned_draws"],
            invalid_draws=primary_row["invalid_draws"],
            recomputed_interval=[float(recomputed_primary_row["lower"]),
                                 float(recomputed_primary_row["upper"])],
            max_endpoint_recompute_difference=max(
                abs(float(primary_row["lower"]) - float(recomputed_primary_row["lower"])),
                abs(float(primary_row["upper"]) - float(recomputed_primary_row["upper"])),
            ),
        ),
    }
    records: dict[str, Any] = {
        "block_length": block_length,
        "seed": primary_module.SEED_BASE + block_length,
        "event_bounds": event_bounds,
        "methods": methods,
    }
    if taylor_interval is None:
        for method in ("active_face_kkt", "natural_bnb", "affine_bnb"):
            methods[method] = _method_record("ABSTAIN_TAYLOR_INTERVAL_UNAVAILABLE", None)
        return records, event_bounds

    exact = creutz_log_extrema_over_box_projection(
        loop_mean_bounds=event_bounds["loop_mean_bounds"],
        g_projection=np.asarray(taylor_module.SIGNS / np.asarray(
            taylor_module.FIXED_MIDPOINT_PILOT)),
        projected_mean_interval=event_bounds["projected_mean_interval"],
        precision_dps=100,
    )
    exact_interval = _interval_from_result(exact)
    methods["active_face_kkt"] = _method_record(
        exact["status"], exact_interval,
        candidate_count=exact.get("candidate_count", 0),
        extremizer_candidates=exact.get("extremizer_candidates", []),
        coverage_verified=False,
    )
    g = taylor_module.SIGNS / np.asarray(taylor_module.FIXED_MIDPOINT_PILOT)
    for label, bound_name in (("natural_bnb", "natural"),
                              ("affine_bnb", "affine_intersection")):
        result = interval_branch_bound_creutz_extrema(
            loop_mean_bounds=event_bounds["loop_mean_bounds"],
            g_projection=g,
            projected_mean_interval=event_bounds["projected_mean_interval"],
            tolerance=0.03,
            max_subdivisions=SUBDIVISION_BUDGET,
            precision_dps=100,
            objective_bound=bound_name,
        )
        interval = _interval_from_result(result, "extrema_interval")
        active_candidates = exact.get("extremizer_candidates", [])
        contained = None if interval is None else all(
            interval[0] <= candidate["objective_interval"][0]
            and candidate["objective_interval"][1] <= interval[1]
            for candidate in active_candidates
        )
        methods[label] = _method_record(
            result["status"], interval,
            subdivisions=result.get("subdivisions", 0),
            retained_leaf_count=result.get("retained_leaf_count", 0),
            minimum_extremum_bracket=result.get("minimum_extremum_bracket"),
            maximum_extremum_bracket=result.get("maximum_extremum_bracket"),
            all_active_face_candidates_contained=contained,
            stop_reason=result.get("stop_reason"),
            tolerance=0.03,
            subdivision_budget=SUBDIVISION_BUDGET,
            coverage_verified=False,
        )
    return records, event_bounds


def _interval_plot(path: Path, rows: list[dict[str, Any]]) -> None:
    fig, axes = plt.subplots(2, 1, figsize=(13.5, 9.0), constrained_layout=True,
                             gridspec_kw={"height_ratios": [2.1, 1.0]})
    colors = {
        "frozen_mbb_primary": "#1f77b4",
        "six_event_taylor": "#d99000",
        "active_face_kkt": "#348a62",
        "natural_bnb": "#7d62a3",
        "affine_bnb": "#c14d58",
    }
    labels = {
        "frozen_mbb_primary": "frozen MBB primary",
        "six_event_taylor": "six-event Taylor intersection",
        "active_face_kkt": "active-face extrema",
        "natural_bnb": "natural B&B",
        "affine_bnb": "slab-aware affine B&B",
    }
    y_ticks, y_labels = [], []
    y = 0
    width_rows = []
    for row in rows:
        for method in METHOD_ORDER:
            record = row["methods"][method]
            interval = record["interval"]
            if interval is not None:
                axes[0].plot(interval, [y, y], "o-", color=colors[method],
                             linewidth=2.0, markersize=5,
                             label=labels[method] if row["block_length"] == 2 else None)
                width_rows.append((f"L={row['block_length']}\n{labels[method]}",
                                   record["halfwidth"], method))
            y_ticks.append(y)
            y_labels.append(f"L={row['block_length']}  {labels[method]}")
            y += 1
        y += 0.4
    axes[0].axvline(0.0, color="#444444", linewidth=0.8, alpha=0.7)
    axes[0].set_yticks(y_ticks, y_labels, fontsize=7.5)
    axes[0].set_xlabel("Creutz-log interval")
    axes[0].set_title("Same open D0–99 bytes; retrospective method shadow")
    axes[0].grid(axis="x", alpha=0.22)
    axes[0].legend(ncol=3, fontsize=8, loc="best")

    x = np.arange(len(width_rows))
    bar_colors = [colors[row[2]] for row in width_rows]
    axes[1].bar(x, [row[1] for row in width_rows], color=bar_colors, alpha=0.86)
    axes[1].axhline(primary_module.HALFWIDTH_TARGET, color="#333333", linestyle="--",
                    label="0.02 primary numeric precision target")
    axes[1].set_xticks(x, [row[0] for row in width_rows], rotation=70, ha="right", fontsize=6.7)
    axes[1].set_ylabel("half-width")
    axes[1].set_title("Width is descriptive; the line is not a coverage claim")
    axes[1].grid(axis="y", alpha=0.2)
    axes[1].legend(fontsize=8)
    fig.suptitle("C lane: finite-T Creutz (R,T)=(2,5); physical_score=null")
    fig.savefig(path, dpi=175)
    plt.close(fig)


def _denominator(rows: list[dict[str, Any]]) -> dict[str, Any]:
    output = {}
    for method in METHOD_ORDER:
        records = [row["methods"][method] for row in rows]
        valid = sum(record["interval"] is not None for record in records)
        failed = sum(str(record["status"]).startswith("FAIL") for record in records)
        output[method] = {
            "unit": "block_length_method",
            "planned": len(records),
            "valid": valid,
            "failed": failed,
            "abstained": len(records) - valid - failed,
        }
    return output


def build(input_root: Path, output_dir: Path = DEFAULT_OUTPUT) -> dict[str, Any]:
    if output_dir.exists():
        raise FileExistsError(f"refusing to overwrite existing output directory: {output_dir}")
    input_root = Path(input_root).expanduser().resolve(strict=True)
    if not input_root.is_dir():
        raise ValueError("input_root must be the open development transaction directory")
    snapshot = capture_source_snapshot(
        input_root,
        EXPECTED_INPUT_HASHES,
        {key: value for key, value in SOURCE_ROLES.items()},
        max_total_bytes=1_000_000,
    )
    ids, loops, protocol_hash, trajectories, data_hashes = primary_module.load_transaction(
        source_snapshot=snapshot,
        source_names={role: role for role in SOURCE_ROLES},
    )
    means, point, point_valid, primary_rows, _draws, hull_low, hull_high, hull_halfwidth, _gate = (
        primary_module.analyze(loops)
    )
    archived_primary, archive_identity = _verify_frozen_primary_archive(
        data_hashes, primary_rows, point,
    )
    frozen_primary_rows = archived_primary["block_intervals"]
    corners = _corners(loops)
    comparisons = []
    event_bound_rows = []
    recomputed_by_length = {int(row["block_length"]): row for row in primary_rows}
    for primary_row in frozen_primary_rows:
        row, event_bounds = _comparison_for_block_length(
            corners, data_hashes["loops_array_sha256"],
            int(primary_row["block_length"]), primary_row,
            recomputed_by_length[int(primary_row["block_length"])],
        )
        comparisons.append(row)
        for name, bounds in zip(taylor_module.CORNER_ORDER,
                                event_bounds["loop_mean_bounds"]):
            event_bound_rows.append({
                "block_length": row["block_length"], "event": name,
                "lower": bounds[0], "upper": bounds[1],
                "tail_probability_each": event_bounds["two_sided_event_tail_probability"],
                "coverage_verified": False,
            })
        for event_name, bounds in (
            ("signed_projection", event_bounds["projected_mean_interval"]),
            ("U2_upper", [None, event_bounds["projected_second_moment_upper"]]),
        ):
            event_bound_rows.append({
                "block_length": row["block_length"], "event": event_name,
                "lower": bounds[0], "upper": bounds[1],
                "tail_probability_each": (
                    event_bounds["projection_upper_tail_probability"]
                    if event_name == "U2_upper"
                    else event_bounds["two_sided_event_tail_probability"]
                ),
                "coverage_verified": False,
            })

    point_corners = np.asarray([means[r, t] for r, t in CORNER_INDEX], dtype=float)
    point_projection = float(np.dot(
        taylor_module.SIGNS / np.asarray(taylor_module.FIXED_MIDPOINT_PILOT),
        point_corners,
    ))
    output_dir = Path(output_dir).expanduser().resolve()
    output_dir.mkdir(parents=True, exist_ok=False)
    source_map = {
        "tasks/wilson_loop/c_lane_development_shadow.py": Path(__file__).resolve(),
        "tasks/wilson_loop/c_lane_open_development_diagnostic.py": Path(primary_module.__file__).resolve(),
        "tasks/wilson_loop/c_lane_projection_taylor.py": Path(taylor_module.__file__).resolve(),
        "tasks/wilson_loop/c_lane_exact_box_projection.py": Path(
            TASK_DIR / "c_lane_exact_box_projection.py"),
        "tasks/wilson_loop/c_lane_interval_branch_bound.py": Path(branch_bound_module.__file__).resolve(),
        "tests/test_wilson_c_lane_development_shadow.py":
            TASK_DIR.parents[1] / "tests" / "test_wilson_c_lane_development_shadow.py",
        "core/io.py": TASK_DIR.parents[1] / "core" / "io.py",
        "core/npz_safety.py": TASK_DIR.parents[1] / "core" / "npz_safety.py",
        "core/numerics.py": TASK_DIR.parents[1] / "core" / "numerics.py",
        "core/source_integrity.py": TASK_DIR.parents[1] / "core" / "source_integrity.py",
    }
    for relative, source in source_map.items():
        destination = output_dir / "source_snapshot" / relative
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source, destination)
    shutil.copyfile(FROZEN_PRIMARY_DIR / "summary.json",
                    output_dir / "source_snapshot" / "frozen_primary_summary.json")
    shutil.copyfile(FROZEN_PRIMARY_DIR / "manifest.json",
                    output_dir / "source_snapshot" / "frozen_primary_manifest.json")
    archived_hull = archived_primary["interval_hull"]
    summary = {
        "schema": "wilson-c-lane-development-shadow-v1",
        "status": "RETROSPECTIVE_DEVELOPMENT_ONLY_NOT_CONFIRMATION",
        "certified": False,
        "physical_score": None,
        "observable": "absolute finite-T Creutz chi_stout(R=2,T=5)",
        "planned_configurations": int(len(ids)),
        "configuration_ids": [int(ids[0]), int(ids[-1])],
        "hmc_trajectory_range": [int(min(trajectories)), int(max(trajectories))],
        "source_file_denominator": snapshot.capture_entries and {
            "unit": "exact transaction file", "planned": 3,
            "valid": sum(entry["status"] == "valid"
                         for entry in snapshot.capture_entries.values()),
            "failed": sum(entry["status"] == "failed"
                          for entry in snapshot.capture_entries.values()),
            "abstained": sum(entry["status"] == "abstained"
                             for entry in snapshot.capture_entries.values()),
        },
        "source_hashes": data_hashes,
        "input_protocol_hash": protocol_hash,
        "primary_point_estimate": float(archived_primary["point_estimate"]),
        "primary_recomputed_point_estimate": point,
        "primary_point_valid": point_valid,
        "primary_mbb_hull": [float(archived_hull["lower"]), float(archived_hull["upper"])],
        "primary_mbb_hull_halfwidth": float(archived_hull["halfwidth"]),
        "frozen_primary_archive_identity": archive_identity,
        "current_recompute_hull": [hull_low, hull_high],
        "current_recompute_hull_halfwidth": hull_halfwidth,
        "fixed_midpoint_pilot": list(taylor_module.FIXED_MIDPOINT_PILOT),
        "projection_point_estimate": point_projection,
        "alpha_lane": ALPHA_LANE,
        "six_event_alpha_ledger": {
            "planned_events": EVENT_COUNT,
            "alpha_per_event": PER_EVENT_ALPHA,
            "two_sided_tail_per_side": PER_EVENT_ALPHA / 2.0,
            "U2_upper_tail": PER_EVENT_ALPHA,
            "diagnostic_assumed_initial_law_tv_bound": 0.0,
            "independent_tv_bound_receipt_present": False,
            "interpretation": "arithmetic allocation only; MBB percentile coverage is not verified",
        },
        "runtime_versions": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "matplotlib": matplotlib.__version__,
            "mpmath": mpmath.__version__,
        },
        "block_length_denominators": _denominator(comparisons),
        "block_length_results": comparisons,
        "limits": [
            "D0-99 is already-open development data and cannot serve as independent calibration or confirmation.",
            "Six event quantiles are same-path percentile MBB diagnostics, not Markov/gap/TV confidence events.",
            "The fixed p=(1/4)^4 pilot is predeclared and path-independent, but this does not establish event coverage.",
            "The exact KKT and interval B&B only bound the deterministic box/slab feasible set supplied to them.",
            "This package has Nt=16 only and is not the F-lane ground-state force estimand.",
        ],
    }
    protocol = {
        "schema": "wilson-c-lane-development-shadow-protocol-v1",
        "status": summary["status"],
        "source_files_read": list(SOURCE_ROLES.values()),
        "split": "open D-chain development IDs 0-99 only",
        "geometry": [16, 16, 16, 16], "beta": 6.0,
        "boundary_conditions": "periodic_all_directions", "temporal_extent_Nt": 16,
        "kernel_id": primary_module.KERNEL_ID,
        "estimand": "frozen finite-T Creutz (R,T)=(2,5)",
        "primary_bootstrap": {
            "method": "same-index circular MBB; archived frozen primary procedure",
            "block_lengths": list(primary_module.BLOCK_LENGTHS),
            "draws_per_length": primary_module.N_DRAWS,
            "seed_rule": f"{primary_module.SEED_BASE} + block_length",
            "alpha": ALPHA_LANE,
        },
        "alternative_six_event_method": {
            "events": ["W25 mean", "W26 mean", "W35 mean", "W36 mean",
                       "signed projection mean", "projection second moment U2"],
            "alpha_per_event": PER_EVENT_ALPHA,
            "resampling": "same circular MBB draws as the frozen primary at each L",
            "quantiles": "numpy linear empirical quantiles; not coverage calibrated",
            "Taylor": "fixed support-midpoint pilot; exact-arithmetic log remainder enclosure",
            "active_face": "rational KKT/box-face candidate enumeration with outward log intervals",
            "B&B": {
                "natural": "monotone natural interval bound",
                "affine": "slab-aware signed-log tangent/secant bound intersected with natural bound",
                "endpoint_tolerance": TOLERANCE,
                "subdivision_budget": SUBDIVISION_BUDGET,
            },
        },
        "source_hashes": data_hashes,
        "frozen_primary_archive": archive_identity,
        "runtime_versions": summary["runtime_versions"],
        "coverage_verified": False,
        "sealed_data_access": "none",
    }
    (output_dir / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True, allow_nan=False) + "\n")
    (output_dir / "protocol.json").write_text(
        json.dumps(protocol, indent=2, sort_keys=True, allow_nan=False) + "\n")
    with (output_dir / "six_event_bounds.csv").open("w", newline="") as stream:
        fields = ["block_length", "event", "lower", "upper",
                  "tail_probability_each", "coverage_verified"]
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(event_bound_rows)
    _interval_plot(output_dir / "method_intervals.png", comparisons)
    readme = _render_readme(summary)
    (output_dir / "README.md").write_text(readme)
    manifest_files = [
        output_dir / "README.md", output_dir / "protocol.json", output_dir / "summary.json",
        output_dir / "six_event_bounds.csv", output_dir / "method_intervals.png",
        *sorted(path for path in (output_dir / "source_snapshot").rglob("*")
                if path.is_file()),
    ]
    manifest = {
        "schema": "latticearena-diagnostic-manifest-v1",
        "status": summary["status"],
        "files": {str(path.relative_to(output_dir)): _sha_file(path)
                  for path in manifest_files},
        "input_hashes": data_hashes,
    }
    (output_dir / "manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True, allow_nan=False) + "\n")
    return summary


def _render_readme(summary: dict[str, Any]) -> str:
    lines = [
        "# C-lane retrospective development shadow",
        "",
        "**Status:** `RETROSPECTIVE_DEVELOPMENT_ONLY_NOT_CONFIRMATION`; `physical_score=null`; no release gate changes.",
        "",
        "## Data boundary",
        "",
        "The reader captured and hash-checked exactly `development.npz`, `development_provenance.json`, and `development.commit.json` for the already-open D-chain development transaction. It validates generation, source fingerprints, configuration IDs 0–99, kernel and loop-array hash. The displayed primary intervals are read from the existing archived summary after checking its manifest digest and matching input hashes; a fresh recomputation is compared within 2e-12. It did not read validation, gap, holdout, confirmation, raw gauge, or GPU files. No raw transaction bytes are copied into this report.",
        "",
        "## Compared procedures",
        "",
        "At each frozen block length `L=2,5,10`, the original C-lane percentile MBB interval is reproduced. On the same bootstrap indices, six descriptive percentile events are also formed: four corner means in `(W25,W26,W35,W36)` order, the signed projection with fixed `p=(1/4)^4`, and its second moment `U2`. The equal event allocation is `alpha_C/6=0.0041667`; two-sided events use tails `alpha_C/12`, and `U2` uses upper tail `alpha_C/6`.",
        "",
        "Those empirical percentiles feed the fixed-midpoint Taylor/log-box intersection. The same box and projection slab are sent to the exact active-face/KKT extrema and two independent interval B&B bounds (natural and slab-aware affine). The affine B&B is a deterministic enclosure of that supplied feasible set, not another confidence procedure.",
        "",
        "## Results",
        "",
        f"- Input: {summary['planned_configurations']} configurations, IDs {summary['configuration_ids'][0]}–{summary['configuration_ids'][1]}, loop-array SHA-256 `{summary['source_hashes']['loops_array_sha256']}`.",
        f"- Frozen primary: point `{summary['primary_point_estimate']:.8f}`, hull `{summary['primary_mbb_hull'][0]:.8f}` to `{summary['primary_mbb_hull'][1]:.8f}`, half-width `{summary['primary_mbb_hull_halfwidth']:.8f}`.",
        "- Method endpoints, half-widths, split counts, event bounds, status denominators and KKT-candidate containment are in `summary.json` and `six_event_bounds.csv`.",
        "",
        "![Retrospective C-lane method interval comparison](method_intervals.png)",
        "",
        "The figure's upper panel places the frozen MBB, Taylor intersection, active-face extrema and both B&B outer intervals on one Creutz-log axis for each `L`. Its lower panel compares descriptive half-widths; the dashed 0.02 line is the existing primary numeric precision target and says nothing about coverage.",
        "",
        "## Interpretation and limits",
        "",
        "This is strictly a retrospective software/method shadow. D0–99 was already used for development, so no interval here estimates independent confirmation performance. The six percentile summaries do not establish Markov-chain gap, initial-law TV, finite-dependence, same-path U2 coverage, or MBB coverage. The Taylor helper checks algebraic propagation only. The KKT/B&B results bound only the deterministic box/slab constructed from these empirical event summaries. Thus any narrower interval is a sensitivity result, not a more trustworthy uncertainty statement.",
        "",
        "Text flow: `exact open D0–99 transaction -> immutable three-file snapshot -> same-index L=2/5/10 MBB -> frozen primary interval + six descriptive event quantiles -> Taylor intersection -> exact KKT and natural/affine B&B cross-check -> retrospective report only; independent calibration/coverage and confirmation remain open`.",
        "",
        "The observable remains the absolute finite-`T` Creutz value at `(R,T)=(2,5)`, not the F-lane ground-state static force. Wilson remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed inputs remain closed.",
        "",
        "Rerun with the exact open transaction directory: `python -m tasks.wilson_loop.c_lane_development_shadow --input-root /path/to/s16t16d_development_20261120 --output-dir NEW_DIRECTORY`.",
    ]
    return "\n".join(lines) + "\n"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-root", type=Path, required=True,
                        help="exact directory containing the pinned open D0--99 transaction")
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT,
                        help="new report directory; existing directories are never overwritten")
    args = parser.parse_args()
    summary = build(args.input_root, args.output_dir)
    compact = {
        "output_dir": str(args.output_dir.resolve()),
        "status": summary["status"],
        "source_file_denominator": summary["source_file_denominator"],
        "primary_point_estimate": summary["primary_point_estimate"],
        "primary_mbb_hull": summary["primary_mbb_hull"],
        "block_length_denominators": summary["block_length_denominators"],
        "method_intervals": [
            {"L": row["block_length"], "methods": {
                name: {"status": value["status"], "interval": value["interval"],
                       "halfwidth": value["halfwidth"],
                       "subdivisions": value.get("subdivisions"),
                       "active_face_candidates_contained": value.get(
                           "all_active_face_candidates_contained")}
                for name, value in row["methods"].items()
            }} for row in summary["block_length_results"]
        ],
        "coverage_verified": False,
        "physical_score": None,
    }
    print(json.dumps(compact, indent=2, sort_keys=True, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
