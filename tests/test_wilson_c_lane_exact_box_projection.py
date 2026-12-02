import hashlib
import json
from pathlib import Path

import numpy as np

from tasks.wilson_loop.c_lane_exact_box_projection import (
    creutz_log_extrema_over_box_projection,
)
from tasks.wilson_loop.c_lane_exact_box_projection_diagnostic import build


def test_exact_box_projection_contains_dense_feasible_grid():
    boxes = np.asarray([[0.24, 0.29], [0.18, 0.25],
                        [0.20, 0.27], [0.17, 0.23]])
    g = np.asarray([-4.0, 4.0, 4.0, -4.0])
    interval = [-0.075, -0.045]
    result = creutz_log_extrema_over_box_projection(
        loop_mean_bounds=boxes,
        g_projection=g,
        projected_mean_interval=interval,
    )
    grid = np.stack(np.meshgrid(*[
        np.linspace(lo, hi, 9) for lo, hi in boxes
    ], indexing="ij"), axis=-1).reshape(-1, 4)
    projected = grid @ g
    feasible = grid[(projected >= interval[0]) & (projected <= interval[1])]
    chi = np.log(feasible) @ np.asarray([-1.0, 1.0, 1.0, -1.0])
    assert result["status"] == "CONDITIONAL_EXACT_BOX_PROJECTION_EXTREMA"
    assert chi.min() >= result["interval"][0] - 1e-12
    assert chi.max() <= result["interval"][1] + 1e-12
    assert result["candidate_count"] > 0


def test_exact_box_projection_handles_balanced_free_ray_exactly():
    boxes = np.asarray([[0.20, 0.30]] * 4)
    result = creutz_log_extrema_over_box_projection(
        loop_mean_bounds=boxes,
        g_projection=[-4.0, 4.0, 4.0, -4.0],
        projected_mean_interval=[0.0, 0.0],
    )
    assert result["status"] == "CONDITIONAL_EXACT_BOX_PROJECTION_EXTREMA"
    assert result["candidate_patterns"].get("active_slab_degenerate_ray", 0) > 0
    assert result["interval"][0] <= 0.0 <= result["interval"][1]
    balanced_rows = [row for row in result["extremizer_candidates"]
                     if row["pattern"] == "active_slab_degenerate_ray"]
    assert any(row["objective_interval"][0] <= 0.0 <= row["objective_interval"][1]
               for row in balanced_rows)


def test_exact_box_projection_abstains_for_empty_slab_and_nonpositive_mean():
    boxes = np.asarray([[0.20, 0.30]] * 4)
    g = [-4.0, 4.0, 4.0, -4.0]
    empty = creutz_log_extrema_over_box_projection(
        loop_mean_bounds=boxes, g_projection=g,
        projected_mean_interval=[10.0, 11.0],
    )
    assert empty["status"] == "ABSTAIN_EMPTY_BOX_PROJECTION_INTERSECTION"
    boxes[0, 0] = 0.0
    nonpositive = creutz_log_extrema_over_box_projection(
        loop_mean_bounds=boxes, g_projection=g,
        projected_mean_interval=[-0.1, 0.1],
    )
    assert nonpositive["status"] == "ABSTAIN_NONPOSITIVE_MEAN_LCB"


def test_exact_projection_diagnostic_compares_to_taylor_and_records_hashes(tmp_path):
    output = tmp_path / "c-exact-projection"
    summary = build(output, grid_points_per_axis=7)
    assert summary["physical_score"] is None
    assert summary["dense_grid_crosscheck"]["all_feasible_grid_objectives_enclosed"]
    assert summary["interval_widths"]["exact_box_projection"] <= (
        summary["interval_widths"]["old_intersection"] + 1e-12
    )
    assert summary["negative_controls"]["empty_projection_slab_status"] == (
        "ABSTAIN_EMPTY_BOX_PROJECTION_INTERSECTION"
    )
    assert (output / "exact_projection_vs_taylor.png").is_file()
    artifacts = json.loads((output / "artifact_hashes.json").read_text())
    for name, digest in artifacts.items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == digest
    root = Path(__file__).resolve().parents[1]
    for name, digest in summary["source_hashes"].items():
        assert hashlib.sha256((root / name).read_bytes()).hexdigest() == digest
