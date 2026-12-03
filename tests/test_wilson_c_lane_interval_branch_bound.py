import gzip
import hashlib
import json
from fractions import Fraction
from pathlib import Path

import mpmath
import pytest
from mpmath.ctx_iv import MPIntervalContext

from tasks.wilson_loop.c_lane_exact_box_projection import (
    creutz_log_extrema_over_box_projection,
)
from tasks.wilson_loop.c_lane_interval_branch_bound import (
    _mp_interval_fractions,
    interval_branch_bound_creutz_extrema,
)
from tasks.wilson_loop.c_lane_interval_branch_bound_diagnostic import build


def _contains(outer, value, tolerance=1e-12):
    return outer[0] - tolerance <= value <= outer[1] + tolerance


def test_locked_mpmath_interval_endpoints_convert_exactly_beyond_float_range():
    assert mpmath.__version__ == "1.4.1"
    ctx = MPIntervalContext()
    ctx.dps = 80
    reciprocal = ctx.mpf(1) / ctx.mpf("1e-323")
    lower, upper = _mp_interval_fractions(ctx, reciprocal)
    assert lower <= Fraction(10**323, 1) <= upper
    assert lower.numerator.bit_length() > 1024
    with pytest.raises(ArithmeticError, match="non-finite mpmath endpoint"):
        _mp_interval_fractions(ctx, ctx.mpf("inf"))


def test_independent_interval_bnb_brackets_active_face_kkt_extrema():
    boxes = [[0.24, 0.29], [0.18, 0.25], [0.20, 0.27], [0.17, 0.23]]
    g = [-4.0, 4.0, 4.0, -4.0]
    slab = [-0.075, -0.045]
    active_face = creutz_log_extrema_over_box_projection(
        loop_mean_bounds=boxes, g_projection=g,
        projected_mean_interval=slab,
    )
    interval = interval_branch_bound_creutz_extrema(
        loop_mean_bounds=boxes, g_projection=g,
        projected_mean_interval=slab, tolerance=Fraction(3, 100),
        max_subdivisions=5000, precision_dps=60,
    )
    assert interval["status"] == "CONDITIONAL_INTERVAL_BNB_EXTREMA"
    assert interval["stop_reason"] == "tolerance"
    assert interval["minimum_extremum_bracket"][1] - interval[
        "minimum_extremum_bracket"][0
    ] <= 0.03 + 1e-12
    assert interval["maximum_extremum_bracket"][1] - interval[
        "maximum_extremum_bracket"][0
    ] <= 0.03 + 1e-12
    assert _contains(interval["minimum_extremum_bracket"], active_face["interval"][0])
    assert _contains(interval["maximum_extremum_bracket"], active_face["interval"][1])
    assert interval["retained_leaf_count"] == len(interval["leaf_cells"])
    assert interval["subdivisions"] == len(interval["split_events"])
    for cell in interval["leaf_cells"]:
        bounds = [tuple(map(Fraction, pair)) for pair in cell["mean_bounds"]]
        witness = tuple(map(Fraction, cell["feasible_witness"]))
        projection = sum(Fraction(g_i) * mu_i for g_i, mu_i in zip(g, witness))
        assert all(lo <= value <= hi for (lo, hi), value in zip(bounds, witness))
        assert Fraction(-0.075) <= projection <= Fraction(-0.045)


def test_bnb_keeps_all_unresolved_cells_when_budget_stops():
    boxes = [[0.24, 0.29], [0.18, 0.25], [0.20, 0.27], [0.17, 0.23]]
    g = [-4.0, 4.0, 4.0, -4.0]
    slab = [-0.075, -0.045]
    active_face = creutz_log_extrema_over_box_projection(
        loop_mean_bounds=boxes, g_projection=g,
        projected_mean_interval=slab,
    )
    result = interval_branch_bound_creutz_extrema(
        loop_mean_bounds=boxes, g_projection=g,
        projected_mean_interval=slab, tolerance=Fraction(1, 10_000),
        max_subdivisions=0, precision_dps=60,
    )
    assert result["status"] == "ABSTAIN_SUBDIVISION_BUDGET"
    assert result["subdivisions"] == 0
    assert result["retained_leaf_count"] == 1
    assert len(result["leaf_cells"]) == 1
    assert _contains(result["minimum_extremum_bracket"], active_face["interval"][0])
    assert _contains(result["maximum_extremum_bracket"], active_face["interval"][1])


def test_singleton_projection_corner_and_empty_slab_controls():
    boxes = [[0.25, 0.375]] * 4
    g = [-4.0, 4.0, 4.0, -4.0]
    active_face = creutz_log_extrema_over_box_projection(
        loop_mean_bounds=boxes, g_projection=g,
        projected_mean_interval=[1.0, 1.0],
    )
    corner = interval_branch_bound_creutz_extrema(
        loop_mean_bounds=boxes, g_projection=g,
        projected_mean_interval=[1.0, 1.0], tolerance=Fraction(1, 10**8),
        max_subdivisions=10, precision_dps=60,
    )
    assert corner["status"] == "CONDITIONAL_INTERVAL_BNB_EXTREMA"
    assert corner["subdivisions"] == 0
    assert len(corner["leaf_cells"]) == 1
    assert _contains(corner["minimum_extremum_bracket"], active_face["interval"][0])
    assert _contains(corner["maximum_extremum_bracket"], active_face["interval"][1])

    empty = interval_branch_bound_creutz_extrema(
        loop_mean_bounds=[[0.2, 0.3]] * 4, g_projection=g,
        projected_mean_interval=[10.0, 11.0], max_subdivisions=10,
    )
    assert empty["status"] == "ABSTAIN_EMPTY_BOX_PROJECTION_INTERSECTION"
    assert empty["leaf_cells"] == []


def test_diagnostic_records_bnb_comparison_and_complete_cell_ledger(tmp_path):
    output = tmp_path / "c-lane-bnb"
    summary = build(output)
    assert summary["physical_score"] is None
    assert summary["scenario_denominators"] == {
        "planned": 12, "valid": 8, "failed": 0, "abstained": 4,
    }
    cases = {row["name"]: row for row in summary["scenarios"]}
    assert summary["randomized_crosscheck"]["random_box_cases"] == 6
    assert summary["randomized_crosscheck"]["active_face_candidates_checked"] > 100
    assert summary["randomized_crosscheck"]["all_candidate_objective_intervals_contained"]
    assert cases["pilot_active_slab"]["active_face_endpoints_contained"]
    assert cases["single_free_coordinate"]["all_active_face_candidate_values_contained"]
    assert cases["seeded_random_box_01"]["all_active_face_candidate_values_contained"]
    assert cases["seeded_random_box_03"]["interval_bnb_status"] == (
        "ABSTAIN_SUBDIVISION_BUDGET"
    )
    assert cases["balanced_degenerate_slab_budget"]["interval_bnb_status"] == (
        "ABSTAIN_SUBDIVISION_BUDGET"
    )
    assert cases["balanced_degenerate_slab_budget"]["retained_leaf_count"] == 257
    assert cases["singleton_projection_corner"]["subdivisions"] == 0
    ledger_path = output / summary["ledger"]["path"]
    assert hashlib.sha256(ledger_path.read_bytes()).hexdigest() == summary[
        "ledger"]["sha256"]
    rows = [json.loads(line) for line in gzip.open(ledger_path, "rt", encoding="utf-8")]
    for name, case in cases.items():
        leaf_count = sum(row["scenario"] == name and row["record_type"] == "leaf_cell"
                         for row in rows)
        assert leaf_count == case["retained_leaf_count"]
    artifacts = json.loads((output / "artifact_hashes.json").read_text())
    for name, digest in artifacts.items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == digest
    root = Path(__file__).resolve().parents[1]
    for name, digest in summary["source_hashes"].items():
        assert hashlib.sha256((root / name).read_bytes()).hexdigest() == digest
