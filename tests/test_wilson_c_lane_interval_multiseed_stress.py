from __future__ import annotations

import hashlib
import json
from pathlib import Path

from tasks.wilson_loop.c_lane_interval_multiseed_stress_diagnostic import (
    _scenario_specs,
    build,
)


def test_stress_generator_is_fixed_seed_scale_varied_and_keeps_edge_controls():
    first = _scenario_specs(12)
    second = _scenario_specs(12)
    assert first == second
    assert len(first) == 68
    categories = {case["category"] for case in first}
    assert categories == {
        "seeded_logscale_random", "exact_boundary", "degenerate_active_slab",
        "exact_tangent_boundary", "active_face_boundary", "near_zero_positive_lcb",
        "infeasible_negative_control", "budget_negative_control",
        "synthetic_sign_preserving_direction_perturbation",
        "subnormal_positive_lcb",
    }
    assert {case["seed"] for case in first if case["category"] == "seeded_logscale_random"} == {
        20261201, 20261202, 20261203,
    }
    assert sum(case["category"] == "seeded_logscale_random" for case in first) == 36
    direction_cases = [
        case for case in first
        if case["category"] == "synthetic_sign_preserving_direction_perturbation"
    ]
    assert len(direction_cases) == 24
    for case in direction_cases:
        direction = case["g_projection"]
        assert direction[0] < 0 < direction[1]
        assert direction[2] > 0 > direction[3]
        assert all(3.0 <= abs(value) <= 5.0 for value in direction)
        assert case["witness"] is not None
    for case in first:
        if case["category"] == "seeded_logscale_random":
            assert all(lower > 0 for lower, _ in case["boxes"])
            assert case["witness"] is not None
        if case["category"] == "subnormal_positive_lcb":
            assert min(lower for lower, _ in case["boxes"]) == 5e-324
            assert case["slab"] == [0.0, 0.0]


def test_stress_report_checks_containment_and_preserves_budget_abstentions(tmp_path):
    output = tmp_path / "crossseed"
    summary = build(output, random_count=12, max_subdivisions=60)
    assert summary["scenario_denominator"]["planned"] == 68
    assert summary["scenario_denominator"]["failed"] == 0
    assert summary["scenario_denominator"]["valid"] >= 65
    assert summary["scenario_denominator"]["abstained"] >= 1
    assert summary["direction_perturbation_count"] == 24
    rows = summary["rows"]
    assert any(row["name"] == "zero_subdivision_budget"
               and "BUDGET" in row["bnb_status"]
               and row["bnb_interval"] is not None for row in rows)
    assert any(row["name"] == "empty_projection_slab"
               and row["outcome"] == "ABSTAIN_NO_GLOBAL_INTERVAL" for row in rows)
    subnormal = next(row for row in rows if row["name"] == "subnormal_positive_lcb")
    assert subnormal["bnb_status"] == "CONDITIONAL_INTERVAL_BNB_EXTREMA"
    assert subnormal["containment"] is True
    assert subnormal["witness_feasible_exact_dyadic"] is True
    assert subnormal["witness_in_bnb_interval_high_precision"] is True
    assert subnormal["independent_candidate_values_checked"] == (
        subnormal["active_face_candidate_count"]
    )
    for row in rows:
        if row["active_face_interval"] is not None and row["bnb_interval"] is not None:
            assert row["containment"] is True
        if row["category"] == "synthetic_sign_preserving_direction_perturbation":
            direction = row["g_projection"]
            assert direction[0] < 0 < direction[1]
            assert direction[2] > 0 > direction[3]
            assert all(3.0 <= abs(value) <= 5.0 for value in direction)
        if row["witness"] is not None:
            assert row["witness_feasible_exact_dyadic"] is True
            assert row["witness_in_bnb_interval_high_precision"] is True
    audit = summary["independent_decimal_audit"]
    assert audit["candidate_values_checked"] == sum(
        row["active_face_candidate_count"] for row in rows
    )
    assert audit["candidate_interval_escapes"] == 0
    assert audit["witnesses_exact_dyadic_feasible"] == audit["witnesses_planned"]
    assert audit["witnesses_in_bnb_global_interval"] == audit["witnesses_planned"]
    assert (output / "active_face_vs_affine_bnb_stress.png").stat().st_size > 10_000
    for name, digest in json.loads((output / "artifact_hashes.json").read_text()).items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == digest
    root = Path(__file__).resolve().parents[1]
    for name, digest in summary["source_hashes"].items():
        assert hashlib.sha256((root / name).read_bytes()).hexdigest() == digest
