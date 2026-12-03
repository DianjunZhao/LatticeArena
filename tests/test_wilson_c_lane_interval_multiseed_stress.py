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
    assert len(first) == 41
    categories = {case["category"] for case in first}
    assert categories == {
        "seeded_logscale_random", "exact_boundary", "degenerate_active_slab",
        "active_face_boundary", "infeasible_negative_control", "budget_negative_control",
    }
    assert {case["seed"] for case in first if case["category"] == "seeded_logscale_random"} == {
        20261201, 20261202, 20261203,
    }
    assert sum(case["category"] == "seeded_logscale_random" for case in first) == 36
    for case in first:
        if case["category"] == "seeded_logscale_random":
            assert all(lower > 0 for lower, _ in case["boxes"])
            assert case["witness"] is not None


def test_stress_report_checks_containment_and_preserves_budget_abstentions(tmp_path):
    output = tmp_path / "crossseed"
    summary = build(output, random_count=12, max_subdivisions=60)
    assert summary["scenario_denominator"]["planned"] == 41
    assert summary["scenario_denominator"]["failed"] == 0
    assert summary["scenario_denominator"]["valid"] >= 39
    assert summary["scenario_denominator"]["abstained"] >= 1
    rows = summary["rows"]
    assert any(row["name"] == "zero_subdivision_budget"
               and "BUDGET" in row["bnb_status"]
               and row["bnb_interval"] is not None for row in rows)
    assert any(row["name"] == "empty_projection_slab"
               and row["outcome"] == "ABSTAIN_NO_GLOBAL_INTERVAL" for row in rows)
    for row in rows:
        if row["active_face_interval"] is not None and row["bnb_interval"] is not None:
            assert row["containment"] is True
    assert (output / "active_face_vs_affine_bnb_stress.png").stat().st_size > 10_000
    for name, digest in json.loads((output / "artifact_hashes.json").read_text()).items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == digest
    root = Path(__file__).resolve().parents[1]
    for name, digest in summary["source_hashes"].items():
        assert hashlib.sha256((root / name).read_bytes()).hexdigest() == digest
