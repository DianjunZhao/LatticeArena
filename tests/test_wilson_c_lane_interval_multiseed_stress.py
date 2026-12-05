from __future__ import annotations

import hashlib
import json
from pathlib import Path

from tasks.wilson_loop.c_lane_interval_multiseed_stress_diagnostic import (
    build,
)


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
    for name, digest in json.loads((output / "artifact_hashes.json").read_text()).items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == digest
    root = Path(__file__).resolve().parents[1]
    for name, digest in summary["source_hashes"].items():
        assert hashlib.sha256((root / name).read_bytes()).hexdigest() == digest
