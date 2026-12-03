"""Tests for the pointwise D11 odd-branch primitive error DAG."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import pytest

from tasks.optimize_gaussian.local_learned_smear_primitive_dag import (
    build,
    evaluate_primitive_dag,
    validate_trace,
)


@pytest.fixture(scope="module")
def primitive_summary():
    return evaluate_primitive_dag()


def test_odd_branch_primitive_vectors_close_to_macro_branch_residual(primitive_summary):
    summary = primitive_summary
    assert summary["production_status"] == "NOT_READY/UNCERTIFIED"
    assert summary["physical_score"] is None
    assert len(summary["rows"]) == 2
    for row in summary["rows"]:
        assert row["scope"] == "pointwise_named_rhs"
        assert row["primitive_error_sum_exact_zero"] is True
        assert row["primitive_error_sum_remainder_norm_squared_exact"] == "0/1"
        assert row["production_odd_branch_byte_equal"] is True
        assert row["root_y_action_calls"] == 16
        assert row["full_odd_dag_y_action_calls"] == 20
        assert row["full_p_production_replay_y_action_calls"] == 32
        assert row["primitive_trace_validation"]["valid"] is True
        assert row["primitive_trace_validation"]["node_count"] == len(row["primitive_rows"])
        assert any(Fraction(item["local_residual_norm_squared_exact"]) > 0
                   for item in row["primitive_rows"])
        assert row["negative_controls"]["complex_real_imag_permutation_detected"] is True
        assert row["negative_controls"]["downward_norm_rounding_detected"] is True
        assert row["negative_controls"]["layout_mismatch_status"] == "ABSTAIN_INPUT_LAYOUT"
        assert Fraction(row["negative_controls"]["missing_nonzero_residual_remainder_squared_exact"]) > 0
        assert Fraction(row["negative_controls"]["double_count_remainder_squared_exact"]) > 0
        assert Fraction(row["negative_controls"]["D1_Y_reordering_residual_squared_exact"]) > 0


def test_trace_validator_rejects_reorder_duplicate_missing_scope_and_hash_mismatch(primitive_summary):
    row = primitive_summary["rows"][1]
    records = row["primitive_rows"]
    assert validate_trace(records, scope="pointwise_named_rhs")["valid"] is True
    assert validate_trace(records, scope="uniform_operator_norm")["status"] == "ABSTAIN_SCOPE"
    assert validate_trace(records[1:], scope="pointwise_named_rhs")["status"] == "ABSTAIN_TRACE_ORDER"
    assert validate_trace(records + [records[-1]], scope="pointwise_named_rhs")["status"] == "ABSTAIN_DUPLICATE_NODE"
    reordered = list(records)
    reordered[1], reordered[2] = reordered[2], reordered[1]
    assert validate_trace(reordered, scope="pointwise_named_rhs")["status"] == "ABSTAIN_TRACE_ORDER"
    altered = [dict(item) for item in records]
    altered[1]["operator_sha256"] = "0" * 64
    assert validate_trace(altered, scope="pointwise_named_rhs")["status"] == "ABSTAIN_OPERATOR_HASH"
    altered_parent = [dict(item) for item in records]
    parent_step = next(i for i, item in enumerate(altered_parent) if item["parents"])
    altered_parent[parent_step]["parent_output_sha256"] = ["f" * 64] * len(
        altered_parent[parent_step]["parents"],
    )
    assert validate_trace(altered_parent, scope="pointwise_named_rhs")["status"] == "ABSTAIN_PARENT_HASH_MISMATCH"


def test_report_hashes_and_figure_are_complete(tmp_path):
    out = tmp_path / "primitive-dag"
    summary = build(out)
    assert summary["planned_valid_failed_abstained"]["method_arms"] == {
        "planned": 2, "valid": 2, "failed": 0, "abstained": 0,
    }
    controls = summary["range_stress_controls"]
    assert controls["planned_valid_failed_abstained"] == {
        "planned": 2, "valid": 2, "failed": 0, "abstained": 0,
    }
    assert controls["tiny_rhs"]["underflow_detected"] is True
    assert controls["tiny_rhs"]["output_nonzero_component_count"] == 0
    assert controls["large_finite_rhs"]["overflow_rejected_by_Y_primitive"] is True
    assert controls["large_finite_rhs"]["nonfinite_output_component_count"] > 0
    assert (out / "odd_branch_primitive_dag.png").is_file()
    for line in (out / "SHA256SUMS").read_text().splitlines():
        digest, name = line.split("  ", 1)
        assert hashlib.sha256((out / name).read_bytes()).hexdigest() == digest
    source = json.loads((out / "summary.json").read_text())["source_sha256"]
    for name, digest in source.items():
        assert hashlib.sha256(Path(name).read_bytes()).hexdigest() == digest
