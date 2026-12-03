from __future__ import annotations

import hashlib
import json
from pathlib import Path

from tasks.optimize_gaussian import local_learned_smear_full_primitive_dag as diagnostic


def test_full_primitive_dag_closes_and_matches_both_cpu_paths(tmp_path: Path):
    report = tmp_path / "full-primitive-dag"
    summary = diagnostic.build(report)

    assert summary["production_status"] == "NOT_READY/UNCERTIFIED"
    assert summary["physical_score"] is None
    assert summary["accounting"]["observed_full_y_callbacks_by_method"] == [36, 36]
    assert summary["accounting"]["P_y_callbacks_per_rhs"] == 32
    assert summary["accounting"]["outer_G2_y_callbacks_per_rhs"] == 4
    assert summary["planned_valid_failed_abstained"] == {
        "method_arms": {"planned": 2, "valid": 2, "failed": 0, "abstained": 0},
        "production_receipts": {"planned": 1, "valid": 0, "failed": 0, "abstained": 1},
    }

    for row in summary["rows"]:
        assert row["production_full_path_byte_equal"]
        assert row["production_p_path_byte_equal"]
        assert row["full_y_callback_count"] == 36
        assert row["p_y_callback_count"] == 32
        assert row["traced_y_nodes"] == 32
        assert row["compound_r2_y_calls_not_internally_traced"] == 4
        assert row["grouped_vector_closure_exact"]
        assert row["residual_closure_remainder_norm_squared_exact"] == "0/1"
        assert row["negative_controls"]["each_rejected"]
        assert row["primitive_trace_validation"]["valid"]

    manifest = {}
    for line in (report / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        digest, filename = line.split("  ", maxsplit=1)
        manifest[filename] = digest
    assert set(manifest) == set(diagnostic.ARTIFACTS)
    for filename, expected in manifest.items():
        actual = hashlib.sha256((report / filename).read_bytes()).hexdigest()
        assert actual == expected

    saved = json.loads((report / "summary.json").read_text(encoding="utf-8"))
    assert saved["source_sha256"][
        "tests/test_optimize_local_learned_smear_full_primitive_dag.py"
    ] == hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
