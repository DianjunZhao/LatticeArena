from __future__ import annotations

import hashlib
import json
from pathlib import Path

from core.source_integrity import capture_source_snapshot
from tasks.optimize_gaussian.d11_operator_contract_audit import audit, build
from tasks.optimize_gaussian.d11_runtime_arithmetic_contract import (
    d11_runtime_dag_sha256,
    verify_d11_runtime_arithmetic_receipt,
    verify_d11_runtime_arithmetic_snapshot,
)


def test_d11_audit_binds_and_retains_shared_numeric_validation(tmp_path):
    result = audit()
    output = tmp_path / "d11-audit"
    build(output)

    assert result["denominator"] == {
        "planned": 11, "valid": 9, "failed": 0, "abstained": 2,
        "unit": "one source/algebra contract obligation",
    }
    source_path = Path(__file__).resolve().parents[1] / "core/numerics.py"
    expected_hash = hashlib.sha256(source_path.read_bytes()).hexdigest()
    assert result["source_hashes"]["core/numerics.py"] == expected_hash

    protocol = json.loads((output / "protocol.json").read_text())
    assert protocol["source_hashes"]["core/numerics.py"] == expected_hash
    assert hashlib.sha256(
        (output / "snapshot_core_numerics.py").read_bytes()
    ).hexdigest() == expected_hash

    artifacts = json.loads((output / "artifact_hashes.json").read_text())
    assert "snapshot_core_numerics.py" in artifacts
    for name, digest in artifacts.items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == digest


def test_d11_refreshed_report_matches_current_sources_and_artifacts():
    repo_root = Path(__file__).resolve().parents[1]
    report = repo_root / "tasks/optimize_gaussian/d11_operator_contract_audit_20261202_v1"
    current = audit()
    protocol = json.loads((report / "protocol.json").read_text())
    artifacts = json.loads((report / "artifact_hashes.json").read_text())

    assert protocol["schema"] == "optimize-d11-operator-audit-v1"
    assert protocol["denominator"] == {
        "planned": 11, "valid": 9, "failed": 0, "abstained": 2,
        "unit": "one source/algebra contract obligation",
    }
    assert protocol["source_hashes"] == current["source_hashes"]
    assert {row["status"] for row in protocol["checks"]} == {"valid", "abstained"}
    assert any(row["check"] == "opt_in_approximate_unitarity_spectral_guard"
               and row["status"] == "valid" for row in protocol["checks"])
    assert any(row["check"] == "cpu_residual_gate_widens_links_before_gram"
               and row["status"] == "valid" for row in protocol["checks"])
    for name, digest in artifacts.items():
        assert hashlib.sha256((report / name).read_bytes()).hexdigest() == digest


def test_d11_runtime_receipt_replays_exact_dag_and_rejects_finite_panel(tmp_path):
    h = lambda char: char * 64
    receipt = {
        "schema": "optimize-d11-runtime-arithmetic-receipt-v1",
        "implementation": "degree4_chebyshev",
        "input_domain": {
            "scope": "all_rhs_in_certified_norm_shell",
            "dtype": "complex128",
            "shape": [12, 8, 8, 8],
            "zero_components_allowed": True,
            "subnormal_components_allowed": True,
            "norm_definition": "encoded RHS has exact dyadic L2 distance at most delta from its intended exact unit RHS",
            "delta_bound_exact": "1/100",
            "direction_encoding_receipt_sha256": h("1"),
            "coverage_proof_sha256": h("2"),
        },
        "dispatch": {
            "id": "cpu-reference-v1",
            "binary_sha256": h("3"),
            "kernel_sha256": h("4"),
            "runtime_config_sha256": h("5"),
            "compiler": "reference",
            "compiler_version": "1",
            "compiler_flags_sha256": h("6"),
            "architecture": "cpu",
        },
        "arithmetic": {
            "rounding_mode": "roundTiesToEven",
            "fma_policy": "disabled",
            "reduction_order": "fixed left-to-right",
            "division_path": "binary64 divide",
            "ftz": False,
            "daz": False,
            "underflow_bound_included": True,
        },
        "dag": {
            "sha256": h("7"),
            "output_node": "combine",
            "proof_receipt_sha256": h("8"),
            "nodes": [
                {
                    "name": "apply",
                    "parents": ["rhs"],
                    "edge_operator_norms": {"rhs": "2"},
                    "local_roundoff_bound_exact": "1/100",
                    "local_bound_receipt_sha256": h("9"),
                    "component_abs_upper_bound_exact": "4",
                    "range_receipt_sha256": h("a"),
                },
                {
                    "name": "combine",
                    "parents": ["apply"],
                    "edge_operator_norms": {"apply": "3"},
                    "local_roundoff_bound_exact": "1/1000",
                    "local_bound_receipt_sha256": h("b"),
                    "component_abs_upper_bound_exact": "8",
                    "range_receipt_sha256": h("c"),
                },
            ],
        },
        "error_claim": {
            "reported_total_error_bound_exact": "71/1000",
            "operator_output_norm_upper_exact": "4",
            "reviewed_bound_receipt_sha256": h("d"),
        },
        "review_receipt_sha256": hashlib.sha256(b"independent review bytes").hexdigest(),
    }
    receipt["dag"]["sha256"] = d11_runtime_dag_sha256(receipt["dag"])

    payload = json.dumps(receipt, sort_keys=True, separators=(",", ":")).encode()
    (tmp_path / "runtime.json").write_bytes(payload)
    (tmp_path / "review.json").write_bytes(b"independent review bytes")
    expected_hash = hashlib.sha256(payload).hexdigest()
    snapshot = capture_source_snapshot(
        tmp_path,
        {
            "runtime_receipt": expected_hash,
            "review_receipt": receipt["review_receipt_sha256"],
        },
        {"runtime_receipt": "runtime.json", "review_receipt": "review.json"},
    )
    result = verify_d11_runtime_arithmetic_snapshot(
        snapshot,
        source_name="runtime_receipt",
        expected_receipt_sha256=expected_hash,
        review_source_name="review_receipt",
        expected_review_receipt_sha256=receipt["review_receipt_sha256"],
        expected_implementation="degree4_chebyshev",
        expected_dag_sha256=receipt["dag"]["sha256"],
    )
    assert result["status"] == "RATIONAL_DAG_REPLAYED_NOT_RUNTIME_PROOF"
    assert result["computed_dag_error_upper_bound_exact"] == "31/1000"
    assert result["direction_encoding_contribution_exact"] == "1/25"
    assert result["minimum_required_total_error_bound_exact"] == "71/1000"
    assert result["source_verification"]["denominator"]["valid"] == 2
    assert result["certified"] is False

    malformed_output = json.loads(json.dumps(receipt))
    malformed_output["dag"]["output_node"] = []
    malformed_output["dag"]["sha256"] = d11_runtime_dag_sha256(
        malformed_output["dag"]
    )
    result = verify_d11_runtime_arithmetic_receipt(malformed_output)
    assert result["status"] == "ABSTAIN_RUNTIME_CONTRACT"
    assert any("output_node" in reason for reason in result["reasons"])

    tampered_dag = json.loads(json.dumps(receipt))
    tampered_dag["dag"]["nodes"][0]["local_roundoff_bound_exact"] = "1/5"
    result = verify_d11_runtime_arithmetic_receipt(tampered_dag)
    assert result["status"] == "ABSTAIN_RUNTIME_CONTRACT"
    assert any("dag.sha256" in reason for reason in result["reasons"])

    receipt["input_domain"]["scope"] = "finite_rhs_panel"
    result = verify_d11_runtime_arithmetic_receipt(receipt)
    assert result["status"] == "ABSTAIN_RUNTIME_CONTRACT"
    assert any("not a finite panel" in reason for reason in result["reasons"])
