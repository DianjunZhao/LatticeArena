from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import numpy as np

from tasks.optimize_gaussian.d11_operator_contract_audit import audit
from tasks.optimize_gaussian.d11_runtime_arithmetic_contract import (
    SCALED_OUTPUT_REPRESENTATION,
    SCALED_RANGE_SCHEMA,
    SCALED_RHS_POLICY,
    d11_runtime_dag_sha256,
    scale_rhs_to_shared_binary_exponent,
    scaled_rhs_roundoff_delta_exact,
    verify_d11_runtime_arithmetic_receipt,
)


def test_d11_audit_retains_shared_numeric_validation():
    result = audit()

    assert result["denominator"] == {
        "planned": 11, "valid": 9, "failed": 0, "abstained": 2,
        "unit": "one source/algebra contract obligation",
    }
    source_path = Path(__file__).resolve().parents[1] / "core/numerics.py"
    expected_hash = hashlib.sha256(source_path.read_bytes()).hexdigest()
    assert result["source_hashes"]["core/numerics.py"] == expected_hash


def test_d11_runtime_receipt_replays_exact_dag_and_rejects_finite_panel():
    h = lambda char: char * 64
    receipt = {
        "schema": "optimize-d11-runtime-arithmetic-receipt-v2",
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
            "reported_total_error_bound_exact": "811/10000",
            "executed_exact_operator_sha256": h("f"),
            "canonical_target_operator_sha256": h("e"),
            "operator_difference_bound_exact": "1/100",
            "canonical_operator_output_norm_upper_exact": "4",
            "operator_relation_receipt_sha256": h("a"),
            "reviewed_bound_receipt_sha256": h("d"),
        },
        "proof_bundle_sha256": h("e"),
        "review_receipt_sha256": hashlib.sha256(b"independent review bytes").hexdigest(),
    }
    receipt["dag"]["sha256"] = d11_runtime_dag_sha256(receipt["dag"])
    receipt["error_claim"]["executed_exact_operator_sha256"] = receipt["dag"]["sha256"]
    result = verify_d11_runtime_arithmetic_receipt(receipt)
    assert result["status"] == "RATIONAL_DAG_REPLAYED_NOT_RUNTIME_PROOF"
    assert result["computed_dag_error_upper_bound_exact"] == "31/1000"
    assert result["operator_model_contribution_exact"] == "101/10000"
    assert result["direction_encoding_contribution_exact"] == "1/25"
    assert result["minimum_required_total_error_bound_exact"] == "811/10000"
    assert result["certified"] is False

    underreported_bridge = json.loads(json.dumps(receipt))
    underreported_bridge["error_claim"]["reported_total_error_bound_exact"] = "71/1000"
    result = verify_d11_runtime_arithmetic_receipt(underreported_bridge)
    assert result["status"] == "ABSTAIN_RUNTIME_CONTRACT"
    assert any("operator-bridge" in reason for reason in result["reasons"])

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

    exact_domain_with_shell_claims = json.loads(json.dumps(receipt))
    exact_domain_with_shell_claims["input_domain"].update({
        "scope": "all_exact_dyadic_unit_rhs",
        "norm_definition": "exact dyadic L2 norm of the frozen real/complex vector equals one",
    })
    result = verify_d11_runtime_arithmetic_receipt(exact_domain_with_shell_claims)
    assert result["status"] == "ABSTAIN_RUNTIME_CONTRACT"
    assert any("exact-unit input_domain must not include norm-shell" in reason
               for reason in result["reasons"])

    receipt["input_domain"]["scope"] = "finite_rhs_panel"
    result = verify_d11_runtime_arithmetic_receipt(receipt)
    assert result["status"] == "ABSTAIN_RUNTIME_CONTRACT"
    assert any("not a finite panel" in reason for reason in result["reasons"])

    full_range = json.loads(json.dumps(receipt))
    full_range["schema"] = "optimize-d11-runtime-arithmetic-receipt-v3"
    full_range["input_domain"].update({
        "scope": "all_finite_encoded_rhs",
        "norm_definition": (
            "all finite binary64 real components, including zeros and subnormals; "
            "exact encoded RHS is the target input"
        ),
    })
    full_range["input_domain"].pop("delta_bound_exact")
    full_range["input_domain"].pop("direction_encoding_receipt_sha256")
    full_range["arithmetic"].update({
        "scaling_policy": "none",
        "reassociation_policy": "fixed instruction order",
    })
    result = verify_d11_runtime_arithmetic_receipt(full_range)
    assert result["status"] == "ABSTAIN_RUNTIME_CONTRACT"
    assert any("overflow-capable output representation" in reason
               for reason in result["reasons"])

    scaled_full_range = json.loads(json.dumps(full_range))
    scaled_full_range["schema"] = SCALED_RANGE_SCHEMA
    scaled_full_range["input_domain"]["rhs_layout_sha256"] = h("d")
    scaled_full_range["output_representation"] = SCALED_OUTPUT_REPRESENTATION
    scaled_full_range["arithmetic"].update({
        "scaling_policy": SCALED_RHS_POLICY,
        "reassociation_policy": "fixed instruction order",
    })
    scaled_full_range["error_claim"]["reported_total_error_bound_exact"] = "2"
    result = verify_d11_runtime_arithmetic_receipt(scaled_full_range)
    assert result["status"] == "RATIONAL_DAG_REPLAYED_NOT_RUNTIME_PROOF"
    assert result["scaled_rhs_norm_upper_exact"] == "111"
    assert result["scaled_rhs_norm_units"] == "mantissa_space_l2"
    assert result["input_scaling_contribution_exact"] == str(Fraction(111, 1 << 1073))
    assert result["error_bound_units"] == "mantissa_space_absolute_l2"
    assert result["physical_absolute_error_bound"]["power_of_two_exponent"] == (
        "same per-input exponent e"
    )
    assert result["certified"] is False
    noncanonical_output_zero = json.loads(json.dumps(scaled_full_range))
    noncanonical_output_zero["output_representation"]["output_zero_sign_policy"] = (
        "preserve instruction-generated sign"
    )
    result = verify_d11_runtime_arithmetic_receipt(noncanonical_output_zero)
    assert result["status"] == "ABSTAIN_RUNTIME_CONTRACT"
    assert any("output representation" in reason for reason in result["reasons"])
    uncharged_scaling = json.loads(json.dumps(scaled_full_range))
    uncharged_scaling["error_claim"]["reported_total_error_bound_exact"] = "1141/1000"
    result = verify_d11_runtime_arithmetic_receipt(uncharged_scaling)
    assert result["status"] == "ABSTAIN_RUNTIME_CONTRACT"
    assert any("input-scaling" in reason for reason in result["reasons"])

    smallest = np.nextafter(np.float64(0), np.float64(1))
    scaled, exponent, _ = scale_rhs_to_shared_binary_exponent(np.array([smallest]))
    assert exponent == -1073 and scaled[0] == 0.5
    largest = np.finfo(np.float64).max
    scaled, exponent, _ = scale_rhs_to_shared_binary_exponent(
        np.array([largest], dtype=np.float64),
    )
    assert exponent == 1024 and scaled[0] < 1.0
    assert scaled_rhs_roundoff_delta_exact([1], "complex128") == str(Fraction(1, 1 << 1074))
