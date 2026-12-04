"""Fail-closed replay of a D11 all-input runtime arithmetic receipt.

This module checks receipt structure and recomputes rational error propagation.
It cannot authenticate the binary, compiler, reviewer or claimed local bounds;
those claims remain conditional until their source bytes and independent review
are verified by the production intake path.
"""
from __future__ import annotations

import hashlib
import json
import re
from fractions import Fraction
from sys import float_info
from typing import Any

from core.source_integrity import SourceByteSnapshot, verify_source_snapshot


SCHEMA = "optimize-d11-runtime-arithmetic-receipt-v1"
_HASH = re.compile(r"^[0-9a-f]{64}$")
_RATIONAL = re.compile(r"^(?:0|[1-9][0-9]*)(?:/[1-9][0-9]*)?$")


def d11_runtime_dag_sha256(dag: object) -> str:
    """Hash the ordered runtime DAG content, excluding only its digest field."""
    if (not isinstance(dag, dict)
            or set(dag) != {"sha256", "nodes", "output_node", "proof_receipt_sha256"}):
        raise ValueError("D11 DAG fields do not match the runtime arithmetic schema")
    content = {
        "nodes": dag["nodes"],
        "output_node": dag["output_node"],
        "proof_receipt_sha256": dag["proof_receipt_sha256"],
    }
    payload = json.dumps(
        content, sort_keys=True, separators=(",", ":"),
        ensure_ascii=False, allow_nan=False,
    ).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()


def _hash(value: object, name: str) -> str:
    if not isinstance(value, str) or _HASH.fullmatch(value) is None or value == "0" * 64:
        raise ValueError(f"{name} must be a non-placeholder lowercase SHA-256")
    return value


def _nonnegative_fraction(value: object, name: str) -> Fraction:
    if not isinstance(value, str) or _RATIONAL.fullmatch(value) is None:
        raise ValueError(f"{name} must be a nonnegative integer or rational string")
    result = Fraction(value)
    if result < 0:
        raise ValueError(f"{name} must be nonnegative")
    return result


def _abstain(reasons: list[str]) -> dict[str, Any]:
    return {
        "schema": "d11-runtime-arithmetic-verification-v1",
        "status": "ABSTAIN_RUNTIME_CONTRACT",
        "reasons": reasons,
        "denominator": {"planned": 1, "valid": 0, "failed": 0, "abstained": 1},
        "certified": False,
        "physical_score": None,
    }


def verify_d11_runtime_arithmetic_receipt(
    receipt: object,
    *,
    expected_implementation: str | None = None,
    expected_dispatch_sha256: str | None = None,
    expected_dag_sha256: str | None = None,
) -> dict[str, Any]:
    """Replay exact DAG error bounds for a declared uniform RHS domain.

    The input scope must cover every finite RHS of the frozen shape and dtype
    whose exact dyadic norm is one, or a source-bound norm shell around that
    domain. A finite RHS panel is intentionally rejected as non-uniform.
    """
    if not isinstance(receipt, dict):
        return _abstain(["receipt must be a mapping"])
    required = {
        "schema", "implementation", "input_domain", "dispatch", "arithmetic",
        "dag", "error_claim", "review_receipt_sha256",
    }
    if set(receipt) != required:
        return _abstain(["runtime receipt fields do not match the frozen schema"])
    reasons: list[str] = []
    if receipt.get("schema") != SCHEMA:
        reasons.append(f"schema must be {SCHEMA!r}")
    implementation = receipt.get("implementation")
    if (not isinstance(implementation, str)
            or implementation not in {"learned_smear", "degree4_chebyshev"}):
        reasons.append("implementation must be learned_smear or degree4_chebyshev")
    if expected_implementation is not None and implementation != expected_implementation:
        reasons.append("implementation does not match the selected D11 arm")

    domain = receipt.get("input_domain")
    if not isinstance(domain, dict) or set(domain) not in (
        {"scope", "dtype", "shape", "zero_components_allowed",
         "subnormal_components_allowed", "norm_definition", "coverage_proof_sha256"},
        {"scope", "dtype", "shape", "zero_components_allowed",
         "subnormal_components_allowed", "norm_definition", "delta_bound_exact",
         "direction_encoding_receipt_sha256", "coverage_proof_sha256"},
    ):
        reasons.append("input_domain fields are incomplete or contain unknown claims")
        domain = {}
    scope = domain.get("scope")
    if (not isinstance(scope, str)
            or scope not in {"all_exact_dyadic_unit_rhs", "all_rhs_in_certified_norm_shell"}):
        reasons.append("input_domain must cover all admissible RHS, not a finite panel")
    if (not isinstance(domain.get("dtype"), str)
            or domain.get("dtype") not in {"float64", "complex128"}):
        reasons.append("input_domain.dtype must be frozen as float64 or complex128")
    shape = domain.get("shape")
    if (not isinstance(shape, list) or not shape
            or any(type(axis) is not int or axis <= 0 for axis in shape)):
        reasons.append("input_domain.shape must be a nonempty list of positive dimensions")
    if domain.get("zero_components_allowed") is not True:
        reasons.append("uniform RHS domain must include zero components")
    if domain.get("subnormal_components_allowed") is not True:
        reasons.append("uniform RHS domain must include subnormal components")
    expected_norm = (
        "exact dyadic L2 norm of the frozen real/complex vector equals one"
        if scope == "all_exact_dyadic_unit_rhs"
        else "encoded RHS has exact dyadic L2 distance at most delta from its intended exact unit RHS"
    )
    if domain.get("norm_definition") != expected_norm:
        reasons.append("input_domain.norm_definition does not match its declared scope")
    try:
        _hash(domain.get("coverage_proof_sha256"), "input_domain.coverage_proof_sha256")
    except ValueError as exc:
        reasons.append(str(exc))

    direction_contribution = Fraction(0)
    if scope == "all_rhs_in_certified_norm_shell":
        try:
            delta = _nonnegative_fraction(
                domain.get("delta_bound_exact"), "input_domain.delta_bound_exact",
            )
            direction_receipt = _hash(
                domain.get("direction_encoding_receipt_sha256"),
                "input_domain.direction_encoding_receipt_sha256",
            )
        except ValueError as exc:
            reasons.append(str(exc))
            delta = Fraction(0)
            direction_receipt = None
        if delta >= 1:
            reasons.append("norm-shell delta must be smaller than one")
    else:
        delta = Fraction(0)
        direction_receipt = None

    dispatch = receipt.get("dispatch")
    dispatch_fields = {
        "id", "binary_sha256", "kernel_sha256", "runtime_config_sha256",
        "compiler", "compiler_version", "compiler_flags_sha256", "architecture",
    }
    if not isinstance(dispatch, dict) or set(dispatch) != dispatch_fields:
        reasons.append("dispatch must bind the binary, kernel, compiler, flags, runtime and architecture")
        dispatch = {}
    for key in ("binary_sha256", "kernel_sha256", "runtime_config_sha256", "compiler_flags_sha256"):
        try:
            _hash(dispatch.get(key), f"dispatch.{key}")
        except ValueError as exc:
            reasons.append(str(exc))
    for key in ("id", "compiler", "compiler_version", "architecture"):
        if not isinstance(dispatch.get(key), str) or not dispatch[key].strip():
            reasons.append(f"dispatch.{key} must be a nonempty string")
    dispatch_digest = None
    if set(dispatch) == dispatch_fields:
        dispatch_digest = hashlib.sha256(json.dumps(
            dispatch, sort_keys=True, separators=(",", ":"), ensure_ascii=False,
        ).encode("utf-8")).hexdigest()
    if expected_dispatch_sha256 is not None and dispatch_digest != expected_dispatch_sha256:
        reasons.append("runtime dispatch does not match the expected frozen dispatch")

    arithmetic = receipt.get("arithmetic")
    arithmetic_fields = {
        "rounding_mode", "fma_policy", "reduction_order", "division_path",
        "ftz", "daz", "underflow_bound_included",
    }
    if not isinstance(arithmetic, dict) or set(arithmetic) != arithmetic_fields:
        reasons.append("arithmetic must declare rounding, FMA, reduction, division and subnormal policy")
        arithmetic = {}
    if arithmetic.get("rounding_mode") != "roundTiesToEven":
        reasons.append("arithmetic.rounding_mode must be roundTiesToEven")
    if (not isinstance(arithmetic.get("fma_policy"), str)
            or arithmetic.get("fma_policy") not in {"disabled", "contracted", "instruction_specific"}):
        reasons.append("arithmetic.fma_policy is missing or unsupported")
    for key in ("reduction_order", "division_path"):
        if not isinstance(arithmetic.get(key), str) or not arithmetic[key].strip():
            reasons.append(f"arithmetic.{key} must be explicit")
    if type(arithmetic.get("ftz")) is not bool or type(arithmetic.get("daz")) is not bool:
        reasons.append("arithmetic.ftz and arithmetic.daz must be explicit booleans")
    if ((arithmetic.get("ftz") is True or arithmetic.get("daz") is True)
            and arithmetic.get("underflow_bound_included") is not True):
        reasons.append("FTZ/DAZ requires an explicit underflow contribution in the local bounds")
    if arithmetic.get("underflow_bound_included") is not True:
        reasons.append("underflow allowance must be included in the node-local error bounds")

    dag = receipt.get("dag")
    dag_fields = {"sha256", "nodes", "output_node", "proof_receipt_sha256"}
    if not isinstance(dag, dict) or set(dag) != dag_fields:
        reasons.append("dag must bind its hash, ordered nodes, output node and arithmetic proof receipt")
        dag = {}
    for key in ("sha256", "proof_receipt_sha256"):
        try:
            _hash(dag.get(key), f"dag.{key}")
        except ValueError as exc:
            reasons.append(str(exc))
    dag_digest = None
    try:
        recomputed_dag_digest = d11_runtime_dag_sha256(dag)
        if dag.get("sha256") != recomputed_dag_digest:
            reasons.append("dag.sha256 does not match the ordered runtime DAG content")
        else:
            dag_digest = recomputed_dag_digest
    except (TypeError, ValueError, OverflowError):
        reasons.append("runtime DAG content cannot be canonically hashed")
    if expected_dag_sha256 is not None and dag_digest != expected_dag_sha256:
        reasons.append("runtime DAG does not match the expected frozen operator graph")

    nodes = dag.get("nodes")
    node_fields = {
        "name", "parents", "edge_operator_norms", "local_roundoff_bound_exact",
        "local_bound_receipt_sha256", "component_abs_upper_bound_exact", "range_receipt_sha256",
    }
    errors: dict[str, Fraction] = {"rhs": Fraction(0)}
    propagated: list[dict[str, str]] = []
    if not isinstance(nodes, list) or not nodes:
        reasons.append("dag.nodes must contain the complete ordered runtime DAG")
        nodes = []
    for index, node in enumerate(nodes):
        label = f"dag.nodes[{index}]"
        if not isinstance(node, dict) or set(node) != node_fields:
            reasons.append(f"{label} fields do not match the arithmetic-node schema")
            continue
        name = node.get("name")
        parents = node.get("parents")
        edge_norms = node.get("edge_operator_norms")
        valid_parents = (
            isinstance(parents, list)
            and all(isinstance(parent, str) and parent for parent in parents)
            and len(parents) == len(set(parents))
        )
        if (not isinstance(name, str) or not name or name in errors
                or not valid_parents or not isinstance(edge_norms, dict)
                or set(parents) != set(edge_norms)):
            reasons.append(f"{label} must have a unique name and matching parents/edge norms")
            continue
        if not parents:
            reasons.append(f"{label} must bind at least one input edge")
        try:
            local = _nonnegative_fraction(
                node.get("local_roundoff_bound_exact"), f"{label}.local_roundoff_bound_exact",
            )
            magnitude = _nonnegative_fraction(
                node.get("component_abs_upper_bound_exact"), f"{label}.component_abs_upper_bound_exact",
            )
            if magnitude > Fraction.from_float(float_info.max):
                raise ValueError(f"{label} range bound permits finite overflow")
            _hash(node.get("local_bound_receipt_sha256"), f"{label}.local_bound_receipt_sha256")
            _hash(node.get("range_receipt_sha256"), f"{label}.range_receipt_sha256")
            total = local
            for parent in parents:
                if parent not in errors:
                    raise ValueError(f"{label} references a missing or forward parent {parent!r}")
                edge = _nonnegative_fraction(edge_norms[parent], f"{label}.edge_operator_norms[{parent}]")
                total += edge * errors[parent]
        except ValueError as exc:
            reasons.append(str(exc))
            continue
        errors[name] = total
        propagated.append({
            "node": name,
            "error_upper_bound_exact": f"{total.numerator}/{total.denominator}",
            "component_abs_upper_bound_exact": f"{magnitude.numerator}/{magnitude.denominator}",
        })

    output_name = dag.get("output_node")
    valid_output_name = (
        isinstance(output_name, str) and output_name in errors and output_name != "rhs"
    )
    if not valid_output_name:
        reasons.append("dag.output_node must name a node in the complete DAG")
    else:
        node_by_name = {
            node["name"]: node for node in nodes
            if isinstance(node, dict) and isinstance(node.get("name"), str)
        }
        ancestors = set()
        pending = [output_name]
        while pending:
            current = pending.pop()
            if current in ancestors or current not in node_by_name:
                continue
            ancestors.add(current)
            parents = node_by_name[current].get("parents")
            if isinstance(parents, list):
                pending.extend(parent for parent in parents if isinstance(parent, str))
        if ancestors != set(node_by_name):
            reasons.append("dag.nodes contains runtime operations not propagated to the output")

    claim = receipt.get("error_claim")
    claim_fields = {
        "reported_total_error_bound_exact", "operator_output_norm_upper_exact",
        "reviewed_bound_receipt_sha256",
    }
    if not isinstance(claim, dict) or set(claim) != claim_fields:
        reasons.append("error_claim must bind a total bound, operator norm and reviewable receipt")
        claim = {}
    try:
        reported = _nonnegative_fraction(
            claim.get("reported_total_error_bound_exact"),
            "error_claim.reported_total_error_bound_exact",
        )
        operator_norm = _nonnegative_fraction(
            claim.get("operator_output_norm_upper_exact"),
            "error_claim.operator_output_norm_upper_exact",
        )
        _hash(claim.get("reviewed_bound_receipt_sha256"), "error_claim.reviewed_bound_receipt_sha256")
    except ValueError as exc:
        reasons.append(str(exc))
        reported = operator_norm = Fraction(0)
    try:
        _hash(receipt.get("review_receipt_sha256"), "review_receipt_sha256")
    except ValueError as exc:
        reasons.append(str(exc))
    if scope == "all_rhs_in_certified_norm_shell":
        direction_contribution = operator_norm * delta
    computed_dag_error = errors[output_name] if valid_output_name else Fraction(0)
    computed = computed_dag_error + direction_contribution
    if reported < computed:
        reasons.append("reported total bound is smaller than exact DAG plus direction-shell propagation")
    if reasons:
        return _abstain(reasons)

    return {
        "schema": "d11-runtime-arithmetic-verification-v1",
        "status": "RATIONAL_DAG_REPLAYED_NOT_RUNTIME_PROOF",
        "implementation": implementation,
        "input_domain_scope": scope,
        "direction_encoding_receipt_sha256": direction_receipt,
        "dispatch_sha256": dispatch_digest,
        "dag_sha256": dag_digest,
        "computed_dag_error_upper_bound_exact": f"{computed_dag_error.numerator}/{computed_dag_error.denominator}",
        "direction_encoding_contribution_exact": f"{direction_contribution.numerator}/{direction_contribution.denominator}",
        "minimum_required_total_error_bound_exact": f"{computed.numerator}/{computed.denominator}",
        "reported_total_error_upper_bound_exact": f"{reported.numerator}/{reported.denominator}",
        "node_error_propagation": propagated,
        "denominator": {"planned": 1, "valid": 1, "failed": 0, "abstained": 0},
        "certified": False,
        "physical_score": None,
        "limitations": [
            "receipt hashes and reviewer claims are not authenticated by this pure verifier",
            "the declared dispatch and complete runtime DAG require independent source review",
            "local roundoff and range receipts must prove their bounds over the whole declared RHS domain",
        ],
    }


def verify_d11_runtime_arithmetic_snapshot(
    snapshot: SourceByteSnapshot,
    *,
    source_name: str,
    expected_receipt_sha256: str,
    review_source_name: str,
    expected_review_receipt_sha256: str,
    expected_implementation: str | None = None,
    expected_dispatch_sha256: str | None = None,
    expected_dag_sha256: str | None = None,
) -> dict[str, Any]:
    """Read and replay the runtime contract from a hash-checked snapshot byte."""
    try:
        expected_hash = _hash(expected_receipt_sha256, "expected_receipt_sha256")
        expected_review_hash = _hash(
            expected_review_receipt_sha256, "expected_review_receipt_sha256",
        )
    except ValueError as exc:
        return _abstain([str(exc)])
    if not isinstance(snapshot, SourceByteSnapshot):
        return _abstain(["runtime arithmetic receipt requires an immutable source snapshot"])
    if (not isinstance(source_name, str) or not source_name.strip()
            or not isinstance(review_source_name, str) or not review_source_name.strip()
            or source_name == review_source_name):
        return _abstain(["runtime receipt and review receipt need distinct captured source names"])
    try:
        source_result = verify_source_snapshot(snapshot, {
            source_name: expected_hash,
            review_source_name: expected_review_hash,
        })
        if source_result.get("status") != "verified":
            return {
                **_abstain(["runtime arithmetic or review receipt bytes are missing or hash-mismatched"]),
                "source_verification": source_result,
            }
        payload = snapshot.read_bytes(source_name)
        review_payload = snapshot.read_bytes(review_source_name)

        def reject_duplicates(pairs):
            result = {}
            for key, value in pairs:
                if key in result:
                    raise ValueError(f"duplicate JSON key: {key}")
                result[key] = value
            return result

        receipt = json.loads(
            payload.decode("utf-8"),
            object_pairs_hook=reject_duplicates,
            parse_float=lambda value: (_ for _ in ()).throw(
                ValueError(f"non-rational JSON number is not allowed: {value}")),
            parse_constant=lambda value: (_ for _ in ()).throw(
                ValueError(f"non-finite JSON token: {value}")),
        )
        if not isinstance(receipt, dict):
            raise ValueError("receipt root must be a JSON object")
    except (UnicodeDecodeError, json.JSONDecodeError, OSError, TypeError, ValueError) as exc:
        return {
            **_abstain([f"runtime arithmetic source snapshot could not be parsed: {exc}"]),
            "source_verification": locals().get("source_result"),
        }
    result = verify_d11_runtime_arithmetic_receipt(
        receipt,
        expected_implementation=expected_implementation,
        expected_dispatch_sha256=expected_dispatch_sha256,
        expected_dag_sha256=expected_dag_sha256,
    )
    if receipt.get("review_receipt_sha256") != expected_review_hash:
        result = _abstain([
            "runtime arithmetic receipt does not bind the captured independent-review bytes",
        ])
        result["source_verification"] = source_result
        return result
    result["source_verification"] = source_result
    result["source_sha256"] = expected_hash
    result["source_name"] = source_name
    result["review_source_sha256"] = expected_review_hash
    result["review_source_name"] = review_source_name
    return result
