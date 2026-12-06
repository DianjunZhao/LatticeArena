"""Fail-closed replay of a D11 all-input runtime arithmetic receipt.

This module checks receipt structure and recomputes rational error propagation.
It cannot authenticate the binary, compiler, reviewer or claimed local bounds;
those claims remain conditional until their source bytes and independent review
are verified by the production intake path.
"""
from __future__ import annotations

import base64
import binascii
import hashlib
import json
from math import frexp, isqrt, prod
import re
from collections.abc import Mapping
from fractions import Fraction
from sys import float_info
from typing import Any

import numpy as np

from core.source_integrity import SourceByteSnapshot, verify_source_snapshot


SCHEMA = "optimize-d11-runtime-arithmetic-receipt-v2"
FULL_RANGE_SCHEMA = "optimize-d11-runtime-arithmetic-receipt-v3"
SCALED_RANGE_SCHEMA = "optimize-d11-runtime-arithmetic-receipt-v7"
FULL_RANGE_SCOPE = "all_finite_encoded_rhs"
FULL_RANGE_NORM = (
    "all finite binary64 real components, including zeros and subnormals; "
    "exact encoded RHS is the target input"
)
SCALED_OUTPUT_REPRESENTATION = {
    "schema": "optimize-d11-scaled-output-representation-v3",
    "mantissa_dtype": "complex128",
    "exponent_dtype": "int16",
    "value_semantics": "each output component represents 2**e times its stored mantissa component",
    "exponent_source": "frexp exponent of max absolute real/imaginary RHS component; all-zero RHS uses 0",
    "exponent_min": -1073,
    "exponent_max": 1024,
    "decode_policy": "retain mantissa/exponent pair; ordinary complex128 materialization is excluded",
    "error_bound_units": "mantissa-space absolute L2 bound; physical error pair uses the same exponent e",
    "input_zero_sign_policy": "source bytes distinguish signed zeros; shared-exponent scaling preserves the input sign bit",
    "norm_zero_policy": "signed zeros are equal as real values in L2 error enclosures",
    "output_zero_sign_policy": (
        "canonicalize every zero-valued output mantissa component to positive zero "
        "before pair serialization; the consumer preserves the stored mantissa/exponent pair"
    ),
}
SCALED_RHS_POLICY = (
    "per-component RN-even scalbn by negative frexp exponent of max absolute real/imaginary RHS component; "
    "preserve signed-zero input bits; all-zero exponent 0; gradual underflow; FTZ/DAZ disabled; return input exponent"
)
_DISPATCH_PROOFS = {"dispatch_binary": "binary_sha256", "dispatch_kernel": "kernel_sha256",
                    "runtime_config": "runtime_config_sha256", "compiler_flags": "compiler_flags_sha256"}
PROOF_SCHEMA = "optimize-d11-runtime-proof-bytes-v1"
RHS_LAYOUT_SCHEMA = "optimize-d11-runtime-rhs-layout-v2"
REVIEW_SCHEMA = "optimize-d11-runtime-review-v2"
REVIEW_SCOPE = (
    "all-rhs-domain; dispatch; ordered-dag; local-roundoff-and-range-bounds; "
    "canonical-operator-bridge; scaled-output-pair-serialization-and-consumer-abi; "
    "proof-bytes; exact-rational-replay"
)
_SOURCE_ROOT_KEYS = frozenset({"link_manifest", "operator_map", "kernel_source", "su3_receipt", "rhs_layout"})
_HASH = re.compile(r"^[0-9a-f]{64}$")
_RATIONAL = re.compile(r"^(?:0|[1-9][0-9]*)(?:/[1-9][0-9]*)?$")


def componentwise_binary64_encoding_delta_exact(shape: list[int], dtype: str) -> str:
    """Uniform L2 error for one RN-even cast of an exact unit vector to binary64."""
    if (not isinstance(shape, list) or not shape
            or any(type(axis) is not int or axis <= 0 for axis in shape)
            or not isinstance(dtype, str)
            or dtype not in {"float64", "complex128"}):
        raise ValueError("shape and dtype do not define a binary64 vector")
    real_components = prod(shape) * (2 if dtype == "complex128" else 1)
    root = isqrt(real_components)
    if root * root < real_components:
        root += 1
    delta = Fraction(1, 1 << 53) + Fraction(root, 1 << 1075)
    return f"{delta.numerator}/{delta.denominator}"


def scaled_rhs_roundoff_delta_exact(shape: list[int], dtype: str) -> str:
    """Exact L2 error bound for power-of-two scaling of finite binary64 RHS data."""
    if (not isinstance(shape, list) or not shape
            or any(type(axis) is not int or axis <= 0 for axis in shape)
            or not isinstance(dtype, str)
            or dtype not in {"float64", "complex128"}):
        raise ValueError("shape and dtype do not define a nonempty binary64 RHS")
    components = prod(shape) * (2 if dtype == "complex128" else 1)
    root = isqrt(components)
    if root * root < components:
        root += 1
    delta = Fraction(root, 1 << 1075)
    return f"{delta.numerator}/{delta.denominator}"


def scale_rhs_to_shared_binary_exponent(value: Any) -> tuple[np.ndarray, int, str]:
    """Scale finite float64/complex128 RHS components into a bounded range.

    The returned pair denotes ``2**exponent * scaled``. The exact rational
    delta string bounds componentwise RN-even scaling under gradual underflow.
    The caller must establish that FTZ and DAZ are disabled for the operation.
    """
    rhs = np.asarray(value)
    if (rhs.ndim == 0 or rhs.size == 0
            or rhs.dtype not in (np.dtype(np.float64), np.dtype(np.complex128))
            or not np.isfinite(rhs).all()):
        raise ValueError("RHS must be a nonempty finite float64 or complex128 array")
    if np.iscomplexobj(rhs):
        real = rhs.real
        imag = rhs.imag
        max_component = max(float(np.max(np.abs(real))), float(np.max(np.abs(imag))))
        dtype = "complex128"
    else:
        real = rhs
        imag = None
        max_component = float(np.max(np.abs(real)))
        dtype = "float64"
    exponent = frexp(max_component)[1] if max_component else 0
    with np.errstate(under="ignore"):
        scaled_real = np.ldexp(real, -exponent)
        if imag is None:
            scaled = scaled_real
        else:
            scaled = np.empty(rhs.shape, dtype=np.complex128)
            scaled.real = scaled_real
            scaled.imag = np.ldexp(imag, -exponent)
    if not np.isfinite(scaled).all():
        raise ValueError("power-of-two RHS scaling produced nonfinite values")
    if max_component and max(
            float(np.max(np.abs(scaled.real if np.iscomplexobj(scaled) else scaled))),
            float(np.max(np.abs(scaled.imag))) if np.iscomplexobj(scaled) else 0.0,
    ) > 1.0:
        raise ValueError("scaled RHS component exceeded the frexp unit bound")
    return scaled, exponent, scaled_rhs_roundoff_delta_exact(list(rhs.shape), dtype)


def _canonical_sha256(value: object) -> str:
    payload = json.dumps(
        value, sort_keys=True, separators=(",", ":"),
        ensure_ascii=False, allow_nan=False,
    ).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()


def d11_runtime_claim_sha256(receipt: object) -> str:
    """Hash the runtime claim without its review-file digest (no review cycle)."""
    if not isinstance(receipt, dict) or "review_receipt_sha256" not in receipt:
        raise ValueError("runtime claim must contain review_receipt_sha256")
    return _canonical_sha256({
        key: value for key, value in receipt.items() if key != "review_receipt_sha256"
    })


def _strict_json_object(payload: bytes, label: str) -> dict[str, Any]:
    def reject_duplicates(pairs):
        result = {}
        for key, value in pairs:
            if key in result:
                raise ValueError(f"{label} has duplicate JSON key {key!r}")
            result[key] = value
        return result

    def reject_constant(value):
        raise ValueError(f"{label} has non-finite JSON token {value}")

    value = json.loads(
        payload.decode("utf-8"), object_pairs_hook=reject_duplicates,
        parse_constant=reject_constant,
    )
    if not isinstance(value, dict):
        raise ValueError(f"{label} root must be a JSON object")
    return value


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

    The accepted v2 domains are all exact-unit RHS vectors and a source-bound
    norm shell.  v3 describes the full finite binary64 input range without an
    output representation and is rejected.  v7 uses a shared input exponent,
    retains the output as a mantissa/exponent pair, and freezes signed-zero
    input, norm, and output-byte semantics.
    """
    if not isinstance(receipt, dict):
        return _abstain(["receipt must be a mapping"])
    base_required = {
        "schema", "implementation", "input_domain", "dispatch", "arithmetic",
        "dag", "error_claim", "proof_bundle_sha256", "review_receipt_sha256",
    }
    scaled_full_range = receipt.get("schema") == SCALED_RANGE_SCHEMA
    required = base_required | ({"output_representation"} if scaled_full_range else set())
    if set(receipt) != required:
        return _abstain(["runtime receipt fields do not match the frozen schema"])
    reasons: list[str] = []
    full_range = receipt.get("schema") in {FULL_RANGE_SCHEMA, SCALED_RANGE_SCHEMA}
    if not full_range and receipt.get("schema") != SCHEMA:
        reasons.append("unrecognized runtime arithmetic schema")
    if receipt.get("schema") == FULL_RANGE_SCHEMA:
        # v3 describes every finite binary64 input amplitude but has no
        # output representation or replayable overflow contract.  For the
        # current unscaled Gaussian sandwich this domain is not representable
        # in ordinary binary64 output (see the constant-mode counterexample
        # in the task TODO).  Keep v3 diagnostic-only until a versioned schema
        # specifies an overflow-capable output and proves its encode/decode
        # error over the whole domain.
        reasons.append(
            "all_finite_encoded_rhs lacks a replayable overflow-capable output representation"
        )
    if scaled_full_range and receipt.get("output_representation") != SCALED_OUTPUT_REPRESENTATION:
        reasons.append("v7 output representation does not match the frozen shared-exponent and signed-zero contract")
    implementation = receipt.get("implementation")
    if (not isinstance(implementation, str)
            or implementation not in {"learned_smear", "degree4_chebyshev"}):
        reasons.append("implementation must be learned_smear or degree4_chebyshev")
    if expected_implementation is not None and implementation != expected_implementation:
        reasons.append("implementation does not match the selected D11 arm")

    domain = receipt.get("input_domain")
    domain_fields = {
        "scope", "dtype", "shape", "zero_components_allowed",
        "subnormal_components_allowed", "norm_definition", "coverage_proof_sha256",
    }
    allowed_domain_fields = {
        frozenset(domain_fields),
        frozenset(domain_fields | {
            "delta_bound_exact", "direction_encoding_receipt_sha256",
        }),
    }
    if scaled_full_range:
        allowed_domain_fields = {
            frozenset(domain_fields | {"rhs_layout_sha256"}),
        }
    if not isinstance(domain, dict) or frozenset(domain) not in allowed_domain_fields:
        reasons.append("input_domain fields are incomplete or contain unknown claims")
        domain = {}
    scope = domain.get("scope")
    if full_range:
        if (scope != FULL_RANGE_SCOPE or "delta_bound_exact" in domain
                or "direction_encoding_receipt_sha256" in domain):
            reasons.append("full-range schema requires every finite encoded RHS without a unit-direction claim")
    elif (not isinstance(scope, str)
            or scope not in {"all_exact_dyadic_unit_rhs", "all_rhs_in_certified_norm_shell"}):
        reasons.append("input_domain must cover all admissible RHS, not a finite panel")
    elif scope == "all_exact_dyadic_unit_rhs" and (
            "delta_bound_exact" in domain
            or "direction_encoding_receipt_sha256" in domain):
        reasons.append("exact-unit input_domain must not include norm-shell delta claims")
    elif scope == "all_rhs_in_certified_norm_shell" and not {
            "delta_bound_exact", "direction_encoding_receipt_sha256"
    }.issubset(domain):
        reasons.append("norm-shell input_domain requires delta and direction-encoding receipt")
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
    if full_range:
        expected_norm = FULL_RANGE_NORM
    if domain.get("norm_definition") != expected_norm:
        reasons.append("input_domain.norm_definition does not match its declared scope")
    try:
        _hash(domain.get("coverage_proof_sha256"), "input_domain.coverage_proof_sha256")
    except ValueError as exc:
        reasons.append(str(exc))
    if scaled_full_range:
        try:
            _hash(domain.get("rhs_layout_sha256"), "input_domain.rhs_layout_sha256")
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
    if full_range:
        arithmetic_fields.update({"scaling_policy", "reassociation_policy"})
    if not isinstance(arithmetic, dict) or set(arithmetic) != arithmetic_fields:
        reasons.append("arithmetic must declare rounding, FMA, reduction, division and subnormal policy")
        arithmetic = {}
    if full_range:
        if scaled_full_range:
            if arithmetic.get("scaling_policy") != SCALED_RHS_POLICY:
                reasons.append("v7 scaling policy does not match the frozen shared-exponent and signed-zero contract")
            if arithmetic.get("ftz") is not False or arithmetic.get("daz") is not False:
                reasons.append("v7 requires gradual underflow with FTZ and DAZ disabled")
        elif arithmetic.get("scaling_policy") not in ("none", "all normalization and rescaling included in DAG"):
            reasons.append("v3 must cover the executed normalization and rescaling, including zero inputs")
        if arithmetic.get("reassociation_policy") not in ("fixed instruction order", "all permitted orders covered"):
            reasons.append("full-range schema must cover the executed reassociation policy")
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
        "reported_total_error_bound_exact", "executed_exact_operator_sha256",
        "canonical_target_operator_sha256", "operator_difference_bound_exact",
        "canonical_operator_output_norm_upper_exact",
        "operator_relation_receipt_sha256", "reviewed_bound_receipt_sha256",
    }
    if not isinstance(claim, dict) or set(claim) != claim_fields:
        reasons.append("error_claim must bind both operators, their difference bound and reviewable receipts")
        claim = {}
    try:
        reported = _nonnegative_fraction(
            claim.get("reported_total_error_bound_exact"),
            "error_claim.reported_total_error_bound_exact",
        )
        operator_difference = _nonnegative_fraction(
            claim.get("operator_difference_bound_exact"),
            "error_claim.operator_difference_bound_exact",
        )
        canonical_operator_norm = _nonnegative_fraction(
            claim.get("canonical_operator_output_norm_upper_exact"),
            "error_claim.canonical_operator_output_norm_upper_exact",
        )
        executed_operator_digest = _hash(
            claim.get("executed_exact_operator_sha256"),
            "error_claim.executed_exact_operator_sha256",
        )
        _hash(
            claim.get("canonical_target_operator_sha256"),
            "error_claim.canonical_target_operator_sha256",
        )
        _hash(
            claim.get("operator_relation_receipt_sha256"),
            "error_claim.operator_relation_receipt_sha256",
        )
        _hash(claim.get("reviewed_bound_receipt_sha256"), "error_claim.reviewed_bound_receipt_sha256")
    except ValueError as exc:
        reasons.append(str(exc))
        reported = operator_difference = canonical_operator_norm = Fraction(0)
        executed_operator_digest = None
    try:
        _hash(receipt.get("review_receipt_sha256"), "review_receipt_sha256")
    except ValueError as exc:
        reasons.append(str(exc))
    try:
        _hash(receipt.get("proof_bundle_sha256"), "proof_bundle_sha256")
    except ValueError as exc:
        reasons.append(str(exc))
    if executed_operator_digest != dag_digest:
        reasons.append("executed exact-operator digest must match the ordered runtime DAG")
    if scope == "all_rhs_in_certified_norm_shell":
        direction_contribution = canonical_operator_norm * delta
    rhs_norm_upper = 1 + delta
    input_scaling_contribution = Fraction(0)
    if scaled_full_range and isinstance(shape, list) and shape and all(type(d) is int and d > 0 for d in shape):
        components = prod(shape) * (2 if domain.get("dtype") == "complex128" else 1)
        rhs_norm_upper = Fraction(isqrt(components - 1) + 1)
        scale_delta = Fraction(isqrt(components - 1) + 1, 1 << 1075)
        input_scaling_contribution = canonical_operator_norm * scale_delta
    elif full_range and isinstance(shape, list) and shape and all(type(d) is int and d > 0 for d in shape):
        # A complex entry contributes two independently finite real components.
        # Compute ceil(sqrt(k) * DBL_MAX) in integers, without runtime overflow.
        k = prod(shape) * (2 if domain.get("dtype") == "complex128" else 1)
        squared = k * int(float_info.max) ** 2
        rhs_norm_upper = Fraction(1 + isqrt(squared - 1))
    operator_model_contribution = operator_difference * rhs_norm_upper
    computed_dag_error = errors[output_name] if valid_output_name else Fraction(0)
    computed = (
        computed_dag_error + operator_model_contribution + direction_contribution
        + input_scaling_contribution
    )
    if reported < computed:
        reasons.append("reported total bound is smaller than DAG, operator-bridge, input-scaling, and direction-shell propagation")
    if reasons:
        return _abstain(reasons)

    return {
        "schema": "d11-runtime-arithmetic-verification-v1",
        "status": "RATIONAL_DAG_REPLAYED_NOT_RUNTIME_PROOF",
        "implementation": implementation,
        "input_domain_scope": scope,
        **({
            "scaled_rhs_norm_upper_exact": str(rhs_norm_upper),
            "scaled_rhs_norm_units": "mantissa_space_l2",
        } if scaled_full_range else {
            "encoded_rhs_norm_upper_exact": str(rhs_norm_upper),
        }),
        **({
            "output_representation": SCALED_OUTPUT_REPRESENTATION,
            "input_exponent_range": [-1073, 1024],
            "error_bound_units": "mantissa_space_absolute_l2",
            "physical_absolute_error_bound": {
                "coefficient_exact": f"{reported.numerator}/{reported.denominator}",
                "power_of_two_exponent": "same per-input exponent e",
            },
        } if scaled_full_range else {}),
        "direction_encoding_receipt_sha256": direction_receipt,
        "dispatch_sha256": dispatch_digest,
        "dag_sha256": dag_digest,
        "executed_exact_operator_sha256": executed_operator_digest,
        "canonical_target_operator_sha256": claim["canonical_target_operator_sha256"],
        "computed_dag_error_upper_bound_exact": f"{computed_dag_error.numerator}/{computed_dag_error.denominator}",
        "operator_model_contribution_exact": f"{operator_model_contribution.numerator}/{operator_model_contribution.denominator}",
        "direction_encoding_contribution_exact": f"{direction_contribution.numerator}/{direction_contribution.denominator}",
        "input_scaling_contribution_exact": f"{input_scaling_contribution.numerator}/{input_scaling_contribution.denominator}",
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
    proofs_source_name: str,
    expected_proofs_sha256: str,
    rhs_layout_source_name: str,
    expected_rhs_layout_sha256: str,
    source_root_hashes: Mapping[str, str],
    expected_implementation: str | None = None,
    expected_dispatch_sha256: str | None = None,
    expected_dag_sha256: str | None = None,
) -> dict[str, Any]:
    """Replay runtime, proof, and review bytes from one hash-checked snapshot."""
    try:
        expected_hash = _hash(expected_receipt_sha256, "expected_receipt_sha256")
        expected_review_hash = _hash(
            expected_review_receipt_sha256, "expected_review_receipt_sha256",
        )
        expected_proof_hash = _hash(expected_proofs_sha256, "expected_proofs_sha256")
    except ValueError as exc:
        return _abstain([str(exc)])
    if not isinstance(snapshot, SourceByteSnapshot):
        return _abstain(["runtime arithmetic receipt requires an immutable source snapshot"])
    source_names = (source_name, review_source_name, proofs_source_name, rhs_layout_source_name)
    if (any(not isinstance(name, str) or not name.strip() for name in source_names)
            or len(set(source_names)) != len(source_names)):
        return _abstain(["runtime, review, and proof bundle need distinct captured source names"])
    if (not isinstance(source_root_hashes, Mapping)
            or set(source_root_hashes) != _SOURCE_ROOT_KEYS):
        return _abstain(["runtime review source root must bind manifest, map, kernel, SU(3), and RHS layout hashes"])
    try:
        for role, digest in source_root_hashes.items():
            _hash(digest, f"source_root_hashes.{role}")
        layout_digest = _hash(expected_rhs_layout_sha256, "expected_rhs_layout_sha256")
    except ValueError as exc:
        return _abstain([str(exc)])
    if source_root_hashes.get("rhs_layout") != layout_digest:
        return _abstain(["runtime review root and expected RHS layout digest differ"])
    try:
        source_result = verify_source_snapshot(snapshot, {
            source_name: expected_hash,
            review_source_name: expected_review_hash,
            proofs_source_name: expected_proof_hash,
            rhs_layout_source_name: _hash(expected_rhs_layout_sha256, "expected_rhs_layout_sha256"),
        })
        if source_result.get("status") != "verified":
            return {
                **_abstain(["runtime, review, or proof bundle bytes are missing or hash-mismatched"]),
                "source_verification": source_result,
            }
        payload = snapshot.read_bytes(source_name)
        review_payload = snapshot.read_bytes(review_source_name)
        receipt = json.loads(
            payload.decode("utf-8"),
            object_pairs_hook=lambda pairs: _unique_pairs(pairs, "runtime receipt"),
            parse_float=lambda value: (_ for _ in ()).throw(
                ValueError(f"non-rational JSON number is not allowed: {value}")),
            parse_constant=lambda value: (_ for _ in ()).throw(
                ValueError(f"non-finite JSON token: {value}")),
        )
        if not isinstance(receipt, dict):
            raise ValueError("receipt root must be a JSON object")
        review = _strict_json_object(review_payload, "runtime arithmetic review receipt")
        proof_bundle = _strict_json_object(
            snapshot.read_bytes(proofs_source_name), "runtime arithmetic proof bundle",
        )
        layout = _strict_json_object(
            snapshot.read_bytes(rhs_layout_source_name), "runtime RHS layout receipt",
        )
    except (UnicodeDecodeError, json.JSONDecodeError, OSError, TypeError, ValueError) as exc:
        return {
            **_abstain([f"runtime arithmetic source snapshot could not be parsed: {exc}"]),
            "source_verification": locals().get("source_result"),
        }
    if receipt.get("proof_bundle_sha256") != expected_proof_hash:
        return {
            **_abstain(["runtime arithmetic receipt does not bind the captured proof bundle"]),
            "source_verification": source_result,
        }
    layout_fields = {
        "schema", "link_manifest_sha256", "shape", "axes", "byte_strides",
        "dtype", "endianness", "complex_packing", "scope",
    }
    shape = layout.get("shape")
    axes = layout.get("axes")
    byte_strides = layout.get("byte_strides")
    dtype = layout.get("dtype")
    shape_valid = (
        isinstance(shape, list) and bool(shape)
        and all(type(axis) is int and axis > 0 for axis in shape)
    )
    component_bytes = 16 if dtype == "complex128" else 8
    complex_packing = (
        "interleaved_real_imag" if dtype == "complex128" else "scalar"
    )
    valid_strides = (
        shape_valid and isinstance(byte_strides, list) and len(byte_strides) == len(shape)
        and all(type(stride) is int and stride >= 0
                and (extent == 1 or stride >= component_bytes)
                for extent, stride in zip(shape, byte_strides))
        and all(stride % 8 == 0 for stride in byte_strides)
    )
    if valid_strides:
        occupied = component_bytes
        for extent, stride in sorted(zip(shape, byte_strides), key=lambda pair: pair[1]):
            if extent > 1 and stride < occupied:
                valid_strides = False
                break
            occupied += (extent - 1) * stride
    if (set(layout) != layout_fields
            or layout.get("schema") != RHS_LAYOUT_SCHEMA
            or layout.get("link_manifest_sha256") != source_root_hashes["link_manifest"]
            or not isinstance(shape, list) or not shape
            or any(type(axis) is not int or axis <= 0 for axis in shape)
            or not isinstance(axes, list) or len(axes) != len(shape)
            or any(not isinstance(axis, str) or not axis.strip() for axis in axes)
            or len(set(axes)) != len(axes)
            or not isinstance(dtype, str) or dtype not in {"float64", "complex128"}
            or not valid_strides
            or not isinstance(layout.get("endianness"), str)
            or layout.get("endianness") not in {"little", "big"}
            or layout.get("complex_packing") != complex_packing
            or not isinstance(layout.get("scope"), str)
            or layout.get("scope") not in {
                "all_finite_encoded_rhs", "all_exact_dyadic_unit_rhs",
                "all_rhs_in_certified_norm_shell",
            }):
        return {
            **_abstain(["captured RHS layout receipt is malformed or not bound to the link manifest"]),
            "source_verification": source_result,
        }
    input_domain = receipt.get("input_domain")
    if (not isinstance(input_domain, dict)
            or input_domain.get("shape") != shape
            or input_domain.get("dtype") != dtype
            or input_domain.get("scope") != layout["scope"]
            or (receipt.get("schema") == SCALED_RANGE_SCHEMA
                and input_domain.get("rhs_layout_sha256") != layout_digest)):
        return {
            **_abstain([
                "runtime RHS shape, dtype, scope, or layout digest differs from the captured field layout",
            ]),
            "source_verification": source_result,
        }
    result = verify_d11_runtime_arithmetic_receipt(
        receipt,
        expected_implementation=expected_implementation,
        expected_dispatch_sha256=expected_dispatch_sha256,
        expected_dag_sha256=expected_dag_sha256,
    )
    if result.get("status") != "RATIONAL_DAG_REPLAYED_NOT_RUNTIME_PROOF":
        result["source_verification"] = source_result
        return result
    if (receipt["error_claim"]["canonical_target_operator_sha256"]
            != source_root_hashes["operator_map"]):
        return {
            **_abstain(["canonical target operator digest does not match the captured operator map"]),
            "source_verification": source_result,
        }
    if receipt.get("review_receipt_sha256") != expected_review_hash:
        result = _abstain([
            "runtime arithmetic receipt does not bind the captured independent-review bytes",
        ])
        result["source_verification"] = source_result
        return result
    try:
        claim_hash = d11_runtime_claim_sha256(receipt)
        source_root = _canonical_sha256({
            **dict(source_root_hashes),
            "runtime_claim_sha256": claim_hash,
            "runtime_proofs_sha256": expected_proof_hash,
        })
        _verify_review_receipt(
            review, claim_hash=claim_hash, proofs_hash=expected_proof_hash,
            source_root_hash=source_root,
        )
        proof_summary = _verify_proof_bundle(receipt, proof_bundle)
    except (TypeError, ValueError, binascii.Error) as exc:
        return {
            **_abstain([str(exc)]),
            "source_verification": source_result,
        }
    result["source_verification"] = source_result
    result["source_sha256"] = expected_hash
    result["source_name"] = source_name
    result["review_source_sha256"] = expected_review_hash
    result["review_source_name"] = review_source_name
    result["proof_bundle_sha256"] = expected_proof_hash
    result["proof_source_name"] = proofs_source_name
    result["rhs_layout_sha256"] = expected_rhs_layout_sha256
    result["rhs_layout_source_name"] = rhs_layout_source_name
    result["rhs_layout_verification"] = {
        "schema": RHS_LAYOUT_SCHEMA,
        "status": "SOURCE_BOUND_LAYOUT_MATCH_NOT_AUTHENTICATED",
        "shape": list(shape), "axes": list(axes),
        "byte_strides": list(byte_strides), "dtype": dtype,
        "endianness": layout["endianness"],
        "complex_packing": layout["complex_packing"],
        "scope": layout["scope"],
        "layout_source_authenticated": False,
    }
    result["runtime_claim_sha256"] = claim_hash
    result["review_identity_authenticated"] = False
    result["proof_byte_verification"] = proof_summary
    return result


def _unique_pairs(pairs, label: str) -> dict[str, Any]:
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"{label} has duplicate JSON key {key!r}")
        result[key] = value
    return result


def _verify_review_receipt(
    review: dict[str, Any], *, claim_hash: str,
    proofs_hash: str, source_root_hash: str,
) -> None:
    required = {
        "schema", "runtime_claim_sha256", "runtime_proofs_sha256",
        "source_root_sha256", "source_owner_id", "reviewer_id",
        "review_status", "independence_attested", "review_scope", "decision",
    }
    if set(review) != required or review.get("schema") != REVIEW_SCHEMA:
        raise ValueError("runtime review receipt keys/schema differ from the frozen contract")
    if (review.get("runtime_claim_sha256") != claim_hash
            or review.get("runtime_proofs_sha256") != proofs_hash
            or review.get("source_root_sha256") != source_root_hash):
        raise ValueError("runtime review receipt does not bind the exact claim, proof bundle, and source root")
    owner = review.get("source_owner_id")
    reviewer = review.get("reviewer_id")
    if (not isinstance(owner, str) or not owner.strip()
            or not isinstance(reviewer, str) or not reviewer.strip()
            or owner.strip() == reviewer.strip()):
        raise ValueError("runtime review must declare a reviewer distinct from the source owner")
    if (review.get("review_status") != "independently_reviewed"
            or review.get("independence_attested") is not True
            or review.get("review_scope") != REVIEW_SCOPE
            or review.get("decision") != "accept"):
        raise ValueError("runtime review status, attestation, scope, or decision is invalid")


def _verify_proof_bundle(
    receipt: dict[str, Any], proof_bundle: dict[str, Any],
) -> dict[str, Any]:
    scope = receipt["input_domain"]["scope"]
    base_fields = {
        "schema", "coverage_proof_b64", "dag_proof_b64",
        "node_local_bounds_b64", "node_ranges_b64", "operator_relation_b64",
        "reviewed_bound_b64",
    }
    expected_fields = base_fields | (
        {"direction_encoding_b64"}
        if scope == "all_rhs_in_certified_norm_shell" else set()
    )
    if scope == FULL_RANGE_SCOPE:
        expected_fields.update(role + "_b64" for role in _DISPATCH_PROOFS)
    if (set(proof_bundle) != expected_fields
            or proof_bundle.get("schema") != PROOF_SCHEMA):
        raise ValueError("runtime proof bundle keys/schema do not match the declared RHS domain")
    dag = receipt["dag"]
    nodes = dag["nodes"]
    node_names = {node["name"] for node in nodes}
    local_bounds = proof_bundle.get("node_local_bounds_b64")
    ranges = proof_bundle.get("node_ranges_b64")
    if (not isinstance(local_bounds, dict) or set(local_bounds) != node_names
            or not isinstance(ranges, dict) or set(ranges) != node_names):
        raise ValueError("proof bundle must contain exactly one local-bound and range byte payload per DAG node")
    claims: dict[str, tuple[object, str]] = {
        "coverage_proof": (
            proof_bundle.get("coverage_proof_b64"),
            receipt["input_domain"]["coverage_proof_sha256"],
        ),
        "dag_proof": (proof_bundle.get("dag_proof_b64"), dag["proof_receipt_sha256"]),
        "reviewed_bound": (
            proof_bundle.get("reviewed_bound_b64"),
            receipt["error_claim"]["reviewed_bound_receipt_sha256"],
        ),
        "operator_relation": (
            proof_bundle.get("operator_relation_b64"),
            receipt["error_claim"]["operator_relation_receipt_sha256"],
        ),
    }
    if scope == FULL_RANGE_SCOPE:
        for role, field in _DISPATCH_PROOFS.items():
            claims[role] = (proof_bundle[role + "_b64"], receipt["dispatch"][field])
    if scope == "all_rhs_in_certified_norm_shell":
        claims["direction_encoding"] = (
            proof_bundle.get("direction_encoding_b64"),
            receipt["input_domain"]["direction_encoding_receipt_sha256"],
        )
    for node in nodes:
        name = node["name"]
        claims[f"node:{name}:local_bound"] = (
            local_bounds[name], node["local_bound_receipt_sha256"],
        )
        claims[f"node:{name}:range"] = (
            ranges[name], node["range_receipt_sha256"],
        )
    checked = {}
    checked_payloads = {}
    for role, (encoded, expected_digest) in claims.items():
        _hash(expected_digest, f"proof reference {role}")
        if not isinstance(encoded, str) or not encoded:
            raise ValueError(f"proof bundle payload {role} must be nonempty base64")
        payload = base64.b64decode(encoded, validate=True)
        if not payload or hashlib.sha256(payload).hexdigest() != expected_digest:
            raise ValueError(f"proof bundle payload {role} does not match its source digest")
        checked[role] = expected_digest
        checked_payloads[role] = payload
    direction_summary = None
    if scope == "all_rhs_in_certified_norm_shell":
        domain = receipt["input_domain"]
        arithmetic = receipt["arithmetic"]
        proof = _strict_json_object(
            checked_payloads["direction_encoding"], "direction-encoding proof",
        )
        direction_fields = {
            "schema", "method", "source_representation", "shape", "dtype",
            "rounding_mode", "subnormal_mode", "delta_formula", "delta_bound_exact",
        }
        if set(proof) != direction_fields or proof.get("schema") != (
                "optimize-d11-direction-encoding-proof-v1"):
            raise ValueError("direction-encoding proof fields/schema differ from the frozen contract")
        if (proof.get("method") != "componentwise_binary64_round_to_nearest_ties_to_even"
                or proof.get("source_representation") != "exact_dyadic_unit_vector_before_cast"
                or proof.get("shape") != domain.get("shape")
                or proof.get("dtype") != domain.get("dtype")
                or proof.get("rounding_mode") != "roundTiesToEven"
                or proof.get("subnormal_mode") != "gradual_underflow"
                or proof.get("delta_formula") != (
                    "2^-53 + ceil(sqrt(n_real_components))*2^-1075"
                )):
            raise ValueError("direction-encoding proof does not bind the direct binary64 cast contract")
        if arithmetic.get("ftz") is not False or arithmetic.get("daz") is not False:
            raise ValueError("direct direction-encoding bound requires gradual underflow without FTZ/DAZ")
        expected_delta = componentwise_binary64_encoding_delta_exact(
            domain["shape"], domain["dtype"],
        )
        if proof.get("delta_bound_exact") != expected_delta:
            raise ValueError("direction-encoding proof delta does not match the shape-derived rounding bound")
        if domain.get("delta_bound_exact") != expected_delta:
            raise ValueError("input_domain delta must equal the verified direct-cast rounding bound")
        direction_summary = {
            "status": "shape_derived_direct_cast_bound_replayed",
            "delta_bound_exact": expected_delta,
            "real_component_count": prod(domain["shape"]) * (
                2 if domain["dtype"] == "complex128" else 1
            ),
        }
    return {
        "schema": PROOF_SCHEMA,
        "denominator": {
            "planned": len(claims), "valid": len(checked), "failed": 0, "abstained": 0,
        },
        "payload_sha256": checked,
        **({"direction_encoding": direction_summary}
           if direction_summary is not None else {}),
    }
