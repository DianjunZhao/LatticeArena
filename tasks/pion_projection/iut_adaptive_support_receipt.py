"""Bind a target-adaptive Pion IUT call to one immutable snapshot and schedule.

This is a consistency gate, not an authority or physics validator. A
source-specific reader must derive the arrays from the supplied snapshot and
capture the reader/scorer/reducer bytes before using the wrapper below. The
decision contract must explicitly bind ``deviation_tail``; the reducer's
default value is not treated as a frozen decision.
"""
from __future__ import annotations

import hashlib
import json
from collections.abc import Mapping, Sequence
from typing import Any

import numpy as np

from core.source_integrity import SourceByteSnapshot
from .bounded_block_risk_iut_adaptive_support import (
    iut_joint_markov_score_decision_adaptive_support,
)


RECEIPT_SCHEMA = "pion-target-adaptive-iut-immutable-binding-v1"


def _json_roundtrip(value: Any) -> Any:
    """Normalize tuples and scalar wrappers to durable JSON-native values."""
    encoded = json.dumps(
        value, sort_keys=True, separators=(",", ":"), ensure_ascii=False,
        allow_nan=False,
    )
    return json.loads(encoded)


def canonical_sha256(value: Any) -> str:
    """Hash a JSON-compatible value using the project canonical encoding."""
    encoded = json.dumps(
        value, sort_keys=True, separators=(",", ":"), ensure_ascii=False,
        allow_nan=False,
    ).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest()


def _array_binding(value: object, *, boolean: bool = False) -> dict[str, Any]:
    array = np.asarray(value)
    if boolean:
        if array.dtype != np.bool_ or array.ndim != 1:
            raise ValueError("valid_blocks must be a one-dimensional boolean array")
        normalized = np.ascontiguousarray(array, dtype=np.bool_)
        dtype_name = "|b1"
    else:
        if np.iscomplexobj(array) or array.dtype.kind not in "biuf":
            raise ValueError("prediction arrays must contain real numeric values")
        normalized = np.ascontiguousarray(array, dtype="<f8")
        if normalized.ndim != 2:
            raise ValueError("prediction arrays must have shape (planned_blocks, comparisons)")
        dtype_name = "<f8"
    header = json.dumps(
        {"dtype": dtype_name, "shape": list(normalized.shape)},
        sort_keys=True, separators=(",", ":"),
    ).encode("ascii")
    digest = hashlib.sha256(header + b"\0" + normalized.tobytes(order="C")).hexdigest()
    return {"dtype": dtype_name, "shape": list(normalized.shape), "sha256": digest}


def _ordered_ids(values: object, *, name: str) -> list[Any]:
    if (isinstance(values, (str, bytes)) or not isinstance(values, Sequence)
            or len(values) == 0):
        raise ValueError(f"{name} must be a nonempty ordered sequence")
    result = _json_roundtrip(list(values))
    canonical_sha256(result)
    if len({canonical_sha256(item) for item in result}) != len(result):
        raise ValueError(f"{name} must not contain duplicate identifiers")
    return result


def _snapshot_bindings(snapshot: SourceByteSnapshot) -> dict[str, dict[str, Any]]:
    if not isinstance(snapshot, SourceByteSnapshot):
        raise ValueError("source_snapshot must be a SourceByteSnapshot")
    if not snapshot.expected_hashes:
        raise ValueError("source_snapshot must capture at least one source file")
    result: dict[str, dict[str, Any]] = {}
    for name in sorted(snapshot.expected_hashes):
        entry = snapshot.capture_entries.get(name)
        if entry is None or entry.get("status") != "valid":
            raise ValueError("source_snapshot contains a non-valid source entry")
        data = snapshot.read_bytes(name)
        observed = hashlib.sha256(data).hexdigest()
        expected = snapshot.expected_hashes[name]
        if observed != expected or entry.get("observed_sha256") != observed:
            raise ValueError("source_snapshot bytes do not match their captured SHA-256")
        result[name] = {"sha256": observed, "byte_count": len(data)}
    return result


def _denominators(valid_blocks: object, planned_blocks: int) -> dict[str, int]:
    valid = np.asarray(valid_blocks)
    if valid.dtype != np.bool_ or valid.shape != (planned_blocks,):
        raise ValueError("valid_blocks must match the ordered planned block IDs")
    n_valid = int(valid.sum())
    return {
        "planned": planned_blocks,
        "valid": n_valid,
        "failed": planned_blocks - n_valid,
        "abstained": 0,
    }


def _binding_payload(
    *,
    source_snapshot: SourceByteSnapshot,
    config_ids: object,
    block_ids: object,
    reference_values: object,
    candidate_values: object,
    valid_blocks: object,
    score_schedule: object,
    decision_contract: object,
) -> dict[str, Any]:
    configs = _ordered_ids(config_ids, name="config_ids")
    blocks = _ordered_ids(block_ids, name="block_ids")
    if not isinstance(score_schedule, Mapping) or not score_schedule:
        raise ValueError("score_schedule must be a nonempty mapping")
    if not isinstance(decision_contract, Mapping) or not decision_contract:
        raise ValueError("decision_contract must be a nonempty mapping")
    schedule = _json_roundtrip(dict(score_schedule))
    decision = _json_roundtrip(dict(decision_contract))
    if (not isinstance(decision.get("deviation_tail"), str)
            or decision["deviation_tail"] not in {"two_sided", "upper"}):
        raise ValueError(
            "decision_contract.deviation_tail must explicitly be two_sided or upper"
        )
    schedule_sha = canonical_sha256(schedule)
    if decision.get("score_schedule_receipt_sha256") != schedule_sha:
        raise ValueError("decision contract score-schedule hash does not match the schedule")
    reference_binding = _array_binding(reference_values)
    candidate_binding = _array_binding(candidate_values)
    valid_binding = _array_binding(valid_blocks, boolean=True)
    planned = len(blocks)
    if reference_binding["shape"][0] != planned:
        raise ValueError("reference array rows must match ordered block IDs")
    if candidate_binding["shape"] != reference_binding["shape"]:
        raise ValueError("candidate array shape must match reference array shape")
    if valid_binding["shape"] != [planned]:
        raise ValueError("valid-block mask must match ordered block IDs")
    return {
        "schema": RECEIPT_SCHEMA,
        "source_snapshot": _snapshot_bindings(source_snapshot),
        "ordered_config_ids_sha256": canonical_sha256(configs),
        "config_count": len(configs),
        "ordered_block_ids_sha256": canonical_sha256(blocks),
        "planned_block_count": planned,
        "reference_array": reference_binding,
        "candidate_array": candidate_binding,
        "valid_mask": valid_binding,
        "denominators": _denominators(valid_blocks, planned),
        "score_schedule": schedule,
        "score_schedule_sha256": schedule_sha,
        "decision_contract": decision,
    }


def build_iut_adaptive_support_receipt(
    *,
    source_snapshot: SourceByteSnapshot,
    config_ids: object,
    block_ids: object,
    reference_values: object,
    candidate_values: object,
    valid_blocks: object,
    score_schedule: object,
    decision_contract: object,
) -> dict[str, Any]:
    """Build the canonical binding payload for one already captured input set.

    The decision contract must explicitly select ``two_sided`` or ``upper``.
    """
    payload = _binding_payload(
        source_snapshot=source_snapshot,
        config_ids=config_ids,
        block_ids=block_ids,
        reference_values=reference_values,
        candidate_values=candidate_values,
        valid_blocks=valid_blocks,
        score_schedule=score_schedule,
        decision_contract=decision_contract,
    )
    return {"payload": payload, "receipt_sha256": canonical_sha256(payload)}


def validate_iut_adaptive_support_receipt(
    receipt: object,
    *,
    source_snapshot: SourceByteSnapshot,
    config_ids: object,
    block_ids: object,
    reference_values: object,
    candidate_values: object,
    valid_blocks: object,
    score_schedule: object,
    decision_contract: object,
) -> dict[str, Any]:
    """Compare a captured receipt against the exact runtime call inputs."""
    if not isinstance(receipt, Mapping) or set(receipt) != {"payload", "receipt_sha256"}:
        return {"status": "ABSTAIN_ADAPTIVE_RECEIPT_BINDING", "reasons": ["receipt_shape_invalid"]}
    payload = receipt.get("payload")
    if not isinstance(payload, Mapping):
        return {"status": "ABSTAIN_ADAPTIVE_RECEIPT_BINDING", "reasons": ["receipt_payload_invalid"]}
    reasons: list[str] = []
    try:
        expected = _binding_payload(
            source_snapshot=source_snapshot,
            config_ids=config_ids,
            block_ids=block_ids,
            reference_values=reference_values,
            candidate_values=candidate_values,
            valid_blocks=valid_blocks,
            score_schedule=score_schedule,
            decision_contract=decision_contract,
        )
    except (TypeError, ValueError, OverflowError):
        return {"status": "ABSTAIN_ADAPTIVE_RECEIPT_BINDING", "reasons": ["runtime_binding_inputs_invalid"]}
    actual = dict(payload)
    for key in sorted(set(expected) | set(actual)):
        if actual.get(key) != expected.get(key):
            reasons.append(f"payload_field_mismatch:{key}")
    try:
        actual_digest = canonical_sha256(actual)
    except (TypeError, ValueError, OverflowError):
        actual_digest = None
    digest = receipt.get("receipt_sha256")
    if actual_digest is None or digest != actual_digest:
        reasons.append("receipt_digest_mismatch")
    return {
        "status": "VALID_BINDING" if not reasons else "ABSTAIN_ADAPTIVE_RECEIPT_BINDING",
        "reasons": reasons,
        "receipt_sha256": digest if isinstance(digest, str) else None,
        "runtime_payload_sha256": canonical_sha256(expected),
        "source_file_count": len(expected["source_snapshot"]),
        "planned_block_count": expected["planned_block_count"],
        "denominators": expected["denominators"],
        "authority_authenticated": False,
        "reader_derivation_authenticated": False,
    }


def iut_joint_markov_score_decision_adaptive_support_from_snapshot(
    reference_values: object,
    candidate_values: object,
    *,
    source_snapshot: SourceByteSnapshot,
    config_ids: object,
    block_ids: object,
    valid_blocks: object,
    score_schedule: object,
    binding_receipt: object,
    **decision_kwargs: Any,
) -> dict[str, Any]:
    """Fail closed on any receipt mismatch, then call the adaptive CPU reducer."""
    binding = validate_iut_adaptive_support_receipt(
        binding_receipt,
        source_snapshot=source_snapshot,
        config_ids=config_ids,
        block_ids=block_ids,
        reference_values=reference_values,
        candidate_values=candidate_values,
        valid_blocks=valid_blocks,
        score_schedule=score_schedule,
        decision_contract=decision_kwargs,
    )
    if binding["status"] != "VALID_BINDING":
        return {
            "schema": "pion-bounded-block-risk-target-adaptive-iut-v1",
            "status": "ABSTAIN_ADAPTIVE_RECEIPT_BINDING",
            "reasons": binding["reasons"],
            "receipt_binding": binding,
            "comparisons": [],
            "certified": False,
            "physical_score": None,
        }
    result = iut_joint_markov_score_decision_adaptive_support(
        reference_values,
        candidate_values,
        adaptive_score_map_receipt_sha256=binding_receipt["receipt_sha256"],
        valid_blocks=valid_blocks,
        **decision_kwargs,
    )
    return {**result, "receipt_binding": binding}
