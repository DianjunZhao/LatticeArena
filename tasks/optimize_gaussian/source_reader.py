"""Immutable-snapshot reader for paired Optimize bounded-block score arrays.

This CPU reader consumes a precomputed q matrix only. It does not run the
optimizer, generate a reference, or establish macroblock independence. Its
output is diagnostic input for later receipt/reviewer gates and never a
physical certification.
"""
from __future__ import annotations

import json
import math
import re
from hashlib import sha256
from io import BytesIO
from collections.abc import Mapping
from pathlib import Path
from typing import Any

import numpy as np

from core.source_integrity import SourceByteSnapshot, verify_source_snapshot
from core.npz_safety import validate_npz_payload
from .bounded_block_risk import ARMS, TIMES, bounded_block_scores
from .bounded_block_risk_iut import bounded_block_risk_iut_decision
from .bounded_block_risk_markov import bounded_block_risk_markov_decision
from .d06_reference_f0_robust import (
    reference_robust_iut_decision,
    reference_union_robust_iut_decision,
)
from .d06_reference_f0_union import multiply_positive_scale_intervals_outward
from .d06_budget_receipt import (
    CALL_CAP_PER_ARM,
    validate_d06_call_budget_receipt,
)


SCHEMA = "optimize-bounded-block-score-matrix-v1"
_REQUIRED_ARRAYS = frozenset({
    "schema", "split_id", "block_ids", "arm_order", "times",
    "q_by_block_arm_time", "arm_failure_mask",
})
_D06_RUN_SPEC_SCHEMA = "optimize-d06-run-spec-v1"
_D06_RUN_SPEC_KEYS = frozenset({
    "schema", "split_id", "planned_block_ids", "arm_order", "times",
    "block_length_configurations", "comparison_family", "seed_plan_sha256",
})
_D06_COMPARISON_FAMILY = [
    "trainable_W_vs_same_budget_SLSQP",
    "trainable_W_vs_fixed_degree4_Chebyshev",
]


def _exact_float64_array(values: np.ndarray) -> np.ndarray:
    """Convert real source values to float64 only when the conversion is exact."""
    source = np.asarray(values)
    if source.dtype.kind not in "iuf":
        raise ValueError("q values must be real numeric data")
    with np.errstate(over="ignore", invalid="ignore"):
        converted = np.asarray(source, dtype=np.float64)
    if source.dtype.kind == "f":
        with np.errstate(over="ignore", invalid="ignore"):
            restored = converted.astype(source.dtype)
        equal = np.equal(restored, source) | (np.isnan(restored) & np.isnan(source))
        if not np.all(equal):
            raise ValueError("q values are not exactly representable as float64")
    else:
        for value in source.flat:
            integer = int(value)
            if int(float(integer)) != integer:
                raise ValueError("q integer values are not exactly representable as float64")
    return converted.copy()


_CLOSED_SPLIT_MARKERS = (
    "gap", "validation", "holdout", "sealed", "confirmation",
)
_BLOCK_CHAIN_RECEIPT_SCHEMA = "optimize-paired-macroblock-chain-receipt-v1"
_GAP_RECEIPT_SCHEMA = "optimize-markov-gap-receipt-v1"
_TV_RECEIPT_SCHEMA = "optimize-initial-law-tv-receipt-v1"
_IUT_NUMERICAL_ERROR_SCHEMA = "optimize-bounded-risk-numerical-error-receipt-v1"
_IUT_NUMERICAL_ERROR_KEYS = frozenset({
    "schema", "score_matrix_sha256", "score_map_sha256_by_route",
    "absolute_error_scope", "epsilon_num", "score_reader_sha256",
    "score_function_sha256", "iut_reducer_sha256", "review_receipt_sha256",
})
_F0_CONFIDENCE_SET_SCHEMA = "optimize-d06-joint-f0-confidence-set-v1"
_F0_CONFIDENCE_SET_KEYS = frozenset({
    "schema", "reference_id", "reference_chain_id", "reference_snapshot_sha256",
    "d04_reference_validation_sha256",
    "time_order", "statistical_scale_bounds_by_time", "joint_coverage_scope",
    "alpha_miss_upper_bound", "candidate_blind", "review_receipt_sha256",
})
_F0_UNION_CONFIDENCE_SET_SCHEMA = "optimize-d06-joint-f0-union-confidence-set-v1"
_F0_UNION_CONFIDENCE_SET_KEYS = frozenset({
    "schema", "reference_id", "reference_chain_id", "reference_snapshot_sha256",
    "d04_reference_validation_sha256", "time_order",
    "statistical_scale_boxes_by_id", "joint_coverage_scope",
    "alpha_miss_upper_bound", "candidate_blind", "review_receipt_sha256",
})
_F0_UNION_BOX_KEYS = frozenset({"box_id", "statistical_scale_bounds_by_time"})
_MAX_F0_UNION_BOXES = 256
_MODEL_DISCREPANCY_SCHEMA = "optimize-d06-f0-model-discrepancy-envelope-v1"
_MODEL_DISCREPANCY_KEYS = frozenset({
    "schema", "reference_id", "reference_snapshot_sha256", "time_order",
    "multiplicative_scale_bounds_by_time", "interpretation", "review_receipt_sha256",
})
_REFERENCE_INDEPENDENCE_SCHEMA = "optimize-d06-reference-score-independence-review-v1"
_REFERENCE_INDEPENDENCE_KEYS = frozenset({
    "schema", "reference_id", "reference_chain_id", "score_chain_id",
    "distinct_chain_ids_confirmed", "configuration_overlap_count",
    "independence_basis", "review_status", "review_receipt_sha256",
})
_F0_BOX_NUMERICAL_ERROR_SCHEMA = "optimize-bounded-risk-f0-box-uniform-numerical-error-receipt-v1"
_F0_BOX_NUMERICAL_ERROR_KEYS = frozenset({
    "schema", "score_matrix_sha256", "score_map_sha256_by_route",
    "f0_confidence_set_sha256", "model_discrepancy_receipt_sha256",
    "reference_score_independence_receipt_sha256", "absolute_error_scope",
    "epsilon_num", "score_reader_sha256", "score_function_sha256",
    "robust_reducer_sha256", "review_receipt_sha256",
})


def _reject_duplicate_json_keys(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON key: {key}")
        result[key] = value
    return result


def _reject_json_constant(value):
    raise ValueError(f"non-finite JSON constant: {value}")


def _parse_finite_json_float(value: str) -> float:
    number = float(value)
    if not math.isfinite(number):
        raise ValueError("non-finite JSON numeric token")
    return number


def read_json_object_snapshot(snapshot: SourceByteSnapshot, *, source_name: str) -> dict[str, Any]:
    """Parse a strict JSON object from bytes retained by a source snapshot."""
    if not isinstance(snapshot, SourceByteSnapshot):
        raise ValueError("snapshot must be a SourceByteSnapshot")
    if not isinstance(source_name, str) or not source_name.strip():
        raise ValueError("source_name must be a nonempty string")
    try:
        payload = snapshot.read_bytes(source_name)
    except (ValueError, TypeError) as exc:
        raise ValueError(f"JSON snapshot source is unavailable: {source_name}") from exc
    observed = sha256(payload).hexdigest()
    if observed != snapshot.expected_hashes.get(source_name):
        raise ValueError(f"JSON snapshot source hash mismatch: {source_name}")
    try:
        document = json.loads(
            payload.decode("utf-8"),
            object_pairs_hook=_reject_duplicate_json_keys,
            parse_constant=_reject_json_constant,
            parse_float=_parse_finite_json_float,
        )
    except (UnicodeDecodeError, json.JSONDecodeError, ValueError) as exc:
        raise ValueError(f"JSON snapshot source is invalid: {source_name}") from exc
    if not isinstance(document, dict):
        raise ValueError(f"JSON snapshot source root must be an object: {source_name}")
    return document


def _read_iut_numerical_error_receipt(
    snapshot: SourceByteSnapshot | None,
    *,
    expected_receipt_sha256: str,
    score_matrix_sha256: str,
    score_map_sha256_by_route: dict[str, str],
    review_receipt_sha256: str,
) -> dict[str, Any]:
    """Validate a separately captured score-roundoff receipt for the D06 IUT.

    This checks byte identity and declared bindings. It does not prove that
    ``epsilon_num`` is a valid bound; that claim still needs independent review.
    """
    if not isinstance(snapshot, SourceByteSnapshot):
        raise ValueError("D06 IUT requires a captured numerical-error receipt")
    verification = verify_source_snapshot(
        snapshot, {"numerical_error_receipt": expected_receipt_sha256},
    )
    if verification.get("status") != "verified":
        raise ValueError("D06 IUT numerical-error receipt bytes are missing or hash-mismatched")
    receipt = read_json_object_snapshot(
        snapshot, source_name="numerical_error_receipt",
    )
    if set(receipt) != _IUT_NUMERICAL_ERROR_KEYS:
        raise ValueError("D06 IUT numerical-error receipt has an unexpected field set")
    if receipt.get("schema") != _IUT_NUMERICAL_ERROR_SCHEMA:
        raise ValueError("D06 IUT numerical-error receipt schema is unsupported")
    if receipt.get("score_matrix_sha256") != score_matrix_sha256:
        raise ValueError("D06 IUT numerical-error receipt is not bound to the captured score matrix")
    if receipt.get("score_map_sha256_by_route") != score_map_sha256_by_route:
        raise ValueError("D06 IUT numerical-error receipt is not bound to all three frozen score maps")
    if receipt.get("absolute_error_scope") != "each_arm_each_paired_macroblock_score":
        raise ValueError("D06 IUT numerical-error receipt must bound every arm score in every block")
    epsilon_num = receipt.get("epsilon_num")
    if (not isinstance(epsilon_num, (int, float)) or isinstance(epsilon_num, bool)
            or not np.isfinite(epsilon_num) or epsilon_num < 0):
        raise ValueError("D06 IUT epsilon_num must be finite and nonnegative")
    current_reader_sha = sha256(Path(__file__).read_bytes()).hexdigest()
    current_score_function_sha = sha256(
        Path(__file__).with_name("bounded_block_risk.py").read_bytes()
    ).hexdigest()
    if receipt.get("score_reader_sha256") != current_reader_sha:
        raise ValueError("D06 IUT numerical-error receipt names a different score reader")
    if receipt.get("score_function_sha256") != current_score_function_sha:
        raise ValueError("D06 IUT numerical-error receipt names a different score function")
    current_iut_reducer_sha = sha256(
        Path(__file__).with_name("bounded_block_risk_iut.py").read_bytes()
    ).hexdigest()
    if receipt.get("iut_reducer_sha256") != current_iut_reducer_sha:
        raise ValueError("D06 IUT numerical-error receipt names a different IUT reducer")
    if receipt.get("review_receipt_sha256") != review_receipt_sha256:
        raise ValueError("D06 IUT numerical-error receipt is not bound to the paired-path review")
    return {
        "sha256": expected_receipt_sha256,
        "epsilon_num": float(epsilon_num),
        "source_verification": verification,
    }


def _read_f0_box_sources(
    snapshot: SourceByteSnapshot | None,
    *,
    expected_hashes: dict[str, str],
    score_chain_id: str,
    d04_reference_validation_sha256: str,
    review_receipt_sha256: str,
) -> dict[str, Any]:
    """Read the candidate-blind reference box and its review-bound sources.

    Byte/schema validation does not prove the coverage or independence claims;
    those remain scoped to the named review receipt and its human review.
    """
    if not isinstance(snapshot, SourceByteSnapshot):
        raise ValueError("D06 F0-box mode requires immutable source snapshots")
    required = (
        "f0_reference", "f0_confidence_set", "model_discrepancy_receipt",
        "reference_score_independence_receipt",
    )
    verified = verify_source_snapshot(
        snapshot, {name: expected_hashes[name] for name in required},
    )
    if verified.get("status") != "verified":
        raise ValueError("D06 F0-box reference sources are missing or hash-mismatched")
    reference_bytes = snapshot.read_bytes("f0_reference")
    if not reference_bytes:
        raise ValueError("D06 F0 reference snapshot is empty")
    reference_sha = sha256(reference_bytes).hexdigest()
    confidence = read_json_object_snapshot(snapshot, source_name="f0_confidence_set")
    discrepancy = read_json_object_snapshot(snapshot, source_name="model_discrepancy_receipt")
    independence = read_json_object_snapshot(
        snapshot, source_name="reference_score_independence_receipt",
    )
    confidence_schema = confidence.get("schema")
    if (confidence_schema == _F0_CONFIDENCE_SET_SCHEMA
            and set(confidence) == _F0_CONFIDENCE_SET_KEYS):
        union_mode = False
    elif (confidence_schema == _F0_UNION_CONFIDENCE_SET_SCHEMA
            and set(confidence) == _F0_UNION_CONFIDENCE_SET_KEYS):
        union_mode = True
    else:
        raise ValueError("D06 F0 confidence-set receipt has an unsupported schema or field set")
    if (set(discrepancy) != _MODEL_DISCREPANCY_KEYS
            or discrepancy.get("schema") != _MODEL_DISCREPANCY_SCHEMA):
        raise ValueError("D06 model-discrepancy receipt has an unsupported schema or field set")
    if (set(independence) != _REFERENCE_INDEPENDENCE_KEYS
            or independence.get("schema") != _REFERENCE_INDEPENDENCE_SCHEMA):
        raise ValueError("D06 reference-score independence receipt has an unsupported schema or field set")

    reference_id = confidence.get("reference_id")
    reference_chain_id = confidence.get("reference_chain_id")
    if not isinstance(score_chain_id, str) or not score_chain_id.strip():
        raise ValueError("D06 paired score envelope must name the scored Markov chain")
    if (not isinstance(reference_id, str) or not reference_id.strip()
            or not isinstance(reference_chain_id, str) or not reference_chain_id.strip()):
        raise ValueError("D06 F0 confidence set must name a reference and reference chain")
    if confidence.get("reference_snapshot_sha256") != reference_sha:
        raise ValueError("D06 F0 confidence set does not bind the captured reference snapshot")
    if confidence.get("d04_reference_validation_sha256") != d04_reference_validation_sha256:
        raise ValueError("D06 F0 confidence set is not tied to the validated D04 reference stage")
    if (not isinstance(d04_reference_validation_sha256, str)
            or len(d04_reference_validation_sha256) != 64
            or any(char not in "0123456789abcdef" for char in d04_reference_validation_sha256)):
        raise ValueError("D06 F0-box reader requires a hash-bound validated D04 reference stage")
    expected_coverage_scope = (
        "simultaneous_joint_coverage_all_selected_times_by_union_of_outer_product_boxes"
        if union_mode else "simultaneous_joint_coverage_all_selected_times"
    )
    if (confidence.get("time_order") != list(TIMES)
            or confidence.get("joint_coverage_scope") != expected_coverage_scope):
        raise ValueError("D06 F0 set must cover the frozen four-time vector with its declared geometry")
    alpha_miss = confidence.get("alpha_miss_upper_bound")
    if (not isinstance(alpha_miss, (int, float)) or isinstance(alpha_miss, bool)
            or not np.isfinite(alpha_miss) or not 0.0 <= alpha_miss <= 0.01):
        raise ValueError("D06 joint F0 miss-probability bound must be within alpha_reference=0.01")
    if confidence.get("candidate_blind") is not True:
        raise ValueError("D06 F0 confidence set must be candidate-blind")

    if (discrepancy.get("reference_id") != reference_id
            or discrepancy.get("reference_snapshot_sha256") != reference_sha
            or discrepancy.get("time_order") != list(TIMES)
            or discrepancy.get("interpretation")
            != "deterministic_multiplicative_outward_envelope"):
        raise ValueError("D06 model-discrepancy envelope is not bound to the selected reference")
    for name, payload in (("f0_confidence_set", confidence),
                          ("model_discrepancy_receipt", discrepancy),
                          ("reference_score_independence_receipt", independence)):
        if payload.get("review_receipt_sha256") != review_receipt_sha256:
            raise ValueError(f"D06 {name} is not bound to the shared review receipt")

    if (independence.get("reference_id") != reference_id
            or independence.get("reference_chain_id") != reference_chain_id
            or independence.get("score_chain_id") != score_chain_id
            or reference_chain_id == score_chain_id
            or independence.get("distinct_chain_ids_confirmed") is not True
            or type(independence.get("configuration_overlap_count")) is not int
            or independence.get("configuration_overlap_count") != 0
            or independence.get("independence_basis")
            != "separate_streams_and_markov_chains_with_disjoint_configuration_lineage_reviewed"
            or independence.get("review_status") != "independently_reviewed"):
        raise ValueError("D06 reference-score chain independence declaration failed the frozen reader checks")

    discrepancy_bounds = np.asarray(discrepancy.get("multiplicative_scale_bounds_by_time"))
    expected_shape = (len(TIMES), 2)
    if (discrepancy_bounds.shape != expected_shape
            or discrepancy_bounds.dtype.kind not in "iuf"
            or not np.isfinite(discrepancy_bounds).all()
            or np.any(discrepancy_bounds[:, 0] <= 0.0)
            or np.any(discrepancy_bounds[:, 1] < discrepancy_bounds[:, 0])):
        raise ValueError("D06 model discrepancy bounds must be positive finite ordered 4-by-2 intervals")

    if union_mode:
        raw_boxes = confidence.get("statistical_scale_boxes_by_id")
        if (not isinstance(raw_boxes, list) or not raw_boxes
                or len(raw_boxes) > _MAX_F0_UNION_BOXES):
            raise ValueError(
                f"D06 F0 union must contain between 1 and {_MAX_F0_UNION_BOXES} ordered boxes"
            )
        statistical_boxes = []
        box_ids = []
        for item in raw_boxes:
            if not isinstance(item, dict) or set(item) != _F0_UNION_BOX_KEYS:
                raise ValueError("D06 F0 union box needs exactly box_id and statistical bounds")
            box_id = item.get("box_id")
            if not isinstance(box_id, str) or not box_id.strip():
                raise ValueError("D06 F0 union box IDs must be nonempty strings")
            bounds = np.asarray(item.get("statistical_scale_bounds_by_time"))
            if (bounds.shape != expected_shape or bounds.dtype.kind not in "iuf"
                    or not np.isfinite(bounds).all() or np.any(bounds[:, 0] <= 0.0)
                    or np.any(bounds[:, 1] < bounds[:, 0])):
                raise ValueError("D06 statistical F0 union bounds must be positive ordered 4-by-2 intervals")
            box_ids.append(box_id)
            statistical_boxes.append(bounds.astype(np.float64, copy=False))
        if len(set(box_ids)) != len(box_ids):
            raise ValueError("D06 F0 union box IDs must be unique")
    else:
        bounds = np.asarray(confidence.get("statistical_scale_bounds_by_time"))
        if (bounds.shape != expected_shape or bounds.dtype.kind not in "iuf"
                or not np.isfinite(bounds).all() or np.any(bounds[:, 0] <= 0.0)
                or np.any(bounds[:, 1] < bounds[:, 0])):
            raise ValueError("D06 statistical F0 bounds must be positive ordered 4-by-2 intervals")
        box_ids = ["single-joint-f0-box"]
        statistical_boxes = [bounds.astype(np.float64, copy=False)]

    combined_boxes = [
        multiply_positive_scale_intervals_outward(bounds, discrepancy_bounds)
        for bounds in statistical_boxes
    ]
    box_records = [
        {"box_id": box_id, "bounds_by_time": bounds}
        for box_id, bounds in zip(box_ids, combined_boxes)
    ]
    result = {
        "reference_id": reference_id,
        "reference_chain_id": reference_chain_id,
        "reference_snapshot_sha256": reference_sha,
        "d04_reference_validation_sha256": d04_reference_validation_sha256,
        "f0_scale_boxes_by_id": box_records,
        "f0_confidence_set_geometry": "finite_union_of_product_boxes" if union_mode
        else "single_product_box",
        "alpha_miss_upper_bound": float(alpha_miss),
        "confidence_set_sha256": expected_hashes["f0_confidence_set"],
        "model_discrepancy_sha256": expected_hashes["model_discrepancy_receipt"],
        "independence_receipt_sha256": expected_hashes["reference_score_independence_receipt"],
        "source_verification": verified,
        "review_scope_limitation": "bytes and declarations checked; reference coverage, box-union coverage, model validity, and chain independence still require scientific review",
    }
    if not union_mode:
        result["f0_scale_bounds_by_time"] = combined_boxes[0]
    return result


def _read_f0_box_numerical_error_receipt(
    snapshot: SourceByteSnapshot | None,
    *,
    expected_receipt_sha256: str,
    score_matrix_sha256: str,
    score_map_sha256_by_route: dict[str, str],
    confidence_set_sha256: str,
    model_discrepancy_sha256: str,
    independence_receipt_sha256: str,
    review_receipt_sha256: str,
    expected_absolute_error_scope: str = (
        "each_arm_each_paired_macroblock_score_uniform_over_combined_f0_box"
    ),
) -> dict[str, Any]:
    """Validate a numerical-error receipt uniform over the complete F0 box."""
    if not isinstance(snapshot, SourceByteSnapshot):
        raise ValueError("D06 F0-box IUT requires a captured uniform numerical-error receipt")
    verification = verify_source_snapshot(
        snapshot, {"numerical_error_receipt": expected_receipt_sha256},
    )
    if verification.get("status") != "verified":
        raise ValueError("D06 F0-box numerical-error receipt bytes are missing or hash-mismatched")
    receipt = read_json_object_snapshot(snapshot, source_name="numerical_error_receipt")
    if (set(receipt) != _F0_BOX_NUMERICAL_ERROR_KEYS
            or receipt.get("schema") != _F0_BOX_NUMERICAL_ERROR_SCHEMA):
        raise ValueError("D06 F0-box numerical-error receipt has an unsupported schema or field set")
    if (receipt.get("score_matrix_sha256") != score_matrix_sha256
            or receipt.get("score_map_sha256_by_route") != score_map_sha256_by_route
            or receipt.get("f0_confidence_set_sha256") != confidence_set_sha256
            or receipt.get("model_discrepancy_receipt_sha256") != model_discrepancy_sha256
            or receipt.get("reference_score_independence_receipt_sha256") != independence_receipt_sha256):
        raise ValueError("D06 F0-box numerical receipt is not bound to all score/reference sources")
    if receipt.get("absolute_error_scope") != expected_absolute_error_scope:
        raise ValueError("D06 epsilon_num must bound every arm/block score uniformly over the complete F0 set")
    epsilon_num = receipt.get("epsilon_num")
    if (not isinstance(epsilon_num, (int, float)) or isinstance(epsilon_num, bool)
            or not np.isfinite(epsilon_num) or epsilon_num < 0):
        raise ValueError("D06 F0-box epsilon_num must be finite and nonnegative")
    current_reader_sha = sha256(Path(__file__).read_bytes()).hexdigest()
    current_score_function_sha = sha256(
        Path(__file__).with_name("bounded_block_risk.py").read_bytes()
    ).hexdigest()
    current_robust_reducer_sha = sha256(
        Path(__file__).with_name("d06_reference_f0_robust.py").read_bytes()
    ).hexdigest()
    if receipt.get("score_reader_sha256") != current_reader_sha:
        raise ValueError("D06 F0-box numerical receipt names a different score reader")
    if receipt.get("score_function_sha256") != current_score_function_sha:
        raise ValueError("D06 F0-box numerical receipt names a different score function")
    if receipt.get("robust_reducer_sha256") != current_robust_reducer_sha:
        raise ValueError("D06 F0-box numerical receipt names a different robust reducer")
    if receipt.get("review_receipt_sha256") != review_receipt_sha256:
        raise ValueError("D06 F0-box numerical receipt is not bound to the paired-path review")
    return {
        "sha256": expected_receipt_sha256,
        "epsilon_num": float(epsilon_num),
        "source_verification": verification,
    }


def _abstention(status: str, reason: str, split_id: object, *,
                source_planned: int = 1, source_abstained: int = 1,
                source_failed: int = 0, source_valid: int = 0,
                planned_blocks: int | None = None) -> dict[str, Any]:
    return {
        "schema": "optimize-bounded-block-snapshot-read-v1",
        "status": status,
        "split_id": split_id if isinstance(split_id, str) else None,
        "reason": reason,
        "source_denominator": {
            "unit": "snapshot_source_file", "planned": source_planned,
            "valid": source_valid, "failed": source_failed,
            "abstained": source_abstained,
        },
        "block_denominator": {
            "unit": "paired_macroblock", "planned": planned_blocks,
            "valid": 0, "failed": 0, "abstained": planned_blocks,
        },
        "physical_score": None,
        "certified": False,
    }


def read_bounded_block_risk_snapshot(
    snapshot: SourceByteSnapshot,
    *,
    source_name: str,
    split_id: str,
    gamma_ps_lower: float | None = None,
    tv_bound_after_burn_in: float = 0.0,
    burn_in_blocks: int = 0,
    method: str = "corrected_markov_pseudo_gap_bernstein",
    expected_block_ids: list[int] | None = None,
) -> dict[str, Any]:
    """Parse one hash-matched D06 calibration NPZ from captured bytes.

    Expected NPZ keys are exact; IDs must be unique and increasing; arms and
    times must match the selected contract. A block-level optimization failure
    is permitted only through ``arm_failure_mask`` and is scored as loss 1 by
    the selected reducer. Malformed/nonfinite unfailed arms fail their whole
    paired macroblock. The function has no filesystem path fallback.
    """
    if not isinstance(snapshot, SourceByteSnapshot):
        return _abstention("ABSTAIN_INVALID_SNAPSHOT", "snapshot has the wrong type", split_id)
    if not isinstance(source_name, str) or not source_name.strip():
        return _abstention("ABSTAIN_SOURCE_NAME_MISSING", "source_name is required", split_id)
    if not isinstance(split_id, str) or not split_id.strip():
        return _abstention("ABSTAIN_SPLIT_ID_MISSING", "split_id is required", split_id)
    if method != "corrected_markov_pseudo_gap_bernstein":
        return _abstention(
            "ABSTAIN_METHOD_UNSUPPORTED",
            "D06 contract requires corrected Markov pseudo-gap Bernstein",
            split_id,
        )
    lowered = split_id.lower()
    if any(marker in lowered for marker in _CLOSED_SPLIT_MARKERS):
        return _abstention(
            "ABSTAIN_CLOSED_SPLIT",
            "D06 snapshot reader refuses gap, validation, holdout, sealed, and confirmation splits",
            split_id,
        )
    if "calibration" not in lowered:
        return _abstention(
            "ABSTAIN_NOT_CALIBRATION_SPLIT",
            "D06 snapshot reader requires an explicitly named calibration split",
            split_id,
        )

    try:
        payload = snapshot.read_bytes(source_name)
    except (ValueError, TypeError) as exc:
        return _abstention("ABSTAIN_SOURCE_UNAVAILABLE", str(exc), split_id)
    observed_sha256 = sha256(payload).hexdigest()
    if observed_sha256 != snapshot.expected_hashes.get(source_name):
        return _abstention(
            "ABSTAIN_SNAPSHOT_DIGEST_MISMATCH",
            "captured bytes no longer match the snapshot's expected source hash",
            split_id, source_failed=1, source_abstained=0,
        )

    try:
        validate_npz_payload(payload)
        with np.load(BytesIO(payload), allow_pickle=False) as archive:
            if set(archive.files) != _REQUIRED_ARRAYS:
                return _abstention(
                    "ABSTAIN_NPZ_SCHEMA_MISMATCH",
                    f"NPZ keys must be exactly {sorted(_REQUIRED_ARRAYS)}",
                    split_id, source_failed=1, source_abstained=0,
                )
            file_schema = str(archive["schema"].item())
            file_split_id = str(archive["split_id"].item())
            block_ids = np.array(archive["block_ids"], copy=True)
            arm_order = np.array(archive["arm_order"], copy=True)
            times = np.array(archive["times"], copy=True)
            q_values = np.array(archive["q_by_block_arm_time"], copy=True)
            failures = np.array(archive["arm_failure_mask"], copy=True)
    except (OSError, ValueError, KeyError, EOFError) as exc:
        return _abstention(
            "ABSTAIN_NPZ_PARSE_FAILED", f"NPZ parse failed: {type(exc).__name__}",
            split_id, source_failed=1, source_abstained=0,
        )

    if file_schema != SCHEMA:
        return _abstention(
            "ABSTAIN_NPZ_SCHEMA_MISMATCH", "NPZ schema does not match the selected reader",
            split_id, source_failed=1, source_abstained=0,
        )
    if file_split_id != split_id:
        return _abstention(
            "ABSTAIN_SPLIT_ID_MISMATCH", "NPZ split_id differs from the caller's frozen split",
            split_id, source_failed=1, source_abstained=0,
        )
    if arm_order.ndim != 1 or arm_order.tolist() != list(ARMS):
        return _abstention(
            "ABSTAIN_ARM_ORDER_MISMATCH", "NPZ arm order differs from the selected paired contract",
            split_id, source_failed=1, source_abstained=0,
        )
    if times.ndim != 1 or times.dtype.kind not in "iu" or times.tolist() != list(TIMES):
        return _abstention(
            "ABSTAIN_TIME_ORDER_MISMATCH", "NPZ times must be the ordered selected points (2,3,4,5)",
            split_id, source_failed=1, source_abstained=0,
        )
    if (block_ids.ndim != 1 or block_ids.dtype.kind not in "iu"
            or block_ids.size < 2 or np.unique(block_ids).size != block_ids.size
            or (block_ids.dtype.kind == "u"
                and np.any(block_ids > np.iinfo(np.int64).max))
            or np.any(block_ids[1:] <= block_ids[:-1])):
        return _abstention(
            "ABSTAIN_BLOCK_ID_ORDER", "block IDs must be unique and strictly increasing integers",
            split_id, source_failed=1, source_abstained=0,
        )
    if expected_block_ids is not None:
        if (not isinstance(expected_block_ids, list) or len(expected_block_ids) < 2
                or any(type(value) is not int or value < 0 for value in expected_block_ids)
                or any(a >= b for a, b in zip(expected_block_ids, expected_block_ids[1:]))
                or block_ids.tolist() != expected_block_ids):
            result = _abstention(
                "ABSTAIN_BLOCK_PLAN_MISMATCH",
                "observed q-matrix IDs must equal the independently captured RunSpec plan",
                split_id, source_failed=1, source_abstained=0,
                planned_blocks=len(expected_block_ids)
                if isinstance(expected_block_ids, list) else None,
            )
            if isinstance(expected_block_ids, list) and block_ids.ndim == 1:
                observed_ids = block_ids.astype(np.int64).tolist()
                expected_set = set(expected_block_ids)
                observed_set = set(observed_ids)
                result["block_plan_mismatch"] = {
                    "planned_id_count": len(expected_block_ids),
                    "observed_id_count": len(observed_ids),
                    "missing_count": len(expected_set - observed_set),
                    "unexpected_count": len(observed_set - expected_set),
                    "missing_examples": sorted(expected_set - observed_set)[:10],
                    "unexpected_examples": sorted(observed_set - expected_set)[:10],
                }
            return result

    n_blocks = int(block_ids.size)
    if (q_values.ndim != 3 or q_values.shape != (n_blocks, len(ARMS), len(TIMES))
            or q_values.dtype.kind not in "iuf"):
        return _abstention(
            "ABSTAIN_Q_SHAPE", "q array must have shape (blocks, 3 arms, 4 ordered times)",
            split_id, source_failed=1, source_abstained=0, planned_blocks=n_blocks,
        )
    if failures.dtype.kind != "b" or failures.shape != (n_blocks, len(ARMS)):
        return _abstention(
            "ABSTAIN_FAILURE_MASK", "arm failure mask must be boolean with shape (blocks, 3 arms)",
            split_id, source_failed=1, source_abstained=0, planned_blocks=n_blocks,
        )

    try:
        values = _exact_float64_array(q_values)
    except (TypeError, ValueError, OverflowError, FloatingPointError) as exc:
        return _abstention(
            "ABSTAIN_Q_NUMERIC_CONVERSION", str(exc),
            split_id, source_failed=1, source_abstained=0, planned_blocks=n_blocks,
        )
    scores = np.full((n_blocks, len(ARMS)), np.nan, dtype=np.float64)
    valid_blocks = np.zeros(n_blocks, dtype=bool)
    for index in range(n_blocks):
        try:
            scores[index] = bounded_block_scores(
                values[index:index + 1], arm_failure_mask=failures[index:index + 1]
            )[0]
            valid_blocks[index] = True
        except (TypeError, ValueError, OverflowError, FloatingPointError):
            continue

    n_valid = int(np.count_nonzero(valid_blocks))
    n_failed = n_blocks - n_valid
    denominator = {
        "unit": "paired_macroblock", "planned": n_blocks,
        "valid": n_valid, "failed": n_failed, "abstained": 0,
    }
    if n_failed:
        return {
            "schema": "optimize-bounded-block-snapshot-read-v1",
            "status": "ABSTAIN_INVALID_PAIRED_BLOCKS",
            "split_id": split_id,
            "reason": "one or more paired macroblocks contain invalid q values outside declared failed arms",
            "source_sha256": observed_sha256,
            "source_read_mode": "immutable_snapshot",
            "source_denominator": {
                "unit": "snapshot_source_file", "planned": 1,
                "valid": 1, "failed": 0, "abstained": 0,
            },
            "block_denominator": denominator,
            "invalid_block_ids": block_ids[~valid_blocks].astype(int).tolist(),
            "physical_score": None,
            "certified": False,
        }

    try:
        decision = bounded_block_risk_markov_decision(
            scores,
            gamma_ps_lower=gamma_ps_lower,
            tv_bound_after_burn_in=tv_bound_after_burn_in,
            burn_in_blocks=burn_in_blocks,
            arm_failure_mask=failures,
        )
    except (TypeError, ValueError, OverflowError, FloatingPointError) as exc:
        result = _abstention(
            "ABSTAIN_MARKOV_PARAMETERS_INVALID",
            f"Markov decision inputs are invalid: {type(exc).__name__}",
            split_id,
            source_planned=1,
            source_abstained=0,
            source_valid=1,
            planned_blocks=n_blocks,
        )
        result["source_sha256"] = observed_sha256
        result["source_read_mode"] = "immutable_snapshot"
        result["block_denominator"] = {
            "unit": "paired_macroblock", "planned": n_blocks,
            "valid": 0, "failed": 0, "abstained": n_blocks,
        }
        return result
    score_matrix_sha256 = sha256(np.ascontiguousarray(scores).tobytes()).hexdigest()
    failure_counts = {
        arm: int(np.count_nonzero(failures[:, index]))
        for index, arm in enumerate(ARMS)
    }
    failed_arm_runs = sum(failure_counts.values())
    return {
        "schema": "optimize-bounded-block-snapshot-read-v1",
        "status": "ARRAY_REDUCED_NOT_CERTIFIED",
        "split_id": split_id,
        "source_name": source_name,
        "source_sha256": observed_sha256,
        "source_read_mode": "immutable_snapshot",
        "arm_order": list(ARMS),
        "times": list(TIMES),
        "block_ids": block_ids.astype(int).tolist(),
        # Kept only inside the in-memory transaction for robust-reference
        # reduction; it is omitted from the public reader summary.
        "q_snapshot": values,
        "block_scores": scores.tolist(),
        "arm_failure_mask": failures.tolist(),
        "block_scores_sha256": score_matrix_sha256,
        "arm_failure_counts": failure_counts,
        "source_denominator": {
            "unit": "snapshot_source_file", "planned": 1,
            "valid": 1, "failed": 0, "abstained": 0,
        },
        "block_denominator": denominator,
        "assigned_arm_run_denominator": {
            "unit": "assigned_solver_arm_run", "planned": n_blocks * len(ARMS),
            "valid": n_blocks * len(ARMS) - failed_arm_runs,
            "failed": failed_arm_runs, "abstained": 0,
        },
        "decision": decision,
        "physical_score": None,
        "certified": False,
        "text_flow": [
            "explicit calibration split + captured NPZ bytes",
            "schema/order/ID preflight -> q(block, arm, t=2,3,4,5)",
            "declared failed arms -> bounded loss 1; invalid unfailed values -> block failure",
            "paired block score matrix -> corrected Markov pseudo-gap Bernstein reducer -> conditional diagnostic only",
        ],
        "limitations": [
            "does not launch trainable-W, SLSQP, or Chebyshev solvers",
            "does not prove macroblock independence, gamma_ps, burn-in, or TV bounds",
            "does not generate or validate D04 E-chain reference uncertainty",
            "does not produce a physical score or certification",
        ],
    }


def _reader_summary(parsed: dict[str, dict[str, Any]]) -> dict[str, Any]:
    summary = {}
    for route, item in parsed.items():
        decision = item.get("decision", {})
        bounds = decision.get("bounds") if isinstance(decision, dict) else None
        comparisons = decision.get("comparisons") if isinstance(decision, dict) else None
        summary[route] = {
            "status": item.get("status"),
            "source_read_mode": item.get("source_read_mode"),
            "source_sha256": item.get("source_sha256"),
            "block_scores_sha256": item.get("block_scores_sha256"),
            "block_denominator": item.get("block_denominator"),
            "assigned_arm_run_denominator": item.get("assigned_arm_run_denominator"),
            "decision_status": decision.get("status") if isinstance(decision, dict) else None,
            "dependence_method": decision.get("dependence_method") if isinstance(decision, dict) else None,
            "gamma_ps_lower_assumed": decision.get("gamma_ps_lower_assumed") if isinstance(decision, dict) else None,
            "tv_bound_after_burn_in": decision.get("tv_bound_after_burn_in") if isinstance(decision, dict) else None,
            "burn_in_blocks": decision.get("burn_in_blocks_excluded_from_scored_denominator") if isinstance(decision, dict) else None,
            "trainable_w_lower_bound": (
                bounds.get("trainable_w_mean", {}).get("lower_bound")
                if isinstance(bounds, dict) and isinstance(bounds.get("trainable_w_mean"), dict)
                else None
            ),
            "comparison_lower_bounds": {
                name: row.get("lower_bound")
                for name, row in comparisons.items()
                if isinstance(row, dict)
            } if isinstance(comparisons, dict) else None,
        }
    return summary


def _read_d06_plan_and_terminal_ledger(
    envelopes: dict[str, Any],
    hashes_by_route: dict[str, Any],
    snapshots_by_route: dict[str, Any],
    routes: tuple[str, ...],
    *,
    expected_run_spec_sha256: str,
) -> dict[str, Any]:
    """Bind q rows to the frozen plan and cross-check per-arm terminal states.

    The RunSpec bytes are the independent left table. The cost ledger supplies
    a structural terminal-state map; its failure labels remain unauthenticated
    claims until their event sources and review are independently established.
    """
    plan_payloads: list[bytes] = []
    terminal_payloads: list[bytes] = []
    for route in routes:
        snapshot = snapshots_by_route.get(route)
        if not isinstance(snapshot, SourceByteSnapshot):
            raise ValueError(f"{route}: D06 plan join requires a captured immutable snapshot")
        hashes = hashes_by_route.get(route)
        if not isinstance(hashes, dict):
            raise ValueError(f"{route}: D06 source hash map is missing")
        for name, payloads in (("manifest", plan_payloads), ("cost_ledger", terminal_payloads)):
            payload = snapshot.read_bytes(name)
            expected = hashes.get(name)
            if (not isinstance(expected, str)
                    or sha256(payload).hexdigest() != expected
                    or snapshot.expected_hashes.get(name) != expected):
                raise ValueError(f"{route}: {name} bytes are not bound by the route source map")
            payloads.append(payload)

    if (len(set(plan_payloads)) != 1 or len(set(terminal_payloads)) != 1
            or len(plan_payloads) != len(routes) or len(terminal_payloads) != len(routes)):
        raise ValueError("paired routes must share one RunSpec and one terminal ledger")
    plan_payload = plan_payloads[0]
    plan_hash = sha256(plan_payload).hexdigest()
    if plan_hash != expected_run_spec_sha256:
        raise ValueError("captured D06 RunSpec bytes differ from the externally frozen hash")
    first_snapshot = snapshots_by_route[routes[0]]
    plan = read_json_object_snapshot(first_snapshot, source_name="manifest")
    if set(plan) != _D06_RUN_SPEC_KEYS or plan.get("schema") != _D06_RUN_SPEC_SCHEMA:
        raise ValueError("D06 manifest must be the exact frozen RunSpec schema")
    ids = plan.get("planned_block_ids")
    if (not isinstance(ids, list) or len(ids) < 2
            or any(type(value) is not int or value < 0 for value in ids)
            or any(left >= right for left, right in zip(ids, ids[1:]))):
        raise ValueError("RunSpec planned_block_ids must be unique ordered nonnegative integers")
    if (not isinstance(plan.get("split_id"), str) or not plan["split_id"].strip()
            or plan.get("arm_order") != list(ARMS)
            or plan.get("times") != list(TIMES)
            or type(plan.get("block_length_configurations")) is not int
            or plan["block_length_configurations"] != 5
            or plan.get("comparison_family") != _D06_COMPARISON_FAMILY):
        raise ValueError("RunSpec split, arm/time order, block length, or comparisons differ from D06")
    seed_plan_sha256 = plan.get("seed_plan_sha256")
    if (not isinstance(seed_plan_sha256, str)
            or re.fullmatch(r"[0-9a-f]{64}", seed_plan_sha256) is None):
        raise ValueError("RunSpec seed_plan_sha256 must be a lowercase SHA-256")
    for route in routes:
        chain = envelopes[route].get("chain") if isinstance(envelopes[route], dict) else None
        if (not isinstance(chain, dict) or chain.get("split_id") != plan["split_id"]
                or chain.get("manifest_sha256") != plan_hash):
            raise ValueError(f"{route}: envelope split/manifest differs from the captured RunSpec")

    terminal_payload = terminal_payloads[0]
    terminal_hash = sha256(terminal_payload).hexdigest()
    terminal = read_json_object_snapshot(first_snapshot, source_name="cost_ledger")
    expected_terminal_fields = {
        "schema", "planned_block_ids", "input_manifest_sha256",
        "seed_plan_sha256", "arms",
    }
    if set(terminal) != expected_terminal_fields:
        raise ValueError("D06 terminal ledger keys do not match the frozen source contract")
    expected_string_ids = [str(value) for value in ids]
    if (terminal.get("planned_block_ids") != expected_string_ids
            or terminal.get("input_manifest_sha256") != plan_hash
            or terminal.get("seed_plan_sha256") != seed_plan_sha256):
        raise ValueError("D06 terminal ledger plan/root differs from the captured RunSpec")

    from .paired_cost_accounting import ARMS as COST_ARMS
    from .paired_cost_accounting import summarize_paired_cost_ledger

    cost_summary = summarize_paired_cost_ledger(terminal)
    if cost_summary.get("status") not in {
        "COST_LEDGER_COMPLETE", "ABSTAIN_COST_LEDGER_INCOMPLETE",
    }:
        raise ValueError("D06 terminal ledger is incomplete or internally inconsistent")
    q_arm_by_cost_arm = {
        "trainable_W": "trainable_w",
        "same_budget_SLSQP": "same_budget_slsqp",
        "fixed_degree4_Chebyshev": "degree4_chebyshev",
    }
    expected_failures = np.zeros((len(ids), len(ARMS)), dtype=bool)
    q_arm_index = {arm: index for index, arm in enumerate(ARMS)}
    terminal_denominator_by_arm = {}
    unresolved_total = 0
    unverified_failure_total = 0
    for cost_arm in COST_ARMS:
        q_arm = q_arm_by_cost_arm[cost_arm]
        rows = terminal["arms"][cost_arm]["blocks"]
        by_id = {row["block_id"]: row["status"] for row in rows}
        if not set(by_id).issubset(expected_string_ids):
            raise ValueError(f"{cost_arm}: terminal ledger contains IDs outside the RunSpec plan")
        counts = {"valid": 0, "failed": 0, "abstained": 0, "missing": 0}
        for row_index, block_id in enumerate(expected_string_ids):
            status = by_id.get(block_id)
            if status not in {"valid", "failed", "abstained", None}:
                raise ValueError(f"{cost_arm}/{block_id}: unsupported terminal status")
            if status is None:
                counts["missing"] += 1
            else:
                counts[status] += 1
            expected_failures[row_index, q_arm_index[q_arm]] = status == "failed"
        arm_unverified_failures = counts["failed"]
        arm_unresolved = counts["abstained"] + counts["missing"] + arm_unverified_failures
        terminal_denominator_by_arm[q_arm] = {
            "planned": len(ids),
            "valid": counts["valid"],
            "failed": 0,
            "cost_ledger_failed_claims": arm_unverified_failures,
            "unresolved": arm_unresolved,
        }
        unresolved_total += arm_unresolved
        unverified_failure_total += arm_unverified_failures

    planned_total = len(ids) * len(ARMS)
    terminal_denominator = {
        "unit": "planned_block_by_arm",
        "planned": planned_total,
        "valid": sum(row["valid"] for row in terminal_denominator_by_arm.values()),
        "failed": 0,
        "cost_ledger_failed_claims": unverified_failure_total,
        "unresolved": unresolved_total,
    }

    return {
        "planned_block_ids": ids,
        "expected_failure_mask": expected_failures,
        "run_spec_sha256": plan_hash,
        "terminal_ledger_sha256": terminal_hash,
        "planned": len(ids),
        "terminal_denominator_by_arm": terminal_denominator_by_arm,
        "terminal_denominator": terminal_denominator,
        "ready": unresolved_total == 0,
        "failure_authority_authenticated": False,
        "cost_summary": cost_summary,
    }


def _read_markov_receipts(
    envelopes: dict[str, Any],
    hashes_by_route: dict[str, Any],
    snapshots_by_route: dict[str, Any],
    readers_by_route: dict[str, dict[str, Any]],
    routes: tuple[str, ...],
) -> tuple[dict[str, Any] | None, dict[str, int], list[str]]:
    """Parse the exact chain/gap/TV receipt bytes used for the Markov bound."""
    specs = {
        "block_chain_receipt": (
            _BLOCK_CHAIN_RECEIPT_SCHEMA,
            {
                "schema", "chain_id", "split_id", "state_unit",
                "block_length_configurations", "block_ids", "arm_order", "times",
                "review_receipt_sha256",
            },
        ),
        "gamma_ps_receipt": (
            _GAP_RECEIPT_SCHEMA,
            {"schema", "chain_id", "split_id", "gamma_ps_lower", "review_receipt_sha256"},
        ),
        "initial_law_tv_receipt": (
            _TV_RECEIPT_SCHEMA,
            {"schema", "chain_id", "split_id", "tv_bound_after_burn_in",
             "burn_in_unit", "burn_in_blocks", "review_receipt_sha256"},
        ),
    }
    states: dict[str, str] = {}
    records: dict[str, dict[str, Any]] = {}
    reasons: list[str] = []

    for name, (schema, required_keys) in specs.items():
        payloads: list[bytes] = []
        missing_states: list[str] = []
        for route in routes:
            snapshot = snapshots_by_route.get(route)
            try:
                if not isinstance(snapshot, SourceByteSnapshot):
                    raise ValueError("invalid source snapshot")
                payload = snapshot.read_bytes(name)
            except (TypeError, ValueError):
                entry = (snapshot.capture_entries.get(name)
                         if isinstance(snapshot, SourceByteSnapshot) else None)
                missing_states.append(
                    entry.get("status", "abstained") if isinstance(entry, Mapping) else "abstained"
                )
                continue
            expected_hashes = hashes_by_route.get(route)
            expected_hash = (expected_hashes.get(name)
                             if isinstance(expected_hashes, dict) else None)
            if not isinstance(expected_hash, str) or sha256(payload).hexdigest() != expected_hash:
                missing_states.append("failed")
                continue
            payloads.append(payload)
        if missing_states:
            states[name] = "failed" if "failed" in missing_states else "abstained"
            reasons.append(f"{name}: a required route snapshot is missing or hash-mismatched")
            continue
        if len(payloads) != len(routes) or any(item != payloads[0] for item in payloads[1:]):
            states[name] = "failed"
            reasons.append(f"{name}: paired routes did not capture identical receipt bytes")
            continue
        try:
            record = json.loads(payloads[0])
        except (UnicodeDecodeError, json.JSONDecodeError):
            states[name] = "failed"
            reasons.append(f"{name}: captured receipt is not valid JSON")
            continue
        if (not isinstance(record, dict) or set(record) != required_keys
                or record.get("schema") != schema):
            states[name] = "failed"
            reasons.append(f"{name}: captured receipt schema or exact key set is invalid")
            continue
        states[name] = "valid"
        records[name] = record

    def fail(name: str, message: str) -> None:
        states[name] = "failed"
        reasons.append(f"{name}: {message}")

    if len(records) == len(specs):
        chain_receipt = records["block_chain_receipt"]
        gamma_receipt = records["gamma_ps_receipt"]
        tv_receipt = records["initial_law_tv_receipt"]
        first_envelope = envelopes.get(routes[0])
        first_chain = first_envelope.get("chain") if isinstance(first_envelope, dict) else None
        first_review = first_envelope.get("review") if isinstance(first_envelope, dict) else None
        first_hashes = hashes_by_route.get(routes[0])
        expected_chain_id = first_chain.get("chain_id") if isinstance(first_chain, dict) else None
        expected_split_id = first_chain.get("split_id") if isinstance(first_chain, dict) else None
        expected_state_unit = first_chain.get("state_unit") if isinstance(first_chain, dict) else None
        expected_review_sha = first_review.get("receipt_sha256") if isinstance(first_review, dict) else None
        expected_block_ids = readers_by_route.get(routes[0], {}).get("block_ids")

        expected_declarations = {}
        for route in routes:
            envelope = envelopes.get(route)
            chain = envelope.get("chain") if isinstance(envelope, dict) else None
            dependence = envelope.get("dependence") if isinstance(envelope, dict) else None
            burn = dependence.get("burn_in") if isinstance(dependence, dict) else None
            review = envelope.get("review") if isinstance(envelope, dict) else None
            hashes = hashes_by_route.get(route)
            expected_declarations[route] = {
                "chain_id": chain.get("chain_id") if isinstance(chain, dict) else None,
                "split_id": chain.get("split_id") if isinstance(chain, dict) else None,
                "state_unit": chain.get("state_unit") if isinstance(chain, dict) else None,
                "gamma_ps_lower": dependence.get("gamma_ps_lower") if isinstance(dependence, dict) else None,
                "tv_bound_after_burn_in": dependence.get("tv_bound_after_burn_in") if isinstance(dependence, dict) else None,
                "burn_in_unit": burn.get("unit") if isinstance(burn, dict) else None,
                "burn_in_blocks": burn.get("count") if isinstance(burn, dict) else None,
                "review_receipt_sha256": review.get("receipt_sha256") if isinstance(review, dict) else None,
                "source_review_receipt_sha256": hashes.get("review_receipt") if isinstance(hashes, dict) else None,
            }
        declarations = list(expected_declarations.values())
        if any(item != declarations[0] for item in declarations[1:]):
            fail("block_chain_receipt", "route envelope declarations are not identical")
        declared = declarations[0]

        for name, receipt in (("block_chain_receipt", chain_receipt),
                              ("gamma_ps_receipt", gamma_receipt),
                              ("initial_law_tv_receipt", tv_receipt)):
            if (receipt.get("chain_id"), receipt.get("split_id"),
                    receipt.get("review_receipt_sha256")) != (
                    expected_chain_id, expected_split_id, expected_review_sha):
                fail(name, "chain, split, or review receipt link differs from the envelope")
            if receipt.get("review_receipt_sha256") != declared["source_review_receipt_sha256"]:
                fail(name, "review receipt digest differs from the route source map")

        if chain_receipt.get("state_unit") != expected_state_unit:
            fail("block_chain_receipt", "state unit differs from the envelope")
        if (type(chain_receipt.get("block_length_configurations")) is not int
                or chain_receipt.get("block_length_configurations") != 5):
            fail("block_chain_receipt", "block length must be the selected five configurations")
        if chain_receipt.get("block_ids") != expected_block_ids:
            fail("block_chain_receipt", "captured block IDs differ from the parsed q matrix")
        if chain_receipt.get("arm_order") != list(ARMS) or chain_receipt.get("times") != list(TIMES):
            fail("block_chain_receipt", "arm/time order differs from the fixed D06 map")

        gamma = gamma_receipt.get("gamma_ps_lower")
        if (not isinstance(gamma, (int, float)) or isinstance(gamma, bool)
                or not np.isfinite(gamma) or not 0 < gamma <= 1
                or gamma != declared["gamma_ps_lower"]):
            fail("gamma_ps_receipt", "gamma_ps lower bound is invalid or differs from the envelope")

        tv = tv_receipt.get("tv_bound_after_burn_in")
        burn_count = tv_receipt.get("burn_in_blocks")
        if (not isinstance(tv, (int, float)) or isinstance(tv, bool)
                or not np.isfinite(tv) or not 0 <= tv < 0.05
                or tv != declared["tv_bound_after_burn_in"]):
            fail("initial_law_tv_receipt", "TV bound is invalid or differs from the envelope")
        if (type(burn_count) is not int or burn_count < 0
                or tv_receipt.get("burn_in_unit") != "paired macroblock"
                or burn_count != declared["burn_in_blocks"]
                or tv_receipt.get("burn_in_unit") != declared["burn_in_unit"]):
            fail("initial_law_tv_receipt", "burn-in unit/count differs from the envelope")

    denominator = {
        "unit": "D06_markov_receipt", "planned": len(specs),
        "valid": sum(value == "valid" for value in states.values()),
        "failed": sum(value == "failed" for value in states.values()),
        "abstained": sum(value == "abstained" for value in states.values()),
    }
    params = None
    if not reasons and len(records) == len(specs):
        params = {
            "gamma_ps_lower": records["gamma_ps_receipt"]["gamma_ps_lower"],
            "tv_bound_after_burn_in": records["initial_law_tv_receipt"]["tv_bound_after_burn_in"],
            "burn_in_blocks": records["initial_law_tv_receipt"]["burn_in_blocks"],
            "burn_in_unit": records["initial_law_tv_receipt"]["burn_in_unit"],
        }
    return params, denominator, reasons


def apply_bounded_block_risk_snapshot_gate(
    run_state: object,
    envelopes: object,
    receipt: object,
    *,
    required_source_hashes_by_envelope: object,
    source_snapshots_by_envelope: object,
    expected_run_spec_sha256: str | None = None,
    method: str = "corrected_markov_pseudo_gap_bernstein",
    decision_mode: str = "simultaneous",
) -> dict[str, Any]:
    """Read paired q arrays, reconcile denominators, then call the D06 gate.

    All three routes must parse the same shared score-matrix bytes and produce
    identical block IDs/scores. The receipt macroblock and assigned-arm counts
    must equal the parser's observed counts. The downstream adapter still
    checks the independent evidence/source bytes and can advance only to
    ``draft``; it does not certify the bound or its assumptions. ``decision_mode``
    may select the point-reference IUT or the separate F0-box robust IUT. The
    latter additionally binds the validated D04 stage, joint reference set,
    model-discrepancy envelope, reviewed chain-independence declaration, and a
    numerical-error receipt uniform over the combined reference box.
    """
    from .evidence_adapter import (
        _D06_F0_BOX_IUT_SOURCE_KEYS, _D06_IUT_SOURCE_KEYS,
        _D06_ROUTES, _D06_SOURCE_KEYS,
        apply_optimize_bounded_block_risk_gate,
    )

    stage = "statistical"
    if (not hasattr(run_state, "status") or stage not in run_state.status
            or not hasattr(run_state, "summary") or not hasattr(run_state, "abstain")):
        raise ValueError("run_state must provide the statistical stage and abstain method")
    if run_state.status[stage] != "not_run":
        return {
            "status": "ABSTAIN_RUNSTATE_STAGE_ALREADY_USED",
            "reasons": [f"{stage} is already {run_state.status[stage]}"],
            "run_state": run_state.summary(), "certified": False,
            "physical_score": None,
        }

    budget_summary: dict[str, Any] | None = None

    def abstain(reason: str, *, route_denominator: dict[str, Any] | None = None,
                planned_block_join: dict[str, Any] | None = None):
        run_state.abstain(stage, reason)
        result = {
            "status": "ABSTAIN_OPTIMIZE_D06_SNAPSHOT_READER",
            "decision_mode": decision_mode,
            "reasons": [reason], "run_state": run_state.summary(),
            "certified": False, "physical_score": None,
        }
        if route_denominator is not None:
            result["reader_route_denominator"] = route_denominator
        if planned_block_join is not None:
            result["planned_block_join"] = planned_block_join
        if budget_summary is not None:
            result["budget_receipt_summary"] = budget_summary
        return result

    if (not isinstance(expected_run_spec_sha256, str)
            or re.fullmatch(r"[0-9a-f]{64}", expected_run_spec_sha256) is None):
        return abstain("D06 snapshot reader requires the expected frozen RunSpec SHA-256")

    if decision_mode not in ("simultaneous", "iut", "f0_box_iut"):
        return abstain("D06 decision_mode must be 'simultaneous', 'iut', or 'f0_box_iut'")
    required_source_keys = {
        "simultaneous": _D06_SOURCE_KEYS,
        "iut": _D06_IUT_SOURCE_KEYS,
        "f0_box_iut": _D06_F0_BOX_IUT_SOURCE_KEYS,
    }[decision_mode]

    def reader_denominator(parsed: dict[str, dict[str, Any]]) -> dict[str, Any]:
        return {
            name: {
                "planned": 1,
                "valid": int(item.get("status") == "ARRAY_REDUCED_NOT_CERTIFIED"),
                "failed": int(item.get("source_denominator", {}).get("failed", 0) > 0),
                "abstained": int(item.get("source_denominator", {}).get("abstained", 0) > 0),
            }
            for name, item in parsed.items()
        }

    for prerequisite in ("operator", "reference", "numerical"):
        if run_state.status.get(prerequisite) != "validated":
            return abstain(f"upstream {prerequisite} stage must be validated before D06 source reading")
    if (not isinstance(envelopes, dict) or set(envelopes) != set(_D06_ROUTES)
            or not isinstance(source_snapshots_by_envelope, dict)
            or set(source_snapshots_by_envelope) != set(_D06_ROUTES)
            or not isinstance(required_source_hashes_by_envelope, dict)
            or set(required_source_hashes_by_envelope) != set(_D06_ROUTES)):
        return abstain("D06 snapshot reader requires exactly the three selected paired routes")

    expected_shared_hashes = {}
    for route in _D06_ROUTES:
        hashes = required_source_hashes_by_envelope[route]
        if not isinstance(hashes, dict) or set(hashes) != required_source_keys:
            return abstain(f"{route}: D06 source-hash map is incomplete or contains unexpected names")
    for name in ("manifest", "score_matrix", "block_chain_receipt",
                 "gamma_ps_receipt", "initial_law_tv_receipt", "budget_receipt"):
        values = {
            required_source_hashes_by_envelope[route].get(name)
            if isinstance(required_source_hashes_by_envelope[route], dict) else None
            for route in _D06_ROUTES
        }
        if len(values) != 1:
            return abstain(f"D06 {name} source hash must be shared across all paired routes")
        expected_shared_hashes[name] = next(iter(values))
    if decision_mode == "iut":
        values = {
            required_source_hashes_by_envelope[route].get("numerical_error_receipt")
            for route in _D06_ROUTES
        }
        if len(values) != 1:
            return abstain("D06 IUT numerical-error receipt hash must be shared across all paired routes")
        expected_shared_hashes["numerical_error_receipt"] = next(iter(values))
    elif decision_mode == "f0_box_iut":
        for name in (
            "numerical_error_receipt", "f0_reference", "f0_confidence_set",
            "model_discrepancy_receipt", "reference_score_independence_receipt",
        ):
            values = {
                required_source_hashes_by_envelope[route].get(name)
                for route in _D06_ROUTES
            }
            if len(values) != 1:
                return abstain(f"D06 F0-box {name} source hash must be shared across all paired routes")
            expected_shared_hashes[name] = next(iter(values))
        for name in (
            "f0_reference", "f0_confidence_set", "model_discrepancy_receipt",
            "reference_score_independence_receipt", "numerical_error_receipt",
        ):
            try:
                captured = [source_snapshots_by_envelope[route].read_bytes(name)
                            for route in _D06_ROUTES]
            except (AttributeError, TypeError, ValueError):
                return abstain(f"D06 F0-box {name} is absent from one immutable route snapshot")
            if len(set(captured)) != 1:
                return abstain(f"D06 F0-box {name} bytes differ across paired route snapshots")

    try:
        plan_binding = _read_d06_plan_and_terminal_ledger(
            envelopes, required_source_hashes_by_envelope,
            source_snapshots_by_envelope, _D06_ROUTES,
            expected_run_spec_sha256=expected_run_spec_sha256,
        )
    except (TypeError, ValueError, KeyError, OverflowError) as exc:
        return abstain(f"D06 frozen plan/terminal join failed: {exc}")
    if not plan_binding["ready"]:
        denominator = plan_binding["terminal_denominator"]
        if denominator["cost_ledger_failed_claims"]:
            reason = (
                "D06 cost ledger contains solver-failure labels without independent event authority; "
                "those planned arm-blocks remain unresolved"
            )
        else:
            reason = "D06 terminal ledger has missing or unresolved planned arm-block rows"
        plan_diagnostic = {
            "status": "ABSTAIN_TERMINAL_LEDGER_UNRESOLVED",
            "run_spec_sha256": plan_binding["run_spec_sha256"],
            "terminal_ledger_sha256": plan_binding["terminal_ledger_sha256"],
            "denominator": denominator,
            "by_arm": plan_binding["terminal_denominator_by_arm"],
            "failure_authority_authenticated": False,
        }
        return abstain(reason, planned_block_join=plan_diagnostic)

    dependence_records = {}
    for route in _D06_ROUTES:
        envelope = envelopes[route]
        dependence = envelope.get("dependence") if isinstance(envelope, dict) else None
        burn_in = dependence.get("burn_in") if isinstance(dependence, dict) else None
        dependence_records[route] = {
            "gamma_ps_lower": dependence.get("gamma_ps_lower") if isinstance(dependence, dict) else None,
            "tv_bound_after_burn_in": (
                dependence.get("tv_bound_after_burn_in") if isinstance(dependence, dict) else None
            ),
            "burn_in_blocks": burn_in.get("count") if isinstance(burn_in, dict) else None,
            "burn_in_unit": burn_in.get("unit") if isinstance(burn_in, dict) else None,
        }
    if len({json.dumps(value, sort_keys=True) for value in dependence_records.values()}) != 1:
        return abstain("D06 envelopes do not provide one shared Markov gap, TV, and burn-in configuration")
    dependence = next(iter(dependence_records.values()))
    if dependence["burn_in_unit"] != "paired macroblock":
        return abstain("D06 source reader requires burn-in to be counted in paired macroblocks")
    if method != "corrected_markov_pseudo_gap_bernstein":
        return abstain("D06 source reader only supports the selected corrected Markov bound")

    parsed: dict[str, dict[str, Any]] = {}
    for route in _D06_ROUTES:
        envelope = envelopes[route]
        chain = envelope.get("chain") if isinstance(envelope, dict) else None
        split_id = chain.get("split_id") if isinstance(chain, dict) else None
        result = read_bounded_block_risk_snapshot(
            source_snapshots_by_envelope[route],
            source_name="score_matrix", split_id=split_id,
            gamma_ps_lower=dependence["gamma_ps_lower"],
            tv_bound_after_burn_in=dependence["tv_bound_after_burn_in"],
            burn_in_blocks=dependence["burn_in_blocks"],
            method=method,
            expected_block_ids=plan_binding["planned_block_ids"],
        )
        parsed[route] = result
        if result.get("status") != "ARRAY_REDUCED_NOT_CERTIFIED":
            plan_diagnostic = None
            if result.get("status") == "ABSTAIN_BLOCK_PLAN_MISMATCH":
                plan_diagnostic = {
                    "status": "ABSTAIN_Q_MATRIX_PLAN_MISMATCH",
                    "run_spec_sha256": plan_binding["run_spec_sha256"],
                    "terminal_ledger_sha256": plan_binding["terminal_ledger_sha256"],
                    "denominator": {
                        "unit": "planned_block_by_arm",
                        "planned": plan_binding["planned"] * len(ARMS),
                        "valid": 0, "failed": 0,
                        "cost_ledger_failed_claims": 0,
                        "unresolved": plan_binding["planned"] * len(ARMS),
                    },
                    "terminal_by_arm": plan_binding["terminal_denominator_by_arm"],
                    "q_matrix": {
                        "route": route,
                        **result.get("block_plan_mismatch", {}),
                    },
                    "failure_authority_authenticated": False,
                }
            else:
                plan_diagnostic = {
                    "status": "ABSTAIN_Q_MATRIX_SOURCE_INVALID",
                    "run_spec_sha256": plan_binding["run_spec_sha256"],
                    "terminal_ledger_sha256": plan_binding["terminal_ledger_sha256"],
                    "denominator": {
                        "unit": "planned_block_by_arm",
                        "planned": plan_binding["planned"] * len(ARMS),
                        "valid": 0, "failed": 0,
                        "cost_ledger_failed_claims": 0,
                        "unresolved": plan_binding["planned"] * len(ARMS),
                    },
                    "terminal_by_arm": plan_binding["terminal_denominator_by_arm"],
                    "q_matrix": {
                        "route": route,
                        "reader_status": result.get("status"),
                        "reader_reason": result.get("reason"),
                        "reader_block_denominator": result.get("block_denominator"),
                    },
                    "failure_authority_authenticated": False,
                }
            return abstain(
                f"{route}: snapshot reader returned {result.get('status')}: {result.get('reason', '')}",
                route_denominator=reader_denominator(parsed),
                planned_block_join=plan_diagnostic,
            )
        route_hashes = required_source_hashes_by_envelope[route]
        if route_hashes.get("score_matrix") != result.get("source_sha256"):
            return abstain(
                f"{route}: parsed score matrix bytes differ from the required source hash",
                planned_block_join={
                    "status": "ABSTAIN_Q_MATRIX_HASH_MISMATCH",
                    "run_spec_sha256": plan_binding["run_spec_sha256"],
                    "terminal_ledger_sha256": plan_binding["terminal_ledger_sha256"],
                    "denominator": {
                        "unit": "planned_block_by_arm",
                        "planned": plan_binding["planned"] * len(ARMS),
                        "valid": 0, "failed": 0,
                        "cost_ledger_failed_claims": 0,
                        "unresolved": plan_binding["planned"] * len(ARMS),
                    },
                    "terminal_by_arm": plan_binding["terminal_denominator_by_arm"],
                    "route": route,
                    "failure_authority_authenticated": False,
                },
            )
        if not np.array_equal(
            np.asarray(result["arm_failure_mask"], dtype=bool),
            plan_binding["expected_failure_mask"],
        ):
            return abstain(
                f"{route}: q failure mask differs from the planned per-arm terminal ledger",
                route_denominator=reader_denominator(parsed),
                planned_block_join={
                    "status": "ABSTAIN_Q_FAILURE_MASK_MISMATCH",
                    "run_spec_sha256": plan_binding["run_spec_sha256"],
                    "terminal_ledger_sha256": plan_binding["terminal_ledger_sha256"],
                    "denominator": {
                        "unit": "planned_block_by_arm",
                        "planned": plan_binding["planned"] * len(ARMS),
                        "valid": 0, "failed": 0,
                        "cost_ledger_failed_claims": 0,
                        "unresolved": plan_binding["planned"] * len(ARMS),
                    },
                    "terminal_by_arm": plan_binding["terminal_denominator_by_arm"],
                    "route": route,
                    "failure_authority_authenticated": False,
                },
            )

    summaries = {
        route: (
            parsed[route]["source_sha256"],
            tuple(parsed[route]["block_ids"]),
            parsed[route]["block_scores_sha256"],
            parsed[route]["arm_failure_counts"],
        )
        for route in _D06_ROUTES
    }
    if len({json.dumps(value, sort_keys=True) for value in summaries.values()}) != 1:
        return abstain("D06 routes did not parse identical paired block IDs, scores, and failures")

    receipt_params, markov_receipt_denominator, receipt_reasons = _read_markov_receipts(
        envelopes, required_source_hashes_by_envelope,
        source_snapshots_by_envelope, parsed, _D06_ROUTES,
    )
    if receipt_reasons or receipt_params is None:
        result = abstain(
            "; ".join(receipt_reasons) or "D06 Markov receipts could not be parsed",
            route_denominator=reader_denominator(parsed),
        )
        result["markov_receipt_denominator"] = markov_receipt_denominator
        result["reader_summary"] = _reader_summary(parsed)
        return result

    budget_payloads: list[bytes] = []
    budget_read_failed = False
    for route in _D06_ROUTES:
        snapshot = source_snapshots_by_envelope.get(route)
        try:
            if not isinstance(snapshot, SourceByteSnapshot):
                raise ValueError("invalid source snapshot")
            budget_payloads.append(snapshot.read_bytes("budget_receipt"))
        except (TypeError, ValueError):
            budget_read_failed = True
            break
    budget_hashes = {
        required_source_hashes_by_envelope[route].get("budget_receipt")
        for route in _D06_ROUTES
    }
    review_hashes = {
        required_source_hashes_by_envelope[route].get("review_receipt")
        for route in _D06_ROUTES
    }
    envelope_review_hashes = {
        (envelopes[route].get("review", {}).get("receipt_sha256")
         if isinstance(envelopes[route], dict)
         and isinstance(envelopes[route].get("review"), dict) else None)
        for route in _D06_ROUTES
    }
    budget_payload = (
        budget_payloads[0]
        if not budget_read_failed and len(budget_payloads) == len(_D06_ROUTES)
        and len(set(budget_payloads)) == 1 else None
    )
    expected_budget_hash = next(iter(budget_hashes)) if len(budget_hashes) == 1 else None
    expected_review_hash = next(iter(review_hashes)) if len(review_hashes) == 1 else None
    if len(envelope_review_hashes) != 1 or envelope_review_hashes != review_hashes:
        expected_review_hash = None
    budget_summary = validate_d06_call_budget_receipt(
        budget_payload,
        expected_source_sha256=expected_budget_hash,
        expected_run_spec_sha256=expected_run_spec_sha256,
        expected_review_receipt_sha256=expected_review_hash,
        expected_call_cap=CALL_CAP_PER_ARM,
    )
    if not budget_summary["budget_pass"]:
        result = abstain(
            f"D06 call-budget receipt did not pass: {budget_summary['status']}",
            route_denominator=reader_denominator(parsed),
        )
        result["markov_receipt_denominator"] = markov_receipt_denominator
        result["reader_summary"] = _reader_summary(parsed)
        return result

    reference = parsed[_D06_ROUTES[0]]
    n_blocks = reference["block_denominator"]["planned"]
    failed_arms = sum(reference["arm_failure_counts"].values())
    try:
        denominators = receipt["denominators"]
        block_counts = denominators["paired_macroblocks"]
        arm_counts = denominators["assigned_arm_runs"]
        count_match = (
            block_counts["planned"] == n_blocks
            and block_counts["valid"] == n_blocks
            and block_counts["failed"] == 0
            and block_counts["abstained"] == 0
            and block_counts.get("not_run", 0) == 0
            and arm_counts["planned"] == n_blocks * len(ARMS)
            and arm_counts["valid"] == n_blocks * len(ARMS) - failed_arms
            and arm_counts["failed"] == failed_arms
            and arm_counts["abstained"] == 0
            and arm_counts.get("not_run", 0) == 0
        )
    except (AttributeError, TypeError, KeyError):
        count_match = False
    if not count_match:
        return abstain("D06 receipt denominators do not match the parsed paired matrix and arm failures")

    decision = reference["decision"]
    iut_decision = None
    numerical_error_receipt = None
    f0_box_sources = None
    if decision_mode == "iut":
        common_review_hashes = {
            required_source_hashes_by_envelope[route]["review_receipt"]
            for route in _D06_ROUTES
        }
        if len(common_review_hashes) != 1:
            return abstain("D06 IUT requires one shared review receipt for its numerical-error bound")
        score_map_hashes = {
            route: required_source_hashes_by_envelope[route]["score_map"]
            for route in _D06_ROUTES
        }
        try:
            numerical_error_receipt = _read_iut_numerical_error_receipt(
                source_snapshots_by_envelope[_D06_ROUTES[0]],
                expected_receipt_sha256=expected_shared_hashes["numerical_error_receipt"],
                score_matrix_sha256=reference["source_sha256"],
                score_map_sha256_by_route=score_map_hashes,
                review_receipt_sha256=next(iter(common_review_hashes)),
            )
            block_ids_by_arm = np.repeat(
                np.asarray(reference["block_ids"], dtype=np.int64)[:, None],
                len(ARMS), axis=1,
            )
            iut_decision = bounded_block_risk_iut_decision(
                reference["block_scores"],
                block_ids_by_arm=block_ids_by_arm,
                gamma_ps_lower=receipt_params["gamma_ps_lower"],
                tv_bound_after_burn_in=receipt_params["tv_bound_after_burn_in"],
                burn_in_blocks=receipt_params["burn_in_blocks"],
                epsilon_num=numerical_error_receipt["epsilon_num"],
                numerical_error_receipt_sha256=numerical_error_receipt["sha256"],
                arm_failure_mask=reference["arm_failure_mask"],
            )
        except (TypeError, ValueError, OverflowError, FloatingPointError) as exc:
            result = abstain(
                f"D06 IUT numerical-error receipt or reducer rejected input: {type(exc).__name__}: {exc}",
                route_denominator=reader_denominator(parsed),
            )
            result["numerical_error_receipt_denominator"] = {
                "planned": 1, "valid": 0, "failed": 1, "abstained": 0,
            }
            return result
        if numerical_error_receipt["source_verification"].get("status") != "verified":
            result = abstain("D06 IUT numerical-error receipt byte verification failed")
            result["numerical_error_receipt_denominator"] = {
                "planned": 1, "valid": 0, "failed": 1, "abstained": 0,
            }
            return result
        if iut_decision.get("status") != "CONDITIONAL_IUT_JOINT_PASS":
            result = abstain(
                "D06 IUT did not pass the positive-denominator witness and both fixed contrasts",
                route_denominator=reader_denominator(parsed),
            )
            result["reader_decision"] = iut_decision
            result["reader_simultaneous_decision"] = decision
            result["reader_summary"] = _reader_summary(parsed)
            result["markov_receipt_denominator"] = markov_receipt_denominator
            result["numerical_error_receipt"] = {
                "sha256": numerical_error_receipt["sha256"],
                "epsilon_num": numerical_error_receipt["epsilon_num"],
                "source_verification": numerical_error_receipt["source_verification"],
                "scientific_validity": "requires independent review; hash binding alone is not a numerical proof",
            }
            result["numerical_error_receipt_denominator"] = {
                "planned": 1, "valid": 1, "failed": 0, "abstained": 0,
            }
            return result
    elif decision_mode == "f0_box_iut":
        common_review_hashes = {
            required_source_hashes_by_envelope[route]["review_receipt"]
            for route in _D06_ROUTES
        }
        if len(common_review_hashes) != 1:
            return abstain("D06 F0-box IUT requires one shared review receipt")
        first_envelope = envelopes[_D06_ROUTES[0]]
        first_chain = first_envelope.get("chain") if isinstance(first_envelope, dict) else None
        score_chain_id = first_chain.get("chain_id") if isinstance(first_chain, dict) else None
        try:
            f0_box_sources = _read_f0_box_sources(
                source_snapshots_by_envelope[_D06_ROUTES[0]],
                expected_hashes=expected_shared_hashes,
                score_chain_id=score_chain_id,
                d04_reference_validation_sha256=(
                    run_state.evidence_hash.get("reference")
                    if isinstance(getattr(run_state, "evidence_hash", None), dict) else None
                ),
                review_receipt_sha256=next(iter(common_review_hashes)),
            )
            reference_records = []
            for route in _D06_ROUTES:
                envelope = envelopes[route]
                reference_record = envelope.get("reference") if isinstance(envelope, dict) else None
                reference_records.append(reference_record)
            if (not all(isinstance(item, dict) for item in reference_records)
                    or len({json.dumps(item, sort_keys=True) for item in reference_records
                            if isinstance(item, dict)}) != 1):
                raise ValueError("paired route reference identities are missing or differ")
            reference_record = reference_records[0]
            expected_reference_record = {
                "reference_id": f0_box_sources["reference_id"],
                "chain_id": f0_box_sources["reference_chain_id"],
                "snapshot_sha256": f0_box_sources["reference_snapshot_sha256"],
                "d04_reference_validation_sha256": f0_box_sources[
                    "d04_reference_validation_sha256"
                ],
                "confidence_set_sha256": f0_box_sources["confidence_set_sha256"],
                "model_discrepancy_receipt_sha256": f0_box_sources["model_discrepancy_sha256"],
                "independence_receipt_sha256": f0_box_sources["independence_receipt_sha256"],
            }
            if reference_record != expected_reference_record:
                raise ValueError("envelope reference identity differs from captured F0 source bytes")
            score_map_hashes = {
                route: required_source_hashes_by_envelope[route]["score_map"]
                for route in _D06_ROUTES
            }
            numerical_error_receipt = _read_f0_box_numerical_error_receipt(
                source_snapshots_by_envelope[_D06_ROUTES[0]],
                expected_receipt_sha256=expected_shared_hashes["numerical_error_receipt"],
                score_matrix_sha256=reference["source_sha256"],
                score_map_sha256_by_route=score_map_hashes,
                confidence_set_sha256=f0_box_sources["confidence_set_sha256"],
                model_discrepancy_sha256=f0_box_sources["model_discrepancy_sha256"],
                independence_receipt_sha256=f0_box_sources["independence_receipt_sha256"],
                review_receipt_sha256=next(iter(common_review_hashes)),
                expected_absolute_error_scope=(
                    "each_arm_each_paired_macroblock_score_uniform_over_combined_f0_union"
                    if f0_box_sources["f0_confidence_set_geometry"] == "finite_union_of_product_boxes"
                    else "each_arm_each_paired_macroblock_score_uniform_over_combined_f0_box"
                ),
            )
            common_iut_inputs = {
                "block_ids": np.asarray(reference["block_ids"], dtype=np.int64),
                "f0_confidence_set_receipt_sha256": f0_box_sources["confidence_set_sha256"],
                "reference_score_independence_receipt_sha256": f0_box_sources[
                    "independence_receipt_sha256"
                ],
                "numerical_error_receipt_sha256": numerical_error_receipt["sha256"],
                "alpha_reference": 0.01,
                "gamma_ps_lower": receipt_params["gamma_ps_lower"],
                "tv_bound_after_burn_in": receipt_params["tv_bound_after_burn_in"],
                "burn_in_blocks": receipt_params["burn_in_blocks"],
                "epsilon_num": numerical_error_receipt["epsilon_num"],
                "arm_failure_mask": np.asarray(reference["arm_failure_mask"], dtype=bool),
            }
            if f0_box_sources["f0_confidence_set_geometry"] == "finite_union_of_product_boxes":
                iut_decision = reference_union_robust_iut_decision(
                    reference["q_snapshot"],
                    f0_scale_boxes_by_id=[
                        {"box_id": item["box_id"],
                         "bounds_by_time": item["bounds_by_time"].tolist()}
                        for item in f0_box_sources["f0_scale_boxes_by_id"]
                    ],
                    **common_iut_inputs,
                )
            else:
                iut_decision = reference_robust_iut_decision(
                    reference["q_snapshot"],
                    f0_scale_bounds=f0_box_sources["f0_scale_bounds_by_time"],
                    **common_iut_inputs,
                )
        except (TypeError, ValueError, OverflowError, FloatingPointError, KeyError) as exc:
            result = abstain(
                f"D06 F0-box source or reducer rejected input: {type(exc).__name__}: {exc}",
                route_denominator=reader_denominator(parsed),
            )
            result["f0_reference_source_denominator"] = {
                "planned": 4, "valid": 0, "failed": 1, "abstained": 0,
            }
            result["numerical_error_receipt_denominator"] = {
                "planned": 1, "valid": 0, "failed": 1, "abstained": 0,
            }
            result["reader_summary"] = _reader_summary(parsed)
            result["markov_receipt_denominator"] = markov_receipt_denominator
            return result
        if iut_decision.get("status") != "CONDITIONAL_F0_ROBUST_IUT_PASS":
            result = abstain(
                "D06 robust F0-box IUT did not pass the uniform denominator witness and both fixed contrasts",
                route_denominator=reader_denominator(parsed),
            )
            result["reader_decision"] = iut_decision
            result["point_reference_decision"] = decision
            result["f0_reference_summary"] = {
                "reference_id": f0_box_sources["reference_id"],
                "reference_chain_id": f0_box_sources["reference_chain_id"],
                "geometry": f0_box_sources["f0_confidence_set_geometry"],
                "f0_scale_boxes_by_id": [
                    {"box_id": item["box_id"],
                     "bounds_by_time": item["bounds_by_time"].tolist()}
                    for item in f0_box_sources["f0_scale_boxes_by_id"]
                ],
                "alpha_miss_upper_bound": f0_box_sources["alpha_miss_upper_bound"],
                "source_verification": f0_box_sources["source_verification"],
                "review_scope_limitation": f0_box_sources["review_scope_limitation"],
            }
            if "f0_scale_bounds_by_time" in f0_box_sources:
                result["f0_reference_summary"]["f0_scale_bounds_by_time"] = (
                    f0_box_sources["f0_scale_bounds_by_time"].tolist()
                )
            result["reader_summary"] = _reader_summary(parsed)
            result["markov_receipt_denominator"] = markov_receipt_denominator
            result["f0_reference_source_denominator"] = {
                "planned": 4, "valid": 4, "failed": 0, "abstained": 0,
            }
            result["numerical_error_receipt_denominator"] = {
                "planned": 1, "valid": 1, "failed": 0, "abstained": 0,
            }
            return result
    elif decision.get("status") != "CONDITIONAL_MARKOV_PASS_BOTH_COMPARISONS":
        result = abstain(
            "D06 bounded-risk reader did not pass both selected effect thresholds and the positive denominator gate",
            route_denominator=reader_denominator(parsed),
        )
        result["reader_decision"] = decision
        result["reader_summary"] = _reader_summary(parsed)
        result["markov_receipt_denominator"] = markov_receipt_denominator
        return result
        if iut_decision.get("decision_envelope_scope") != (
                "one shared f0 vector across every paired macroblock"):
            return abstain(
                "D06 F0-box reducer did not use the frozen shared-reference envelope",
                route_denominator=reader_denominator(parsed),
            )

    result = apply_optimize_bounded_block_risk_gate(
        run_state, envelopes, receipt,
        required_source_hashes_by_envelope=required_source_hashes_by_envelope,
        source_snapshots_by_envelope=source_snapshots_by_envelope,
        require_source_bytes=True,
        decision_mode=decision_mode,
        iut_decision=iut_decision,
    )
    result["reader_decision"] = iut_decision if iut_decision is not None else decision
    if iut_decision is not None:
        result["point_reference_decision" if decision_mode == "f0_box_iut"
               else "reader_simultaneous_decision"] = decision
        result["numerical_error_receipt"] = {
            "sha256": numerical_error_receipt["sha256"],
            "epsilon_num": numerical_error_receipt["epsilon_num"],
            "source_verification": numerical_error_receipt["source_verification"],
            "scientific_validity": (
                "requires independent review; byte binding alone is not a uniform numerical proof"
                if decision_mode == "f0_box_iut" else
                "requires independent review; hash binding alone is not a numerical proof"
            ),
        }
        result["numerical_error_receipt_denominator"] = {
            "planned": 1, "valid": 1, "failed": 0, "abstained": 0,
        }
    if f0_box_sources is not None:
        result["f0_reference_summary"] = {
            "reference_id": f0_box_sources["reference_id"],
            "reference_chain_id": f0_box_sources["reference_chain_id"],
            "geometry": f0_box_sources["f0_confidence_set_geometry"],
            "f0_scale_boxes_by_id": [
                {"box_id": item["box_id"],
                 "bounds_by_time": item["bounds_by_time"].tolist()}
                for item in f0_box_sources["f0_scale_boxes_by_id"]
            ],
            "alpha_miss_upper_bound": f0_box_sources["alpha_miss_upper_bound"],
            "source_verification": f0_box_sources["source_verification"],
            "review_scope_limitation": f0_box_sources["review_scope_limitation"],
        }
        if "f0_scale_bounds_by_time" in f0_box_sources:
            result["f0_reference_summary"]["f0_scale_bounds_by_time"] = (
                f0_box_sources["f0_scale_bounds_by_time"].tolist()
            )
        result["f0_reference_source_denominator"] = {
            "planned": 4, "valid": 4, "failed": 0, "abstained": 0,
        }
    result["reader_summary"] = _reader_summary(parsed)
    result["markov_receipt_denominator"] = markov_receipt_denominator
    result["budget_receipt_summary"] = budget_summary
    result["planned_block_join"] = {
        "status": "STRUCTURALLY_JOINED_NOT_AUTHENTICATED",
        "run_spec_sha256": plan_binding["run_spec_sha256"],
        "terminal_ledger_sha256": plan_binding["terminal_ledger_sha256"],
        "denominator": plan_binding["terminal_denominator"],
        "by_arm": plan_binding["terminal_denominator_by_arm"],
        "failure_authority_authenticated": False,
    }
    result["decision_mode"] = decision_mode
    return result
