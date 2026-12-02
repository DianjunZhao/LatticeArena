"""Snapshot-bound reader for finite Pion reference-family score diagnostics.

The reader checks byte identity and receipt structure for a jointly covered
PP/A4P reference-family claim, then evaluates paired risk draws over exactly
that ordered family. It cannot authenticate who supplied the expected hashes,
reviewer identity, coverage procedure, or the scientific provenance of draws;
all results therefore remain diagnostic-only.
"""
from __future__ import annotations

from hashlib import sha256
from io import BytesIO
import json
from typing import Any

import numpy as np

from core.npz_safety import validate_npz_payload
from core.source_integrity import SourceByteSnapshot
from tasks.pion_projection.robust_score import finite_reference_ratio_envelope


FAMILY_SCHEMA = "pion-joint-reference-shape-family-v1"
COVERAGE_SCHEMA = "pion-joint-reference-shape-coverage-v1"
REVIEW_SCHEMA = "pion-reference-family-independent-review-v1"
DRAWS_SCHEMA = "pion-paired-risk-draws-v1"
RESULT_SCHEMA = "pion-reference-family-snapshot-score-v1"
AXIS_ORDER = tuple(
    [f"PP_t{time}" for time in (2, 3, 4, 5)]
    + [f"A4P_t{time}" for time in (2, 3, 4, 5)]
)
SOURCE_NAMES = {
    "reference_family": "reference_family",
    "coverage_receipt": "coverage_receipt",
    "review_receipt": "review_receipt",
    "pp_source": "pp_source",
    "a4p_source": "a4p_source",
    "paired_risk_draws": "paired_risk_draws",
}


def _strict_json(snapshot: SourceByteSnapshot, name: str) -> tuple[dict[str, Any], bytes]:
    payload = snapshot.read_bytes(name)
    if sha256(payload).hexdigest() != snapshot.expected_hashes.get(name):
        raise ValueError(f"{name}: captured bytes do not match expected hash")

    def no_duplicates(pairs):
        result = {}
        for key, value in pairs:
            if key in result:
                raise ValueError(f"duplicate JSON key: {key}")
            result[key] = value
        return result

    value = json.loads(
        payload.decode("utf-8"), object_pairs_hook=no_duplicates,
        parse_constant=lambda token: (_ for _ in ()).throw(
            ValueError(f"non-finite JSON value {token}")),
    )
    if not isinstance(value, dict):
        raise ValueError(f"{name}: JSON root must be an object")
    return value, payload


def _sha(value: object, name: str) -> str:
    if not isinstance(value, str) or len(value) != 64 or any(
        char not in "0123456789abcdef" for char in value
    ):
        raise ValueError(f"{name} must be a lowercase SHA-256 digest")
    return value


def _positive_finite(value: object, name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{name} must be a finite positive number")
    result = float(value)
    if not np.isfinite(result) or result <= 0.0:
        raise ValueError(f"{name} must be a finite positive number")
    return result


def _finite_number(value: object, name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{name} must be a finite real number")
    result = float(value)
    if not np.isfinite(result):
        raise ValueError(f"{name} must be a finite real number")
    return result


def _read_risk_draws(snapshot: SourceByteSnapshot, name: str):
    payload = snapshot.read_bytes(name)
    digest = sha256(payload).hexdigest()
    if digest != snapshot.expected_hashes.get(name):
        raise ValueError("paired risk draws do not match their captured source hash")
    validate_npz_payload(payload, max_uncompressed_bytes=64 * 1024 * 1024)
    with np.load(BytesIO(payload), allow_pickle=False) as archive:
        if set(archive.files) != {
            "schema", "reference_ids", "candidate_names", "block_ids", "risk_draws",
        }:
            raise ValueError("paired risk-draw NPZ keys differ from the reader contract")
        schema = np.asarray(archive["schema"])
        refs = np.asarray(archive["reference_ids"])
        candidates = np.asarray(archive["candidate_names"])
        block_ids = np.asarray(archive["block_ids"])
        risks = np.asarray(archive["risk_draws"])
    if schema.shape != () or str(schema.item()) != DRAWS_SCHEMA:
        raise ValueError("paired risk-draw schema mismatch")
    for values, label in ((refs, "reference_ids"), (candidates, "candidate_names"),
                          (block_ids, "block_ids")):
        if values.ndim != 1 or values.dtype.kind not in "US":
            raise ValueError(f"{label} must be a one-dimensional string array")
        if not len(values) or any(not str(item) for item in values.tolist()):
            raise ValueError(f"{label} must be nonempty")
        if len(set(str(item) for item in values.tolist())) != len(values):
            raise ValueError(f"{label} must be unique and ordered")
    if risks.ndim != 3 or risks.shape != (len(refs), len(block_ids), len(candidates)):
        raise ValueError("risk_draws axes must be (reference, paired block, candidate)")
    if risks.dtype.kind not in "iuf" or np.iscomplexobj(risks):
        raise ValueError("risk_draws must be explicitly real numeric values")
    risks = risks.astype(np.float64, copy=False)
    if not np.isfinite(risks).all() or np.any(risks < 0.0):
        raise ValueError("risk_draws must be finite and nonnegative")
    return [str(item) for item in refs], [str(item) for item in candidates], \
        [str(item) for item in block_ids], risks, digest


def read_reference_family_score_snapshot(
    snapshot: SourceByteSnapshot,
    *,
    baseline: str,
    alpha_reference: float = 0.01,
    alpha_score: float = 0.04,
    total_alpha: float = 0.05,
    family_name: str = "reference_family",
    coverage_name: str = "coverage_receipt",
    review_name: str = "review_receipt",
    pp_name: str = "pp_source",
    a4p_name: str = "a4p_source",
    draws_name: str = "paired_risk_draws",
) -> dict[str, Any]:
    """Read one captured, open reference-family package and score draw matrix.

    Receipt claims are checked for complete, source-bound structure. Their
    expected digests and asserted review/coverage facts still require a trusted
    external authority; the returned score is never certified here.
    """
    planned_shapes = 0
    planned_blocks = 0
    try:
        if not isinstance(snapshot, SourceByteSnapshot):
            raise ValueError("snapshot must be a SourceByteSnapshot")
        names = [family_name, coverage_name, review_name, pp_name, a4p_name, draws_name]
        if len(set(names)) != len(names) or set(names) != set(snapshot.expected_hashes):
            raise ValueError("snapshot must contain exactly the six contracted sources")
        family, family_bytes = _strict_json(snapshot, family_name)
        coverage, coverage_bytes = _strict_json(snapshot, coverage_name)
        review, review_bytes = _strict_json(snapshot, review_name)
        family_hash = sha256(family_bytes).hexdigest()
        pp_bytes = snapshot.read_bytes(pp_name)
        a4p_bytes = snapshot.read_bytes(a4p_name)
        pp_hash, a4p_hash = sha256(pp_bytes).hexdigest(), sha256(a4p_bytes).hexdigest()
        family_id = family.get("family_id")
        split_id = family.get("split_id")
        if (set(family) != {"schema", "family_id", "split_id", "axis_order", "boxes"}
                or family.get("schema") != FAMILY_SCHEMA):
            raise ValueError("reference-family schema mismatch")
        if (not isinstance(family_id, str) or not family_id.strip()
                or not isinstance(split_id, str) or not split_id.strip()):
            raise ValueError("family_id and split_id are required")
        split_lower = split_id.lower()
        if any(marker in split_lower for marker in ("sealed", "confirmation", "validation", "holdout")):
            raise ValueError("reader accepts only an explicitly open reference split")
        if family.get("axis_order") != list(AXIS_ORDER):
            raise ValueError("reference-family axis order must be PP/A4P at t=2,3,4,5")
        boxes = family.get("boxes")
        if not isinstance(boxes, list) or not boxes:
            raise ValueError("reference family must contain at least one joint shape box")
        planned_shapes = len(boxes)
        shape_ids = []
        for index, box in enumerate(boxes):
            if not isinstance(box, dict) or set(box) != {"shape_id", "bounds"}:
                raise ValueError(f"boxes[{index}] must contain only shape_id and bounds")
            shape_id = box["shape_id"]
            if not isinstance(shape_id, str) or not shape_id.strip():
                raise ValueError(f"boxes[{index}].shape_id must be nonempty")
            shape_ids.append(shape_id)
            bounds = box["bounds"]
            if not isinstance(bounds, list) or len(bounds) != len(AXIS_ORDER):
                raise ValueError(f"boxes[{index}] must bind all eight PP/A4P axes")
            for axis, interval in zip(AXIS_ORDER, bounds):
                if not isinstance(interval, list) or len(interval) != 2:
                    raise ValueError(f"boxes[{index}].{axis} must be a closed interval")
                lower = (_positive_finite(interval[0], f"{axis}.lower")
                         if axis.startswith("PP_") else _finite_number(interval[0], f"{axis}.lower"))
                upper = (_positive_finite(interval[1], f"{axis}.upper")
                         if axis.startswith("PP_") else _finite_number(interval[1], f"{axis}.upper"))
                if not np.isfinite(lower) or not np.isfinite(upper) or lower > upper:
                    raise ValueError(f"boxes[{index}].{axis} interval is invalid")
                if axis.startswith("PP_") and lower <= 0.0:
                    raise ValueError(f"boxes[{index}].{axis} must remain strictly positive")
        if len(set(shape_ids)) != len(shape_ids):
            raise ValueError("reference shape IDs must be unique and ordered")

        coverage_keys = {
            "schema", "family_id", "family_sha256", "pp_source_sha256",
            "a4p_source_sha256", "review_receipt_sha256", "candidate_blind",
            "joint_over_all_axes_and_shapes", "independent_of_scored_blocks",
            "coverage_probability_lower_bound", "shape_ids", "producer_id",
            "paired_block_ids_sha256", "paired_risk_draws_sha256", "method_id",
        }
        if set(coverage) != coverage_keys or coverage.get("schema") != COVERAGE_SCHEMA:
            raise ValueError("coverage receipt schema mismatch")
        if (coverage.get("family_id") != family_id
                or _sha(coverage.get("family_sha256"), "family_sha256") != family_hash
                or _sha(coverage.get("pp_source_sha256"), "pp_source_sha256") != pp_hash
                or _sha(coverage.get("a4p_source_sha256"), "a4p_source_sha256") != a4p_hash
                or _sha(coverage.get("review_receipt_sha256"), "review_receipt_sha256")
                != sha256(review_bytes).hexdigest()):
            raise ValueError("coverage receipt source bindings do not match the snapshot")
        if (coverage.get("candidate_blind") is not True
                or coverage.get("joint_over_all_axes_and_shapes") is not True
                or coverage.get("independent_of_scored_blocks") is not True):
            raise ValueError("coverage receipt must claim candidate-blind joint coverage independent of scored blocks")
        confidence = _positive_finite(coverage.get("coverage_probability_lower_bound"),
                                      "coverage_probability_lower_bound")
        if confidence > 1.0 or confidence < 1.0 - float(alpha_reference):
            raise ValueError("reference-family coverage lower bound is below alpha_reference contract")
        if coverage.get("shape_ids") != shape_ids:
            raise ValueError("coverage receipt shape IDs differ from the ordered family")
        producer_id = coverage.get("producer_id")
        if not isinstance(producer_id, str) or not producer_id.strip():
            raise ValueError("coverage receipt producer_id is required")
        review_keys = {
            "schema", "family_sha256", "reviewer_id", "independent_review_complete",
            "reviewed_items",
        }
        if (set(review) != review_keys or review.get("schema") != REVIEW_SCHEMA
                or review.get("family_sha256") != family_hash):
            raise ValueError("review receipt schema or family binding mismatch")
        reviewer_id = review.get("reviewer_id")
        if (not isinstance(reviewer_id, str) or not reviewer_id.strip()
                or reviewer_id == producer_id or review.get("independent_review_complete") is not True):
            raise ValueError("review receipt must claim a distinct reviewer and completed independent review")
        required_review_items = {
            "PP_A4P_conventions", "joint_shape_coverage", "discrepancy_bounds",
            "score_block_pairing", "failure_denominator",
        }
        reviewed = review.get("reviewed_items")
        if not isinstance(reviewed, list) or not required_review_items.issubset(set(reviewed)):
            raise ValueError("review receipt omits required scientific/provenance review items")
        if not isinstance(coverage.get("method_id"), str) or not coverage["method_id"].strip():
            raise ValueError("coverage receipt method_id is required")

        references, candidates, block_ids, risks, draws_hash = _read_risk_draws(snapshot, draws_name)
        planned_blocks = len(block_ids)
        if references != shape_ids:
            raise ValueError("risk-draw reference IDs differ from the ordered joint shape family")
        if coverage.get("paired_block_ids_sha256") != sha256(
            "\n".join(block_ids).encode("utf-8")
        ).hexdigest():
            raise ValueError("coverage receipt paired block IDs do not match the score draws")
        if coverage.get("paired_risk_draws_sha256") != draws_hash:
            raise ValueError("coverage receipt does not bind the captured paired risk draws")
        score = finite_reference_ratio_envelope(
            references, candidates, risks, baseline=baseline,
            alpha_reference=alpha_reference, alpha_score=alpha_score,
            total_alpha=total_alpha,
        )
        if score.get("status") == "ABSTAIN_SCORE_INPUT":
            raise ValueError("finite-reference score reducer rejected the captured risk draws: "
                             + "; ".join(score.get("reasons", [])))
        return {
            "schema": RESULT_SCHEMA,
            "status": "STRUCTURALLY_BOUND_DIAGNOSTIC_ONLY",
            "classification": "RECEIPT_CLAIMS_STRUCTURALLY_BOUND_BUT_NOT_AUTHENTICATED",
            "certified": False,
            "physical_score": None,
            "family_id": family_id,
            "split_id": split_id,
            "axis_order": list(AXIS_ORDER),
            "shape_ids": shape_ids,
            "paired_block_ids": block_ids,
            "source_hashes": {name: snapshot.expected_hashes[name] for name in names},
            "shape_denominator": {
                "planned": len(shape_ids), "valid": len(shape_ids), "failed": 0,
                "abstained": 0, "unit": "joint PP/A4P reference shape box",
            },
            "paired_block_denominator": {
                "planned": len(block_ids), "valid": len(block_ids), "failed": 0,
                "abstained": 0, "unit": "paired score block ID",
            },
            "score_result": score,
            "receipt_claims": {
                "candidate_blind": True,
                "joint_over_all_axes_and_shapes": True,
                "independent_of_scored_blocks": True,
                "coverage_probability_lower_bound": confidence,
                "producer_id": producer_id,
                "reviewer_id": reviewer_id,
                "independent_review_complete_claimed": True,
            },
            "trust_boundary": (
                "expected hashes, coverage source, reviewer identity, coverage theorem, raw-data interpretation, "
                "risk-draw recomputation, and independence are not authenticated by this reader"
            ),
            "text_flow": (
                "captured PP/A4P bytes + ordered joint shape boxes + source-bound coverage/review claims "
                "-> exact reference and paired-block ID match -> simultaneous ratio envelope "
                "-> diagnostic only; external trust and calibration remain required"
            ),
        }
    except (TypeError, ValueError, OverflowError, json.JSONDecodeError) as exc:
        return {
            "schema": RESULT_SCHEMA,
            "status": "ABSTAIN_REFERENCE_FAMILY_SNAPSHOT",
            "classification": "RECEIPT_OR_SOURCE_NOT_VALIDATED",
            "certified": False,
            "physical_score": None,
            "reasons": [str(exc)],
            "shape_denominator": {
                "planned": planned_shapes, "valid": 0, "failed": 0,
                "abstained": planned_shapes,
                "unit": "joint PP/A4P reference shape box",
            },
            "paired_block_denominator": {
                "planned": planned_blocks, "valid": 0, "failed": 0,
                "abstained": planned_blocks,
                "unit": "paired score block ID",
            },
        }
