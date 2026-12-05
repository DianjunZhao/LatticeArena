"""Structural checks for the C-lane calibration lineage receipt.

This module checks byte binding, declared ancestry/ID/RNG disjointness and
same-estimand metadata. It cannot authenticate the owner or reviewer, or prove
that an external lineage inventory is complete; a valid result is therefore a
reviewed claim, never an independence certificate.
"""
from __future__ import annotations

import hashlib
import json
import re
from collections.abc import Mapping
from typing import Any

from .lane_contract import selected_protocol


LINEAGE_SCHEMA = "wilson-c-calibration-lineage-v1"
_HASH = re.compile(r"^[0-9a-f]{64}$")
_LINEAGE_KEYS = {
    "schema", "target_contract_sha256", "calibration", "comparison_sources",
    "manifest_sha256", "loop_measurements_sha256", "loop_map_sha256", "review",
}
_SAMPLE_KEYS = {
    "source_root_sha256", "run_ids", "state_ids", "ancestor_run_ids",
    "rng_stream_ids", "configuration_ids",
}
_CALIBRATION_KEYS = _SAMPLE_KEYS
_COMPARISON_KEYS = _SAMPLE_KEYS | {"target_contract_sha256"}
_COMPARISON_NAMES = {"d0_99", "candidate_selection", "confirmation_plan"}
_REVIEW_KEYS = {
    "status", "owner_id", "reviewer_id", "scope_sha256", "receipt_sha256",
    "decision",
}


def canonical_json_bytes(value: object) -> bytes:
    return json.dumps(
        value, sort_keys=True, separators=(",", ":"), allow_nan=False,
    ).encode("utf-8")


def _canonical_sha256(value: object) -> str:
    return hashlib.sha256(canonical_json_bytes(value)).hexdigest()


def target_contract_sha256(manifest: Mapping[str, Any], loop_map_sha256: str) -> str:
    """Hash the four-corner target, geometry and selected stout kernel together."""
    try:
        kernel = manifest["primary_kernel_id"]
        parameters = manifest["kernel_parameters"][kernel]
        target = {
            "geometry": manifest["geometry"],
            "action": manifest["action"],
            "boundary_conditions": manifest["boundary_conditions"],
            "r_values": manifest["r_values"],
            "t_values": manifest["t_values"],
            "kernel_ids": manifest["kernel_ids"],
            "primary_kernel_id": kernel,
            "primary_kernel_parameters": parameters,
            "loop_map_sha256": loop_map_sha256,
        }
    except (KeyError, TypeError):
        raise ValueError("C target contract cannot be reconstructed from its manifest") from None
    return _canonical_sha256(target)


def selected_target_contract_sha256(loop_map_sha256: str) -> str:
    """Return the expected C target digest from the frozen lane contract."""
    protocol = selected_protocol()
    common = protocol["ensemble_design"]
    c_lane = protocol["finite_T_Creutz"]
    kernel_id = c_lane["kernel_id"]
    manifest = {
        "geometry": common["geometry"],
        "action": "Wilson gauge action, beta=6",
        "boundary_conditions": common["boundary_conditions"],
        "r_values": [1, 2, 3, 4],
        "t_values": [4, 5, 6, 7, 8],
        "kernel_ids": ["identity", "ape_alpha0.4_n5", kernel_id],
        "primary_kernel_id": kernel_id,
        "kernel_parameters": {
            kernel_id: {"kind": "stout", "rho": 0.1, "steps": 5},
        },
    }
    return target_contract_sha256(manifest, loop_map_sha256)


def calibration_source_root_sha256(source_hashes: Mapping[str, Any]) -> str:
    """Hash the captured calibration manifest, loop matrix and observable map."""
    names = ("manifest", "loop_measurements", "loop_map")
    values = {name: source_hashes.get(name) for name in names}
    for name, value in values.items():
        if not isinstance(value, str) or not _HASH.fullmatch(value):
            raise ValueError(f"captured C source map has no valid {name} digest")
    return _canonical_sha256(values)


def _string_ids(value: object, label: str, *, allow_empty: bool = False) -> tuple[list[str], list[str]]:
    if not isinstance(value, list) or (not value and not allow_empty):
        return [], [f"{label} must be a nonempty list of unique strings"]
    if any(not isinstance(item, str) or not item.strip() for item in value):
        return [], [f"{label} must contain only nonempty strings"]
    if any(item != item.strip() for item in value):
        return [], [f"{label} IDs must not contain leading or trailing whitespace"]
    if len(set(value)) != len(value):
        return [], [f"{label} contains duplicate IDs"]
    return list(value), []


def _hash(value: object, label: str) -> list[str]:
    if not isinstance(value, str) or not _HASH.fullmatch(value):
        return [f"{label} must be a lowercase SHA-256 digest"]
    return []


def _sample_record(value: object, label: str, *, calibration: bool = False):
    if not isinstance(value, dict):
        return None, [f"{label} must be an object"]
    expected = _CALIBRATION_KEYS if calibration else _COMPARISON_KEYS
    if set(value) != expected:
        return None, [f"{label} keys differ from the frozen lineage schema"]
    reasons: list[str] = []
    for key in ("source_root_sha256",):
        reasons.extend(_hash(value.get(key), f"{label}.{key}"))
    normalized: dict[str, Any] = {"source_root_sha256": value.get("source_root_sha256")}
    for key in ("run_ids", "state_ids", "ancestor_run_ids", "rng_stream_ids"):
        ids, errors = _string_ids(value.get(key), f"{label}.{key}")
        reasons.extend(errors)
        normalized[key] = ids
    config_ids = value.get("configuration_ids")
    if (not isinstance(config_ids, list) or len(config_ids) < 2
            or any(type(item) is not int or item < 0 for item in config_ids)
            or any(b <= a for a, b in zip(config_ids, config_ids[1:]))):
        reasons.append(f"{label}.configuration_ids must be a strictly increasing integer list")
        normalized["configuration_ids"] = []
    else:
        normalized["configuration_ids"] = list(config_ids)
    if not calibration:
        target = value.get("target_contract_sha256")
        reasons.extend(_hash(target, f"{label}.target_contract_sha256"))
        normalized["target_contract_sha256"] = target
    return normalized, reasons


def validate_lineage_document(
    value: object,
    *,
    required_source_hashes: object,
    expected_target_contract_sha256: str,
    manifest_config_ids: list[int] | None = None,
) -> dict[str, Any]:
    """Validate a same-source C lineage claim, returning reasons and status.

    A successful status means the receipt is structurally complete and
    byte-bound. It does not authenticate its asserted inventories, reviewer
    identity, or statistical independence.
    """
    reasons: list[str] = []
    if not isinstance(value, dict) or set(value) != _LINEAGE_KEYS:
        return {
            "status": "ABSTAIN_C_LINEAGE_SCHEMA",
            "reasons": ["calibration lineage receipt keys/schema differ from the frozen schema"],
            "independence_proven": False,
        }
    if value.get("schema") != LINEAGE_SCHEMA:
        reasons.append(f"lineage schema must be {LINEAGE_SCHEMA!r}")
    target = value.get("target_contract_sha256")
    reasons.extend(_hash(target, "lineage.target_contract_sha256"))
    if target != expected_target_contract_sha256:
        reasons.append("lineage target contract differs from the selected C estimand")

    if not isinstance(required_source_hashes, Mapping):
        reasons.append("required C source hashes are missing for lineage binding")
        hashes: Mapping[str, Any] = {}
    else:
        hashes = required_source_hashes
    for field, source_name in (
        ("manifest_sha256", "manifest"),
        ("loop_measurements_sha256", "loop_measurements"),
        ("loop_map_sha256", "loop_map"),
    ):
        if value.get(field) != hashes.get(source_name):
            reasons.append(f"lineage {field} differs from the captured C source map")
    if hashes.get("review_receipt") is None:
        reasons.append("review receipt hash is missing from the C source map")

    calibration, errors = _sample_record(value.get("calibration"), "lineage.calibration", calibration=True)
    reasons.extend(errors)
    if calibration is None:
        calibration = {
            "source_root_sha256": None, "run_ids": [], "state_ids": [],
            "ancestor_run_ids": [], "rng_stream_ids": [], "configuration_ids": [],
        }
    if manifest_config_ids is not None and calibration["configuration_ids"] != manifest_config_ids:
        reasons.append("lineage calibration configuration IDs differ from the captured manifest")
    try:
        captured_root = calibration_source_root_sha256(hashes)
    except ValueError as exc:
        reasons.append(str(exc))
        captured_root = None
    if calibration["source_root_sha256"] != captured_root:
        reasons.append("lineage calibration root differs from the captured immutable C snapshot")

    comparisons = value.get("comparison_sources")
    if not isinstance(comparisons, dict) or set(comparisons) != _COMPARISON_NAMES:
        reasons.append("lineage comparison_sources must name D0–99, candidate selection and confirmation plan")
        comparisons = {}
    normalized_comparisons: dict[str, dict[str, Any]] = {}
    for name in sorted(_COMPARISON_NAMES):
        record, errors = _sample_record(comparisons.get(name), f"lineage.comparison_sources.{name}")
        reasons.extend(errors)
        if record is None:
            record = {
                "source_root_sha256": None, "run_ids": [], "state_ids": [],
                "ancestor_run_ids": [], "rng_stream_ids": [], "configuration_ids": [],
                "target_contract_sha256": None,
            }
        normalized_comparisons[name] = record
        if record["source_root_sha256"] == calibration["source_root_sha256"]:
            reasons.append(f"lineage calibration root overlaps {name}")
        if record.get("target_contract_sha256") != expected_target_contract_sha256:
            reasons.append(f"lineage {name} target contract differs from C")

        for key, label in (
            ("configuration_ids", "configuration IDs"),
            ("state_ids", "state IDs"),
            ("rng_stream_ids", "RNG streams"),
        ):
            if set(calibration[key]) & set(record[key]):
                reasons.append(f"lineage calibration and {name} share {label}")
        cal_runs = set(calibration["run_ids"]) | set(calibration["ancestor_run_ids"])
        other_runs = set(record["run_ids"]) | set(record["ancestor_run_ids"])
        if cal_runs & other_runs:
            reasons.append(f"lineage calibration and {name} share run ancestry")

    review = value.get("review")
    if not isinstance(review, dict) or set(review) != _REVIEW_KEYS:
        reasons.append("lineage review record keys differ from the frozen schema")
    else:
        if review.get("status") != "independently_reviewed" or review.get("decision") != "lineage_review_pass":
            reasons.append("lineage reviewer has not recorded an independent pass")
        owner_id = review.get("owner_id")
        reviewer_id = review.get("reviewer_id")
        owner_valid = isinstance(owner_id, str) and bool(owner_id.strip()) and owner_id == owner_id.strip()
        reviewer_valid = (
            isinstance(reviewer_id, str)
            and bool(reviewer_id.strip())
            and reviewer_id == reviewer_id.strip()
        )
        if not owner_valid:
            reasons.append("lineage review owner_id must be a nonempty string without edge whitespace")
        if not reviewer_valid:
            reasons.append("lineage review reviewer_id must be a nonempty string without edge whitespace")
        elif owner_valid and reviewer_id == owner_id:
            reasons.append("lineage reviewer must be distinct from the source owner")
        reasons.extend(_hash(review.get("scope_sha256"), "lineage.review.scope_sha256"))
        reasons.extend(_hash(review.get("receipt_sha256"), "lineage.review.receipt_sha256"))
        if review.get("receipt_sha256") != hashes.get("review_receipt"):
            reasons.append("lineage review digest differs from the captured review receipt")

    # The dependence-receipt file is the canonical JSON encoding of this
    # document. The evidence gate separately verifies its captured file hash.
    if hashes.get("dependence_receipt") != _canonical_sha256(value):
        reasons.append("lineage JSON digest differs from dependence_receipt source hash")

    return {
        "status": "ABSTAIN_C_LINEAGE" if reasons else "LINEAGE_SCHEMA_COMPLETE_NOT_INDEPENDENCE_PROOF",
        "reasons": reasons,
        "independence_proven": False,
        "calibration_configuration_ids": calibration["configuration_ids"],
    }
