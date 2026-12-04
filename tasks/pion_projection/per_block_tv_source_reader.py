"""Read per-block TV bounds from one verified immutable byte snapshot.

This adapter binds a caller-supplied block-risk calculation to the exact TV
bound bytes captured by ``SourceByteSnapshot``. It checks schema, target law,
burn-in, and ordered planned-block IDs before forwarding the source-byte digest
to the opt-in Markov LCB reducer. It does not authenticate the source issuer or
prove that the supplied bounds are mathematically valid.
"""
from __future__ import annotations

import hashlib
import json
import math
import numbers
from collections.abc import Mapping, Sequence
from decimal import Decimal
from fractions import Fraction
from typing import Any

from core.source_integrity import SourceByteSnapshot
from tasks.pion_projection.bounded_block_risk_markov_gap import (
    conditional_block_risk_markov_lcb,
)


TV_BOUNDS_SOURCE_SCHEMA = "pion.per-block-tv-bounds-source.v1"
TV_RECEIPT_SCHEMA = "pion.per-block-tv-mean-shift.v2"
TV_BOUNDS_SCORE_RANGE_SCHEMA = "pion.per-block-tv-bounds-source.v2"
TV_SCORE_RANGE_RECEIPT_SCHEMA = "pion.per-block-tv-mean-shift.v3"
_SCORE_SCOPE = "whole_predeclared_coded_score_including_failure_value"
_HASH_CHARS = frozenset("0123456789abcdef")


def _unique_object(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    result: dict[str, Any] = {}
    for key, value in pairs:
        if key in result:
            raise ValueError("TV-bound JSON contains a duplicate object key")
        result[key] = value
    return result


def _reject_constant(value: str) -> None:
    raise ValueError(f"TV-bound JSON contains invalid numeric constant {value}")


def _canonical_sha256(payload: Mapping[str, Any]) -> str:
    raw = json.dumps(
        dict(payload), sort_keys=True, separators=(",", ":"), ensure_ascii=False,
        allow_nan=False,
    ).encode("utf-8")
    return hashlib.sha256(raw).hexdigest()


def _upper_float(value: object, *, maximum: float = 1.0) -> float:
    """Convert an exact JSON decimal to float64 without rounding a bound down."""
    if isinstance(value, bool) or not isinstance(value, (numbers.Real, Decimal)):
        raise ValueError("TV bound must be a real JSON number")
    if isinstance(value, Decimal):
        if not value.is_finite():
            raise ValueError("TV bound must be finite")
        exact = Fraction(value)
    else:
        if not math.isfinite(float(value)):
            raise ValueError("TV bound must be finite")
        exact = Fraction.from_float(float(value))
    if exact < 0 or exact > Fraction.from_float(maximum):
        raise ValueError(f"upper bound must lie in [0, {maximum}]")
    result = float(exact)
    if not math.isfinite(result):
        raise ValueError("TV bound is outside finite float64 range")
    if Fraction.from_float(result) < exact:
        result = math.nextafter(result, math.inf)
    return result


def read_per_block_tv_bounds(
    source_snapshot: SourceByteSnapshot,
    *,
    source_name: str,
    expected_target_law_id: str,
    expected_burn_in_blocks: int,
    expected_ordered_block_ids: Sequence[str],
) -> dict[str, Any]:
    """Parse and bind one TV-bound JSON file from captured snapshot bytes."""
    if not isinstance(source_snapshot, SourceByteSnapshot):
        return {"status": "ABSTAIN_TV_SOURCE_SNAPSHOT_INVALID",
                "reasons": ["source_snapshot_type_invalid"]}
    if not isinstance(source_name, str) or not source_name.strip():
        return {"status": "ABSTAIN_TV_SOURCE_SCHEMA", "reasons": ["source_name_invalid"]}
    if (not isinstance(expected_target_law_id, str)
            or not expected_target_law_id.strip()):
        return {"status": "ABSTAIN_TV_SOURCE_SCHEMA", "reasons": ["target_law_id_invalid"]}
    if (isinstance(expected_burn_in_blocks, bool)
            or not isinstance(expected_burn_in_blocks, int)
            or expected_burn_in_blocks < 0):
        return {"status": "ABSTAIN_TV_SOURCE_SCHEMA", "reasons": ["burn_in_invalid"]}
    if (not isinstance(expected_ordered_block_ids, Sequence)
            or isinstance(expected_ordered_block_ids, (str, bytes))):
        return {"status": "ABSTAIN_TV_SOURCE_SCHEMA", "reasons": ["planned_block_ids_invalid"]}
    planned_ids = list(expected_ordered_block_ids)
    if (not planned_ids
            or not all(isinstance(item, str) and item.strip() for item in planned_ids)
            or len(set(planned_ids)) != len(planned_ids)):
        return {"status": "ABSTAIN_TV_SOURCE_SCHEMA", "reasons": ["planned_block_ids_invalid"]}

    try:
        raw = source_snapshot.read_bytes(source_name)
    except (KeyError, ValueError, TypeError):
        return {
            "status": "ABSTAIN_TV_SOURCE_SNAPSHOT_INCOMPLETE",
            "reasons": ["tv_bounds_source_not_captured_as_valid"],
            "source_name": source_name,
            "source_denominator": {"planned": 1, "valid": 0, "failed": 0, "abstained": 1},
        }
    source_sha256 = hashlib.sha256(raw).hexdigest()
    try:
        payload = json.loads(
            raw.decode("utf-8"), object_pairs_hook=_unique_object,
            parse_float=Decimal,
            parse_constant=_reject_constant,
        )
    except (UnicodeDecodeError, json.JSONDecodeError, ValueError):
        return {
            "status": "ABSTAIN_TV_SOURCE_JSON",
            "reasons": ["tv_bounds_source_json_invalid"],
            "source_name": source_name,
            "source_sha256": source_sha256,
            "source_denominator": {"planned": 1, "valid": 0, "failed": 1, "abstained": 0},
        }

    expected_fields_v1 = {
        "schema", "scope", "target_law_id", "burn_in_blocks",
        "ordered_block_ids", "tv_upper_bounds",
    }
    schema = payload.get("schema") if isinstance(payload, dict) else None
    expected_fields = (expected_fields_v1 if schema == TV_BOUNDS_SOURCE_SCHEMA else
                       expected_fields_v1 | {
                           "score_scope", "score_contract_id", "score_contract_sha256",
                           "score_oscillation_upper_bound",
                       } if schema == TV_BOUNDS_SCORE_RANGE_SCHEMA else None)
    if not isinstance(payload, dict) or expected_fields is None or set(payload) != expected_fields:
        return {
            "status": "ABSTAIN_TV_SOURCE_SCHEMA",
            "reasons": ["tv_bounds_source_fields_invalid"],
            "source_name": source_name,
            "source_sha256": source_sha256,
            "source_denominator": {"planned": 1, "valid": 0, "failed": 1, "abstained": 0},
        }
    if schema not in {TV_BOUNDS_SOURCE_SCHEMA, TV_BOUNDS_SCORE_RANGE_SCHEMA}:
        return {"status": "ABSTAIN_TV_SOURCE_SCHEMA", "reasons": ["tv_bounds_source_schema_mismatch"],
                "source_name": source_name, "source_sha256": source_sha256,
                "source_denominator": {"planned": 1, "valid": 0, "failed": 1, "abstained": 0}}
    if payload["scope"] != "each_scored_block_marginal":
        return {"status": "ABSTAIN_TV_SOURCE_SCOPE", "reasons": ["tv_bounds_scope_mismatch"],
                "source_name": source_name, "source_sha256": source_sha256,
                "source_denominator": {"planned": 1, "valid": 0, "failed": 1, "abstained": 0}}
    if payload["target_law_id"] != expected_target_law_id:
        return {"status": "ABSTAIN_TV_SOURCE_TARGET_LAW", "reasons": ["target_law_id_mismatch"],
                "source_name": source_name, "source_sha256": source_sha256,
                "source_denominator": {"planned": 1, "valid": 0, "failed": 1, "abstained": 0}}
    burn_in = payload["burn_in_blocks"]
    if (isinstance(burn_in, bool) or not isinstance(burn_in, int)
            or burn_in != expected_burn_in_blocks):
        return {"status": "ABSTAIN_TV_SOURCE_BURN_IN", "reasons": ["burn_in_mismatch"],
                "source_name": source_name, "source_sha256": source_sha256,
                "source_denominator": {"planned": 1, "valid": 0, "failed": 1, "abstained": 0}}
    ids = payload["ordered_block_ids"]
    if (not isinstance(ids, list)
            or not all(isinstance(item, str) and item.strip() for item in ids)
            or len(ids) != len(set(ids))
            or ids != planned_ids):
        return {"status": "ABSTAIN_TV_SOURCE_BLOCK_ORDER", "reasons": ["ordered_block_ids_mismatch"],
                "source_name": source_name, "source_sha256": source_sha256,
                "source_denominator": {"planned": 1, "valid": 0, "failed": 1, "abstained": 0}}
    bounds = payload["tv_upper_bounds"]
    numeric_bounds: list[float] = []
    valid_bounds = isinstance(bounds, list) and len(bounds) == len(planned_ids)
    if valid_bounds:
        for value in bounds:
            try:
                number = _upper_float(value)
            except (OverflowError, TypeError, ValueError):
                valid_bounds = False
                break
            if not math.isfinite(number) or not 0.0 <= number <= 1.0:
                valid_bounds = False
                break
            numeric_bounds.append(number)
    if not valid_bounds:
        return {"status": "ABSTAIN_TV_SOURCE_BOUNDS", "reasons": ["tv_upper_bounds_invalid"],
                "source_name": source_name, "source_sha256": source_sha256,
                "source_denominator": {"planned": 1, "valid": 0, "failed": 1, "abstained": 0}}

    numeric_oscillation: float | None = None
    score_contract_id = None
    score_contract_sha256 = None
    if schema == TV_BOUNDS_SCORE_RANGE_SCHEMA:
        score_contract_id = payload["score_contract_id"]
        score_contract_sha256 = payload["score_contract_sha256"]
        raw_oscillation = payload["score_oscillation_upper_bound"]
        valid_score_bounds = (
            payload["score_scope"] == _SCORE_SCOPE
            and isinstance(score_contract_id, str) and bool(score_contract_id.strip())
            and isinstance(score_contract_sha256, str)
            and len(score_contract_sha256) == 64
            and set(score_contract_sha256) <= _HASH_CHARS
            and not isinstance(raw_oscillation, bool)
            and isinstance(raw_oscillation, (numbers.Real, Decimal))
        )
        if valid_score_bounds:
            try:
                number = _upper_float(raw_oscillation, maximum=2.0)
            except (OverflowError, TypeError, ValueError):
                valid_score_bounds = False
            else:
                if not math.isfinite(number) or not 0.0 <= number <= 2.0:
                    valid_score_bounds = False
                else:
                    numeric_oscillation = number
        if not valid_score_bounds:
            return {
                "status": "ABSTAIN_TV_SOURCE_SCORE_BOUNDS",
                "reasons": ["score_range_contract_or_bounds_invalid"],
                "source_name": source_name,
                "source_sha256": source_sha256,
                "source_denominator": {"planned": 1, "valid": 0, "failed": 1, "abstained": 0},
            }

    receipt_payload = {
        "schema": (TV_SCORE_RANGE_RECEIPT_SCHEMA if schema == TV_BOUNDS_SCORE_RANGE_SCHEMA
                   else TV_RECEIPT_SCHEMA),
        "scope": payload["scope"],
        "target_law_id": payload["target_law_id"],
        "burn_in_blocks": burn_in,
        "ordered_block_ids": list(ids),
        "tv_upper_bounds": numeric_bounds,
        "bound_source_sha256": source_sha256,
    }
    if schema == TV_BOUNDS_SCORE_RANGE_SCHEMA:
        receipt_payload.update({
            "score_scope": payload["score_scope"],
            "score_contract_id": score_contract_id,
            "score_contract_sha256": score_contract_sha256,
            "score_oscillation_upper_bound": numeric_oscillation,
        })
    receipt = {
        **receipt_payload,
        "receipt_sha256": _canonical_sha256(receipt_payload),
    }
    return {
        "status": "VALID_SOURCE_BINDING",
        "reasons": [],
        "source_name": source_name,
        "source_sha256": source_sha256,
        "ordered_block_ids": list(ids),
        "tv_upper_bounds": numeric_bounds,
        "tv_receipt": receipt,
        "score_contract_id": score_contract_id,
        "score_contract_sha256": score_contract_sha256,
        "score_oscillation_upper_bound": numeric_oscillation if schema == TV_BOUNDS_SCORE_RANGE_SCHEMA else None,
        "source_denominator": {"planned": 1, "valid": 1, "failed": 0, "abstained": 0},
        "authority_authenticated": False,
        "tv_bound_derivation_authenticated": False,
    }


def conditional_block_risk_markov_lcb_from_tv_snapshot(
    raw_differences: object,
    *,
    valid_blocks: object,
    planned_block_ids: Sequence[str],
    tv_bounds_snapshot: SourceByteSnapshot,
    tv_bounds_source_name: str,
    target_law_id: str,
    burn_in_blocks: int,
    **lcb_kwargs: Any,
) -> dict[str, Any]:
    """Read a bound from captured bytes, then call the per-block TV LCB route.

    ``lcb_kwargs`` are the remaining arguments accepted by
    ``conditional_block_risk_markov_lcb`` and must include the separate
    whole-path ``initial_law_tv_bound``. The explicit ``burn_in_blocks`` value
    is forwarded to both the source contract and the LCB reducer.
    """
    source = read_per_block_tv_bounds(
        tv_bounds_snapshot,
        source_name=tv_bounds_source_name,
        expected_target_law_id=target_law_id,
        expected_burn_in_blocks=burn_in_blocks,
        expected_ordered_block_ids=planned_block_ids,
    )
    if source["status"] != "VALID_SOURCE_BINDING":
        return {
            "schema": "pion-bounded-block-risk-markov-lcb-v1",
            "status": source["status"],
            "reasons": source["reasons"],
            "tv_source_reader": source,
            "comparisons": [], "certified": False, "physical_score": None,
        }
    result = conditional_block_risk_markov_lcb(
        raw_differences,
        valid_blocks=valid_blocks,
        burn_in_blocks=burn_in_blocks,
        per_block_tv_receipt=source["tv_receipt"],
        planned_block_ids=list(planned_block_ids),
        expected_tv_bounds_source_sha256=source["source_sha256"],
        **lcb_kwargs,
    )
    return {**result, "tv_source_reader": source}
