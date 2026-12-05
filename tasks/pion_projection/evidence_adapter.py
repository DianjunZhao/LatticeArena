"""Pion gate for the selected bounded block-risk protocol.

The adapter binds the shared evidence schema to the frozen F=3 score/anchor
defaults and planned denominators. By default it requires either explicit
source-root/path mappings or per-route immutable source snapshots before a
complete bundle can reach ``draft``. A snapshot can also be consumed by the
task reader so the gate rechecks the same retained bytes. This matches supplied
digests only; it does not authenticate digest authority, reviewer identity,
independence, or physical validity, and it does not compute an LCB or certify a
physical score. A passing result is still draft-only.
"""
from __future__ import annotations

import hashlib
import json
import math
import re
from decimal import Decimal, InvalidOperation
from fractions import Fraction
from pathlib import Path
from typing import Any

from core.evidence import (
    apply_evidence_bundle_gate,
    apply_evidence_bundle_gate_with_source_bytes,
    inspect_evidence_envelope,
)
from core.receipts import RECEIPT_SCHEMA, run_receipt as normalize_run_receipt
from core.source_integrity import (
    SourceByteSnapshot,
    capture_source_snapshot,
    verify_source_snapshot,
)
from .bounded_block_risk_contract import selected_protocol
from .bounded_block_risk_iut import iut_joint_markov_score_decision
from .production_source_reader import (
    read_pion_production_snapshot,
    read_pion_score_prediction_table,
)


STAGE = "statistical"
_SHA256 = re.compile(r"^[0-9a-f]{64}$")
_SCORE_SOURCE_KEYS = frozenset({
    "manifest", "score_map", "block_chain_receipt", "gamma_ps_receipt",
    "initial_law_tv_receipt", "review_receipt",
})
_ANCHOR_SOURCE_KEYS = frozenset({
    "manifest", "scalar_map", "coverage_receipt",
    "anchor_chain_receipt", "gamma_ps_receipt", "initial_law_tv_receipt",
    "support_receipt", "review_receipt",
})
_ANCHOR_SCALAR_BRIDGE_KEYS = frozenset({
    "common_bias_receipt", "branch_coverage_receipt",
})
_COMMON_BIAS_RECEIPT_SCHEMA = "pion-anchor-common-bias-receipt-v2"
_COMMON_BIAS_RECEIPT_KEYS = frozenset({
    "schema", "status", "map_id", "map_sha256", "target_reference_sha256",
    "review_scope_sha256", "quantity", "bound_over_R", "support_interval",
    "branch_coverage_receipt_sha256", "branch_difference_intervals",
    "branch_set_sha256",
})
_COMMON_BIAS_QUANTITY = "abs(E[anchor_scalar_map]-m_star)/R"
_BRANCH_COVERAGE_RECEIPT_SCHEMA = "pion-anchor-branch-coverage-v1"
_BRANCH_COVERAGE_RECEIPT_KEYS = frozenset({
    "schema", "target_reference_sha256", "anchor_scalar_map_sha256",
    "review_scope_sha256", "branch_set_sha256", "branch_ids",
    "coverage_scope", "coverage_method",
})


def _sha256(value: object) -> bool:
    return isinstance(value, str) and _SHA256.fullmatch(value) is not None


def score_map_sha256() -> str:
    """Hash the selected bounded score definition in canonical JSON form."""
    protocol = selected_protocol()
    score = protocol["score"]
    payload = {
        "protocol_id": protocol["protocol_id"],
        "prediction_domain": score["prediction_domain"],
        "units": score["units"],
        "R": score["R"],
        "formula": score["formula"],
        "clipping_interval": score["clipping_interval"],
        "failure_policy": score["failure_policy"],
    }
    encoded = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode()
    return hashlib.sha256(encoded).hexdigest()


def _expected_fields(anchor_scalar_map_id: str,
                     anchor_scalar_map_sha256: str) -> dict[str, dict[str, Any]]:
    protocol = selected_protocol()
    score = protocol["score"]
    family = protocol["comparison_family"]
    dependence = protocol["dependence_design"]
    anchor = protocol["anchor_design"]
    score_hash = score_map_sha256()
    score_family_id = f"{protocol['protocol_id']}/score-F{family['F']}"
    anchor_family_id = f"{protocol['protocol_id']}/anchor"
    return {
        "score": {
            "task": "pion_projection",
            "evidence_kind": "score_dependence",
            "chain.state_unit": "length-5 saved-configuration macroblock",
            "observable.map_id": f"{protocol['protocol_id']}/bounded-score-map",
            "observable.map_sha256": score_hash,
            "observable.support.lower": -1.0,
            "observable.support.upper": 1.0,
            "observable.support.unit": "bounded score",
            "method.name": dependence["method"],
            "dependence.mode": "markov",
            "confidence.family_id": score_family_id,
            "confidence.alpha_total": family["alpha_total"],
            "confidence.alpha_allocated": family["alpha_score"],
            "confidence.family_size": family["F"],
        },
        "anchor": {
            "task": "pion_projection",
            "evidence_kind": "anchor_coverage",
            "chain.state_unit": "saved gauge-configuration state",
            "observable.map_id": anchor_scalar_map_id,
            "observable.map_sha256": anchor_scalar_map_sha256,
            "observable.support.lower": anchor["support_interval"][0],
            "observable.support.upper": anchor["support_interval"][1],
            "observable.support.unit": score["units"],
            "method.name": anchor["method"],
            "dependence.mode": "markov",
            "confidence.family_id": anchor_family_id,
            "confidence.alpha_total": family["alpha_total"],
            "confidence.alpha_allocated": family["alpha_anchor"],
            "confidence.family_size": 1,
        },
    }


def _validate_denominators(receipt: object) -> list[str]:
    reasons: list[str] = []
    if not isinstance(receipt, dict) or receipt.get("schema") != RECEIPT_SCHEMA:
        return [f"receipt.schema must be {RECEIPT_SCHEMA!r}"]
    try:
        normalized = normalize_run_receipt(
            receipt.get("scenario"), receipt.get("denominators"),
            artifact_hashes=receipt.get("artifact_hashes"),
            text_flow=receipt.get("text_flow"),
            reason_rows=receipt.get("reason_rows"),
        )
    except (TypeError, ValueError) as exc:
        return [str(exc)]
    if receipt.get("status") != normalized["status"]:
        reasons.append("receipt.status does not match its denominator counts")
    protocol = selected_protocol()
    family_size = protocol["comparison_family"]["F"]
    planned = {
        "score_family_blocks": (
            protocol["dependence_design"]["planned_scored_blocks"] * family_size
        ),
        "anchor_units": protocol["anchor_design"]["planned_anchor_units"],
    }
    if set(normalized["denominators"]) != set(planned):
        reasons.append(
            "statistical receipt denominators must be exactly score_family_blocks and anchor_units"
        )
    for name, expected_count in planned.items():
        counts = normalized["denominators"].get(name)
        if counts is None:
            continue
        if counts["planned"] != expected_count:
            reasons.append(
                f"{name}: planned {counts['planned']}, expected {expected_count}"
            )
        if counts["not_run"] != 0:
            reasons.append(f"{name}: {counts['not_run']} planned units remain not_run")
        if name == "score_family_blocks":
            if (counts["valid"] + counts["failed"] != expected_count
                    or counts["abstained"]):
                reasons.append(
                    f"{name}: every planned score needs a value or a declared failure loss"
                )
        elif (counts["valid"] != expected_count or counts["failed"]
              or counts["abstained"]):
            reasons.append(
                f"{name}: expected all {expected_count} units to yield a bounded task value"
            )
    return reasons


def _score_table_denominator_reasons(receipt: object, score_table: dict[str, Any]) -> list[str]:
    """Require the run receipt to match source-bound per-comparison outcomes."""
    if not isinstance(receipt, dict):
        return ["score table has no matching run receipt"]
    try:
        normalized = normalize_run_receipt(
            receipt.get("scenario"), receipt.get("denominators"),
            artifact_hashes=receipt.get("artifact_hashes"),
            text_flow=receipt.get("text_flow"), reason_rows=receipt.get("reason_rows"),
        )
    except (TypeError, ValueError) as exc:
        return [f"score table run receipt cannot be normalized: {exc}"]
    recorded = normalized["denominators"].get("score_family_blocks")
    planned = sum(row["planned"] for row in score_table["comparison_denominators"].values())
    complete = sum(row["valid"] for row in score_table["comparison_denominators"].values())
    failed = sum(row["failed"] for row in score_table["comparison_denominators"].values())
    unresolved = sum(row["unresolved"] for row in score_table["comparison_denominators"].values())
    if recorded is None or (
            recorded["planned"] != planned or recorded["valid"] != complete
            or recorded["failed"] != failed or recorded["abstained"] != unresolved
            or recorded["not_run"] != 0):
        return ["score table outcomes do not match the receipt's planned/valid/failed/abstained denominator"]
    return []


def _validate_source_hash_routes(
    value: object, *, allow_direct_target_route: bool = False,
) -> list[str]:
    if not isinstance(value, dict) or set(value) != {"score", "anchor"}:
        return ["required_source_hashes_by_envelope must contain exactly score and anchor routes"]
    reasons: list[str] = []
    for route, required in (("score", _SCORE_SOURCE_KEYS), ("anchor", _ANCHOR_SOURCE_KEYS)):
        hashes = value.get(route)
        if not isinstance(hashes, dict):
            reasons.append(f"{route}: required source hashes must be a mapping")
            continue
        route_required = required
        if route == "anchor":
            if allow_direct_target_route:
                route_required -= _ANCHOR_SCALAR_BRIDGE_KEYS
            else:
                route_required |= _ANCHOR_SCALAR_BRIDGE_KEYS
        missing = sorted(route_required - set(hashes))
        if missing:
            reasons.append(f"{route}: missing required source hashes {missing}")
        for name, digest in hashes.items():
            if not _sha256(digest):
                reasons.append(f"{route}: source hash {name!r} is not lowercase SHA-256")
    return reasons


def _outward_float(value: Fraction, *, lower: bool) -> float:
    """Convert an exact endpoint to the corresponding outward float64 bound."""
    result = float(value)
    represented = Fraction.from_float(result)
    if lower and represented > value:
        result = math.nextafter(result, -math.inf)
    elif not lower and represented < value:
        result = math.nextafter(result, math.inf)
    return result


def _production_target_interval(production_intake: dict[str, Any]) -> list[Fraction]:
    exact_lower, exact_upper = map(Fraction, production_intake["interval_hull"])
    score_domain = selected_protocol()["score"]["prediction_domain"]
    lower, upper = map(lambda value: Fraction(str(value)), score_domain)
    # Preserve the exact rational endpoints through the IUT. Float conversion
    # belongs only in its human-readable output fields.
    return [
        max(lower, exact_lower),
        min(upper, exact_upper),
    ]


def _score_path_float(path: dict[str, Any], name: str, *, lower: bool) -> float:
    return _outward_float(Fraction(path[name]), lower=lower)


def _production_path_envelope_reasons(
    envelopes: dict[str, Any], source_hashes: dict[str, dict[str, str]],
    production_intake: dict[str, Any],
) -> list[str]:
    """Require production lineage and path receipts to match both envelopes."""
    reasons: list[str] = []
    paths = production_intake.get("paths")
    if not isinstance(paths, dict):
        return ["production intake does not contain both path receipts"]
    for route, chain_role in (("score", "block_chain_receipt"),
                              ("anchor", "anchor_chain_receipt")):
        path = paths.get(route)
        envelope = envelopes.get(route)
        hashes = source_hashes.get(route)
        if not isinstance(path, dict) or not isinstance(envelope, dict) or not isinstance(hashes, dict):
            reasons.append(f"{route}: production path/envelope/source-hash binding is incomplete")
            continue
        source_links = {
            chain_role: "lineage_sha256",
            "gamma_ps_receipt": "coverage_proof_sha256",
            "initial_law_tv_receipt": "coverage_sha256",
        }
        if route == "anchor":
            source_links["coverage_receipt"] = "coverage_sha256"
        for role, path_field in source_links.items():
            if hashes.get(role) != path.get(path_field):
                reasons.append(f"{route}: {role} does not bind the production {path_field}")
        try:
            dependence = envelope["dependence"]
            if envelope["chain"]["chain_id"] != path["chain_id"]:
                reasons.append(f"{route}: envelope chain ID differs from the production lineage")
            if Fraction(str(dependence["gamma_ps_lower"])) != Fraction(path["gamma_ps_lower"]):
                reasons.append(f"{route}: envelope gap lower bound differs from the production receipt")
            if Fraction(str(dependence["tv_bound_after_burn_in"])) != Fraction(path["path_tv_upper"]):
                reasons.append(f"{route}: envelope initial-law TV bound differs from the production receipt")
            burn_in = dependence["burn_in"]
            if (burn_in["count"] != path["burn_in_units"]
                    or burn_in["unit"] != path["burn_in_unit"]):
                reasons.append(f"{route}: envelope burn-in count/unit differs from the production lineage")
        except (KeyError, TypeError, ValueError, ZeroDivisionError):
            reasons.append(f"{route}: production path and envelope claims cannot be compared")
    return reasons


def _validate_source_hash_links(envelopes: object,
                                required_hashes: object) -> list[str]:
    if not isinstance(envelopes, dict) or not isinstance(required_hashes, dict):
        return []
    reasons: list[str] = []
    for route in ("score", "anchor"):
        if route not in required_hashes:
            continue
        result = inspect_evidence_envelope(envelopes.get(route), require_review=True)
        if result["status"] != "SCHEMA_COMPLETE_NOT_CERTIFIED":
            continue
        normalized = result["normalized_envelope"]
        hashes = required_hashes[route]
        required = _SCORE_SOURCE_KEYS if route == "score" else _ANCHOR_SOURCE_KEYS
        if route == "anchor":
            required = required - {"score_anchor_independence_receipt"}
        if not isinstance(hashes, dict) or not required.issubset(hashes):
            continue
        if hashes["manifest"] != normalized["chain"]["manifest_sha256"]:
            reasons.append(f"{route}: required manifest hash does not bind the chain manifest")
        if hashes["review_receipt"] != normalized["review"]["receipt_sha256"]:
            reasons.append(f"{route}: required review hash does not bind the review receipt")
        map_key = "score_map" if route == "score" else "scalar_map"
        if hashes[map_key] != normalized["observable"]["map_sha256"]:
            reasons.append(f"{route}: required observable-map hash does not bind the envelope map")
        if route == "anchor" and normalized["dependence"]["mode"] != "markov":
            reasons.append("anchor: selected route requires a Markov-chain envelope")
    return reasons


def _snapshot_source_verification(
    snapshots: dict[str, SourceByteSnapshot],
    required_hashes: dict[str, dict[str, str]],
) -> dict[str, Any]:
    roots = {
        str(Path(snapshots[route].root).resolve(strict=False))
        for route in ("score", "anchor")
    }
    entries: dict[str, dict[str, Any]] = {}
    for route in ("score", "anchor"):
        verification = verify_source_snapshot(snapshots[route], required_hashes[route])
        for name, entry in verification["entries"].items():
            entries[f"{route}::{name}"] = dict(entry)
    all_entries = list(entries.values())
    counts = {
        key: sum(entry.get("status") == key for entry in all_entries)
        for key in ("valid", "failed", "abstained")
    }
    root_binding = {
        "status": "same_root" if len(roots) == 1 else "different_roots",
        "root_count": len(roots),
        "roots_disclosed": False,
    }
    bundle_payload = {
        "root_sha256": hashlib.sha256("\0".join(sorted(roots)).encode()).hexdigest(),
        "sources": {
            name: entry.get("observed_sha256")
            for name, entry in sorted(entries.items())
        },
    }
    bundle_sha256 = hashlib.sha256(
        json.dumps(bundle_payload, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()
    return {
        "schema": "latticearena-source-byte-verification-v1",
        "status": "verified" if counts["valid"] == len(all_entries) and len(roots) == 1 else "incomplete",
        "read_mode": "immutable_snapshot",
        "root_binding": root_binding,
        "snapshot_bundle_sha256": bundle_sha256,
        "denominator": {
            "unit": "source_file", "planned": len(all_entries),
            **counts, "not_run": 0,
        },
        "entries": entries,
    }


def _capture_pion_source_snapshots(
    source_root: str | Path,
    source_hashes: dict[str, dict[str, str]],
    source_paths: dict[str, dict[str, str]],
) -> dict[str, SourceByteSnapshot]:
    """Capture both evidence routes in one immutable package-root read."""
    flat_hashes: dict[str, str] = {}
    flat_paths: dict[str, str] = {}
    for route in ("score", "anchor"):
        if not isinstance(source_paths.get(route), dict):
            raise ValueError(f"{route}: source paths must be a mapping")
        for name, digest in source_hashes[route].items():
            key = f"{route}::{name}"
            flat_hashes[key] = digest
            if name in source_paths[route]:
                flat_paths[key] = source_paths[route][name]

    # Match the previous per-route 64 MiB limit while capturing the joint root.
    bundle = capture_source_snapshot(
        source_root, flat_hashes, flat_paths, max_total_bytes=128 * 1024 * 1024,
    )
    snapshots: dict[str, SourceByteSnapshot] = {}
    for route in ("score", "anchor"):
        hashes = dict(source_hashes[route])
        paths = {name: source_paths[route].get(name) for name in hashes}
        snapshots[route] = SourceByteSnapshot(
            root=bundle.root,
            expected_hashes=hashes,
            source_paths=paths,
            source_bytes={
                name: bundle.source_bytes[f"{route}::{name}"]
                for name in hashes if f"{route}::{name}" in bundle.source_bytes
            },
            capture_entries={
                name: bundle.capture_entries[f"{route}::{name}"]
                for name in hashes if f"{route}::{name}" in bundle.capture_entries
            },
            max_total_bytes=bundle.max_total_bytes,
        )
    return snapshots


def _common_bias_receipt_reasons(
    payload: bytes,
    *,
    envelopes: object,
    anchor_scalar_map_id: str,
    anchor_scalar_map_sha256: str,
    common_bias_bound_over_R: float,
    target_reference_sha256: object,
    observed_branch_coverage_sha256: str | None,
    branch_coverage_payload: bytes | None,
) -> tuple[list[str], dict[str, Any]]:
    """Check that the byte-bound C/R claim matches the current map/reference.

    A successful check verifies internal links only. It does not authenticate
    the reviewer or prove that the claimed common-bias bound is scientifically
    valid; the evidence bundle can still advance only to draft.
    """
    reasons: list[str] = []
    replay: dict[str, Any] = {
        "branch_count": 0,
        "computed_C_over_R_exact": None,
        "branch_coverage_authenticated": False,
        "branch_coverage_structurally_validated": False,
    }

    def no_duplicates(pairs):
        result = {}
        for key, value in pairs:
            if key in result:
                raise ValueError(f"duplicate JSON key: {key}")
            result[key] = value
        return result

    try:
        receipt = json.loads(
            payload.decode("utf-8"), object_pairs_hook=no_duplicates,
            # Keep JSON decimal claims exact.  Parsing through binary64 first
            # can round a value just above the frozen 1/100 limit down to it.
            parse_float=Decimal,
            parse_constant=lambda token: (_ for _ in ()).throw(
                ValueError(f"non-finite JSON token {token}")),
        )
    except (UnicodeDecodeError, json.JSONDecodeError, ValueError) as exc:
        return [f"anchor common-bias receipt is not strict JSON: {exc}"], replay
    if not isinstance(receipt, dict) or set(receipt) != _COMMON_BIAS_RECEIPT_KEYS:
        return ["anchor common-bias receipt keys do not match the selected schema"], replay
    if receipt.get("schema") != _COMMON_BIAS_RECEIPT_SCHEMA:
        reasons.append("anchor common-bias receipt schema mismatch")
    if receipt.get("status") != "reviewed_claim":
        reasons.append("anchor common-bias receipt must carry reviewed_claim status")
    if receipt.get("map_id") != anchor_scalar_map_id:
        reasons.append("anchor common-bias receipt map ID mismatch")
    if receipt.get("map_sha256") != anchor_scalar_map_sha256:
        reasons.append("anchor common-bias receipt map hash mismatch")
    if (not _sha256(target_reference_sha256)
            or receipt.get("target_reference_sha256") != target_reference_sha256):
        reasons.append("anchor common-bias receipt does not bind the validated reference stage")
    if receipt.get("quantity") != _COMMON_BIAS_QUANTITY:
        reasons.append("anchor common-bias receipt quantity mismatch")
    support = selected_protocol()["anchor_design"]["support_interval"]
    observed_support = receipt.get("support_interval")
    try:
        support_matches = (
            isinstance(observed_support, list)
            and len(observed_support) == 2
            and all(not isinstance(item, bool) for item in observed_support)
            and [Decimal(str(item)) for item in observed_support]
            == [Decimal(str(item)) for item in support]
        )
    except (InvalidOperation, ValueError):
        support_matches = False
    if not support_matches:
        reasons.append("anchor common-bias receipt support interval mismatch")
    bound = receipt.get("bound_over_R")
    if (isinstance(bound, bool) or not isinstance(bound, (int, float, Decimal))
            or (isinstance(bound, float) and not math.isfinite(bound))
            or (isinstance(bound, Decimal) and not bound.is_finite())
            or bound < 0):
        reasons.append("anchor common-bias receipt bound_over_R must be finite and nonnegative")
    else:
        cap = Decimal(str(selected_protocol()["anchor_design"][
            "common_bias_bound_C_max_over_R"
        ]))
        try:
            captured_bound = Fraction(bound if isinstance(bound, Decimal) else Decimal(str(bound)))
            caller_bound = Fraction(Decimal(str(common_bias_bound_over_R)))
        except (InvalidOperation, ValueError):
            reasons.append("anchor common-bias C/R cannot be represented as an exact decimal")
        else:
            if captured_bound > Fraction(cap):
                reasons.append("captured common-bias receipt bound_over_R exceeds the selected maximum")
            if caller_bound < captured_bound:
                reasons.append("caller C/R is smaller than the captured common-bias receipt bound")

    try:
        if (observed_branch_coverage_sha256 is None or
                receipt.get("branch_coverage_receipt_sha256") != observed_branch_coverage_sha256):
            raise ValueError("branch coverage digest differs from verified anchor branch_coverage_receipt bytes")
        if branch_coverage_payload is None:
            raise ValueError("captured anchor branch_coverage_receipt bytes are unavailable")
        if hashlib.sha256(branch_coverage_payload).hexdigest() != observed_branch_coverage_sha256:
            raise ValueError("branch coverage payload digest differs from captured source digest")
        rows = receipt.get("branch_difference_intervals")
        if not isinstance(rows, list) or not rows:
            raise ValueError("branch_difference_intervals must be a nonempty list")
        branch_ids: set[str] = set()
        signed_bounds: list[Fraction] = []
        for index, row in enumerate(rows):
            if not isinstance(row, dict) or set(row) != {"branch_id", "lower", "upper"}:
                raise ValueError(f"branch_difference_intervals[{index}] has invalid fields")
            branch_id = row.get("branch_id")
            if not isinstance(branch_id, str) or not branch_id.strip() or branch_id in branch_ids:
                raise ValueError(f"branch_difference_intervals[{index}].branch_id must be unique and nonempty")
            branch_ids.add(branch_id)
            endpoints = []
            for side in ("lower", "upper"):
                raw = row.get(side)
                if not isinstance(raw, str):
                    raise ValueError(f"branch_difference_intervals[{index}].{side} must be an exact decimal string")
                value = Decimal(raw)
                if not value.is_finite():
                    raise ValueError(f"branch_difference_intervals[{index}].{side} must be finite")
                endpoints.append(Fraction(value))
            if endpoints[0] > endpoints[1]:
                raise ValueError(f"branch_difference_intervals[{index}] has reversed endpoints")
            signed_bounds.append(max(abs(endpoints[0]), abs(endpoints[1])))
        canonical_rows = json.dumps(
            rows, sort_keys=True, separators=(",", ":"), ensure_ascii=False,
            allow_nan=False,
        ).encode("utf-8")
        expected_branch_set_sha = hashlib.sha256(canonical_rows).hexdigest()
        if receipt.get("branch_set_sha256") != expected_branch_set_sha:
            raise ValueError("branch_set_sha256 does not match the frozen signed-interval rows")

        coverage = json.loads(
            branch_coverage_payload.decode("utf-8"),
            object_pairs_hook=no_duplicates,
            parse_constant=lambda token: (_ for _ in ()).throw(
                ValueError(f"non-finite JSON token {token}")),
        )
        if not isinstance(coverage, dict) or set(coverage) != _BRANCH_COVERAGE_RECEIPT_KEYS:
            raise ValueError("branch coverage receipt keys do not match the selected schema")
        if coverage.get("schema") != _BRANCH_COVERAGE_RECEIPT_SCHEMA:
            raise ValueError("branch coverage receipt schema mismatch")
        expected_links = {
            "target_reference_sha256": target_reference_sha256,
            "anchor_scalar_map_sha256": anchor_scalar_map_sha256,
            "review_scope_sha256": receipt.get("review_scope_sha256"),
            "branch_set_sha256": expected_branch_set_sha,
        }
        for field, expected in expected_links.items():
            if coverage.get(field) != expected:
                raise ValueError(f"branch coverage receipt {field} mismatch")
        expected_branch_ids = [row["branch_id"] for row in rows]
        coverage_branch_ids = coverage.get("branch_ids")
        if (not isinstance(coverage_branch_ids, list)
                or coverage_branch_ids != expected_branch_ids):
            raise ValueError("branch coverage receipt branch_ids do not match signed interval rows")
        if coverage.get("coverage_scope") != "all-feasible-spectrum-branches":
            raise ValueError("branch coverage receipt must claim all-feasible-spectrum-branches scope")
        if (not isinstance(coverage.get("coverage_method"), str)
                or not coverage["coverage_method"].strip()):
            raise ValueError("branch coverage receipt coverage_method must be nonempty")
        score_range = Fraction(Decimal(str(selected_protocol()["score"]["R"])))
        computed = max(signed_bounds) / score_range
        replay.update({
            "branch_count": len(rows),
            "signed_branch_intervals": {
                row["branch_id"]: [str(Fraction(Decimal(row[k]))) for k in ("lower", "upper")]
                for row in rows
            },
            "computed_C_over_R_exact": f"{computed.numerator}/{computed.denominator}",
            "branch_coverage_receipt_sha256": receipt["branch_coverage_receipt_sha256"],
            "branch_coverage_structurally_validated": True,
            "branch_coverage_scope": coverage["coverage_scope"],
            "branch_coverage_method": coverage["coverage_method"],
        })
        if isinstance(bound, (int, float, Decimal)) and not isinstance(bound, bool):
            captured_exact = Fraction(Decimal(str(bound)))
            if captured_exact < computed:
                reasons.append("captured common-bias C/R understates the replayed branch envelope")
        caller_exact = Fraction(Decimal(str(common_bias_bound_over_R)))
        if caller_exact < computed:
            reasons.append("caller C/R is smaller than the replayed branch envelope")
        if computed > Fraction(Decimal(str(selected_protocol()["anchor_design"][
                "common_bias_bound_C_max_over_R"]
        ))):
            reasons.append("replayed branch envelope exceeds the selected common-bias maximum")
    except (InvalidOperation, TypeError, ValueError, ZeroDivisionError) as exc:
        reasons.append(f"anchor common-bias branch envelope cannot be replayed: {exc}")
    anchor_result = inspect_evidence_envelope(
        envelopes.get("anchor") if isinstance(envelopes, dict) else None,
        require_review=True,
    )
    if anchor_result["status"] == "SCHEMA_COMPLETE_NOT_CERTIFIED":
        expected_scope = anchor_result["normalized_envelope"]["review"]["scope_sha256"]
        if receipt.get("review_scope_sha256") != expected_scope:
            reasons.append("anchor common-bias receipt review scope does not match the envelope")
    else:
        reasons.append("anchor envelope is unavailable for common-bias receipt binding")
    return reasons, replay


def _common_bias_receipt_verification(
    reasons: list[str], replay: dict[str, Any] | None = None,
) -> dict[str, Any]:
    valid = not reasons
    return {
        "schema": "pion-anchor-common-bias-replay-v2",
        "status": "branch_arithmetic_replayed_not_certified" if valid else "rejected",
        "claim_status": "reviewed_claim",
        "authority": "not_authenticated",
        "denominator": {
            "unit": "captured_common_bias_receipt_claim",
            "planned": 1,
            "valid": int(valid),
            "failed": int(not valid),
            "abstained": 0,
            "not_run": 0,
        },
        "reasons": list(reasons),
        **(replay or {}),
    }


def _validate_protocol_claims(envelopes: object) -> list[str]:
    if not isinstance(envelopes, dict) or set(envelopes) != {"score", "anchor"}:
        return ["evidence bundle must contain exactly score and anchor envelopes"]
    reasons: list[str] = []
    results = {
        route: inspect_evidence_envelope(envelope, require_review=True)
        for route, envelope in envelopes.items()
    }
    for route, result in results.items():
        if result["status"] != "SCHEMA_COMPLETE_NOT_CERTIFIED":
            reasons.extend(f"{route}: {reason}" for reason in result["reasons"])
    if reasons:
        return reasons

    protocol = selected_protocol()
    score = results["score"]["normalized_envelope"]
    anchor = results["anchor"]["normalized_envelope"]
    design = protocol["dependence_design"]
    score_dependence = score["dependence"]
    if score_dependence["mode"] != "markov":
        reasons.append("score: selected primary route requires a bounded Markov chain")
    else:
        if score_dependence["gamma_ps_lower"] < design["gamma_ps_lower_bound_requirement"]:
            reasons.append("score: gamma_ps lower bound is below the selected minimum")
        if score_dependence["burn_in"]["count"] < design["burn_in_blocks"]:
            reasons.append("score: burn-in is shorter than the selected block count")
        if score_dependence["tv_bound_after_burn_in"] > design[
            "post_burn_in_tv_bound_per_comparison"
        ]:
            reasons.append("score: post-burn-in TV bound exceeds the selected maximum")
    anchor_dependence = anchor["dependence"]
    anchor_design = protocol["anchor_design"]
    if anchor_dependence["mode"] != "markov":
        reasons.append("anchor: selected primary route requires a bounded Markov chain")
    else:
        if anchor_dependence["gamma_ps_lower"] < anchor_design[
            "gamma_ps_lower_bound_requirement"
        ]:
            reasons.append("anchor: gamma_ps lower bound is below the selected minimum")
        if anchor_dependence["burn_in"]["count"] < anchor_design["burn_in_units"]:
            reasons.append("anchor: burn-in is shorter than the selected state count")
        if anchor_dependence["tv_bound_after_burn_in"] > anchor_design[
            "post_burn_in_tv_bound"
        ]:
            reasons.append("anchor: post-burn-in TV bound exceeds the selected maximum")
    return reasons


def apply_pion_statistical_evidence_gate(
    run_state: object,
    envelopes: object,
    receipt: object,
    *,
    anchor_scalar_map_id: str,
    anchor_scalar_map_sha256: str,
    common_bias_bound_over_R: float | None = None,
    required_source_hashes_by_envelope: object,
    source_root: str | Path | None = None,
    source_paths_by_envelope: object = None,
    source_snapshots_by_envelope: dict[str, SourceByteSnapshot] | None = None,
    require_source_bytes: bool = True,
    source_byte_mode: str = "production",
    expected_e_root_sha256: str | None = None,
    expected_run_spec_sha256: str | None = None,
) -> dict[str, Any]:
    """Apply the Pion statistical metadata gate and optionally verify bytes.

    The anchor map and evidence source hashes must come from externally reviewed
    receipts. In production, both target routes read the same source-bound score
    table and pointwise IUT. The scalar fallback constructs its physical target
    interval from the captured anchor-chain scalar mean box and signed C/R
    branch intervals; it does not require score/anchor independence because the
    target and score events are combined by their marginal error budgets.
    Production bytes must pass the E-root intake with separately pinned E and
    RunSpec hashes. Legacy diagnostic replay is explicitly labelled.
    Those consistency checks do not authenticate hash authority or prove the
    scientific bound. The adapter requires the operator, reference and
    numerical stages to be validated first and accepts only the selected
    12,000 family-block scores plus 4,000 anchor Markov states. A complete
    result advances ``statistical`` to ``draft`` only.
    """
    if (not hasattr(run_state, "status") or not hasattr(run_state, "summary")
            or not hasattr(run_state, "set") or not hasattr(run_state, "abstain")
            or not hasattr(run_state, "evidence_hash")):
        raise ValueError("run_state must provide status, evidence_hash, summary, set and abstain")
    if STAGE not in run_state.status:
        raise ValueError(f"unknown RunState stage {STAGE!r}")
    if run_state.status[STAGE] != "not_run":
        return {
            "status": "ABSTAIN_RUNSTATE_STAGE_ALREADY_USED",
            "reasons": [f"{STAGE} is already {run_state.status[STAGE]}"],
            "run_state": run_state.summary(),
            "certified": False,
            "physical_score": None,
        }
    if not isinstance(require_source_bytes, bool):
        reason = "require_source_bytes must be an explicit boolean"
        run_state.abstain(STAGE, reason)
        return {
            "status": "ABSTAIN_PION_STATISTICAL_ADAPTER",
            "reasons": [reason],
            "run_state": run_state.summary(),
            "certified": False,
            "physical_score": None,
        }

    reasons: list[str] = []
    if source_byte_mode not in ("production", "legacy_diagnostic"):
        reasons.append("source_byte_mode must be production or legacy_diagnostic")
    for stage in ("operator", "reference", "numerical"):
        if run_state.status.get(stage) != "validated":
            reasons.append(f"upstream {stage} stage must be validated before statistical evidence")

    if not isinstance(anchor_scalar_map_id, str) or not anchor_scalar_map_id.strip():
        reasons.append("anchor scalar map ID is missing")
    if not _sha256(anchor_scalar_map_sha256):
        reasons.append("anchor scalar map hash is missing or invalid")
    if common_bias_bound_over_R is not None and (
            not isinstance(common_bias_bound_over_R, (int, float))
            or isinstance(common_bias_bound_over_R, bool)
            or not math.isfinite(float(common_bias_bound_over_R))
            or common_bias_bound_over_R < 0):
        reasons.append("common-bias bound C/R must be a finite nonnegative number")
    elif (common_bias_bound_over_R is not None
          and Decimal(str(common_bias_bound_over_R)) > Decimal(str(selected_protocol()[
        "anchor_design"]["common_bias_bound_C_max_over_R"]
    ))):
        reasons.append("common-bias bound C/R exceeds the selected maximum")
    elif common_bias_bound_over_R is None and source_byte_mode != "production":
        reasons.append("scalar target route requires a common-bias bound C/R")

    reasons.extend(_validate_source_hash_routes(
        required_source_hashes_by_envelope,
        allow_direct_target_route=(source_byte_mode == "production"),
    ))
    reasons.extend(_validate_source_hash_links(
        envelopes, required_source_hashes_by_envelope
    ))
    reasons.extend(_validate_denominators(receipt))
    reasons.extend(_validate_protocol_claims(envelopes))
    if reasons:
        run_state.abstain(STAGE, "; ".join(reasons))
        return {
            "status": "ABSTAIN_PION_STATISTICAL_ADAPTER",
            "reasons": reasons,
            "run_state": run_state.summary(),
            "certified": False,
            "physical_score": None,
        }

    expected = _expected_fields(anchor_scalar_map_id, anchor_scalar_map_sha256)
    score_hash = score_map_sha256()
    source_hashes = required_source_hashes_by_envelope
    if source_hashes["anchor"].get("scalar_map") != anchor_scalar_map_sha256:
        reasons.append("anchor scalar map hash does not match its required source hash")
    if source_hashes["score"].get("score_map") != score_hash:
        reasons.append("score map hash does not match the selected bounded score definition")
    if reasons:
        run_state.abstain(STAGE, "; ".join(reasons))
        return {
            "status": "ABSTAIN_PION_STATISTICAL_ADAPTER",
            "reasons": reasons,
            "run_state": run_state.summary(),
            "certified": False,
            "physical_score": None,
        }

    paths_supplied = (source_root is not None or source_paths_by_envelope is not None
                      or source_snapshots_by_envelope is not None)
    if source_byte_mode == "production" and not require_source_bytes and not paths_supplied:
        reason = "production mode requires source bytes; metadata-only replay must select legacy_diagnostic"
        run_state.abstain(STAGE, reason)
        return {
            "status": "ABSTAIN_PION_PRODUCTION_STATISTICAL_GATE",
            "reasons": [reason],
            "run_state": run_state.summary(),
            "certified": False,
            "physical_score": None,
        }
    if require_source_bytes or paths_supplied:
        if (source_snapshots_by_envelope is not None
                and (source_root is not None or source_paths_by_envelope is not None)):
            reason = "pass per-envelope source snapshots or source_root/source_paths, not both"
            run_state.abstain(STAGE, reason)
            return {
                "status": "ABSTAIN_PION_STATISTICAL_ADAPTER",
                "reasons": [reason],
                "run_state": run_state.summary(),
                "certified": False,
                "physical_score": None,
            }

        snapshots = source_snapshots_by_envelope
        snapshot_capture_mode = "caller_snapshots_same_root"
        if snapshots is None and (source_root is not None or source_paths_by_envelope is not None):
            if source_root is None or source_paths_by_envelope is None:
                reason = "source-byte gate requires both source_root and source_paths_by_envelope"
                run_state.abstain(STAGE, reason)
                return {
                    "status": "ABSTAIN_PION_STATISTICAL_ADAPTER",
                    "reasons": [reason],
                    "run_state": run_state.summary(),
                    "certified": False,
                    "physical_score": None,
                }
            try:
                if (not isinstance(source_paths_by_envelope, dict)
                        or set(source_paths_by_envelope) != {"score", "anchor"}):
                    raise ValueError("source path map must contain score and anchor routes")
                snapshots = _capture_pion_source_snapshots(
                    source_root, source_hashes, source_paths_by_envelope,
                )
            except (OSError, TypeError, ValueError) as exc:
                reason = f"single package-root source snapshot failed: {exc}"
                run_state.abstain(STAGE, reason)
                return {
                    "status": "ABSTAIN_PION_SOURCE_SNAPSHOT",
                    "reasons": [reason],
                    "run_state": run_state.summary(),
                    "certified": False,
                    "physical_score": None,
                }
            snapshot_capture_mode = "single_composite_capture"

        if snapshots is None:
            if not require_source_bytes:
                return apply_evidence_bundle_gate(
                    run_state,
                    STAGE,
                    envelopes,
                    receipt,
                    expected_by_envelope=expected,
                    required_source_hashes_by_envelope=source_hashes,
                    distinct_chain_pairs=(("anchor", "score"),),
                )
            reason = (
                "source-byte gate requires both source_root/source_paths_by_envelope "
                "or per-envelope source snapshots"
            )
            run_state.abstain(STAGE, reason)
            return {
                "status": "ABSTAIN_PION_STATISTICAL_ADAPTER",
                "reasons": [reason],
                "run_state": run_state.summary(),
                "certified": False,
                "physical_score": None,
            }

        common_bias_verification = None
        production_intake = None
        production_target_decision = None
        source_verification = None
        if (isinstance(snapshots, dict) and set(snapshots) == {"score", "anchor"}
                and all(isinstance(snapshots.get(route), SourceByteSnapshot)
                        for route in ("score", "anchor"))):
            anchor_snapshot = snapshots["anchor"]
            source_verification = _snapshot_source_verification(snapshots, source_hashes)
            source_verification["capture_mode"] = snapshot_capture_mode
            if source_verification["root_binding"]["status"] != "same_root":
                reason = "score and anchor source snapshots must resolve to the same package root"
                run_state.abstain(STAGE, reason)
                return {
                    "status": "ABSTAIN_PION_SOURCE_ROOT_MISMATCH",
                    "reasons": [reason],
                    "run_state": run_state.summary(),
                    "source_verification": source_verification,
                    "certified": False,
                    "physical_score": None,
                }
            if source_byte_mode == "production":
                production_intake = read_pion_production_snapshot(
                    anchor_snapshot, expected_e_root_sha256=expected_e_root_sha256,
                    expected_run_spec_sha256=expected_run_spec_sha256,
                    expected_reference_sha256=run_state.evidence_hash.get("reference"),
                    expected_scalar_map_id=anchor_scalar_map_id,
                    expected_scalar_map_sha256=anchor_scalar_map_sha256,
                )
                path_reasons = []
                if production_intake["status"] == "STRUCTURALLY_REPLAYED_NOT_CERTIFIED":
                    path_reasons = _production_path_envelope_reasons(
                        envelopes, source_hashes, production_intake,
                    )
                    reasons.extend(path_reasons)
                if production_intake["status"] != "STRUCTURALLY_REPLAYED_NOT_CERTIFIED":
                    reasons.append(production_intake["reason"])
                elif not path_reasons:
                    target_route = production_intake["target_route"]
                    route_reasons = []
                    if target_route == "surrogate_signed_difference":
                        if (common_bias_bound_over_R is None
                                or "common_bias_receipt" not in source_hashes["anchor"]
                                or "branch_coverage_receipt" not in source_hashes["anchor"]):
                            route_reasons.append(
                                "surrogate target route requires the signed C/R source receipts"
                            )
                        elif Fraction(str(common_bias_bound_over_R)) < Fraction(
                                production_intake["common_bias_over_R"]):
                            route_reasons.append(
                                "scalar gate C/R is below the E-bound joint branch envelope"
                            )
                    if route_reasons:
                        reasons.extend(route_reasons)
                    else:
                        table = read_pion_score_prediction_table(
                            snapshots["score"],
                            expected_e_root_sha256=production_intake["e_root_sha256"],
                            expected_run_spec_sha256=production_intake["run_spec_sha256"],
                            expected_score_map_sha256=source_hashes["score"]["score_map"],
                            expected_candidate_artifact_sha256=(
                                run_state.evidence_hash["operator"]
                            ),
                            expected_ordered_block_ids=production_intake[
                                "ordered_score_block_ids"
                            ],
                        )
                        production_intake["score_table"] = {
                            key: value for key, value in table.items()
                            if key not in {
                                "reference_values", "candidate_values", "valid_blocks",
                                "failure_blocks",
                            }
                        }
                        if table["status"] != "STRUCTURALLY_REPLAYED_NOT_AUTHENTICATED":
                            reasons.append(table.get("reason", "score prediction table is not replayable"))
                        else:
                            denominator_reasons = _score_table_denominator_reasons(
                                receipt, table,
                            )
                            try:
                                if denominator_reasons:
                                    raise ValueError("; ".join(denominator_reasons))
                                protocol = selected_protocol()
                                family = protocol["comparison_family"]
                                score_path = production_intake["paths"]["score"]
                                target_miss = Fraction(
                                    production_intake["target_coverage_miss_upper"]
                                )
                                if target_miss > Fraction(1, 100):
                                    raise ValueError(
                                        "target-set coverage exceeds the frozen 0.01 budget"
                                    )
                                source_score_event_bound = Fraction(
                                    score_path["adjusted_event_size"]
                                )
                                planned_score_alpha = Fraction(
                                    str(family["alpha_score"])
                                )
                                if not 0 < source_score_event_bound <= planned_score_alpha:
                                    raise ValueError(
                                        "score path stationary-event-plus-TV bound must be positive "
                                        "and within the frozen score alpha"
                                    )
                                score_alpha = _outward_float(
                                    source_score_event_bound, lower=True,
                                )
                                target_set_hash = production_intake[
                                    "target_set_receipt_sha256"
                                ]
                                anchor_shift_receipt = (
                                    production_intake["target_proof_sha256"]
                                    if target_route == "direct_physical_A_star"
                                    else target_set_hash
                                )
                                production_target_decision = iut_joint_markov_score_decision(
                                    table["reference_values"],
                                    table["candidate_values"],
                                    valid_blocks=table["valid_blocks"],
                                    target_interval=_production_target_interval(production_intake),
                                    prediction_domain=protocol["score"]["prediction_domain"],
                                    target_domain_policy="coverage_interval_subset_of_domain",
                                    score_scale_R=protocol["score"]["R"],
                                    gamma_ps_lower=_score_path_float(
                                        score_path, "gamma_ps_lower", lower=True,
                                    ),
                                    alpha_score=score_alpha,
                                    alpha_anchor=family["alpha_anchor"],
                                    alpha_total=family["alpha_total"],
                                    initial_law_mode="post_burn_in_tv",
                                    burn_in_blocks=score_path["burn_in_units"],
                                    initial_law_tv_bound=_score_path_float(
                                        score_path, "path_tv_upper", lower=False,
                                    ),
                                    finite_plan_tv_bounds=production_intake[
                                        "ordered_score_marginal_tv_upper_bounds"
                                    ],
                                    anchor_score_shift_bound=0.0,
                                    gamma_ps_lower_receipt_sha256=score_path[
                                        "coverage_proof_sha256"
                                    ],
                                    dependence_evidence_receipt_sha256=score_path[
                                        "coverage_proof_sha256"
                                    ],
                                    block_chain_receipt_sha256=score_path[
                                        "lineage_sha256"
                                    ],
                                    initial_law_receipt_sha256=score_path[
                                        "initial_law_sha256"
                                    ],
                                    anchor_shift_receipt_sha256=anchor_shift_receipt,
                                    score_schedule_receipt_sha256=production_intake[
                                        "run_spec_sha256"
                                    ],
                                    target_set_coverage_receipt_sha256=target_set_hash,
                                    prediction_domain_receipt_sha256=source_hashes[
                                        "score"
                                    ]["score_map"],
                                )
                                production_target_decision["target_bridge"] = target_route
                                production_target_decision["common_bias_bound_over_R_applied"] = (
                                    target_route == "surrogate_signed_difference"
                                )
                                production_target_decision["target_receipt_sha256"] = (
                                    production_intake["target_receipt_sha256"]
                                )
                                production_target_decision["target_proof_sha256"] = (
                                    production_intake["target_proof_sha256"]
                                )
                                production_target_decision["target_set_receipt_sha256"] = target_set_hash
                                production_target_decision["target_coverage_miss_upper"] = str(
                                    target_miss
                                )
                                production_target_decision["source_score_event_bound"] = str(
                                    source_score_event_bound
                                )
                            except (KeyError, TypeError, ValueError, ArithmeticError) as exc:
                                reasons.append(
                                    f"{target_route} source-bound IUT could not be replayed: {exc}"
                                )
                if snapshot_capture_mode != "single_composite_capture":
                    reasons.append("production statistical gate requires one score/anchor composite capture")
                if (source_verification["status"] != "verified"
                        or set(anchor_snapshot.expected_hashes) != set(source_hashes["anchor"])):
                    reasons.append("production intake requires every captured anchor role in the verified envelope")
                if reasons:
                    run_state.abstain(STAGE, "; ".join(reasons))
                    return {"status": "ABSTAIN_PION_PRODUCTION_STATISTICAL_GATE", "reasons": reasons,
                            "production_intake": production_intake, "source_verification": source_verification,
                            "run_state": run_state.summary(), "certified": False, "physical_score": None}
            source_entry = source_verification["entries"].get("anchor::common_bias_receipt")
            if (production_intake is None
                    or production_intake.get("target_route") == "surrogate_signed_difference"):
                common_bias_route_active = True
            else:
                common_bias_route_active = False
            if (common_bias_route_active and source_entry is not None
                    and source_entry.get("status") == "valid"):
                try:
                    bias_bytes = anchor_snapshot.read_bytes("common_bias_receipt")
                except ValueError:
                    bias_bytes = None
                if bias_bytes is not None:
                    target_hash = run_state.evidence_hash.get("reference")
                    coverage_entry = source_verification["entries"].get("anchor::branch_coverage_receipt", {})
                    try:
                        branch_coverage_bytes = (
                            anchor_snapshot.read_bytes("branch_coverage_receipt")
                            if coverage_entry.get("status") == "valid" else None
                        )
                    except ValueError:
                        branch_coverage_bytes = None
                    bias_reasons, bias_replay = _common_bias_receipt_reasons(
                        bias_bytes,
                        envelopes=envelopes,
                        anchor_scalar_map_id=anchor_scalar_map_id,
                        anchor_scalar_map_sha256=anchor_scalar_map_sha256,
                        common_bias_bound_over_R=float(common_bias_bound_over_R),
                        target_reference_sha256=target_hash,
                        observed_branch_coverage_sha256=(
                            coverage_entry.get("observed_sha256") if coverage_entry.get("status") == "valid" else None
                        ),
                        branch_coverage_payload=branch_coverage_bytes,
                    )
                    if (production_intake is not None and not bias_reasons
                            and bias_replay.get("signed_branch_intervals") != production_intake["branch_intervals"]):
                        bias_reasons.append("scalar and E-source signed branch intervals differ")
                    common_bias_verification = _common_bias_receipt_verification(
                        bias_reasons, bias_replay,
                    )
                    if bias_reasons:
                        run_state.abstain(STAGE, "; ".join(bias_reasons))
                        return {
                            "status": "ABSTAIN_PION_COMMON_BIAS_RECEIPT",
                            "reasons": bias_reasons,
                            "run_state": run_state.summary(),
                            "source_verification": source_verification,
                            "common_bias_receipt_verification": common_bias_verification,
                            "certified": False,
                            "physical_score": None,
                        }

        result = apply_evidence_bundle_gate_with_source_bytes(
            run_state,
            STAGE,
            envelopes,
            receipt,
            source_snapshots_by_envelope=snapshots,
            expected_by_envelope=expected,
            required_source_hashes_by_envelope=source_hashes,
            distinct_chain_pairs=(("anchor", "score"),),
        )
        if (isinstance(source_verification, dict)
                and isinstance(result.get("source_verification"), dict)):
            result["source_verification"]["root_binding"] = source_verification[
                "root_binding"
            ]
            result["source_verification"]["capture_mode"] = snapshot_capture_mode
            result["source_verification"]["snapshot_bundle_sha256"] = source_verification[
                "snapshot_bundle_sha256"
            ]
        result["source_byte_mode"] = source_byte_mode
        if production_intake is not None:
            result["production_intake"] = production_intake
        if production_target_decision is not None:
            result["production_target_iut"] = production_target_decision
            if production_target_decision.get("target_bridge") == "direct_physical_A_star":
                result["direct_target_iut"] = production_target_decision
            else:
                result["surrogate_target_iut"] = production_target_decision
        if common_bias_verification is not None:
            result["common_bias_receipt_verification"] = common_bias_verification
        return result

    return apply_evidence_bundle_gate(
        run_state,
        STAGE,
        envelopes,
        receipt,
        expected_by_envelope=expected,
        required_source_hashes_by_envelope=source_hashes,
        distinct_chain_pairs=(("anchor", "score"),),
    )
