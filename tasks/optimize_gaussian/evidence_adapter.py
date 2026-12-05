"""Optimize task gates for D04, bounded-block D06, and D11 evidence.

These adapters bind task metadata and denominators to the selected Optimize
contracts. By default they also require either an explicit root/path map or
immutable source snapshots before a successful transition can reach ``draft``.
Snapshot callers can use the same retained bytes in their reader and gate. The
explicit metadata-only option is for synthetic fixtures. Neither byte
matching nor metadata validates scientific content, source authority, or
reviewer independence; ``physical_score`` remains unset.
"""
from __future__ import annotations

import hashlib
import json
import math
import re
from numbers import Real
from pathlib import Path
from typing import Any

from core.evidence import (
    apply_evidence_bundle_gate,
    apply_evidence_bundle_gate_with_source_bytes,
    apply_evidence_gate,
    apply_evidence_gate_with_source_bytes,
)
from core.receipts import RECEIPT_SCHEMA, run_receipt as normalize_run_receipt
from core.source_integrity import (
    SOURCE_VERIFICATION_SCHEMA, SourceByteSnapshot, capture_source_snapshot,
    verify_source_snapshot,
)
from .bounded_block_risk import R_STAR
from .d11_runtime_arithmetic_contract import (
    FULL_RANGE_SCOPE, SCALED_OUTPUT_REPRESENTATION, verify_d11_runtime_arithmetic_snapshot,
)
from .source_reader import read_json_object_snapshot


TASK = "optimize_gaussian"
CONTRACT_PATH = Path(__file__).with_name("research_contract_v1.json")
_HASH = re.compile(r"^[0-9a-f]{64}$")
_RATIO = 10.0 / 9.0
_D06_ALPHA = 0.05
_D06_EVENTS = 3
_D06_ALPHA_PER_EVENT = _D06_ALPHA / _D06_EVENTS
_D06_DECISION_MODES = {
    "simultaneous": {
        "method": "corrected_markov_pseudo_gap_bernstein_support_only",
        "family_id": "optimize-bounded-block-risk-v1/F3",
        "family_size": 3,
        "event_count": 3,
    },
    "iut": {
        "method": "bounded_block_risk_intersection_union_decision_only",
        "family_id": "optimize-bounded-block-risk-v1/IUT",
        "family_size": 1,
        "event_count": 1,
    },
    "f0_box_iut": {
        "method": "bounded_block_risk_reference_box_iut_decision_only",
        "family_id": "optimize-bounded-block-risk-v1/F0-BOX-IUT",
        "family_size": 1,
        "event_count": 1,
    },
}
_D04_FIT_VARIANTS = 3 * 2
_D04_FIT_IDS = tuple(
    f"tmin{tmin}_nstates{nstates}"
    for tmin in (2, 3, 4) for nstates in (2, 3)
)
_D06_ROUTES = ("same_budget_slsqp", "degree4_chebyshev", "trainable_w")
_D06_SOURCE_KEYS = frozenset({
    "manifest", "score_map", "score_matrix", "block_chain_receipt",
    "gamma_ps_receipt", "initial_law_tv_receipt", "review_receipt",
    "authorization_receipt", "budget_receipt", "cost_ledger",
})
_D06_IUT_SOURCE_KEYS = _D06_SOURCE_KEYS | frozenset({"numerical_error_receipt"})
_D06_F0_BOX_IUT_SOURCE_KEYS = _D06_IUT_SOURCE_KEYS | frozenset({
    "f0_reference", "f0_confidence_set", "model_discrepancy_receipt",
    "reference_score_independence_receipt",
})
_D04_SOURCE_KEYS = frozenset({
    "manifest", "correlator_receipt", "fit_map", "fit_diagnostics",
    "reference_summary", "dependence_receipt", "gof_calibration_receipt",
    "gof_calibration_sample", "gof_coverage_receipt", "gof_independence_receipt",
    "review_receipt",
    "authorization_receipt",
})
_D11_SOURCE_KEYS = frozenset({
    "link_manifest", "operator_map", "operator_summary", "kernel_source",
    "su3_receipt", "review_receipt", "authorization_receipt",
    "runtime_arithmetic_receipt", "runtime_arithmetic_review",
    "runtime_arithmetic_proofs", "rhs_layout",
})
_D04_SUMMARY_FIELDS = frozenset({
    "reference_mass", "reference_mass_error", "relative_mass_error_max",
    "gof_calibration_id", "gof_calibration_receipt_sha256", "gof_p_intervals",
    "max_channel_or_window_shift_paired_se", "fit_variants",
    "boundary_hit_count", "summary_content_sha256",
})
_D11_SUMMARY_FIELDS = frozenset({
    "production_links", "su3_provenance_valid", "shape_and_periodic_boundary_valid",
    "unitarity_valid", "finite_values_valid", "bernstein_constraints_valid",
    "spectral_interval_valid", "clenshaw_reference_agrees",
    "runtime_arithmetic_receipt_sha256", "runtime_arithmetic_review_sha256",
    "runtime_arithmetic_proofs_sha256",
    "runtime_dispatch_sha256", "runtime_dag_sha256", "runtime_rhs_layout_sha256",
    "summary_content_sha256",
})


def _contract() -> dict[str, Any]:
    return json.loads(CONTRACT_PATH.read_text())


def _canonical_hash(value: object) -> str:
    payload = json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
    return hashlib.sha256(payload).hexdigest()


def summary_content_sha256(summary: dict[str, Any]) -> str:
    """Hash summary fields without a self-referential digest field."""
    if not isinstance(summary, dict):
        raise TypeError("summary must be a mapping")
    return _canonical_hash({
        key: value for key, value in summary.items()
        if key != "summary_content_sha256"
    })


def _check_summary_content(summary: object, *, fields: frozenset[str], label: str) -> list[str]:
    if not isinstance(summary, dict):
        return [f"{label} summary is missing"]
    reasons = []
    if set(summary) != fields:
        reasons.append(f"{label} summary keys do not match its frozen schema")
    digest = summary.get("summary_content_sha256")
    if not _valid_hash(digest):
        reasons.append(f"{label} summary_content_sha256 must be lowercase SHA-256")
    else:
        try:
            observed = summary_content_sha256(summary)
        except (TypeError, ValueError, OverflowError):
            reasons.append(f"{label} summary cannot be canonically serialized")
        else:
            if digest != observed:
                reasons.append(f"{label} summary content hash does not match its fields")
    return reasons


def _check_d04_gof_intervals(
    summary: object,
    *,
    expected_calibration_receipt_sha256: object,
    expected_source_hashes: object,
    calibration_receipt: object | None = None,
) -> tuple[list[str], float | None]:
    """Check six fit-indexed GOF intervals and their captured receipt hash.

    This is a structural and byte-binding check. It cannot establish that the
    declared calibration is statistically valid or independently reviewed.
    """
    if not isinstance(summary, dict):
        return ["D04 calibrated GOF intervals are missing"], None
    reasons: list[str] = []
    calibration_id = summary.get("gof_calibration_id")
    if not isinstance(calibration_id, str) or not calibration_id.strip():
        reasons.append("D04 GOF calibration ID must be nonempty")
    calibration_hash = summary.get("gof_calibration_receipt_sha256")
    if not _valid_hash(calibration_hash):
        reasons.append("D04 GOF calibration receipt hash must be lowercase SHA-256")
    if calibration_hash != expected_calibration_receipt_sha256:
        reasons.append("D04 summary GOF calibration hash differs from the source map")
    if calibration_receipt is not None:
        expected_receipt_fields = {
            "schema", "calibration_id", "method_id", "fit_intervals",
            "source_hashes", "receipt_content_sha256",
        }
        if not isinstance(calibration_receipt, dict) or set(calibration_receipt) != expected_receipt_fields:
            reasons.append("D04 GOF calibration receipt keys do not match its frozen schema")
        else:
            if calibration_receipt.get("schema") != "optimize-d04-gof-calibration-receipt-v1":
                reasons.append("D04 GOF calibration receipt schema mismatch")
            if calibration_receipt.get("calibration_id") != calibration_id:
                reasons.append("D04 summary and GOF receipt calibration IDs differ")
            method_id = calibration_receipt.get("method_id")
            if not isinstance(method_id, str) or not method_id.strip():
                reasons.append("D04 GOF calibration method ID must be nonempty")
            expected_nested = {
                "fit_diagnostics": "fit_diagnostics",
                "fit_map": "fit_map",
                "calibration_sample": "gof_calibration_sample",
                "coverage_receipt": "gof_coverage_receipt",
                "independence_receipt": "gof_independence_receipt",
            }
            nested = calibration_receipt.get("source_hashes")
            if (not isinstance(nested, dict)
                    or set(nested) != set(expected_nested)):
                reasons.append("D04 GOF receipt must bind calibration, coverage, and independence sources")
            else:
                source_hashes = expected_source_hashes if isinstance(expected_source_hashes, dict) else {}
                for nested_name, source_name in expected_nested.items():
                    if not _valid_hash(nested.get(nested_name)):
                        reasons.append(f"D04 GOF nested source hash {nested_name} is invalid")
                    elif nested.get(nested_name) != source_hashes.get(source_name):
                        reasons.append(f"D04 GOF nested source hash {nested_name} differs from the source map")
            digest = calibration_receipt.get("receipt_content_sha256")
            if not _valid_hash(digest):
                reasons.append("D04 GOF receipt content hash must be lowercase SHA-256")
            else:
                payload = {key: value for key, value in calibration_receipt.items()
                           if key != "receipt_content_sha256"}
                if digest != _canonical_hash(payload):
                    reasons.append("D04 GOF receipt content hash does not match its fields")
            if calibration_receipt.get("fit_intervals") != summary.get("gof_p_intervals"):
                reasons.append("D04 summary GOF intervals differ from the captured calibration receipt")
    intervals = summary.get("gof_p_intervals")
    if not isinstance(intervals, list) or len(intervals) != _D04_FIT_VARIANTS:
        reasons.append("D04 GOF intervals must cover all six planned fit variants")
        return reasons, None
    lower_values: list[float] = []
    observed_ids: list[object] = []
    for item in intervals:
        if not isinstance(item, dict) or set(item) != {"fit_id", "p_lower", "p_upper"}:
            reasons.append("each D04 GOF interval must contain only fit_id, p_lower, and p_upper")
            continue
        observed_ids.append(item.get("fit_id"))
        lower, upper = item.get("p_lower"), item.get("p_upper")
        if not _finite(lower) or not _finite(upper):
            reasons.append("D04 GOF interval endpoints must be finite numeric values")
            continue
        lower, upper = float(lower), float(upper)
        if not 0 <= lower <= upper <= 1:
            reasons.append("D04 GOF intervals must satisfy 0 <= p_lower <= p_upper <= 1")
            continue
        lower_values.append(lower)
    if tuple(observed_ids) != _D04_FIT_IDS:
        reasons.append("D04 GOF intervals must follow the six frozen fit IDs in order")
    if len(lower_values) == _D04_FIT_VARIANTS:
        minimum_lower = min(lower_values)
        if minimum_lower < 0.01:
            reasons.append("D04 calibrated GOF lower endpoint is below 0.01")
        return reasons, minimum_lower
    return reasons, None


def _read_d04_gof_calibration_receipt(
    *,
    source_snapshot: SourceByteSnapshot | None,
    source_root: str | Path | None,
    source_paths: dict[str, str] | None,
    expected_hashes: object,
) -> tuple[dict[str, Any] | None, str | None]:
    """Read strict JSON calibration receipt bytes already covered by source verification."""
    try:
        if source_snapshot is not None:
            document = read_json_object_snapshot(
                source_snapshot, source_name="gof_calibration_receipt"
            )
            return document, None
        if source_root is None or not isinstance(source_paths, dict):
            return None, "D04 GOF calibration receipt bytes were not captured"
        relative = source_paths.get("gof_calibration_receipt")
        if not isinstance(relative, str) or not relative.strip():
            return None, "D04 GOF calibration receipt path is missing"
        raw = (Path(source_root) / relative).read_bytes()
        observed = hashlib.sha256(raw).hexdigest()
        expected = expected_hashes.get("gof_calibration_receipt") if isinstance(expected_hashes, dict) else None
        if observed != expected:
            return None, "D04 GOF calibration receipt bytes differ from the expected source hash"

        def unique_object(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
            result: dict[str, Any] = {}
            for key, value in pairs:
                if key in result:
                    raise ValueError("duplicate JSON key")
                result[key] = value
            return result

        def reject_constant(value: str) -> None:
            raise ValueError(f"non-finite JSON constant {value}")

        def finite_float(value: str) -> float:
            number = float(value)
            if not math.isfinite(number):
                raise ValueError("non-finite JSON numeric token")
            return number

        document = json.loads(
            raw.decode("utf-8"), object_pairs_hook=unique_object,
            parse_constant=reject_constant, parse_float=finite_float,
        )
        if not isinstance(document, dict):
            return None, "D04 GOF calibration receipt JSON root must be an object"
        return document, None
    except (OSError, UnicodeDecodeError, json.JSONDecodeError, ValueError, TypeError) as exc:
        return None, f"D04 GOF calibration receipt could not be read as strict JSON: {exc}"


def d04_reference_map_sha256() -> str:
    """Hash the selected D04 reference fit and target definition."""
    contract = _contract()["D04_reference"]
    return _canonical_hash({
        key: contract[key]
        for key in ("observable", "units", "reference_method", "fit_protocol")
    })


def d11_operator_map_sha256() -> str:
    """Hash the selected D11 mathematical operator contract."""
    contract = _contract()["D11_strong_spectral_operator"]
    return _canonical_hash({
        key: value for key, value in contract.items()
        if key not in ("independent_review_receipt",)
    })


def bounded_risk_map_sha256(route: str) -> str:
    """Hash one bounded-block score or contrast map, including its role."""
    if route not in _D06_ROUTES:
        raise ValueError(f"unknown D06 route {route!r}")
    support = [0.0, 1.0] if route == "trainable_w" else [-R_STAR, 1.0]
    role = "trainable_w_mean" if route == "trainable_w" else f"contrast:{route}"
    return _canonical_hash({
        "schema": "optimize-bounded-block-risk-markov-v1",
        "role": role,
        "times": [2, 3, 4, 5],
        "score": "mean_t min((q-1)^2,1); assigned-arm solver failure scores 1",
        "contrast": None if route == "trainable_w" else "X_comparator - (10/9)*X_trainable_w",
        "r_star": _RATIO,
        "support": support,
    })


def _valid_hash(value: object) -> bool:
    return isinstance(value, str) and _HASH.fullmatch(value) is not None


def _finite(value: object) -> bool:
    if not isinstance(value, Real) or isinstance(value, bool):
        return False
    try:
        return math.isfinite(float(value))
    except (OverflowError, TypeError, ValueError):
        return False


def _abstain(run_state: object, stage: str, reasons: list[str], status: str):
    if (not hasattr(run_state, "status") or stage not in run_state.status
            or not hasattr(run_state, "summary") or not hasattr(run_state, "abstain")):
        raise ValueError("run_state must be a core.RunState-compatible object")
    if run_state.status[stage] != "not_run":
        return {
            "status": "ABSTAIN_RUNSTATE_STAGE_ALREADY_USED",
            "reasons": [f"{stage} is already {run_state.status[stage]}"],
            "run_state": run_state.summary(),
            "certified": False,
            "physical_score": None,
        }
    run_state.abstain(stage, "; ".join(reasons) or status)
    return {
        "status": status,
        "reasons": reasons,
        "run_state": run_state.summary(),
        "certified": False,
        "physical_score": None,
    }


def _source_map(value: object, required: frozenset[str], label: str) -> list[str]:
    if not isinstance(value, dict):
        return [f"{label} source hashes must be a mapping"]
    reasons = []
    missing = sorted(required - set(value))
    extra = sorted(set(value) - required)
    if missing:
        reasons.append(f"{label} source hashes missing {missing}")
    if extra:
        reasons.append(f"{label} source hashes contain unexpected keys {extra}")
    for key, digest in value.items():
        if not _valid_hash(digest):
            reasons.append(f"{label} source hash {key!r} is not lowercase SHA-256")
    return reasons


def _missing_source_byte_receipt(value: object) -> dict[str, Any]:
    """Account for every expected source when no root/path map was supplied."""
    expected: dict[str, object] = {}
    if isinstance(value, dict):
        if value and all(isinstance(item, dict) for item in value.values()):
            for route, hashes in value.items():
                expected.update({f"{route}::{name}": digest for name, digest in hashes.items()})
        else:
            expected = {str(name): digest for name, digest in value.items()}
    entries = {
        name: {
            "status": "abstained",
            "path": None,
            "expected_sha256": digest if _valid_hash(digest) else None,
            "observed_sha256": None,
            "reason": "source_root_or_path_map_missing",
        }
        for name, digest in expected.items()
    }
    planned = len(entries)
    return {
        "schema": SOURCE_VERIFICATION_SCHEMA,
        "status": "incomplete",
        "denominator": {
            "unit": "source_file", "planned": planned, "valid": 0,
            "failed": 0, "abstained": planned, "not_run": 0,
        },
        "entries": entries,
    }


def _snapshot_source_blocker(run_state: object, stage: str, hashes: object,
                             snapshot: SourceByteSnapshot | None,
                             status: str) -> dict[str, Any] | None:
    if snapshot is None or not isinstance(hashes, dict):
        return None
    try:
        verification = verify_source_snapshot(snapshot, hashes)
    except (TypeError, ValueError):
        return None
    if verification["status"] == "verified":
        return None
    result = _abstain(
        run_state, stage,
        ["source snapshot does not contain all matching task evidence bytes"], status,
    )
    result["source_verification"] = verification
    return result


def _check_receipt(receipt: object, expected: dict[str, int] | None = None,
                   *, dynamic: frozenset[str] = frozenset()) -> tuple[dict[str, Any] | None, list[str]]:
    if not isinstance(receipt, dict) or receipt.get("schema") != RECEIPT_SCHEMA:
        return None, [f"receipt.schema must be {RECEIPT_SCHEMA!r}"]
    try:
        normalized = normalize_run_receipt(
            receipt.get("scenario"), receipt.get("denominators"),
            artifact_hashes=receipt.get("artifact_hashes"),
            text_flow=receipt.get("text_flow"),
            reason_rows=receipt.get("reason_rows"),
        )
    except (TypeError, ValueError) as exc:
        return None, [str(exc)]
    reasons = []
    if receipt.get("status") != normalized["status"]:
        reasons.append("receipt.status does not match denominator counts")
    denominators = normalized["denominators"]
    if expected is not None and set(denominators) != set(expected) | set(dynamic):
        reasons.append("receipt denominator names do not exactly match the task plan")
    for name, count in (expected or {}).items():
        item = denominators.get(name)
        if item is not None and item["planned"] != count:
            reasons.append(f"{name}: planned {item['planned']}, expected {count}")
    for name in dynamic:
        item = denominators.get(name)
        if item is not None and item["planned"] < 1:
            reasons.append(f"{name}: at least one planned unit is required")
    for name, item in denominators.items():
        if item["not_run"]:
            reasons.append(f"{name}: {item['not_run']} units remain not_run")
    return normalized, reasons


def _link_sources(envelope: object, hashes: object, *, manifest_key: str,
                  map_key: str, summary_key: str) -> list[str]:
    if not isinstance(envelope, dict) or not isinstance(hashes, dict):
        return ["envelope and route source hashes must be mappings"]
    chain = envelope.get("chain")
    observable = envelope.get("observable")
    review = envelope.get("review")
    source = envelope.get("source_hashes")
    if not all(isinstance(item, dict) for item in (chain, observable, review, source)):
        return ["envelope chain, observable, review, and source_hashes must be mappings"]
    reasons = []
    if hashes.get(manifest_key) != chain.get("manifest_sha256"):
        reasons.append(f"{manifest_key} does not bind the chain manifest")
    if hashes.get(map_key) != observable.get("map_sha256"):
        reasons.append(f"{map_key} does not bind the observable map")
    if hashes.get("review_receipt") != review.get("receipt_sha256"):
        reasons.append("review_receipt does not bind the envelope review")
    if hashes.get(summary_key) not in source.values():
        reasons.append(f"{summary_key} is not included in envelope source_hashes")
    if source != hashes:
        reasons.append("envelope source_hashes differ from the required source-hash map")
    return reasons


def _scenario_name(receipt: dict[str, Any] | None, name: str) -> list[str]:
    if receipt is None or not isinstance(receipt.get("scenario"), dict):
        return ["receipt scenario is missing"]
    if receipt["scenario"].get("name") != name:
        return [f"receipt scenario name must be {name!r}"]
    return []


def _closed_split(envelope: object, *, require_calibration: bool = False) -> list[str]:
    if not isinstance(envelope, dict) or not isinstance(envelope.get("chain"), dict):
        return ["chain metadata is missing"]
    split_id = str(envelope["chain"].get("split_id", "")).lower()
    forbidden = ("confirmation", "validation", "shared-holdout", "shared_holdout", "sealed", "gap")
    if any(token in split_id for token in forbidden):
        return ["sealed, gap, validation, shared-holdout, and confirmation splits are closed"]
    if require_calibration and "calibration" not in split_id:
        return ["D06 production evidence must use an explicitly named calibration split"]
    return []


def apply_optimize_d04_reference_gate(
    run_state: object,
    envelope: object,
    receipt: object,
    reference_summary: object,
    *,
    required_source_hashes: object,
    source_root: str | Path | None = None,
    source_paths: dict[str, str] | None = None,
    source_snapshot: SourceByteSnapshot | None = None,
    require_source_bytes: bool = True,
) -> dict[str, Any]:
    """Check the selected independent E-chain D04 fit and advance to draft.

    Six planned joint fits cover three ``tmin`` checks crossed with two/three
    states. When a source snapshot is supplied, ``reference_summary`` is
    parsed from its captured ``reference_summary`` bytes; a conflicting caller
    object or unreadable source abstains. Any fit failure or failed frozen
    reference criterion abstains.
    """
    stage = "reference"
    if not hasattr(run_state, "status") or stage not in run_state.status:
        raise ValueError("run_state must provide the reference stage")
    hashes = required_source_hashes
    blocked = _snapshot_source_blocker(
        run_state, stage, hashes, source_snapshot, "ABSTAIN_SOURCE_BYTES",
    )
    if blocked is not None:
        return blocked
    summary_read_error = None
    gof_calibration_receipt = None
    if source_snapshot is not None:
        try:
            captured_summary = read_json_object_snapshot(
                source_snapshot, source_name="reference_summary"
            )
        except ValueError as exc:
            summary_read_error = str(exc)
            reference_summary = None
        else:
            if reference_summary is not None and reference_summary != captured_summary:
                summary_read_error = "caller-provided D04 summary differs from captured summary bytes"
                reference_summary = None
            else:
                reference_summary = captured_summary
    if source_snapshot is not None or source_root is not None:
        gof_calibration_receipt, gof_receipt_read_error = _read_d04_gof_calibration_receipt(
            source_snapshot=source_snapshot,
            source_root=source_root,
            source_paths=source_paths,
            expected_hashes=hashes,
        )
    else:
        gof_receipt_read_error = None
    reasons = _source_map(hashes, _D04_SOURCE_KEYS, "D04")
    if summary_read_error is not None:
        reasons.append(summary_read_error)
    if gof_receipt_read_error is not None:
        reasons.append(gof_receipt_read_error)
    normalized, receipt_reasons = _check_receipt(
        receipt, {"reference_fit_variants": _D04_FIT_VARIANTS}
    )
    reasons.extend(receipt_reasons)
    reasons.extend(_scenario_name(normalized, "optimize-d04-reference"))
    denominators = {} if normalized is None else normalized["denominators"]
    fits = denominators.get("reference_fit_variants")
    if fits and (fits["valid"] != _D04_FIT_VARIANTS or fits["failed"]
                 or fits["abstained"]):
        reasons.append("all six planned D04 fit variants must be valid")

    reasons.extend(_check_summary_content(
        reference_summary, fields=_D04_SUMMARY_FIELDS, label="D04",
    ))
    gof_reasons, _ = _check_d04_gof_intervals(
        reference_summary,
        expected_calibration_receipt_sha256=(
            hashes.get("gof_calibration_receipt") if isinstance(hashes, dict) else None
        ),
        expected_source_hashes=hashes,
        calibration_receipt=gof_calibration_receipt,
    )
    reasons.extend(gof_reasons)
    if isinstance(reference_summary, dict):
        numeric = (
            "reference_mass", "reference_mass_error",
            "relative_mass_error_max",
            "max_channel_or_window_shift_paired_se", "fit_variants",
            "boundary_hit_count",
        )
        for key in numeric:
            if not _finite(reference_summary.get(key)):
                reasons.append(f"D04 summary {key} must be finite")
        if all(_finite(reference_summary.get(key)) for key in numeric):
            if reference_summary["reference_mass"] <= 0:
                reasons.append("D04 reference mass must be positive")
            if reference_summary["reference_mass_error"] < 0:
                reasons.append("D04 reference mass uncertainty must be nonnegative")
            if reference_summary["relative_mass_error_max"] > 0.05:
                reasons.append("D04 relative mass error exceeds 0.05")
            if reference_summary["relative_mass_error_max"] < 0:
                reasons.append("D04 relative mass error must be nonnegative")
            if reference_summary["max_channel_or_window_shift_paired_se"] < 0:
                reasons.append("D04 channel/window shift must be nonnegative")
            if (isinstance(reference_summary["fit_variants"], bool)
                    or not isinstance(reference_summary["fit_variants"], int)):
                reasons.append("D04 fit_variants must be an integer denominator")
            if reference_summary["max_channel_or_window_shift_paired_se"] > 2.5:
                reasons.append("D04 channel/window/model shift exceeds 2.5 paired SE")
            if reference_summary["fit_variants"] != _D04_FIT_VARIANTS:
                reasons.append("D04 summary does not cover all six fit variants")
            if (isinstance(reference_summary["boundary_hit_count"], bool)
                    or not isinstance(reference_summary["boundary_hit_count"], int)):
                reasons.append("D04 boundary_hit_count must be an integer count")
            if reference_summary["boundary_hit_count"] != 0:
                reasons.append("D04 fit hit a frozen parameter boundary")
    if isinstance(envelope, dict):
        chain = envelope.get("chain", {})
        observable = envelope.get("observable", {})
        method = envelope.get("method", {})
        if not isinstance(chain, dict) or not str(chain.get("split_id", "")).upper().startswith("E"):
            reasons.append("D04 chain split_id must identify the independent E-chain")
        reasons.extend(_closed_split(envelope))
        if isinstance(observable, dict):
            support = observable.get("support", {})
            if not isinstance(support, dict):
                reasons.append("D04 observable support must be a mapping")
                support = {}
            if support.get("unit") != "a_t m_pi":
                reasons.append("D04 observable support unit must be a_t m_pi")
            if not _finite(support.get("lower")) or support["lower"] < 0:
                reasons.append("D04 reference mass support must be nonnegative")
            if (not _finite(support.get("upper"))
                    or (_finite(support.get("lower")) and support["upper"] <= support["lower"])):
                reasons.append("D04 observable support must be finite and nonempty")
            if (isinstance(reference_summary, dict)
                    and _finite(reference_summary.get("reference_mass"))
                    and _finite(support.get("lower")) and _finite(support.get("upper"))
                    and not support["lower"] <= reference_summary["reference_mass"] <= support["upper"]):
                reasons.append("D04 fitted reference mass lies outside the declared observable support")
        if not isinstance(method, dict) or method.get("name") != "candidate_blind_joint_PP_A4P_two_state_fit":
            reasons.append("D04 method must be the selected candidate-blind joint PP/A4P fit")
        if isinstance(observable, dict):
            if observable.get("map_id") != "optimize-d04-joint-reference-v1":
                reasons.append("D04 observable map_id differs from the selected reference contract")
            if observable.get("map_sha256") != d04_reference_map_sha256():
                reasons.append("D04 observable map hash differs from the selected reference contract")
    reasons.extend(_link_sources(
        envelope, hashes, manifest_key="manifest", map_key="fit_map",
        summary_key="reference_summary",
    ))
    if reasons:
        return _abstain(run_state, stage, reasons, "ABSTAIN_OPTIMIZE_D04_REFERENCE")
    expected = {
        "task": TASK,
        "evidence_kind": "d04_e_chain_reference",
        "observable.map_id": "optimize-d04-joint-reference-v1",
        "observable.map_sha256": d04_reference_map_sha256(),
        "observable.support.unit": "a_t m_pi",
        "method.name": "candidate_blind_joint_PP_A4P_two_state_fit",
    }
    if (require_source_bytes is False and source_root is None and source_paths is None
            and source_snapshot is None):
        return apply_evidence_gate(
            run_state, stage, envelope, receipt, expected=expected,
            required_source_hashes=hashes,
        )
    if source_snapshot is not None:
        if source_root is not None or source_paths is not None:
            result = _abstain(
                run_state, stage,
                ["D04 pass a source snapshot or source_root/source_paths, not both"],
                "ABSTAIN_OPTIMIZE_D04_REFERENCE",
            )
            result["source_verification"] = _missing_source_byte_receipt(hashes)
            return result
        return apply_evidence_gate_with_source_bytes(
            run_state, stage, envelope, receipt,
            source_snapshot=source_snapshot,
            expected=expected, required_source_hashes=hashes,
        )
    if source_root is None or source_paths is None:
        result = _abstain(
            run_state, stage,
            ["D04 source-byte verification requires source_root and an explicit source_paths map"],
            "ABSTAIN_OPTIMIZE_D04_REFERENCE",
        )
        result["source_verification"] = _missing_source_byte_receipt(hashes)
        return result
    return apply_evidence_gate_with_source_bytes(
        run_state, stage, envelope, receipt,
        source_root=str(source_root), source_paths=source_paths,
        expected=expected, required_source_hashes=hashes,
    )


def apply_optimize_d11_operator_gate(
    run_state: object,
    envelope: object,
    receipt: object,
    operator_summary: object,
    *,
    required_source_hashes: object,
    source_root: str | Path | None = None,
    source_paths: dict[str, str] | None = None,
    source_snapshot: SourceByteSnapshot | None = None,
    require_source_bytes: bool = True,
) -> dict[str, Any]:
    """Bind D11 production-link/operator receipts; success remains draft-only.

    When a source snapshot is supplied, ``operator_summary`` is parsed from
    its captured ``operator_summary`` bytes. A conflicting caller object or
    unreadable source abstains.
    """
    stage = "operator"
    if not hasattr(run_state, "status") or stage not in run_state.status:
        raise ValueError("run_state must provide the operator stage")
    hashes = required_source_hashes
    captured_from_paths = False
    if (source_snapshot is None and source_root is not None
            and source_paths is not None and isinstance(hashes, dict)):
        try:
            source_snapshot = capture_source_snapshot(
                source_root, hashes, source_paths,
            )
            captured_from_paths = True
            source_root = None
            source_paths = None
        except (TypeError, ValueError, OSError) as exc:
            result = _abstain(
                run_state, stage,
                [f"D11 source snapshot capture failed: {exc}"],
                "ABSTAIN_OPTIMIZE_D11_OPERATOR",
            )
            result["source_verification"] = _missing_source_byte_receipt(hashes)
            return result
    blocked = _snapshot_source_blocker(
        run_state, stage, hashes, source_snapshot, "ABSTAIN_SOURCE_BYTES",
    )
    if blocked is not None:
        return blocked
    summary_read_error = None
    if source_snapshot is not None:
        try:
            captured_summary = read_json_object_snapshot(
                source_snapshot, source_name="operator_summary"
            )
        except ValueError as exc:
            summary_read_error = str(exc)
            operator_summary = None
        else:
            if operator_summary is not None and operator_summary != captured_summary:
                summary_read_error = "caller-provided D11 summary differs from captured summary bytes"
                operator_summary = None
            else:
                operator_summary = captured_summary
    reasons = _source_map(hashes, _D11_SOURCE_KEYS, "D11")
    if summary_read_error is not None:
        reasons.append(summary_read_error)
    normalized, receipt_reasons = _check_receipt(receipt, dynamic=frozenset({"operator_cases"}))
    reasons.extend(receipt_reasons)
    reasons.extend(_scenario_name(normalized, "optimize-d11-production-operator"))
    denominators = {} if normalized is None else normalized["denominators"]
    cases = denominators.get("operator_cases")
    if cases and (cases["valid"] != cases["planned"] or cases["failed"] or cases["abstained"]):
        reasons.append("every planned D11 production operator case must be valid")
    reasons.extend(_check_summary_content(
        operator_summary, fields=_D11_SUMMARY_FIELDS, label="D11",
    ))
    runtime_verification = None
    if isinstance(operator_summary, dict):
        flags = (
            "production_links", "su3_provenance_valid", "shape_and_periodic_boundary_valid",
            "unitarity_valid", "finite_values_valid", "bernstein_constraints_valid",
            "spectral_interval_valid", "clenshaw_reference_agrees",
        )
        for key in flags:
            if operator_summary.get(key) is not True:
                reasons.append(f"D11 summary requires {key}=true")
        for summary_key, source_key in (
            ("runtime_arithmetic_receipt_sha256", "runtime_arithmetic_receipt"),
            ("runtime_arithmetic_review_sha256", "runtime_arithmetic_review"),
            ("runtime_arithmetic_proofs_sha256", "runtime_arithmetic_proofs"),
            ("runtime_rhs_layout_sha256", "rhs_layout"),
        ):
            expected_digest = hashes.get(source_key) if isinstance(hashes, dict) else None
            if operator_summary.get(summary_key) != expected_digest:
                reasons.append(f"D11 summary does not bind {source_key} bytes")
        for key in ("runtime_dispatch_sha256", "runtime_dag_sha256"):
            value = operator_summary.get(key)
            if (not isinstance(value, str) or _HASH.fullmatch(value) is None
                    or value == "0" * 64):
                reasons.append(f"D11 summary {key} must be a non-placeholder SHA-256")
    if (source_snapshot is not None and isinstance(operator_summary, dict)
            and isinstance(hashes, dict)):
        runtime_verification = verify_d11_runtime_arithmetic_snapshot(
            source_snapshot,
            source_name="runtime_arithmetic_receipt",
            expected_receipt_sha256=hashes.get("runtime_arithmetic_receipt"),
            review_source_name="runtime_arithmetic_review",
            expected_review_receipt_sha256=hashes.get("runtime_arithmetic_review"),
            proofs_source_name="runtime_arithmetic_proofs",
            expected_proofs_sha256=hashes.get("runtime_arithmetic_proofs"),
            rhs_layout_source_name="rhs_layout",
            expected_rhs_layout_sha256=hashes.get("rhs_layout"),
            source_root_hashes={
                key: hashes.get(key)
                for key in ("link_manifest", "operator_map", "kernel_source", "su3_receipt", "rhs_layout")
            },
            expected_implementation="degree4_chebyshev",
            expected_dispatch_sha256=operator_summary.get("runtime_dispatch_sha256"),
            expected_dag_sha256=operator_summary.get("runtime_dag_sha256"),
        )
        if runtime_verification.get("status") != "RATIONAL_DAG_REPLAYED_NOT_RUNTIME_PROOF":
            reasons.extend(
                f"D11 runtime arithmetic: {reason}"
                for reason in runtime_verification.get("reasons", ["runtime contract did not verify"])
            )
        elif (runtime_verification.get("input_domain_scope") != FULL_RANGE_SCOPE
              or runtime_verification.get("output_representation") != SCALED_OUTPUT_REPRESENTATION):
            reasons.append("D11 production requires the all-finite-RHS shared-exponent output contract")
    elif require_source_bytes or not (
        isinstance(envelope, dict)
        and isinstance(envelope.get("chain"), dict)
        and any(term in str(envelope["chain"].get("split_id", "")).lower()
                for term in ("synthetic", "fixture", "toy"))
    ):
        reasons.append("D11 requires a captured all-input runtime arithmetic receipt and review bytes")
    else:
        runtime_verification = {
            "status": "NOT_RUN_SYNTHETIC_METADATA_ONLY",
            "certified": False,
            "physical_score": None,
        }
    if isinstance(envelope, dict):
        chain = envelope.get("chain", {})
        observable = envelope.get("observable", {})
        method = envelope.get("method", {})
        if not isinstance(chain, dict) or chain.get("state_unit") != "production gauge-link field":
            reasons.append("D11 chain state_unit must identify a production gauge-link field")
        if isinstance(chain, dict) and any(
            term in str(chain.get("split_id", "")).lower()
            for term in ("synthetic", "fixture", "toy")
        ):
            reasons.append("D11 production operator gate rejects synthetic split IDs")
        if not isinstance(observable, dict):
            reasons.append("D11 observable is missing")
        else:
            support = observable.get("support", {})
            if not isinstance(support, dict):
                reasons.append("D11 observable support must be a mapping")
                support = {}
            if observable.get("map_id") != "optimize-d11-degree4-operator-v1":
                reasons.append("D11 observable map_id differs from the selected contract")
            if observable.get("map_sha256") != d11_operator_map_sha256():
                reasons.append("D11 observable map hash differs from the selected contract")
            if (support.get("lower"), support.get("upper"), support.get("unit")) != (
                -12.0, 0.0, "dimensionless operator spectrum"
            ):
                reasons.append("D11 spectral support must be [-12, 0] in dimensionless operator units")
        if not isinstance(method, dict) or method.get("name") != "degree4_bernstein_chebyshev_clenshaw":
            reasons.append("D11 method must use the selected degree-4 Bernstein/Chebyshev operator")
        dependence = envelope.get("dependence", {})
        if not isinstance(dependence, dict) or dependence.get("mode") != "deterministic":
            reasons.append("D11 operator evidence must declare deterministic algebraic dependence")
    reasons.extend(_link_sources(
        envelope, hashes, manifest_key="link_manifest", map_key="operator_map",
        summary_key="operator_summary",
    ))
    if reasons:
        result = _abstain(run_state, stage, reasons, "ABSTAIN_OPTIMIZE_D11_OPERATOR")
        result["source_verification"] = (
            verify_source_snapshot(source_snapshot, hashes)
            if source_snapshot is not None and isinstance(hashes, dict)
            else _missing_source_byte_receipt(hashes)
        )
        result["runtime_arithmetic_verification"] = runtime_verification
        return result
    expected = {
        "task": TASK,
        "evidence_kind": "d11_production_operator",
        "observable.map_id": "optimize-d11-degree4-operator-v1",
        "observable.map_sha256": d11_operator_map_sha256(),
        "method.name": "degree4_bernstein_chebyshev_clenshaw",
        "dependence.mode": "deterministic",
    }
    if (require_source_bytes is False and source_root is None and source_paths is None
            and source_snapshot is None):
        result = apply_evidence_gate(
            run_state, stage, envelope, receipt, expected=expected,
            required_source_hashes=hashes,
        )
        result["runtime_arithmetic_verification"] = runtime_verification
        return result
    if source_snapshot is not None:
        if source_root is not None or source_paths is not None:
            result = _abstain(
                run_state, stage,
                ["D11 pass a source snapshot or source_root/source_paths, not both"],
                "ABSTAIN_OPTIMIZE_D11_OPERATOR",
            )
            result["source_verification"] = _missing_source_byte_receipt(hashes)
            return result
        result = apply_evidence_gate_with_source_bytes(
            run_state, stage, envelope, receipt,
            source_snapshot=source_snapshot,
            expected=expected, required_source_hashes=hashes,
        )
        result["runtime_arithmetic_verification"] = runtime_verification
        result["source_capture_mode"] = "source_root_and_paths" if captured_from_paths else "provided_snapshot"
        return result
    if source_root is None or source_paths is None:
        result = _abstain(
            run_state, stage,
            ["D11 source-byte verification requires source_root and an explicit source_paths map"],
            "ABSTAIN_OPTIMIZE_D11_OPERATOR",
        )
        result["source_verification"] = _missing_source_byte_receipt(hashes)
        return result
    result = apply_evidence_gate_with_source_bytes(
        run_state, stage, envelope, receipt,
        source_root=str(source_root), source_paths=source_paths,
        expected=expected, required_source_hashes=hashes,
    )
    result["runtime_arithmetic_verification"] = runtime_verification
    return result


def apply_optimize_bounded_block_risk_gate(
    run_state: object,
    envelopes: object,
    receipt: object,
    *,
    required_source_hashes_by_envelope: object,
    source_root: str | Path | None = None,
    source_paths_by_envelope: dict[str, dict[str, str]] | None = None,
    source_snapshots_by_envelope: dict[str, SourceByteSnapshot] | None = None,
    require_source_bytes: bool = True,
    decision_mode: str = "simultaneous",
    iut_decision: object | None = None,
) -> dict[str, Any]:
    """Atomically gate both bounded-risk contrasts and their shared denominator.

    The D04 risk-ratio estimand remains separate and uncalibrated. This adapter
    covers only the accepted clipped bounded-block-risk estimand, with one
    common paired macroblock chain and the two agreed comparators. ``simultaneous``
    uses the three-event interval route; ``iut`` records the distinct decision-only
    family contract and requires a passing decision produced by the snapshot reader.
    ``f0_box_iut`` is a separate decision-only family that also pays for one joint
    positive reference set and requires its immutable source receipts.
    """
    stage = "statistical"
    if not hasattr(run_state, "status") or stage not in run_state.status:
        raise ValueError("run_state must provide the statistical stage")
    reasons: list[str] = []
    if decision_mode not in _D06_DECISION_MODES:
        reasons.append("D06 decision_mode must be 'simultaneous', 'iut', or 'f0_box_iut'")
        decision_mode = "simultaneous"
    decision_contract = _D06_DECISION_MODES[decision_mode]
    required_d06_source_keys = {
        "simultaneous": _D06_SOURCE_KEYS,
        "iut": _D06_IUT_SOURCE_KEYS,
        "f0_box_iut": _D06_F0_BOX_IUT_SOURCE_KEYS,
    }[decision_mode]
    for prerequisite in ("operator", "reference", "numerical"):
        if run_state.status.get(prerequisite) != "validated":
            reasons.append(f"upstream {prerequisite} stage must be validated")
    if not isinstance(envelopes, dict) or set(envelopes) != set(_D06_ROUTES):
        reasons.append("D06 bundle must contain SLSQP, degree-4 Chebyshev, and trainable-W envelopes")
        envelopes = envelopes if isinstance(envelopes, dict) else {}
    source_routes = required_source_hashes_by_envelope
    if not isinstance(source_routes, dict) or set(source_routes) != set(_D06_ROUTES):
        reasons.append("D06 source hashes must contain exactly the three selected routes")
        source_routes = source_routes if isinstance(source_routes, dict) else {}
    for route in _D06_ROUTES:
        reasons.extend(_source_map(
            source_routes.get(route), required_d06_source_keys, f"D06 {route}"
        ))

    normalized, receipt_reasons = _check_receipt(
        receipt,
        {},
        dynamic=frozenset({"paired_macroblocks", "assigned_arm_runs"}),
    )
    # The number of future scored blocks is not frozen by the method contract;
    # require a positive plan and bind exactly three assigned arm-runs per block.
    reasons.extend(receipt_reasons)
    reasons.extend(_scenario_name(normalized, "optimize-d06-bounded-block-risk"))
    denominators = {} if normalized is None else normalized["denominators"]
    macroblocks = denominators.get("paired_macroblocks")
    arm_runs = denominators.get("assigned_arm_runs")
    if macroblocks:
        if macroblocks["planned"] < 2:
            reasons.append("D06 Markov bound requires at least two planned paired macroblocks")
        if (macroblocks["valid"] != macroblocks["planned"]
                or macroblocks["failed"] or macroblocks["abstained"]):
            reasons.append("every D06 paired macroblock must have a complete bounded score")
    if macroblocks and arm_runs and arm_runs["planned"] != 3 * macroblocks["planned"]:
        reasons.append("assigned_arm_runs planned count must equal three arms per paired macroblock")

    expected_by_route: dict[str, dict[str, Any]] = {}
    if set(envelopes) == set(_D06_ROUTES) and set(source_routes) == set(_D06_ROUTES):
        chain_identities = []
        dependence_records = []
        shared_hash_keys = ("manifest", "score_matrix", "block_chain_receipt",
                            "gamma_ps_receipt", "initial_law_tv_receipt", "budget_receipt")
        if decision_mode == "iut":
            shared_hash_keys = (*shared_hash_keys, "numerical_error_receipt")
        elif decision_mode == "f0_box_iut":
            shared_hash_keys = (*shared_hash_keys, "numerical_error_receipt",
                                "f0_reference", "f0_confidence_set",
                                "model_discrepancy_receipt",
                                "reference_score_independence_receipt")
        for route in _D06_ROUTES:
            envelope = envelopes[route]
            hashes = source_routes[route]
            reasons.extend(_link_sources(
                envelope, hashes, manifest_key="manifest", map_key="score_map",
                summary_key="score_matrix",
            ))
            if not isinstance(envelope, dict):
                continue
            chain = envelope.get("chain", {})
            observable = envelope.get("observable", {})
            method = envelope.get("method", {})
            dependence = envelope.get("dependence", {})
            confidence = envelope.get("confidence", {})
            if isinstance(chain, dict):
                chain_identities.append((chain.get("chain_id"), chain.get("manifest_sha256"),
                                         chain.get("split_id"), chain.get("state_unit")))
                reasons.extend(_closed_split(envelope, require_calibration=True))
            if isinstance(dependence, dict):
                dependence_records.append((dependence.get("gamma_ps_lower"),
                                           dependence.get("tv_bound_after_burn_in"),
                                           dependence.get("burn_in")))
            role = "trainable_w_mean" if route == "trainable_w" else f"contrast:{route}"
            lower, upper = ((0.0, 1.0) if route == "trainable_w" else (-_RATIO, 1.0))
            map_id = f"optimize-bounded-block-risk-v1/{role}"
            expected_by_route[route] = {
                "task": TASK,
                "evidence_kind": "bounded_block_risk",
                "chain.state_unit": "paired length-5 saved-configuration macroblock",
                "observable.map_id": map_id,
                "observable.map_sha256": bounded_risk_map_sha256(route),
                "observable.support.lower": lower,
                "observable.support.upper": upper,
                "observable.support.unit": "bounded block-risk summand",
                "method.name": decision_contract["method"],
                "dependence.mode": "markov",
                "confidence.family_id": decision_contract["family_id"],
                "confidence.alpha_total": _D06_ALPHA,
                "confidence.family_size": decision_contract["family_size"],
            }
        if chain_identities and (len(set(chain_identities)) != 1):
            reasons.append("all D06 paired-block envelopes must bind the same chain, manifest, split, and state unit")
        if dependence_records and (len(set(json.dumps(item, sort_keys=True) for item in dependence_records)) != 1):
            reasons.append("all D06 envelopes must share one gamma, TV, and burn-in receipt")
        if dependence_records:
            gamma, tv, _burn = dependence_records[0]
            if not _finite(gamma) or not 0 < float(gamma) <= 1:
                reasons.append("D06 requires a positive gamma_ps lower-bound receipt")
            if not _finite(tv) or not 0 <= float(tv) < _D06_ALPHA:
                reasons.append("D06 post-burn-in TV bound must be below alpha_total")
            alpha_reference = 0.01 if decision_mode == "f0_box_iut" else 0.0
            if (decision_mode == "f0_box_iut"
                    and _finite(tv) and float(tv) >= _D06_ALPHA - alpha_reference):
                reasons.append("D06 F0-box IUT TV bound exhausts the Markov alpha after the reference allocation")
            alpha = ((_D06_ALPHA - alpha_reference - float(tv))
                     / decision_contract["event_count"]
                     if _finite(tv) and 0 <= float(tv) < _D06_ALPHA else None)
            if alpha is not None:
                for route in _D06_ROUTES:
                    expected_by_route[route]["confidence.alpha_allocated"] = alpha
        if decision_mode == "iut":
            if not isinstance(iut_decision, dict):
                reasons.append("D06 IUT mode requires a passing decision from the immutable-snapshot reader")
            else:
                if (iut_decision.get("schema") != "optimize-bounded-block-risk-iut-v1"
                        or iut_decision.get("status") != "CONDITIONAL_IUT_JOINT_PASS"):
                    reasons.append("D06 IUT decision must use the supported schema and pass jointly")
                if (iut_decision.get("certified") is not False
                        or iut_decision.get("physical_score") is not None
                        or iut_decision.get("ratio_interval") is not None):
                    reasons.append("D06 IUT decision must remain uncertified and interval-free")
                if (iut_decision.get("r_star") != R_STAR
                        or iut_decision.get("alpha_total") != _D06_ALPHA):
                    reasons.append("D06 IUT decision uses a different fixed effect threshold or alpha")
                if len(dependence_records) == len(_D06_ROUTES):
                    gamma, tv, burn = dependence_records[0]
                    burn_count = burn.get("count") if isinstance(burn, dict) else None
                    if (not _finite(tv)
                            or iut_decision.get("tv_probability_cost_once") != tv
                            or iut_decision.get("alpha_stationary_per_true_null_component")
                            != _D06_ALPHA - float(tv)):
                        reasons.append("D06 IUT decision does not match the shared TV and alpha budget")
                    if (iut_decision.get("gamma_ps_lower_assumed") != gamma
                            or iut_decision.get("burn_in_blocks_excluded_from_scored_denominator")
                            != burn_count):
                        reasons.append("D06 IUT decision does not match the shared gap and burn-in receipt")
                if (not macroblocks
                        or iut_decision.get("planned_scored_blocks") != macroblocks["planned"]):
                    reasons.append("D06 IUT decision denominator does not match the run receipt")
                iut_hashes = {
                    source_routes[route].get("numerical_error_receipt")
                    for route in _D06_ROUTES
                    if isinstance(source_routes.get(route), dict)
                }
                if (len(iut_hashes) != 1
                        or iut_decision.get("numerical_error_receipt_sha256")
                        != next(iter(iut_hashes), None)):
                    reasons.append("D06 IUT decision does not bind the shared numerical-error receipt")
                epsilon = iut_decision.get("epsilon_num")
                if not _finite(epsilon) or float(epsilon) < 0.0:
                    reasons.append("D06 IUT decision has an invalid numerical-error bound")
                witness = iut_decision.get("positive_denominator_witness")
                if not isinstance(witness, dict) or witness.get("observed") is not True:
                    reasons.append("D06 IUT decision lacks a positive-denominator witness")
                contrast_tests = iut_decision.get("contrast_tests")
                required_contrasts = {"same_budget_slsqp", "degree4_chebyshev"}
                if not isinstance(contrast_tests, dict) or set(contrast_tests) != required_contrasts:
                    reasons.append("D06 IUT decision must include exactly both frozen comparator tests")
                else:
                    for route, contrast in contrast_tests.items():
                        if (not isinstance(contrast, dict)
                                or contrast.get("pass") is not True
                                or not _finite(contrast.get("lower_bound"))
                                or float(contrast["lower_bound"]) <= 0.0
                                or contrast.get("alpha_stationary")
                                != iut_decision.get("alpha_stationary_per_true_null_component")):
                            reasons.append(f"D06 IUT {route} contrast is not a passing fixed-null test")
        elif decision_mode == "f0_box_iut":
            if not isinstance(iut_decision, dict):
                reasons.append("D06 F0-box IUT requires a passing immutable-snapshot decision")
            else:
                if (iut_decision.get("schema") != "optimize-d06-reference-f0-robust-iut-v1"
                        or iut_decision.get("status") != "CONDITIONAL_F0_ROBUST_IUT_PASS"):
                    reasons.append("D06 F0-box IUT decision must use the supported schema and pass jointly")
                envelope_scope = iut_decision.get("decision_envelope_scope")
                single_box_scope = "one shared f0 vector across every paired macroblock"
                union_scope = "minimum over a finite union of positive outer product boxes"
                if envelope_scope not in {single_box_scope, union_scope}:
                    reasons.append("D06 F0-box IUT must minimize the aggregate over its shared F0 set")
                if envelope_scope == union_scope:
                    box_ids = iut_decision.get("reference_union_box_ids")
                    if (not isinstance(box_ids, list) or not box_ids
                            or len(box_ids) != iut_decision.get("reference_union_box_count")
                            or any(not isinstance(box_id, str) or not box_id.strip()
                                   for box_id in box_ids)
                            or len(set(box_ids)) != len(box_ids)
                            or "one fixed-null Markov radius" not in str(
                                iut_decision.get("union_inference_rule", "")
                            )):
                        reasons.append("D06 F0 union IUT lacks unique box identities or the single-radius rule")
                if (iut_decision.get("certified") is not False
                        or iut_decision.get("physical_score") is not None
                        or iut_decision.get("ratio_interval") is not None):
                    reasons.append("D06 F0-box IUT decision must remain uncertified and interval-free")
                if (iut_decision.get("r_star") != R_STAR
                        or iut_decision.get("alpha_total") != _D06_ALPHA
                        or iut_decision.get("alpha_reference") != 0.01):
                    reasons.append("D06 F0-box IUT uses a different fixed effect threshold or alpha ledger")
                if len(dependence_records) == len(_D06_ROUTES):
                    gamma, tv, burn = dependence_records[0]
                    burn_count = burn.get("count") if isinstance(burn, dict) else None
                    alpha_markov = _D06_ALPHA - 0.01 - float(tv) if _finite(tv) else None
                    if (alpha_markov is None or alpha_markov <= 0.0
                            or iut_decision.get("alpha_path_tv") != tv
                            or iut_decision.get("alpha_markov_stationary") != alpha_markov):
                        reasons.append("D06 F0-box IUT decision does not match the reference/TV alpha ledger")
                    ledger = iut_decision.get("alpha_ledger")
                    if (not isinstance(ledger, dict)
                            or ledger.get("reference_set_miss") != 0.01
                            or ledger.get("stationary_markov_iut") != alpha_markov
                            or ledger.get("path_tv_once") != tv
                            or ledger.get("total") != _D06_ALPHA
                            or ledger.get("IUT_comparator_multiplicity_division") != 1):
                        reasons.append("D06 F0-box IUT alpha ledger does not account for reference, Markov, and TV once")
                    if (iut_decision.get("gamma_ps_lower_assumed") != gamma
                            or iut_decision.get("burn_in_blocks_excluded_from_scored_denominator")
                            != burn_count):
                        reasons.append("D06 F0-box IUT decision does not match the shared gap and burn-in receipt")
                if (not macroblocks
                        or iut_decision.get("planned_blocks") != macroblocks["planned"]):
                    reasons.append("D06 F0-box IUT denominator does not match the run receipt")
                expected_receipt_hashes = {
                    "f0_confidence_set_receipt_sha256": "f0_confidence_set",
                    "reference_score_independence_receipt_sha256": "reference_score_independence_receipt",
                    "numerical_error_receipt_sha256": "numerical_error_receipt",
                }
                decision_receipts = iut_decision.get("receipt_sha256")
                for decision_key, source_key in expected_receipt_hashes.items():
                    values = {
                        source_routes[route].get(source_key)
                        for route in _D06_ROUTES
                        if isinstance(source_routes.get(route), dict)
                    }
                    if (len(values) != 1 or not isinstance(decision_receipts, dict)
                            or decision_receipts.get(decision_key) != next(iter(values), None)):
                        reasons.append(f"D06 F0-box IUT decision does not bind {source_key}")
                epsilon = iut_decision.get("epsilon_num")
                if not _finite(epsilon) or float(epsilon) < 0.0:
                    reasons.append("D06 F0-box IUT decision has an invalid uniform numerical-error bound")
                witness = iut_decision.get("positive_denominator_witness")
                witness_key = (
                    "observed_for_every_reference_in_union"
                    if envelope_scope == union_scope else
                    "observed_for_every_reference_in_box"
                )
                if not isinstance(witness, dict) or witness.get(witness_key) is not True:
                    reasons.append("D06 F0-box IUT lacks a positive-denominator witness uniform over the reference set")
                contrast_tests = iut_decision.get("contrast_tests")
                required_contrasts = {"same_budget_slsqp", "degree4_chebyshev"}
                if not isinstance(contrast_tests, dict) or set(contrast_tests) != required_contrasts:
                    reasons.append("D06 F0-box IUT must include exactly both frozen comparator tests")
                else:
                    for route, contrast in contrast_tests.items():
                        if (not isinstance(contrast, dict)
                                or contrast.get("pass") is not True
                                or not _finite(contrast.get("lower_bound"))
                                or float(contrast["lower_bound"]) <= 0.0
                                or contrast.get("stationary_alpha_for_fixed_null_component")
                                != iut_decision.get("alpha_markov_stationary")):
                            reasons.append(f"D06 F0-box IUT {route} contrast is not a passing fixed-null test")
                reference_records = []
                for route in _D06_ROUTES:
                    envelope = envelopes.get(route, {})
                    reference = envelope.get("reference") if isinstance(envelope, dict) else None
                    reference_records.append(reference)
                if (not all(isinstance(reference, dict) for reference in reference_records)
                        or len({json.dumps(reference, sort_keys=True) for reference in reference_records
                                if isinstance(reference, dict)}) != 1):
                    reasons.append("D06 F0-box routes must share one explicit reference identity")
                elif len(dependence_records) == len(_D06_ROUTES):
                    reference = reference_records[0]
                    hashes = source_routes[_D06_ROUTES[0]]
                    reference_fields = {
                        "reference_id", "chain_id", "snapshot_sha256",
                        "d04_reference_validation_sha256",
                        "confidence_set_sha256", "model_discrepancy_receipt_sha256",
                        "independence_receipt_sha256",
                    }
                    if set(reference) != reference_fields:
                        reasons.append("D06 F0-box reference identity fields do not match the frozen schema")
                    else:
                        for field, source_key in (
                            ("snapshot_sha256", "f0_reference"),
                            ("confidence_set_sha256", "f0_confidence_set"),
                            ("model_discrepancy_receipt_sha256", "model_discrepancy_receipt"),
                            ("independence_receipt_sha256", "reference_score_independence_receipt"),
                        ):
                            if reference[field] != hashes.get(source_key):
                                reasons.append(f"D06 F0-box reference {field} does not match its captured source")
                        if reference.get("chain_id") == chain_identities[0][0]:
                            reasons.append("D06 F0-box reference and scored chain identities must be distinct")
                        upstream_reference_hash = (
                            run_state.evidence_hash.get("reference")
                            if isinstance(getattr(run_state, "evidence_hash", None), dict)
                            else None
                        )
                        if (not _valid_hash(upstream_reference_hash)
                                or reference.get("d04_reference_validation_sha256")
                                != upstream_reference_hash):
                            reasons.append("D06 F0-box reference must bind the validated D04 reference-stage hash")
        if source_routes and all(isinstance(source_routes.get(route), dict)
                                for route in _D06_ROUTES):
            for key in shared_hash_keys:
                values = {source_routes[route].get(key) for route in _D06_ROUTES}
                if len(values) != 1:
                    reasons.append(f"D06 {key} must be shared across the paired bundle")

    snapshot_root_binding = None
    if (source_snapshots_by_envelope is not None
            and isinstance(source_snapshots_by_envelope, dict)
            and set(source_snapshots_by_envelope) == set(_D06_ROUTES)
            and all(isinstance(source_snapshots_by_envelope[route], SourceByteSnapshot)
                    for route in _D06_ROUTES)):
        try:
            roots = {
                str(Path(source_snapshots_by_envelope[route].root).resolve(strict=True))
                for route in _D06_ROUTES
            }
        except (OSError, ValueError):
            roots = set()
        snapshot_root_binding = {
            "status": "same_root" if len(roots) == 1 else "mismatch",
            "route_count": len(_D06_ROUTES),
            "distinct_root_count": len(roots),
        }
        if len(roots) != 1:
            reasons.append("D06 route snapshots must resolve to one immutable source root")

    if reasons:
        result = _abstain(run_state, stage, reasons, "ABSTAIN_OPTIMIZE_D06_BOUNDED_RISK")
        if snapshot_root_binding is not None and snapshot_root_binding["status"] != "same_root":
            result["source_verification"] = _missing_source_byte_receipt(source_routes)
            result["source_verification"]["root_binding"] = snapshot_root_binding
        return result
    if (require_source_bytes is False and source_root is None
            and source_paths_by_envelope is None and source_snapshots_by_envelope is None):
        return apply_evidence_bundle_gate(
            run_state, stage, envelopes, receipt,
            expected_by_envelope=expected_by_route,
            required_source_hashes_by_envelope=source_routes,
        )
    if source_snapshots_by_envelope is not None:
        if source_root is not None or source_paths_by_envelope is not None:
            result = _abstain(
                run_state, stage,
                ["D06 pass per-envelope snapshots or source_root/source_paths, not both"],
                "ABSTAIN_OPTIMIZE_D06_BOUNDED_RISK",
            )
            result["source_verification"] = _missing_source_byte_receipt(source_routes)
            return result
        result = apply_evidence_bundle_gate_with_source_bytes(
            run_state, stage, envelopes, receipt,
            source_snapshots_by_envelope=source_snapshots_by_envelope,
            expected_by_envelope=expected_by_route,
            required_source_hashes_by_envelope=source_routes,
        )
        if snapshot_root_binding is not None:
            verification = result.get("source_verification")
            if isinstance(verification, dict):
                verification["root_binding"] = snapshot_root_binding
        return result
    if source_root is None or source_paths_by_envelope is None:
        result = _abstain(
            run_state, stage,
            ["D06 source-byte verification requires source_root and an explicit per-route source_paths map"],
            "ABSTAIN_OPTIMIZE_D06_BOUNDED_RISK",
        )
        result["source_verification"] = _missing_source_byte_receipt(source_routes)
        return result
    result = apply_evidence_bundle_gate_with_source_bytes(
        run_state, stage, envelopes, receipt,
        source_root=str(source_root),
        source_paths_by_envelope=source_paths_by_envelope,
        expected_by_envelope=expected_by_route,
        required_source_hashes_by_envelope=source_routes,
    )
    verification = result.get("source_verification")
    if isinstance(verification, dict):
        verification["root_binding"] = {
            "status": "same_root",
            "route_count": len(_D06_ROUTES),
            "distinct_root_count": 1,
        }
    return result
