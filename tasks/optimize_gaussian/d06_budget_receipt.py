"""Strict replay of the D06 per-arm objective/gradient call budget.

This reader validates captured receipt bytes and checks the declared cap. It
does not authenticate the event producer, prove event completeness, or certify
the optimizer or physical result; those require source/reviewer evidence.
"""
from __future__ import annotations

import hashlib
import json
import math
import re
from typing import Any


SCHEMA = "optimize-d06-call-budget-receipt-v1"
SUMMARY_SCHEMA = "optimize-d06-call-budget-summary-v1"
SCOPE = "one_paired_D06_RunSpec_per_arm"
ROUTES = ("same_budget_slsqp", "degree4_chebyshev", "trainable_w")
CALL_CAP_PER_ARM = 160
PHASES = frozenset({"setup", "training", "solve", "selection", "failure_recovery"})
CALL_KINDS = frozenset({"objective", "gradient"})
GRADIENT_ORIGINS = frozenset({"analytic_gradient", "automatic_differentiation"})
ORIGINS = frozenset({
    "solver_callback", "analytic_gradient", "automatic_differentiation",
    "finite_difference_probe", "recovery_retry", "model_selection",
})
RUN_STATUSES = frozenset({"success", "failed", "abstained"})
_SHA256 = re.compile(r"^[0-9a-f]{64}$")
_ROOT_KEYS = frozenset({
    "schema", "scope", "run_spec_sha256", "review_receipt_sha256",
    "call_cap_per_arm", "arms",
})
_ARM_KEYS = frozenset({"run_id", "start_ids", "run_status", "events", "native_counts"})
_EVENT_KEYS = frozenset({
    "sequence", "event_id", "run_id", "start_id", "phase", "call_kind", "origin",
})
_COUNT_KEYS = frozenset({"objective", "gradient"})


def _reject_duplicate_keys(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    result: dict[str, Any] = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON key: {key}")
        result[key] = value
    return result


def _reject_constant(value: str) -> None:
    raise ValueError(f"non-finite JSON constant: {value}")


def _parse_float(value: str) -> float:
    parsed = float(value)
    if not math.isfinite(parsed):
        raise ValueError("non-finite JSON numeric token")
    return parsed


def _valid_hash(value: object) -> bool:
    return isinstance(value, str) and _SHA256.fullmatch(value) is not None


def _valid_count(value: object) -> bool:
    return type(value) is int and value >= 0


def _one_of(value: object, choices: frozenset[str]) -> bool:
    """Check enum-shaped JSON values without hashing untrusted containers."""
    return isinstance(value, str) and value in choices


def _empty_summary(
    *, status: str, cap: int | None, run_spec_sha256: str | None,
    reasons: list[str], denominator: dict[str, int] | None = None,
) -> dict[str, Any]:
    counts = denominator or {"planned": 3, "valid": 0, "failed": 0, "abstained": 3}
    return {
        "schema": SUMMARY_SCHEMA,
        "status": status,
        "budget_pass": False,
        "certified": False,
        "physical_score": None,
        "run_spec_sha256": run_spec_sha256,
        "call_cap_per_arm": cap,
        "arms": {},
        "denominators": {
            "unit": "D06_optimizer_arm_run",
            **counts,
        },
        "reasons": reasons,
        "hashes_are_syntactically_checked_not_authenticated": True,
        "text_flow": (
            "captured budget receipt + expected RunSpec/reviewer identities -> strict JSON and event replay "
            "-> reconcile objective/gradient events with native counts -> check each arm total against cap "
            "-> budget pass or abstain; cost ledger and physical evidence remain separate"
        ),
    }


def validate_d06_call_budget_receipt(
    payload: object,
    *,
    expected_source_sha256: str,
    expected_run_spec_sha256: str,
    expected_review_receipt_sha256: str,
    expected_call_cap: int,
) -> dict[str, Any]:
    """Replay a captured receipt and independently total the three D06 arms.

    Each event represents one objective or gradient evaluation. Finite
    difference probes are objective events, so they count individually. Exactly
    one frozen start and one solver run are allowed per arm. A failed solver run
    can still pass the budget check when all observed calls are within the cap;
    its outcome remains separately visible in the returned arm summary.
    """
    if not isinstance(payload, bytes):
        return _empty_summary(
            status="ABSTAIN_CALL_BUDGET_INVALID", cap=None, run_spec_sha256=None,
            reasons=["budget receipt payload must be captured bytes"],
        )
    expected_hashes = {
        "source": expected_source_sha256,
        "RunSpec": expected_run_spec_sha256,
        "review receipt": expected_review_receipt_sha256,
    }
    invalid_expected = [name for name, value in expected_hashes.items() if not _valid_hash(value)]
    if invalid_expected:
        return _empty_summary(
            status="ABSTAIN_CALL_BUDGET_INVALID", cap=None, run_spec_sha256=None,
            reasons=[f"expected {name} SHA-256 must be 64 lowercase hexadecimal characters"
                     for name in invalid_expected],
        )
    if not _valid_count(expected_call_cap) or expected_call_cap < 1:
        return _empty_summary(
            status="ABSTAIN_CALL_BUDGET_INVALID", cap=None,
            run_spec_sha256=expected_run_spec_sha256,
            reasons=["expected_call_cap must be a positive integer"],
        )
    observed_hash = hashlib.sha256(payload).hexdigest()
    if observed_hash != expected_source_sha256:
        return _empty_summary(
            status="ABSTAIN_CALL_BUDGET_INVALID", cap=expected_call_cap,
            run_spec_sha256=expected_run_spec_sha256,
            reasons=["captured budget receipt bytes do not match the required source SHA-256"],
            denominator={"planned": 3, "valid": 0, "failed": 3, "abstained": 0},
        )
    try:
        root = json.loads(
            payload.decode("utf-8"),
            object_pairs_hook=_reject_duplicate_keys,
            parse_constant=_reject_constant,
            parse_float=_parse_float,
        )
    except (UnicodeDecodeError, json.JSONDecodeError, ValueError) as exc:
        return _empty_summary(
            status="ABSTAIN_CALL_BUDGET_INVALID", cap=expected_call_cap,
            run_spec_sha256=expected_run_spec_sha256,
            reasons=[f"captured budget receipt is not strict finite JSON: {type(exc).__name__}: {exc}"],
            denominator={"planned": 3, "valid": 0, "failed": 3, "abstained": 0},
        )
    if not isinstance(root, dict) or set(root) != _ROOT_KEYS:
        return _empty_summary(
            status="ABSTAIN_CALL_BUDGET_INVALID", cap=expected_call_cap,
            run_spec_sha256=expected_run_spec_sha256,
            reasons=[f"budget receipt root must contain exactly {sorted(_ROOT_KEYS)}"],
            denominator={"planned": 3, "valid": 0, "failed": 3, "abstained": 0},
        )
    root_reasons: list[str] = []
    if root.get("schema") != SCHEMA:
        root_reasons.append(f"schema must equal {SCHEMA!r}")
    if root.get("scope") != SCOPE:
        root_reasons.append(f"scope must equal {SCOPE!r}")
    if root.get("run_spec_sha256") != expected_run_spec_sha256:
        root_reasons.append("receipt is not bound to the expected frozen RunSpec SHA-256")
    if root.get("review_receipt_sha256") != expected_review_receipt_sha256:
        root_reasons.append("receipt review digest differs from the required review receipt")
    if not _valid_count(root.get("call_cap_per_arm")) or root["call_cap_per_arm"] != expected_call_cap:
        root_reasons.append("receipt call cap differs from the expected contract cap")
    arms = root.get("arms")
    if not isinstance(arms, dict) or set(arms) != set(ROUTES):
        root_reasons.append(f"arms must contain exactly {list(ROUTES)}")
    if root_reasons:
        return _empty_summary(
            status="ABSTAIN_CALL_BUDGET_INVALID", cap=expected_call_cap,
            run_spec_sha256=expected_run_spec_sha256, reasons=root_reasons,
            denominator={"planned": 3, "valid": 0, "failed": 3, "abstained": 0},
        )

    arm_summaries: dict[str, dict[str, Any]] = {}
    reasons: list[str] = []
    valid = failed = 0
    exceeded = False
    seen_run_ids: set[str] = set()
    seen_start_ids: set[str] = set()
    seen_event_ids: set[str] = set()
    for route in ROUTES:
        record = arms[route]
        arm_reasons: list[str] = []
        if not isinstance(record, dict) or set(record) != _ARM_KEYS:
            reasons.append(f"{route}: arm receipt must contain exactly {sorted(_ARM_KEYS)}")
            failed += 1
            arm_summaries[route] = {
                "status": "invalid", "objective_calls": None,
                "gradient_calls": None, "total_calls": None,
                "cap": expected_call_cap, "reasons": ["invalid arm receipt shape"],
            }
            continue
        run_id = record.get("run_id")
        starts = record.get("start_ids")
        solver_status = record.get("run_status")
        events = record.get("events")
        native = record.get("native_counts")
        if not isinstance(run_id, str) or not run_id.strip():
            arm_reasons.append("run_id must be a nonempty string")
        elif run_id in seen_run_ids:
            arm_reasons.append("run_id must be unique across the three route arms")
        else:
            seen_run_ids.add(run_id)
        if (not isinstance(starts, list) or len(starts) != 1
                or not isinstance(starts[0], str) or not starts[0].strip()):
            arm_reasons.append("exactly one nonempty prespecified start_id is required")
            start_id = None
        else:
            start_id = starts[0]
            if start_id in seen_start_ids:
                arm_reasons.append("start_id must be unique across the three route arms")
            else:
                seen_start_ids.add(start_id)
        if not _one_of(solver_status, RUN_STATUSES):
            arm_reasons.append("run_status must be success, failed, or abstained")
        if not isinstance(events, list):
            arm_reasons.append("events must be a list")
            events = []
        if not isinstance(native, dict) or set(native) != _COUNT_KEYS:
            arm_reasons.append(f"native_counts must contain exactly {sorted(_COUNT_KEYS)}")
            native_counts = None
        elif any(not _valid_count(native[name]) for name in _COUNT_KEYS):
            arm_reasons.append("native_counts must contain nonnegative exact integers")
            native_counts = None
        else:
            native_counts = {name: native[name] for name in _COUNT_KEYS}

        observed = {"objective": 0, "gradient": 0}
        for index, event in enumerate(events):
            if not isinstance(event, dict) or set(event) != _EVENT_KEYS:
                arm_reasons.append(f"event {index} must contain exactly {sorted(_EVENT_KEYS)}")
                continue
            sequence = event.get("sequence")
            if type(sequence) is not int or sequence != index:
                arm_reasons.append(f"event {index} sequence must equal its contiguous zero-based position")
            event_id = event.get("event_id")
            if not isinstance(event_id, str) or not event_id.strip() or event_id in seen_event_ids:
                arm_reasons.append(f"event {index} ID must be unique and nonempty")
            else:
                seen_event_ids.add(event_id)
            if event.get("run_id") != run_id or event.get("start_id") != start_id:
                arm_reasons.append(f"event {index} is not bound to this arm's single run and start")
            if not _one_of(event.get("phase"), PHASES):
                arm_reasons.append(f"event {index} has an unsupported phase")
            call_kind = event.get("call_kind")
            origin = event.get("origin")
            if not _one_of(call_kind, CALL_KINDS):
                arm_reasons.append(f"event {index} call_kind must be objective or gradient")
                continue
            if not _one_of(origin, ORIGINS):
                arm_reasons.append(f"event {index} has an unsupported call origin")
            if origin == "finite_difference_probe" and call_kind != "objective":
                arm_reasons.append(f"event {index} finite-difference probe must count as an objective call")
            if _one_of(origin, GRADIENT_ORIGINS) and call_kind != "gradient":
                arm_reasons.append(f"event {index} gradient origin must be counted as a gradient call")
            observed[call_kind] += 1

        total = observed["objective"] + observed["gradient"]
        if native_counts is not None and observed != native_counts:
            arm_reasons.append("replayed event totals differ from native objective/gradient counts")
        if total > expected_call_cap:
            arm_reasons.append(
                f"replayed total {total} objective/gradient calls exceeds cap {expected_call_cap}"
            )
            exceeded = True
        arm_valid = not arm_reasons
        if arm_valid:
            valid += 1
            status = "within_cap"
        else:
            failed += 1
            status = "over_cap" if total > expected_call_cap else "invalid"
        reasons.extend(f"{route}: {reason}" for reason in arm_reasons)
        arm_summaries[route] = {
            "status": status,
            "run_id": run_id,
            "start_id": start_id,
            "run_status": solver_status,
            "objective_calls": observed["objective"],
            "gradient_calls": observed["gradient"],
            "total_calls": total,
            "native_counts": native_counts,
            "cap": expected_call_cap,
            "reasons": arm_reasons,
        }

    overall = "CALL_BUDGET_PASS" if valid == len(ROUTES) else (
        "ABSTAIN_CALL_BUDGET_EXCEEDED" if exceeded else "ABSTAIN_CALL_BUDGET_INVALID"
    )
    return {
        "schema": SUMMARY_SCHEMA,
        "status": overall,
        "budget_pass": overall == "CALL_BUDGET_PASS",
        "certified": False,
        "physical_score": None,
        "run_spec_sha256": expected_run_spec_sha256,
        "call_cap_per_arm": expected_call_cap,
        "arms": arm_summaries,
        "denominators": {
            "unit": "D06_optimizer_arm_run",
            "planned": len(ROUTES), "valid": valid,
            "failed": failed, "abstained": 0,
        },
        "reasons": reasons,
        "hashes_are_syntactically_checked_not_authenticated": True,
        "text_flow": (
            "captured budget receipt + expected RunSpec/reviewer identities -> strict JSON and event replay "
            "-> reconcile objective/gradient events with native counts -> check each arm total against cap "
            "-> budget pass or abstain; cost ledger and physical evidence remain separate"
        ),
    }
