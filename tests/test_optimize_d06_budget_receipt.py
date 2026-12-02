from __future__ import annotations

import copy
import hashlib
import json
from pathlib import Path

import pytest

from tasks.optimize_gaussian.d06_budget_receipt import (
    CALL_CAP_PER_ARM,
    ROUTES,
    SCHEMA,
    SCOPE,
    validate_d06_call_budget_receipt,
)


RUN_SPEC = "a" * 64
REVIEW = "b" * 64


def _arm(route, objective, gradient, *, finite_difference=0, run_status="success"):
    start_id = f"{route}-start"
    run_id = f"{route}-run"
    total = objective + gradient
    events = []
    for sequence in range(total):
        is_objective = sequence < objective
        origin = (
            "finite_difference_probe"
            if is_objective and sequence < finite_difference
            else "solver_callback" if is_objective
            else "analytic_gradient"
        )
        events.append({
            "sequence": sequence,
            "event_id": f"{run_id}-{sequence}",
            "run_id": run_id,
            "start_id": start_id,
            "phase": "solve",
            "call_kind": "objective" if is_objective else "gradient",
            "origin": origin,
        })
    return {
        "run_id": run_id,
        "start_ids": [start_id],
        "run_status": run_status,
        "events": events,
        "native_counts": {"objective": objective, "gradient": gradient},
    }


def _receipt():
    return {
        "schema": SCHEMA,
        "scope": "one_paired_D06_RunSpec_per_arm",
        "run_spec_sha256": RUN_SPEC,
        "review_receipt_sha256": REVIEW,
        "call_cap_per_arm": CALL_CAP_PER_ARM,
        "arms": {
            "same_budget_slsqp": _arm(
                "same_budget_slsqp", 80, 80, finite_difference=3,
                run_status="failed",
            ),
            "degree4_chebyshev": _arm("degree4_chebyshev", 0, 0),
            "trainable_w": _arm("trainable_w", 120, 40, finite_difference=2),
        },
    }


def _validate(receipt):
    payload = json.dumps(receipt, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
    return validate_d06_call_budget_receipt(
        payload,
        expected_source_sha256=hashlib.sha256(payload).hexdigest(),
        expected_run_spec_sha256=RUN_SPEC,
        expected_review_receipt_sha256=REVIEW,
        expected_call_cap=CALL_CAP_PER_ARM,
    )


def test_exact_cap_passes_and_replays_finite_difference_objective_probes():
    summary = _validate(_receipt())

    assert summary["status"] == "CALL_BUDGET_PASS"
    assert summary["budget_pass"] is True
    assert summary["denominators"] == {
        "unit": "D06_optimizer_arm_run", "planned": 3,
        "valid": 3, "failed": 0, "abstained": 0,
    }
    assert summary["arms"]["same_budget_slsqp"]["total_calls"] == 160
    assert summary["arms"]["same_budget_slsqp"]["objective_calls"] == 80
    assert summary["arms"]["same_budget_slsqp"]["gradient_calls"] == 80
    assert summary["arms"]["same_budget_slsqp"]["run_status"] == "failed"
    assert summary["certified"] is False and summary["physical_score"] is None


def test_161_calls_fail_even_when_event_totals_match_native_counts():
    receipt = _receipt()
    arm = receipt["arms"]["trainable_w"]
    extra = copy.deepcopy(arm["events"][-1])
    extra.update({
        "sequence": len(arm["events"]),
        "event_id": f"{arm['run_id']}-extra",
        "call_kind": "objective",
        "origin": "finite_difference_probe",
    })
    arm["events"].append(extra)
    arm["native_counts"]["objective"] += 1

    summary = _validate(receipt)

    assert summary["status"] == "ABSTAIN_CALL_BUDGET_EXCEEDED"
    assert summary["budget_pass"] is False
    assert summary["arms"]["trainable_w"]["total_calls"] == 161
    assert summary["denominators"]["failed"] == 1


@pytest.mark.parametrize("mutation, expected_fragment", [
    ("second_start", "exactly one"),
    ("sequence_gap", "contiguous"),
    ("duplicate_event", "unique and nonempty"),
    ("native_mismatch", "native objective/gradient counts"),
    ("fd_as_gradient", "finite-difference probe must count as an objective"),
    ("unhashable_run_status", "run_status must be success, failed, or abstained"),
    ("unhashable_phase", "unsupported phase"),
    ("unhashable_origin", "unsupported call origin"),
    ("unhashable_call_kind", "call_kind must be objective or gradient"),
])
def test_malformed_or_incomplete_call_event_streams_abstain(mutation, expected_fragment):
    receipt = _receipt()
    arm = receipt["arms"]["trainable_w"]
    if mutation == "second_start":
        arm["start_ids"].append("unbudgeted-start")
    elif mutation == "sequence_gap":
        arm["events"][4]["sequence"] = 9
    elif mutation == "duplicate_event":
        arm["events"][4]["event_id"] = arm["events"][3]["event_id"]
    elif mutation == "native_mismatch":
        arm["native_counts"]["objective"] += 1
    elif mutation == "fd_as_gradient":
        arm["events"][0]["call_kind"] = "gradient"
    elif mutation == "unhashable_run_status":
        arm["run_status"] = []
    elif mutation == "unhashable_phase":
        arm["events"][0]["phase"] = []
    elif mutation == "unhashable_origin":
        arm["events"][0]["origin"] = {}
    elif mutation == "unhashable_call_kind":
        arm["events"][0]["call_kind"] = {}

    summary = _validate(receipt)

    assert summary["status"] == "ABSTAIN_CALL_BUDGET_INVALID"
    assert summary["denominators"]["failed"] == 1
    assert any(expected_fragment in reason for reason in summary["reasons"])


@pytest.mark.parametrize("replace, expected_fragment", [
    (RUN_SPEC.replace("a", "c"), "expected frozen RunSpec"),
    (REVIEW.replace("b", "c"), "review digest differs"),
])
def test_run_spec_and_reviewer_bindings_are_checked(replace, expected_fragment):
    receipt = _receipt()
    if expected_fragment.startswith("expected frozen"):
        receipt["run_spec_sha256"] = replace
    else:
        receipt["review_receipt_sha256"] = replace

    summary = _validate(receipt)

    assert summary["status"] == "ABSTAIN_CALL_BUDGET_INVALID"
    assert any(expected_fragment in reason for reason in summary["reasons"])


def test_strict_json_rejects_duplicate_keys_and_nonfinite_tokens():
    duplicate = b'{"schema":"x","schema":"y"}'
    nonfinite = b'{"schema":"x","value":1e999}'
    for payload in (duplicate, nonfinite):
        summary = validate_d06_call_budget_receipt(
            payload,
            expected_source_sha256=hashlib.sha256(payload).hexdigest(),
            expected_run_spec_sha256=RUN_SPEC,
            expected_review_receipt_sha256=REVIEW,
            expected_call_cap=CALL_CAP_PER_ARM,
        )
        assert summary["status"] == "ABSTAIN_CALL_BUDGET_INVALID"
        assert summary["denominators"]["failed"] == 3


def test_receipt_cap_must_match_contract_value():
    receipt = _receipt()
    receipt["call_cap_per_arm"] = CALL_CAP_PER_ARM + 1

    summary = _validate(receipt)

    assert summary["status"] == "ABSTAIN_CALL_BUDGET_INVALID"
    assert any("contract cap" in reason for reason in summary["reasons"])


@pytest.mark.parametrize("duplicate_field, expected_fragment", [
    ("run_id", "run_id must be unique"),
    ("start_id", "start_id must be unique"),
    ("event_id", "ID must be unique and nonempty"),
])
def test_event_identity_is_unique_across_route_arms(duplicate_field, expected_fragment):
    receipt = _receipt()
    first = receipt["arms"][ROUTES[0]]
    second = receipt["arms"][ROUTES[2]]
    if duplicate_field == "run_id":
        second["run_id"] = first["run_id"]
        for event in second["events"]:
            event["run_id"] = first["run_id"]
    elif duplicate_field == "start_id":
        second["start_ids"] = list(first["start_ids"])
        for event in second["events"]:
            event["start_id"] = first["start_ids"][0]
    else:
        second["events"][0]["event_id"] = first["events"][0]["event_id"]

    summary = _validate(receipt)

    assert summary["status"] == "ABSTAIN_CALL_BUDGET_INVALID"
    assert any(expected_fragment in reason for reason in summary["reasons"])


def test_d06_budget_receipt_reader_matches_the_frozen_research_contract():
    contract_path = Path(__file__).parents[1] / "tasks/optimize_gaussian/research_contract_v1.json"
    contract = json.loads(contract_path.read_text())
    budget = contract["fair_budget"]

    assert budget["objective_gradient_call_cap_per_arm"] == CALL_CAP_PER_ARM
    assert budget["call_budget_receipt_schema"] == SCHEMA
    assert budget["call_budget_scope"] == "one paired D06 RunSpec task batch per arm"
    assert SCOPE == "one_paired_D06_RunSpec_per_arm"
    assert set(_receipt()["arms"]) == set(ROUTES)
    assert budget["call_event_policy"]["event_unit"] == "one objective or gradient callback evaluation"
