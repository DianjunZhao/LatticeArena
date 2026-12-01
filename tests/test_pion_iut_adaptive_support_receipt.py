import copy
import hashlib
import json

import numpy as np
import pytest

from core.source_integrity import capture_source_snapshot
from tasks.pion_projection.iut_adaptive_support_receipt import (
    build_iut_adaptive_support_receipt,
    canonical_sha256,
    iut_joint_markov_score_decision_adaptive_support_from_snapshot,
    validate_iut_adaptive_support_receipt,
)


def _snapshot(tmp_path, content=b"synthetic score-source fixture"):
    tmp_path.mkdir(parents=True, exist_ok=True)
    (tmp_path / "score_source.bin").write_bytes(content)
    digest = hashlib.sha256(content).hexdigest()
    return capture_source_snapshot(
        tmp_path,
        {"score_source": digest},
        {"score_source": "score_source.bin"},
    )


def _inputs(snapshot):
    n_blocks = 64
    reference = np.full((n_blocks, 3), 3.0)
    candidate = np.full((n_blocks, 3), 1.55)
    valid = np.ones(n_blocks, dtype=bool)
    valid[17] = False
    schedule = {
        "schema": "pion-target-adaptive-score-map-v1",
        "prediction_domain": [0.1, 3.0],
        "score_scale_R": 2.9,
        "target_support": "M(t)=max(t^2,(1-t)^2)",
        "affine_map": "z=(s+(1-M)/2)/lambda",
        "failure_score": -1.0,
    }
    decision = {
        "target_interval": (1.35, 1.75),
        "prediction_domain": (0.1, 3.0),
        "target_domain_policy": "coverage_interval_subset_of_domain",
        "score_scale_R": 2.9,
        "gamma_ps_lower": 0.75,
        "alpha_score": 0.04,
        "alpha_anchor": 0.01,
        "alpha_total": 0.05,
        "deviation_tail": "two_sided",
        "initial_law_mode": "post_burn_in_tv",
        "burn_in_blocks": 2,
        "initial_law_tv_bound": 0.005,
        "anchor_score_shift_bound": 0.002,
        "gamma_ps_lower_receipt_sha256": "a" * 64,
        "dependence_evidence_receipt_sha256": "b" * 64,
        "block_chain_receipt_sha256": "c" * 64,
        "initial_law_receipt_sha256": "d" * 64,
        "anchor_shift_receipt_sha256": "e" * 64,
        "score_schedule_receipt_sha256": canonical_sha256(schedule),
        "target_set_coverage_receipt_sha256": "1" * 64,
        "prediction_domain_receipt_sha256": "2" * 64,
        "threshold": 0.05,
    }
    runtime = {
        "source_snapshot": snapshot,
        "config_ids": [f"cfg-{index:03d}" for index in range(4)],
        "block_ids": [f"block-{index:04d}" for index in range(n_blocks)],
        "reference_values": reference,
        "candidate_values": candidate,
        "valid_blocks": valid,
        "score_schedule": schedule,
        "decision_contract": decision,
    }
    receipt = build_iut_adaptive_support_receipt(**runtime)
    return runtime, receipt


def _run(runtime, receipt):
    return iut_joint_markov_score_decision_adaptive_support_from_snapshot(
        runtime["reference_values"],
        runtime["candidate_values"],
        source_snapshot=runtime["source_snapshot"],
        config_ids=runtime["config_ids"],
        block_ids=runtime["block_ids"],
        valid_blocks=runtime["valid_blocks"],
        score_schedule=runtime["score_schedule"],
        binding_receipt=receipt,
        **runtime["decision_contract"],
    )


def test_valid_receipt_binds_source_ids_arrays_schedule_and_failed_denominator(tmp_path):
    runtime, receipt = _inputs(_snapshot(tmp_path))
    receipt = json.loads(json.dumps(receipt))
    result = _run(runtime, receipt)
    assert result["receipt_binding"]["status"] == "VALID_BINDING"
    assert result["receipt_binding"]["denominators"] == {
        "planned": 64, "valid": 63, "failed": 1, "abstained": 0,
    }
    assert result["physical_score"] is None
    assert result["certified"] is False


@pytest.mark.parametrize("field", [
    "ordered_config_ids_sha256",
    "ordered_block_ids_sha256",
    "reference_array",
    "candidate_array",
    "valid_mask",
    "denominators",
    "score_schedule_sha256",
    "decision_contract",
    "source_snapshot",
])
def test_mutated_receipt_payload_abstains_even_if_new_digest_is_self_consistent(tmp_path, field):
    runtime, receipt = _inputs(_snapshot(tmp_path))
    altered = copy.deepcopy(receipt)
    if field in {"reference_array", "candidate_array", "valid_mask", "denominators",
                 "source_snapshot", "decision_contract"}:
        altered["payload"][field] = {"tampered": True}
    else:
        altered["payload"][field] = "0" * 64
    altered["receipt_sha256"] = canonical_sha256(altered["payload"])
    result = _run(runtime, altered)
    assert result["status"] == "ABSTAIN_ADAPTIVE_RECEIPT_BINDING"
    assert f"payload_field_mismatch:{field}" in result["reasons"]


def test_runtime_changed_block_order_source_bytes_schedule_or_scores_abstain(tmp_path):
    runtime, receipt = _inputs(_snapshot(tmp_path))
    changed = dict(runtime)
    changed["block_ids"] = list(reversed(runtime["block_ids"]))
    assert _run(changed, receipt)["status"] == "ABSTAIN_ADAPTIVE_RECEIPT_BINDING"

    changed = dict(runtime)
    changed["candidate_values"] = runtime["candidate_values"].copy()
    changed["candidate_values"][0, 0] += 0.01
    assert _run(changed, receipt)["status"] == "ABSTAIN_ADAPTIVE_RECEIPT_BINDING"

    changed = dict(runtime)
    changed["score_schedule"] = dict(runtime["score_schedule"], failure_score=-0.5)
    changed["decision_contract"] = dict(runtime["decision_contract"])
    changed["decision_contract"]["score_schedule_receipt_sha256"] = canonical_sha256(
        changed["score_schedule"]
    )
    assert _run(changed, receipt)["status"] == "ABSTAIN_ADAPTIVE_RECEIPT_BINDING"

    changed = dict(runtime)
    changed["source_snapshot"] = _snapshot(tmp_path / "changed", b"different source bytes")
    assert _run(changed, receipt)["status"] == "ABSTAIN_ADAPTIVE_RECEIPT_BINDING"


def test_bad_schedule_hash_and_unrepresentable_abstention_fail_closed(tmp_path):
    runtime, receipt = _inputs(_snapshot(tmp_path))
    changed = dict(runtime)
    changed["decision_contract"] = dict(runtime["decision_contract"])
    changed["decision_contract"]["score_schedule_receipt_sha256"] = "f" * 64
    checked = validate_iut_adaptive_support_receipt(
        receipt, **changed,
    )
    assert checked["status"] == "ABSTAIN_ADAPTIVE_RECEIPT_BINDING"

    altered = copy.deepcopy(receipt)
    altered["payload"]["denominators"]["abstained"] = 1
    altered["receipt_sha256"] = canonical_sha256(altered["payload"])
    result = _run(runtime, altered)
    assert result["status"] == "ABSTAIN_ADAPTIVE_RECEIPT_BINDING"

    altered = copy.deepcopy(receipt)
    altered["receipt_sha256"] = "0" * 64
    assert _run(runtime, altered)["status"] == "ABSTAIN_ADAPTIVE_RECEIPT_BINDING"


def test_tail_choice_is_part_of_the_decision_contract_receipt(tmp_path):
    runtime, receipt = _inputs(_snapshot(tmp_path))
    changed = dict(runtime)
    changed["decision_contract"] = dict(runtime["decision_contract"])
    changed["decision_contract"]["deviation_tail"] = "upper"
    result = _run(changed, receipt)
    assert result["status"] == "ABSTAIN_ADAPTIVE_RECEIPT_BINDING"
    assert "payload_field_mismatch:decision_contract" in result["reasons"]


@pytest.mark.parametrize("tail", [None, "lower"])
def test_decision_contract_requires_an_explicit_supported_tail(tmp_path, tail):
    runtime, _receipt = _inputs(_snapshot(tmp_path))
    changed = dict(runtime)
    changed["decision_contract"] = dict(runtime["decision_contract"])
    if tail is None:
        changed["decision_contract"].pop("deviation_tail")
    else:
        changed["decision_contract"]["deviation_tail"] = tail
    with pytest.raises(ValueError, match="decision_contract.deviation_tail"):
        build_iut_adaptive_support_receipt(**changed)


def test_upper_tail_roundtrips_only_with_matching_immutable_receipt(tmp_path):
    runtime, two_sided_receipt = _inputs(_snapshot(tmp_path))
    two_sided = _run(runtime, two_sided_receipt)

    upper_runtime = dict(runtime)
    upper_runtime["decision_contract"] = dict(runtime["decision_contract"])
    upper_runtime["decision_contract"]["deviation_tail"] = "upper"
    upper_receipt = build_iut_adaptive_support_receipt(**upper_runtime)
    upper = _run(upper_runtime, upper_receipt)

    assert upper["receipt_binding"]["status"] == "VALID_BINDING"
    assert upper["deviation_tail"] == "upper"
    assert upper["certified"] is False and upper["physical_score"] is None
    for old_comparison, new_comparison in zip(
            two_sided["comparisons"], upper["comparisons"]):
        for old_endpoint, new_endpoint in zip(
                old_comparison["endpoint_bounds"],
                new_comparison["endpoint_bounds"]):
            assert new_endpoint["log_tail"] == pytest.approx(
                old_endpoint["log_tail"] - np.log(2.0)
            )
