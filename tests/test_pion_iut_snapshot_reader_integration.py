"""Synthetic reader-to-receipt integration; no production source format implied."""
from __future__ import annotations

import hashlib
import json

import numpy as np

from core.source_integrity import capture_source_snapshot
from tasks.pion_projection.iut_adaptive_support_receipt import (
    build_iut_adaptive_support_receipt,
    canonical_sha256,
    iut_joint_markov_score_decision_adaptive_support_from_snapshot,
)


_PARSER_SOURCE = b'''import json\n\ndef parse_score_payload(raw):\n    value = json.loads(raw.decode("utf-8"))\n    if value.get("schema") != "pion-synthetic-reader-fixture-v1":\n        raise ValueError("unexpected fixture schema")\n    return value\n'''


def _decision_contract(schedule):
    return {
        "target_interval": [1.35, 1.75],
        "prediction_domain": [0.1, 3.0],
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


def _capture_fixture(tmp_path):
    n_blocks = 64
    schedule = {
        "schema": "pion-target-adaptive-score-map-v1",
        "prediction_domain": [0.1, 3.0],
        "score_scale_R": 2.9,
        "target_support": "M(t)=max(t^2,(1-t)^2)",
        "affine_map": "z=(s+(1-M)/2)/lambda",
        "failure_score": -1.0,
    }
    payload = {
        "schema": "pion-synthetic-reader-fixture-v1",
        "config_ids": [f"cfg-{index:03d}" for index in range(4)],
        "block_ids": [f"block-{index:04d}" for index in range(n_blocks)],
        "reference_values": np.full((n_blocks, 3), 3.0).tolist(),
        "candidate_values": np.full((n_blocks, 3), 1.55).tolist(),
        "valid_blocks": [index != 17 for index in range(n_blocks)],
        "score_schedule": schedule,
        "decision_contract": _decision_contract(schedule),
    }
    input_bytes = json.dumps(
        payload, sort_keys=True, separators=(",", ":"), allow_nan=False,
    ).encode("utf-8")
    (tmp_path / "score_input.json").write_bytes(input_bytes)
    (tmp_path / "reader_source.py").write_bytes(_PARSER_SOURCE)
    expected = {
        "score_input": hashlib.sha256(input_bytes).hexdigest(),
        "reader_source": hashlib.sha256(_PARSER_SOURCE).hexdigest(),
    }
    snapshot = capture_source_snapshot(
        tmp_path,
        expected,
        {"score_input": "score_input.json", "reader_source": "reader_source.py"},
    )
    return snapshot, input_bytes, payload


def _runtime_from_captured_bytes(snapshot):
    # Execute the fixed parser bytes that are themselves in the immutable snapshot.
    namespace = {}
    exec(compile(snapshot.read_bytes("reader_source"), "captured_reader.py", "exec"), namespace)
    parsed = namespace["parse_score_payload"](snapshot.read_bytes("score_input"))
    runtime = {
        "source_snapshot": snapshot,
        "config_ids": parsed["config_ids"],
        "block_ids": parsed["block_ids"],
        "reference_values": np.asarray(parsed["reference_values"], dtype=np.float64),
        "candidate_values": np.asarray(parsed["candidate_values"], dtype=np.float64),
        "valid_blocks": np.asarray(parsed["valid_blocks"], dtype=bool),
        "score_schedule": parsed["score_schedule"],
        "decision_contract": parsed["decision_contract"],
    }
    return runtime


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


def test_snapshot_reader_parses_captured_bytes_then_calls_receipted_iut(tmp_path):
    snapshot, input_bytes, _ = _capture_fixture(tmp_path)
    # Disk edits after capture cannot change what the reader and wrapper consume.
    (tmp_path / "score_input.json").write_bytes(b'{"tampered":true}')
    (tmp_path / "reader_source.py").write_bytes(b"raise RuntimeError('disk parser changed')\n")

    runtime = _runtime_from_captured_bytes(snapshot)
    assert runtime["candidate_values"].shape == (64, 3)
    assert runtime["candidate_values"][0, 0] == 1.55
    assert snapshot.read_bytes("score_input") == input_bytes
    receipt = build_iut_adaptive_support_receipt(**runtime)
    result = _run(runtime, receipt)

    assert result["receipt_binding"]["status"] == "VALID_BINDING"
    assert result["receipt_binding"]["source_file_count"] == 2
    assert result["receipt_binding"]["denominators"] == {
        "planned": 64, "valid": 63, "failed": 1, "abstained": 0,
    }
    assert result["receipt_binding"]["reader_derivation_authenticated"] is False
    assert result["physical_score"] is None
    assert result["certified"] is False

    changed_order = dict(runtime)
    changed_order["block_ids"] = list(reversed(runtime["block_ids"]))
    rejected = _run(changed_order, receipt)
    assert rejected["status"] == "ABSTAIN_ADAPTIVE_RECEIPT_BINDING"
    assert rejected["comparisons"] == []
