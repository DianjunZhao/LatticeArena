"""Snapshot and receipt-contract tests for the Pion robust-score reader."""
from __future__ import annotations

from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path

import numpy as np

from core.source_integrity import capture_source_snapshot
from tasks.pion_projection.robust_score_reader import (
    AXIS_ORDER,
    COVERAGE_SCHEMA,
    DRAWS_SCHEMA,
    FAMILY_SCHEMA,
    REVIEW_SCHEMA,
    read_reference_family_score_snapshot,
)


def _digest(payload: bytes) -> str:
    return sha256(payload).hexdigest()


def _package(tmp_path: Path, *, split_id="reference-open-synthetic",
             refs=None, block_ids=None, coverage=0.99, risk_zero=False,
             reviewer_id="independent-reviewer", invalid_pp=False):
    refs = list(refs or ["shape-low", "shape-high"])
    block_ids = list(block_ids or [f"block-{index:03d}" for index in range(256)])
    pp = b"synthetic PP source bytes; no physical correlator data\n"
    a4p = b"synthetic A4P source bytes; no physical correlator data\n"
    boxes = []
    for index, shape_id in enumerate(refs):
        pp_bounds = [[0.8 + 0.1 * index, 1.0 + 0.1 * index] for _ in range(4)]
        if invalid_pp and index == 0:
            pp_bounds[1] = [-0.1, 0.2]
        a4p_bounds = [[-0.2 + 0.02 * index, 0.2 + 0.02 * index] for _ in range(4)]
        boxes.append({"shape_id": shape_id, "bounds": pp_bounds + a4p_bounds})
    family = {
        "schema": FAMILY_SCHEMA,
        "family_id": "family-synthetic-v1",
        "split_id": split_id,
        "axis_order": list(AXIS_ORDER),
        "boxes": boxes,
    }
    family_bytes = (json.dumps(family, sort_keys=True, separators=(",", ":")) + "\n").encode()

    names = ["local", "candidate"]
    risks = np.ones((len(refs), len(block_ids), len(names)), dtype=np.float64)
    risks[:, :, 1] = np.asarray([0.8 + 0.1 * i for i in range(len(refs))])[:, None]
    if risk_zero:
        risks[0, 0, 1] = 0.0
    buffer = BytesIO()
    np.savez_compressed(
        buffer,
        schema=np.asarray(DRAWS_SCHEMA),
        reference_ids=np.asarray(refs, dtype="U"),
        candidate_names=np.asarray(names, dtype="U"),
        block_ids=np.asarray(block_ids, dtype="U"),
        risk_draws=risks,
    )
    draws_bytes = buffer.getvalue()
    review = {
        "schema": REVIEW_SCHEMA,
        "family_sha256": _digest(family_bytes),
        "reviewer_id": reviewer_id,
        "independent_review_complete": True,
        "reviewed_items": [
            "PP_A4P_conventions", "joint_shape_coverage", "discrepancy_bounds",
            "score_block_pairing", "failure_denominator",
        ],
    }
    review_bytes = (json.dumps(review, sort_keys=True, separators=(",", ":")) + "\n").encode()
    coverage_receipt = {
        "schema": COVERAGE_SCHEMA,
        "family_id": family["family_id"],
        "family_sha256": _digest(family_bytes),
        "pp_source_sha256": _digest(pp),
        "a4p_source_sha256": _digest(a4p),
        "review_receipt_sha256": _digest(review_bytes),
        "candidate_blind": True,
        "joint_over_all_axes_and_shapes": True,
        "independent_of_scored_blocks": True,
        "coverage_probability_lower_bound": coverage,
        "shape_ids": refs,
        "producer_id": "reference-family-producer",
        "paired_block_ids_sha256": _digest("\n".join(block_ids).encode()),
        "paired_risk_draws_sha256": _digest(draws_bytes),
        "method_id": "synthetic-contract-fixture-not-a-calibration-method",
    }
    coverage_bytes = (json.dumps(coverage_receipt, sort_keys=True, separators=(",", ":")) + "\n").encode()
    sources = {
        "reference_family": family_bytes,
        "coverage_receipt": coverage_bytes,
        "review_receipt": review_bytes,
        "pp_source": pp,
        "a4p_source": a4p,
        "paired_risk_draws": draws_bytes,
    }
    for name, payload in sources.items():
        (tmp_path / name).write_bytes(payload)
    return capture_source_snapshot(
        tmp_path,
        {name: _digest(payload) for name, payload in sources.items()},
        {name: name for name in sources},
    )


def test_snapshot_bound_family_score_is_diagnostic_and_keeps_joint_axes(tmp_path):
    result = read_reference_family_score_snapshot(_package(tmp_path), baseline="local")
    assert result["status"] == "STRUCTURALLY_BOUND_DIAGNOSTIC_ONLY"
    assert result["classification"] == "RECEIPT_CLAIMS_STRUCTURALLY_BOUND_BUT_NOT_AUTHENTICATED"
    assert result["certified"] is False and result["physical_score"] is None
    assert result["axis_order"] == list(AXIS_ORDER)
    assert result["shape_denominator"]["planned"] == 2
    assert result["paired_block_denominator"]["planned"] == 256
    assert result["score_result"]["reference_ids"] == ["shape-low", "shape-high"]
    assert "not authenticated" in result["trust_boundary"]


def test_receipt_mismatch_and_undercoverage_keep_planned_shape_denominator(tmp_path):
    snapshot = _package(tmp_path, coverage=0.98)
    result = read_reference_family_score_snapshot(snapshot, baseline="local")
    assert result["status"] == "ABSTAIN_REFERENCE_FAMILY_SNAPSHOT"
    assert result["shape_denominator"] == {
        "planned": 2, "valid": 0, "failed": 0, "abstained": 2,
        "unit": "joint PP/A4P reference shape box",
    }
    assert "below alpha_reference" in result["reasons"][0]


def test_open_split_axis_order_and_positive_pp_bounds_are_contractual(tmp_path):
    snapshot = _package(tmp_path, split_id="sealed-reference-split")
    result = read_reference_family_score_snapshot(snapshot, baseline="local")
    assert result["status"] == "ABSTAIN_REFERENCE_FAMILY_SNAPSHOT"
    assert "open reference split" in result["reasons"][0]

    tmp_path2 = tmp_path / "pp-negative"
    tmp_path2.mkdir()
    result = read_reference_family_score_snapshot(
        _package(tmp_path2, invalid_pp=True), baseline="local",
    )
    assert result["status"] == "ABSTAIN_REFERENCE_FAMILY_SNAPSHOT"
    assert "finite positive" in result["reasons"][0]


def test_reference_and_block_id_mismatches_fail_closed(tmp_path):
    snapshot = _package(tmp_path, refs=["shape-1", "shape-2"], block_ids=["b0", "b0"])
    result = read_reference_family_score_snapshot(snapshot, baseline="local")
    assert result["status"] == "ABSTAIN_REFERENCE_FAMILY_SNAPSHOT"
    assert "block_ids must be unique" in result["reasons"][0]


def test_zero_candidate_risk_is_preserved_as_score_abstention(tmp_path):
    result = read_reference_family_score_snapshot(
        _package(tmp_path, risk_zero=True), baseline="local",
    )
    assert result["status"] == "STRUCTURALLY_BOUND_DIAGNOSTIC_ONLY"
    assert result["score_result"]["status"] == "ABSTAIN_ZERO_OR_UNRESOLVED_RISK_DENOMINATOR"
    assert result["physical_score"] is None


def test_same_producer_and_reviewer_claim_does_not_pass_structural_contract(tmp_path):
    snapshot = _package(tmp_path, reviewer_id="reference-family-producer")
    result = read_reference_family_score_snapshot(snapshot, baseline="local")
    assert result["status"] == "ABSTAIN_REFERENCE_FAMILY_SNAPSHOT"
    assert "distinct reviewer" in result["reasons"][0]
