from __future__ import annotations

import hashlib
import json

import numpy as np

from core.source_integrity import capture_source_snapshot
from tasks.pion_projection.per_block_tv_source_reader import (
    conditional_block_risk_markov_lcb_from_tv_snapshot,
    read_per_block_tv_bounds,
)


BLOCK_IDS = ["b01", "b02", "b03", "b04"]


def _payload(*, block_ids=BLOCK_IDS, law="stationary-v1", burn_in=8, bounds=None,
             score_oscillation=None):
    payload = {
        "schema": ("pion.per-block-tv-bounds-source.v2" if score_oscillation is not None
                   else "pion.per-block-tv-bounds-source.v1"),
        "scope": "each_scored_block_marginal",
        "target_law_id": law,
        "burn_in_blocks": burn_in,
        "ordered_block_ids": list(block_ids),
        "tv_upper_bounds": list(bounds if bounds is not None else [0.005, 0.003, 0.001, 0.002]),
    }
    if score_oscillation is not None:
        payload.update({
            "score_scope": "whole_predeclared_coded_score_including_failure_value",
            "score_contract_id": "pion-bounded-score-map-v1",
            "score_contract_sha256": "b" * 64,
            "score_oscillation_upper_bound": score_oscillation,
        })
    return payload


def _snapshot(tmp_path, payload, *, expected_digest=None):
    tmp_path.mkdir(parents=True, exist_ok=True)
    raw = json.dumps(payload, separators=(",", ":")).encode("utf-8")
    (tmp_path / "tv.json").write_bytes(raw)
    digest = expected_digest or hashlib.sha256(raw).hexdigest()
    return capture_source_snapshot(
        tmp_path, {"tv_bounds": digest}, {"tv_bounds": "tv.json"},
    )


def _kwargs():
    return {
        "score_scale_R": 2.0,
        "gamma_ps_lower": 1.0,
        "family": 2,
        "alpha_score": 0.04,
        "alpha_anchor": 0.01,
        "alpha_total": 0.05,
        "relative_anchor_bound_B_over_R": 0.03,
        # This remains the separate joint/path event bound.
        "initial_law_tv_bound": 0.005,
    }


def test_snapshot_reader_binds_bytes_order_law_and_lcb_source_digest(tmp_path):
    snapshot = _snapshot(tmp_path, _payload())
    result = conditional_block_risk_markov_lcb_from_tv_snapshot(
        [0.4, -0.1, 0.8, np.nan],
        valid_blocks=np.asarray([True, True, True, False]),
        planned_block_ids=BLOCK_IDS,
        tv_bounds_snapshot=snapshot,
        tv_bounds_source_name="tv_bounds",
        target_law_id="stationary-v1",
        burn_in_blocks=8,
        **_kwargs(),
    )
    assert result["tv_source_reader"]["status"] == "VALID_SOURCE_BINDING"
    assert result["tv_source_reader"]["source_denominator"] == {
        "planned": 1, "valid": 1, "failed": 0, "abstained": 0,
    }
    assert result["finite_plan_tv_mean_shift"]["mean_shift_penalty"] == np.nextafter(0.0055, np.inf)
    assert result["initial_law"]["familywise_probability_cost"] == 0.01
    assert result["initial_law"]["stationary_score_alpha_after_tv"] == 0.03
    assert result["tv_source_reader"]["authority_authenticated"] is False
    assert result["tv_source_reader"]["tv_bound_derivation_authenticated"] is False
    assert result["physical_score"] is None and result["certified"] is False

    outward = read_per_block_tv_bounds(
        _snapshot(tmp_path / "outward", _payload(bounds=[0.3] * len(BLOCK_IDS))),
        source_name="tv_bounds", expected_target_law_id="stationary-v1",
        expected_burn_in_blocks=8, expected_ordered_block_ids=BLOCK_IDS,
    )
    assert outward["tv_upper_bounds"][0] == np.nextafter(0.3, np.inf)


def test_score_range_schema_binds_contract_and_only_tightens_mean_shift(tmp_path):
    payload = _payload(score_oscillation=1.0)
    snapshot = _snapshot(tmp_path, payload)
    result = conditional_block_risk_markov_lcb_from_tv_snapshot(
        [0.4, -0.1, 0.8, np.nan],
        valid_blocks=np.asarray([True, True, True, False]),
        planned_block_ids=BLOCK_IDS,
        tv_bounds_snapshot=snapshot,
        tv_bounds_source_name="tv_bounds",
        target_law_id="stationary-v1",
        burn_in_blocks=8,
        **_kwargs(),
    )
    reader = result["tv_source_reader"]
    assert reader["status"] == "VALID_SOURCE_BINDING"
    assert reader["tv_receipt"]["schema"] == "pion.per-block-tv-mean-shift.v3"
    assert reader["tv_receipt"]["score_contract_sha256"] == "b" * 64
    assert reader["tv_receipt"]["score_oscillation_upper_bound"] == 1.0
    assert result["finite_plan_tv_mean_shift"]["mean_shift_penalty"] == np.nextafter(0.00275, np.inf)
    assert result["initial_law"]["familywise_probability_cost"] == 0.01
    assert result["physical_score"] is None and result["certified"] is False


def test_source_reader_rejects_order_target_law_burn_in_and_partial_snapshot(tmp_path):
    snapshot = _snapshot(tmp_path, _payload())
    wrong_ids = read_per_block_tv_bounds(
        snapshot, source_name="tv_bounds", expected_target_law_id="stationary-v1",
        expected_burn_in_blocks=8, expected_ordered_block_ids=list(reversed(BLOCK_IDS)),
    )
    assert wrong_ids["status"] == "ABSTAIN_TV_SOURCE_BLOCK_ORDER"

    wrong_law = read_per_block_tv_bounds(
        snapshot, source_name="tv_bounds", expected_target_law_id="other-law",
        expected_burn_in_blocks=8, expected_ordered_block_ids=BLOCK_IDS,
    )
    assert wrong_law["status"] == "ABSTAIN_TV_SOURCE_TARGET_LAW"

    wrong_burn = read_per_block_tv_bounds(
        snapshot, source_name="tv_bounds", expected_target_law_id="stationary-v1",
        expected_burn_in_blocks=9, expected_ordered_block_ids=BLOCK_IDS,
    )
    assert wrong_burn["status"] == "ABSTAIN_TV_SOURCE_BURN_IN"

    missing = read_per_block_tv_bounds(
        snapshot, source_name="not_captured", expected_target_law_id="stationary-v1",
        expected_burn_in_blocks=8, expected_ordered_block_ids=BLOCK_IDS,
    )
    assert missing["status"] == "ABSTAIN_TV_SOURCE_SNAPSHOT_INCOMPLETE"


def test_bad_source_hash_and_duplicate_json_keys_abstain(tmp_path):
    bad_hash = _snapshot(tmp_path / "bad-hash", _payload(), expected_digest="0" * 64)
    result = read_per_block_tv_bounds(
        bad_hash, source_name="tv_bounds", expected_target_law_id="stationary-v1",
        expected_burn_in_blocks=8, expected_ordered_block_ids=BLOCK_IDS,
    )
    assert result["status"] == "ABSTAIN_TV_SOURCE_SNAPSHOT_INCOMPLETE"

    raw = b'{"schema":"pion.per-block-tv-bounds-source.v1","schema":"bad"}'
    folder = tmp_path / "duplicate"
    folder.mkdir()
    (folder / "tv.json").write_bytes(raw)
    snapshot = capture_source_snapshot(
        folder, {"tv_bounds": hashlib.sha256(raw).hexdigest()}, {"tv_bounds": "tv.json"},
    )
    result = read_per_block_tv_bounds(
        snapshot, source_name="tv_bounds", expected_target_law_id="stationary-v1",
        expected_burn_in_blocks=8, expected_ordered_block_ids=BLOCK_IDS,
    )
    assert result["status"] == "ABSTAIN_TV_SOURCE_JSON"


def test_tv_source_box_rejects_nonfinite_and_boolean_bounds(tmp_path):
    # A finite JSON numeric token can overflow binary64 during parsing.
    raw = json.dumps(_payload(), separators=(",", ":")).encode("utf-8")
    raw = raw.replace(b"[0.005,0.003,0.001,0.002]", b"[0.0,0.0,1e309,0.0]")
    folder = tmp_path / "overflow"
    folder.mkdir()
    (folder / "tv.json").write_bytes(raw)
    snapshot = capture_source_snapshot(
        folder, {"tv_bounds": hashlib.sha256(raw).hexdigest()}, {"tv_bounds": "tv.json"},
    )
    result = read_per_block_tv_bounds(
        snapshot, source_name="tv_bounds", expected_target_law_id="stationary-v1",
        expected_burn_in_blocks=8, expected_ordered_block_ids=BLOCK_IDS,
    )
    assert result["status"] == "ABSTAIN_TV_SOURCE_BOUNDS"

    # JSON booleans are not numerical upper bounds even though bool subclasses int.
    for bounds in ([0.0, 0.0, True, 0.0],):
        folder = tmp_path / str(len(list(tmp_path.iterdir())))
        folder.mkdir()
        snapshot = _snapshot(folder, _payload(bounds=bounds))
        result = read_per_block_tv_bounds(
            snapshot, source_name="tv_bounds", expected_target_law_id="stationary-v1",
            expected_burn_in_blocks=8, expected_ordered_block_ids=BLOCK_IDS,
        )
        assert result["status"] == "ABSTAIN_TV_SOURCE_BOUNDS"


def test_source_reader_rejects_observed_or_malformed_score_width_contracts(tmp_path):
    payload = _payload(score_oscillation=1.0)
    payload["score_scope"] = "observed_score_range"
    snapshot = _snapshot(tmp_path / "bad-scope", payload)
    result = read_per_block_tv_bounds(
        snapshot, source_name="tv_bounds", expected_target_law_id="stationary-v1",
        expected_burn_in_blocks=8, expected_ordered_block_ids=BLOCK_IDS,
    )
    assert result["status"] == "ABSTAIN_TV_SOURCE_SCORE_BOUNDS"

    payload = _payload(score_oscillation=2.01)
    snapshot = _snapshot(tmp_path / "bad-width", payload)
    result = read_per_block_tv_bounds(
        snapshot, source_name="tv_bounds", expected_target_law_id="stationary-v1",
        expected_burn_in_blocks=8, expected_ordered_block_ids=BLOCK_IDS,
    )
    assert result["status"] == "ABSTAIN_TV_SOURCE_SCORE_BOUNDS"

