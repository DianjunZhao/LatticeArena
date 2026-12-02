from __future__ import annotations

import copy
import hashlib
import json

import numpy as np
import pytest

from tasks.pion_projection.bounded_block_risk_markov_gap import (
    conditional_block_risk_markov_lcb,
)


BLOCK_IDS = ["block-01", "block-02", "block-03", "block-04"]


def _receipt():
    receipt = {
        "schema": "pion.per-block-tv-mean-shift.v2",
        "scope": "each_scored_block_marginal",
        "target_law_id": "stationary-law-v1",
        "burn_in_blocks": 8,
        "ordered_block_ids": list(BLOCK_IDS),
        "tv_upper_bounds": [0.005, 0.003, 0.001, 0.002],
        "bound_source_sha256": "a" * 64,
    }
    canonical = json.dumps(
        receipt, sort_keys=True, separators=(",", ":"), ensure_ascii=False,
    ).encode("utf-8")
    receipt["receipt_sha256"] = hashlib.sha256(canonical).hexdigest()
    return receipt


def _score_range_receipt():
    receipt = _receipt()
    receipt.pop("receipt_sha256")
    receipt.update({
        "schema": "pion.per-block-tv-mean-shift.v3",
        "score_scope": "whole_predeclared_coded_score_including_failure_value",
        "score_contract_id": "pion-bounded-score-map-v1",
        "score_contract_sha256": "b" * 64,
        "score_oscillation_upper_bound": 1.0,
    })
    canonical = json.dumps(
        receipt, sort_keys=True, separators=(",", ":"), ensure_ascii=False,
    ).encode("utf-8")
    receipt["receipt_sha256"] = hashlib.sha256(canonical).hexdigest()
    return receipt


def _calibration():
    return {
        "score_scale_R": 2.0,
        "gamma_ps_lower": 1.0,
        "family": 2,
        "alpha_score": 0.04,
        "alpha_anchor": 0.01,
        "alpha_total": 0.05,
        "relative_anchor_bound_B_over_R": 0.03,
        "burn_in_blocks": 8,
        # This remains the event-probability transfer bound.
        "initial_law_tv_bound": 0.005,
    }


def test_per_block_tv_receipt_only_tightens_finite_plan_mean_ledger():
    result = conditional_block_risk_markov_lcb(
        [0.4, -0.1, 0.8, np.nan],
        valid_blocks=np.asarray([True, True, True, False]),
        per_block_tv_receipt=_receipt(),
        planned_block_ids=BLOCK_IDS,
        expected_tv_bounds_source_sha256="a" * 64,
        **_calibration(),
    )

    tv = result["finite_plan_tv_mean_shift"]
    assert tv["mode"] == "per_block_marginal_tv_opt_in_v2"
    assert tv["mean_tv_bound"] == pytest.approx(0.00275)
    assert tv["mean_shift_penalty"] == pytest.approx(0.0055)
    assert tv["receipt_validation"].startswith("field/shape/canonical-content digest checked")
    assert result["initial_law"]["familywise_probability_cost"] == pytest.approx(0.01)
    assert result["initial_law"]["stationary_score_alpha_after_tv"] == pytest.approx(0.03)
    assert result["initial_law_mean_penalty"] == pytest.approx(0.0055)
    assert result["denominators"] == {
        "planned_blocks": 4,
        "valid_blocks": 3,
        "failed_blocks": 1,
        "abstained_blocks": 0,
    }
    assert result["physical_score"] is None
    assert result["certified"] is False


def test_predeclared_per_block_score_oscillation_tightens_only_mean_shift():
    result = conditional_block_risk_markov_lcb(
        [0.4, -0.1, 0.8, np.nan],
        valid_blocks=np.asarray([True, True, True, False]),
        per_block_tv_receipt=_score_range_receipt(),
        planned_block_ids=BLOCK_IDS,
        expected_tv_bounds_source_sha256="a" * 64,
        **_calibration(),
    )
    tv = result["finite_plan_tv_mean_shift"]
    assert tv["mode"] == "per_block_marginal_tv_score_oscillation_opt_in_v3"
    assert tv["mean_shift_penalty"] == pytest.approx(0.00275)
    assert tv["score_oscillation_scope"] == (
        "whole_predeclared_coded_score_including_failure_value"
    )
    assert tv["score_contract_sha256"] == "b" * 64
    # The path-event TV bound remains unchanged.
    assert result["initial_law"]["familywise_probability_cost"] == pytest.approx(0.01)
    assert result["initial_law"]["stationary_score_alpha_after_tv"] == pytest.approx(0.03)
    assert result["denominators"]["planned_blocks"] == 4
    assert result["denominators"]["failed_blocks"] == 1
    assert result["physical_score"] is None and result["certified"] is False



def test_tampered_payload_with_well_formed_old_digest_fails_closed():
    receipt = _receipt()
    receipt["tv_upper_bounds"][0] = 0.004
    with pytest.raises(ValueError, match="does not match the canonical receipt payload"):
        conditional_block_risk_markov_lcb(
            [0.4, -0.1, 0.8, np.nan],
            valid_blocks=np.asarray([True, True, True, False]),
            per_block_tv_receipt=receipt,
            planned_block_ids=BLOCK_IDS,
            expected_tv_bounds_source_sha256="a" * 64,
            **_calibration(),
        )


def test_scalar_tv_fallback_still_controls_mean_and_event_cost():
    result = conditional_block_risk_markov_lcb(
        [0.4, -0.1, 0.8, np.nan],
        valid_blocks=np.asarray([True, True, True, False]),
        **_calibration(),
    )
    assert result["finite_plan_tv_mean_shift"]["mode"] == "scalar_uniform_tv_fallback"
    assert result["initial_law_mean_penalty"] == pytest.approx(0.01)
    assert result["initial_law"]["familywise_probability_cost"] == pytest.approx(0.01)


@pytest.mark.parametrize("mutation, message", [
    (lambda r: r.update(ordered_block_ids=list(reversed(BLOCK_IDS)),
                       tv_upper_bounds=list(reversed(r["tv_upper_bounds"]))), "match TV receipt order"),
    (lambda r: r.update(burn_in_blocks=7), "burn-in must match"),
    (lambda r: r.update(tv_upper_bounds=[0.0, 0.0, 0.0]), "full planned block set"),
    (lambda r: r.update(tv_upper_bounds=[0.0, 0.0, float("nan"), 0.0]), "finite values"),
    (lambda r: r.update(bound_source_sha256="not-a-hash"), "SHA-256 hex"),
    (lambda r: r.update(scope="whole_path"), "each scored-block marginal"),
])
def test_invalid_or_misaligned_per_block_tv_receipts_fail_closed(mutation, message):
    receipt = copy.deepcopy(_receipt())
    mutation(receipt)
    with pytest.raises(ValueError, match=message):
        conditional_block_risk_markov_lcb(
            [0.4, -0.1, 0.8, np.nan],
            valid_blocks=np.asarray([True, True, True, False]),
            per_block_tv_receipt=receipt,
            planned_block_ids=BLOCK_IDS,
            expected_tv_bounds_source_sha256="a" * 64,
            **_calibration(),
        )



def test_per_block_tv_receipt_must_match_reader_verified_bound_source():
    with pytest.raises(ValueError, match="does not match the reader-verified source"):
        conditional_block_risk_markov_lcb(
            [0.4, -0.1, 0.8, np.nan],
            valid_blocks=np.asarray([True, True, True, False]),
            per_block_tv_receipt=_receipt(),
            planned_block_ids=BLOCK_IDS,
            expected_tv_bounds_source_sha256="c" * 64,
            **_calibration(),
        )
    with pytest.raises(ValueError, match="expected_bound_source_sha256"):
        conditional_block_risk_markov_lcb(
            [0.4, -0.1, 0.8, np.nan],
            valid_blocks=np.asarray([True, True, True, False]),
            per_block_tv_receipt=_receipt(),
            planned_block_ids=BLOCK_IDS,
            **_calibration(),
        )


def test_per_block_receipt_requires_external_ordered_block_ids():
    with pytest.raises(ValueError, match="planned_block_ids"):
        conditional_block_risk_markov_lcb(
            [0.4, -0.1, 0.8, np.nan],
            valid_blocks=np.asarray([True, True, True, False]),
            per_block_tv_receipt=_receipt(),
            **_calibration(),
        )


@pytest.mark.parametrize("field, value, message", [
    ("score_oscillation_upper_bound", 2.01, "finite and in \\[0, 2\\]"),
    ("score_oscillation_upper_bound", True, "finite and in \\[0, 2\\]"),
    ("score_scope", "observed_score_range", "complete coded score"),
    ("score_contract_sha256", "x" * 64, "lowercase SHA-256"),
])
def test_v3_score_range_receipt_rejects_unbound_or_invalid_widths(field, value, message):
    receipt = _score_range_receipt()
    receipt[field] = value
    receipt.pop("receipt_sha256")
    canonical = json.dumps(
        receipt, sort_keys=True, separators=(",", ":"), ensure_ascii=False,
    ).encode("utf-8")
    receipt["receipt_sha256"] = hashlib.sha256(canonical).hexdigest()
    with pytest.raises(ValueError, match=message):
        conditional_block_risk_markov_lcb(
            [0.4, -0.1, 0.8, np.nan],
            valid_blocks=np.asarray([True, True, True, False]),
            per_block_tv_receipt=receipt,
            planned_block_ids=BLOCK_IDS,
            expected_tv_bounds_source_sha256="a" * 64,
            **_calibration(),
        )
