from __future__ import annotations

import copy

import numpy as np
import pytest

from tasks.pion_projection.bounded_block_risk_markov_gap import (
    conditional_block_risk_markov_lcb,
)


BLOCK_IDS = ["block-01", "block-02", "block-03", "block-04"]


def _receipt():
    return {
        "schema": "pion.per-block-tv-mean-shift.v1",
        "scope": "each_scored_block_marginal",
        "target_law_id": "stationary-law-v1",
        "burn_in_blocks": 8,
        "ordered_block_ids": list(BLOCK_IDS),
        "tv_upper_bounds": [0.005, 0.003, 0.001, 0.002],
        "bound_source_sha256": "a" * 64,
        "receipt_sha256": "b" * 64,
    }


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
        **_calibration(),
    )

    tv = result["finite_plan_tv_mean_shift"]
    assert tv["mode"] == "per_block_marginal_tv_opt_in_v1"
    assert tv["mean_tv_bound"] == pytest.approx(0.00275)
    assert tv["mean_shift_penalty"] == pytest.approx(0.0055)
    assert tv["receipt_validation"].startswith("field/shape/hash-format checked only")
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
