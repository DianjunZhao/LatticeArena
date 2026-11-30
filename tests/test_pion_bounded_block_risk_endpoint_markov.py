from __future__ import annotations

import hashlib

import numpy as np
import pytest

from tasks.pion_projection.bounded_block_risk_endpoint_markov import (
    endpoint_uniform_markov_score_lcb,
)


def _hash(name: str) -> str:
    return hashlib.sha256(name.encode("utf-8")).hexdigest()


def _call(reference, candidate, valid, target_interval, **overrides):
    kwargs = dict(
        valid_blocks=valid,
        target_interval=target_interval,
        prediction_domain=[0.1, 3.0],
        target_domain_policy="external_mstar_domain_receipt",
        score_scale_R=2.9,
        gamma_ps_lower=0.5,
        alpha_score=0.04,
        alpha_anchor=0.01,
        alpha_total=0.05,
        initial_law_mode="post_burn_in_tv",
        burn_in_blocks=8,
        initial_law_tv_bound=0.0001,
        anchor_score_shift_bound=0.0,
        gamma_ps_lower_receipt_sha256=_hash("gap"),
        dependence_evidence_receipt_sha256=_hash("dependence"),
        block_chain_receipt_sha256=_hash("blocks"),
        initial_law_receipt_sha256=_hash("initial-law"),
        anchor_shift_receipt_sha256=_hash("anchor-shift"),
        score_schedule_receipt_sha256=_hash("schedule"),
        target_set_coverage_receipt_sha256=_hash("target-set"),
        prediction_domain_receipt_sha256=_hash("domain"),
    )
    kwargs.update(overrides)
    return endpoint_uniform_markov_score_lcb(reference, candidate, **kwargs)


def test_endpoint_family_interpolates_over_data_dependent_target_set():
    rng = np.random.default_rng(20261130)
    reference = rng.uniform(0.2, 2.8, size=(64, 3))
    candidate = rng.uniform(0.2, 2.8, size=(64, 3))
    valid = np.ones(64, dtype=bool)
    valid[-1] = False
    reference[-1, :] = np.nan
    candidate[-1, :] = np.nan

    # The set endpoints depend on score-chain predictions; validity is still
    # governed by the marginal target-set coverage receipt supplied by caller.
    center = float(np.mean(candidate[valid, 0]))
    target_interval = [max(0.1, center - 0.12), min(3.0, center + 0.12)]
    result = _call(reference, candidate, valid, target_interval)

    assert result["status"] == "CONDITIONAL_ENDPOINT_UNIFORM_BOUND_ONLY"
    assert result["target_set_score_independence_required"] is False
    assert result["simultaneous_endpoint_family_size"] == 6
    assert result["alpha_allocation"]["familywise_tv_cost"] == pytest.approx(0.0006)
    assert result["alpha_allocation"]["stationary_familywise_alpha"] == pytest.approx(0.0394)
    assert result["alpha_allocation"]["radius_log_tail"] == pytest.approx(
        np.log(2.0 * 6 / 0.0394),
    )
    assert result["block_denominators"] == {
        "planned_blocks": 64, "valid_blocks": 63,
        "failed_blocks": 1, "abstained_blocks": 0,
    }
    assert result["result_denominators"] == {
        "planned": 3, "valid": 3, "failed": 0, "abstained": 0,
    }
    assert result["confidence_coverage"] is None
    assert result["certified"] is False
    assert result["physical_score"] is None
    assert len(result["text_flow"]) == 7

    targets = np.linspace(*target_interval, 301)
    for j, row in enumerate(result["comparisons"]):
        endpoint = row["endpoint_bounds"]
        assert [item["target"] for item in endpoint] == [0.1, 3.0]
        assert all(item["family_size"] == 6 for item in endpoint)
        endpoint_means = [item["sample_mean"] for item in endpoint]
        endpoint_lcbs = [
            item["normalized_lower_bound"] for item in endpoint
        ]
        direct_means = []
        interpolated_means = []
        interpolated_lcbs = []
        for target in targets:
            raw = ((target - reference[valid, j]) ** 2
                   - (target - candidate[valid, j]) ** 2) / 2.9**2
            direct_means.append(
                (np.clip(raw, -1.0, 1.0).sum() - 1.0) / len(reference)
            )
            lam = (target - 0.1) / 2.9
            interpolated_means.append(
                (1.0 - lam) * endpoint_means[0] + lam * endpoint_means[1]
            )
            interpolated_lcbs.append(
                (1.0 - lam) * endpoint_lcbs[0] + lam * endpoint_lcbs[1]
            )
        assert direct_means == pytest.approx(interpolated_means, abs=2e-14)
        assert row["uniform_target_set_lower_bound"] == pytest.approx(
            min(interpolated_lcbs), abs=2e-14,
        )


def test_failures_remain_in_planned_denominator_and_no_valid_blocks_abstain():
    reference = np.full((3, 3), np.nan)
    candidate = np.full((3, 3), np.nan)
    valid = np.zeros(3, dtype=bool)
    result = _call(reference, candidate, valid, [1.0, 2.0])

    assert result["status"] == "ABSTAIN_NO_VALID_BLOCKS"
    assert result["block_denominators"] == {
        "planned_blocks": 3, "valid_blocks": 0,
        "failed_blocks": 3, "abstained_blocks": 0,
    }
    assert result["result_denominators"] == {
        "planned": 3, "valid": 0, "failed": 0, "abstained": 3,
    }
    assert result["comparisons"] == []
    assert result["physical_score"] is None


def test_empty_target_domain_intersection_abstains():
    reference = np.full((4, 3), 1.0)
    candidate = np.full((4, 3), 2.0)
    valid = np.ones(4, dtype=bool)
    result = _call(reference, candidate, valid, [3.1, 4.0])

    assert result["status"] == "ABSTAIN_TARGET_SET_DISJOINT_FROM_DOMAIN"
    assert result["target_set_intersection"] is None
    assert result["result_denominators"]["abstained"] == 3


def test_coverage_interval_route_requires_full_containment_and_implies_target_support():
    reference = np.full((8, 3), 1.0)
    candidate = np.full((8, 3), 2.0)
    valid = np.ones(8, dtype=bool)
    kwargs = {"target_domain_policy": "coverage_interval_subset_of_domain"}

    contained = _call(reference, candidate, valid, [0.2, 2.8], **kwargs)
    assert contained["status"] == "CONDITIONAL_ENDPOINT_UNIFORM_BOUND_ONLY"
    assert contained["target_interval_contained_in_domain"] is True
    assert any("coverage event implies" in item for item in contained["assumptions"])
    assert contained["target_set_intersection"] == [0.2, 2.8]

    for interval in ([2.9, 3.1], [3.1, 4.0]):
        result = _call(reference, candidate, valid, interval, **kwargs)
        assert result["status"] == "ABSTAIN_TARGET_SET_NOT_CONTAINED_IN_DOMAIN"
        assert result["target_interval_contained_in_domain"] is False
        assert result["result_denominators"] == {
            "planned": 3, "valid": 0, "failed": 0, "abstained": 3,
        }
        assert result["comparisons"] == []


def test_target_domain_policy_must_be_explicit_and_recognized():
    reference = np.full((4, 3), 1.0)
    candidate = np.full((4, 3), 2.0)
    valid = np.ones(4, dtype=bool)
    with pytest.raises(ValueError, match="target_domain_policy"):
        _call(reference, candidate, valid, [1.0, 2.0], target_domain_policy="silent_clip")


def test_invalid_support_and_tv_budget_fail_closed():
    reference = np.full((4, 3), 1.0)
    candidate = np.full((4, 3), 2.0)
    valid = np.ones(4, dtype=bool)

    with pytest.raises(ValueError, match="inside prediction_domain"):
        _call(reference, np.full((4, 3), 3.1), valid, [1.0, 2.0])
    with pytest.raises(ValueError, match="must not exceed score_scale_R"):
        _call(
            reference, candidate, valid, [1.0, 2.0],
            prediction_domain=[0.1, 4.0], score_scale_R=2.9,
        )
    with pytest.raises(ValueError, match=r"family \* initial_law_tv_bound"):
        _call(reference, candidate, valid, [1.0, 2.0],
              initial_law_tv_bound=0.01)
    with pytest.raises(ValueError, match="threshold must be a finite real number"):
        _call(reference, candidate, valid, [1.0, 2.0], threshold=np.nan)
