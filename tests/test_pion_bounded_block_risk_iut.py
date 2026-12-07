from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

from tasks.pion_projection.bounded_block_risk_iut import (
    iut_joint_markov_score_decision,
)
from tasks.pion_projection.bounded_block_risk_iut_diagnostic import (
    build as build_iut_diagnostic,
)
from tasks.pion_projection.bounded_block_risk_markov_varying import (
    time_varying_markov_radius_from_gap_bound,
)


def _hash(name: str) -> str:
    return hashlib.sha256(name.encode("utf-8")).hexdigest()


def _call(reference, candidate, valid, target_interval, **overrides):
    kwargs = dict(
        valid_blocks=valid,
        target_interval=target_interval,
        prediction_domain=[0.1, 3.0],
        target_domain_policy="coverage_interval_subset_of_domain",
        score_scale_R=2.9,
        gamma_ps_lower=1.0,
        alpha_score=0.04,
        alpha_anchor=0.01,
        alpha_total=0.05,
        initial_law_mode="post_burn_in_tv",
        burn_in_blocks=8,
        initial_law_tv_bound=0.001,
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
    return iut_joint_markov_score_decision(reference, candidate, **kwargs)


def test_joint_iut_uses_pointwise_alpha_and_accepts_score_dependent_target_set():
    n = 16_384
    reference = np.full((n, 3), 3.0)
    candidate = np.full((n, 3), 1.55)
    valid = np.ones(n, dtype=bool)

    # This interval is deliberately derived from the same score array. The
    # caller-supplied 99% marginal coverage is an assumption, not a test proof.
    lower = 1.55 - 0.005 * (candidate[0, 0] == 1.55)
    target_interval = [lower, lower + 0.01]
    result = _call(reference, candidate, valid, target_interval)

    assert result["status"] == "CONDITIONAL_IUT_JOINT_PASS"
    assert result["target_set_score_independence_required"] is False
    assert result["score_family_size_per_pointwise_test"] == 1
    assert result["alpha_allocation"]["pointwise_score_alpha"] == pytest.approx(0.04)
    assert result["alpha_allocation"]["joint_false_release_bound"] == pytest.approx(0.05)
    assert result["decision_denominators"] == {
        "planned_comparisons": 3,
        "evaluated_comparisons": 3,
        "threshold_exceeded": 3,
        "not_exceeded": 0,
        "abstained": 0,
    }
    assert all(
        bound["family_size"] == 1
        for comparison in result["comparisons"]
        for bound in comparison["target_interval_endpoint_tests"]
    )
    assert result["confidence_coverage"] is None
    assert "no simultaneous confidence band" in result["decision_scope"]
    assert result["certified"] is False and result["physical_score"] is None


def test_joint_iut_is_intersection_union_not_three_separate_passes():
    n = 16_384
    reference = np.full((n, 3), 3.0)
    candidate = np.full((n, 3), 1.55)
    candidate[:, 1] = 3.0
    reference[:, 1] = 1.55
    valid = np.ones(n, dtype=bool)

    result = _call(reference, candidate, valid, [1.54, 1.56])

    assert result["status"] == "CONDITIONAL_IUT_JOINT_ABSTAIN"
    assert [row["threshold_exceeded"] for row in result["comparisons"]] == [
        True, False, True,
    ]
    assert result["decision_denominators"]["threshold_exceeded"] == 2
    assert result["decision_denominators"]["planned_comparisons"] == 3


def test_iut_markov_radius_matches_fixed_target_affine_score():
    rng = np.random.default_rng(2026113001)
    n = 96
    reference = rng.uniform(0.2, 2.8, size=(n, 3))
    candidate = rng.uniform(0.2, 2.8, size=(n, 3))
    valid = np.ones(n, dtype=bool)
    target_interval = [1.1, 1.3]
    result = _call(reference, candidate, valid, target_interval)
    expected_radius = time_varying_markov_radius_from_gap_bound(
        blocks=n,
        gamma_ps_lower=1.0,
        family=1,
        alpha_stationary=0.039,
    )["radius"]

    for j, comparison in enumerate(result["comparisons"]):
        direct_lcbs = []
        for target in target_interval:
            scores = (((target - reference[:, j]) ** 2
                       - (target - candidate[:, j]) ** 2) / 2.9**2)
            direct_lcbs.append(float(scores.mean() - expected_radius - 0.002))
        endpoint_rows = comparison["target_interval_endpoint_tests"]
        assert [row["target_exact"] for row in endpoint_rows] == ["11/10", "13/10"]
        assert [row["target"] for row in endpoint_rows] == pytest.approx(target_interval)
        assert [row["pointwise_lcb"]
                for row in endpoint_rows] == pytest.approx(direct_lcbs)
        assert comparison["decision_lower_envelope"] == pytest.approx(min(direct_lcbs))


def test_iut_rejects_domain_escape_and_all_failed_denominators():
    reference = np.full((4, 3), 1.0)
    candidate = np.full((4, 3), 2.0)
    valid = np.ones(4, dtype=bool)
    escaped = _call(reference, candidate, valid, [2.9, 3.1])
    assert escaped["status"] == "ABSTAIN_TARGET_SET_NOT_CONTAINED_IN_DOMAIN"
    assert escaped["comparisons"] == []

    no_valid = _call(
        np.full((4, 3), np.nan), np.full((4, 3), np.nan),
        np.zeros(4, dtype=bool), [1.0, 2.0],
    )
    assert no_valid["status"] == "ABSTAIN_NO_VALID_BLOCKS"
    assert no_valid["block_denominators"]["planned_blocks"] == 4
    assert no_valid["block_denominators"]["valid_blocks"] == 0
    assert no_valid["block_denominators"]["failed_blocks"] == 4
    assert no_valid["decision_denominators"]["abstained"] == 3


def test_iut_preserves_comparison_specific_failure_denominators():
    n = 8
    reference = np.full((n, 3), 1.0)
    candidate = np.full((n, 3), 2.0)
    valid = np.zeros((n, 3), dtype=bool)
    valid[:3, 0] = True
    valid[[0, 2, 3], 1] = True
    reference[~valid] = np.nan
    candidate[~valid] = np.nan

    result = _call(
        reference, candidate, valid, [1.2, 1.4],
        finite_plan_tv_bounds=[0.0001] * n,
    )

    assert result["status"] == "CONDITIONAL_IUT_JOINT_ABSTAIN"
    assert result["block_denominators"]["valid_blocks_by_comparison"] == [3, 3, 0]
    assert result["block_denominators"]["failed_blocks_by_comparison"] == [5, 5, 8]
    assert result["alpha_allocation"]["initial_law_tv_cost_for_pointwise_test"] == 0.001
    assert result["alpha_allocation"]["finite_plan_mean_shift_penalty"] == pytest.approx(0.0002)
    assert result["alpha_allocation"]["finite_plan_mean_shift_penalty"] < 0.002
    assert [row["block_denominators"] for row in result["comparisons"]] == [
        {"planned_blocks": 8, "valid_blocks": 3, "failed_blocks": 5},
        {"planned_blocks": 8, "valid_blocks": 3, "failed_blocks": 5},
        {"planned_blocks": 8, "valid_blocks": 0, "failed_blocks": 8},
    ]
    assert result["comparisons"][2]["status"] == "ABSTAIN_NO_VALID_BLOCKS"
    assert result["decision_denominators"] == {
        "planned_comparisons": 3,
        "evaluated_comparisons": 2,
        "threshold_exceeded": 0,
        "not_exceeded": 2,
        "abstained": 1,
    }


def test_iut_rejects_invalid_error_ledger_and_prediction_support():
    reference = np.full((8, 3), 1.0)
    candidate = np.full((8, 3), 2.0)
    valid = np.ones(8, dtype=bool)
    with pytest.raises(ValueError, match="initial-law path TV leaves no stationary score alpha"):
        _call(reference, candidate, valid, [1.0, 2.0], initial_law_tv_bound=0.04)
    with pytest.raises(ValueError, match="inside prediction_domain"):
        _call(reference, np.full((8, 3), 3.1), valid, [1.0, 2.0])


def test_iut_diagnostic_binds_sources_and_all_report_artifacts(tmp_path):
    output = tmp_path / "iut-diagnostic"
    summary = build_iut_diagnostic(output)

    assert summary["status"] == "SYNTHETIC_METHOD_DIAGNOSTIC_ONLY"
    assert summary["denominators"] == {
        "planned_scenario_replicates": 20_000,
        "valid_replicates": 20_000,
        "failed_replicates": 0,
        "abstained_replicates": 0,
        "physical_measurements": 0,
    }
    protocol = json.loads((output / "protocol.json").read_text())
    root = Path(__file__).resolve().parents[1]
    for relative, expected in protocol["source_hashes"].items():
        assert hashlib.sha256((root / relative).read_bytes()).hexdigest() == expected

    artifact_hashes = json.loads((output / "artifact_hashes.json").read_text())
    assert set(artifact_hashes) == {
        "README.md", "protocol.json", "summary.json",
        "replicate_results.csv", "coverage_and_power.png",
    }
    for name, expected in artifact_hashes.items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == expected
