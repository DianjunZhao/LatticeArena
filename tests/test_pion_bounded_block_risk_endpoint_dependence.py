import numpy as np
import pytest

from tasks.pion_projection.bounded_block_risk_endpoint_dependence_screen import (
    ALPHA_ANCHOR,
    HIGH_STATE_MISS_PROBABILITY,
    _conditional_miss_probability,
    _parameters,
    _production_parity,
    _run,
)


def test_dependent_interval_has_exact_marginal_coverage_and_distinct_conditionals():
    miss_high = _conditional_miss_probability(first_score_high=True)
    miss_low = _conditional_miss_probability(first_score_high=False)

    assert miss_high == HIGH_STATE_MISS_PROBABILITY
    assert 0.30 * miss_high + 0.70 * miss_low == pytest.approx(ALPHA_ANCHOR)
    assert miss_high > miss_low


def test_all_comparisons_are_exactly_at_the_declared_boundary():
    parameters = _parameters()

    assert parameters["true_lower"] == pytest.approx(np.full(3, 0.05), abs=2e-16)
    assert np.all(parameters["true_upper"] > parameters["true_lower"])


def test_small_screen_is_deterministic_and_keeps_joint_events_explicit():
    rows_a, summary_a = _run(replicates=100, blocks=64, seed=117)
    rows_b, summary_b = _run(replicates=100, blocks=64, seed=117)

    assert rows_a == rows_b
    assert summary_a["coverage"] == summary_b["coverage"]
    assert summary_a["union_bound_joint_coverage_lower"] == 0.95
    assert summary_a["denominators"]["planned_chain_states"] == 6_400
    for row in rows_a:
        assert row["dependent_joint_covered"] == (
            row["dependent_score_family_covered"]
            and row["dependent_target_covered"]
        )
        assert row["independent_joint_covered"] == (
            row["independent_score_family_covered"]
            and row["independent_target_covered"]
        )


def test_vectorized_endpoint_means_match_production_helper():
    parity = _production_parity(blocks=128, seed=991)

    assert parity["passed"]
    assert parity["replicates_checked"] == 3
    assert parity["maximum_sample_mean_or_lcb_difference"] <= parity["tolerance"]
