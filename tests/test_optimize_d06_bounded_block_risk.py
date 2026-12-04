import hashlib
import json
import numpy as np
import pytest
from fractions import Fraction

from tasks.optimize_gaussian.bounded_block_risk import (
    ALPHA_TOTAL,
    BOUND_EVENTS,
    DELTA_PER_BOUND,
    R_STAR,
    bounded_block_risk_decision,
    bounded_block_risk_interval_hoeffding_decision,
    bounded_block_scores,
)
from tasks.optimize_gaussian.d06_bounded_block_risk_diagnostic import build
from tasks.optimize_gaussian.d06_dependency_chromatic_diagnostic import (
    run as run_dependency_chromatic_diagnostic,
)


def test_block_score_clips_squared_deviation_and_averages_time_within_block():
    q = np.ones((2, 3, 4), dtype=float)
    q[0, 0] = [0.5, 1.5, 3.0, -4.0]
    scores = bounded_block_scores(q)
    assert scores.shape == (2, 3)
    assert scores[0, 0] == pytest.approx((0.25 + 0.25 + 1.0 + 1.0) / 4)
    assert np.all(scores[1] == 0)


def test_block_score_rejects_bad_shape_nonfinite_complex_and_handles_huge_finite_q():
    with pytest.raises(ValueError, match="shape"):
        bounded_block_scores(np.ones((5, 3)))
    with pytest.raises(ValueError, match="non-finite"):
        bounded_block_scores(np.full((2, 3, 4), np.nan))
    with pytest.raises(ValueError, match="real-valued"):
        bounded_block_scores(np.ones((2, 3, 4), dtype=complex) * (1 + 1j))
    huge = np.full((2, 3, 4), 1e300)
    assert np.all(bounded_block_scores(huge) == 1.0)


def test_failed_assigned_arm_is_scored_at_one_and_keeps_the_block():
    q = np.full((10, 3, 4), 1.2)
    failures = np.zeros((10, 3), dtype=bool)
    failures[0, 1] = True
    q[0, 1] = np.nan  # a failed solver has no q result
    scores = bounded_block_scores(q, arm_failure_mask=failures)
    assert scores[0, 1] == 1.0
    assert np.all(scores[1:, 1] == pytest.approx(0.04))

    decision = bounded_block_risk_decision(
        scores, arm_failure_mask=failures,
    )
    assert decision["planned_blocks"] == decision["scored_blocks"] == 10
    assert decision["failed_blocks"] == 0  # no observation was dropped
    assert decision["arm_failure_counts"]["same_budget_slsqp"] == 1
    assert decision["algorithm_failure_blocks_any_arm"] == 1
    assert decision["comparisons"]["same_budget_slsqp"]["empirical_risk"] == pytest.approx(0.136)


def test_missing_q_without_declared_algorithm_failure_abstains_by_rejection():
    q = np.full((2, 3, 4), 1.2)
    q[0, 1, 0] = np.nan
    with pytest.raises(ValueError, match="outside a failed arm"):
        bounded_block_scores(q)


def test_failure_mask_shape_and_dropped_failure_score_are_rejected():
    q = np.full((4, 3, 4), 1.2)
    with pytest.raises(ValueError, match="boolean with shape"):
        bounded_block_scores(q, arm_failure_mask=np.ones((4, 3), dtype=int))
    failures = np.zeros((4, 3), dtype=bool)
    failures[0, 2] = True
    scores = bounded_block_scores(q)  # does not carry the failure penalty
    with pytest.raises(ValueError, match="maximum loss score 1"):
        bounded_block_risk_decision(scores, arm_failure_mask=failures)


def test_alpha_split_covers_two_contrasts_and_shared_positive_denominator():
    assert BOUND_EVENTS == 3
    assert DELTA_PER_BOUND == pytest.approx(ALPHA_TOTAL / 3)
    assert BOUND_EVENTS * DELTA_PER_BOUND == pytest.approx(ALPHA_TOTAL)


def test_empirical_bernstein_releases_large_fixed_effect_and_reports_no_physical_score():
    scores = np.tile([0.04, 0.075, 0.08], (20000, 1))
    decision = bounded_block_risk_decision(scores)
    assert decision["status"] == "PASS_BOTH_EFFECT_THRESHOLDS"
    assert decision["trainable_w"]["denominator_proved_positive"]
    assert decision["comparisons"]["same_budget_slsqp"]["contrast"]["lower_bound"] > 0
    assert decision["comparisons"]["degree4_chebyshev"]["contrast"]["lower_bound"] > 0
    assert decision["physical_score"] is None


@pytest.mark.parametrize("method", ["hoeffding", "empirical_bernstein"])
def test_boundary_ratio_does_not_release(method):
    scores = np.tile([0.05, R_STAR * 0.05, R_STAR * 0.05], (20000, 1))
    decision = bounded_block_risk_decision(scores, method=method)
    assert decision["status"] == "NO_FAMILYWISE_RELEASE"
    assert not decision["comparisons"]["same_budget_slsqp"]["threshold_pass"]
    assert not decision["comparisons"]["degree4_chebyshev"]["threshold_pass"]


def test_zero_or_unresolved_trainable_risk_abstains_instead_of_forming_ratio():
    scores = np.tile([0.0, 0.8, 0.9], (1000, 1))
    decision = bounded_block_risk_decision(scores)
    assert decision["status"] == "ABSTAIN_TRAINABLE_RISK_NOT_SEPARATED_FROM_ZERO"
    assert decision["trainable_w"]["empirical_risk"] == 0
    assert decision["comparisons"]["same_budget_slsqp"]["empirical_ratio_if_defined"] is None
    assert decision["valid_blocks"] == 0
    assert decision["abstained_blocks"] == 1000


@pytest.mark.parametrize(
    "scores",
    [
        np.full((3, 3), 0.2 + 0.1j),
        [[10**400, 0, 0]],
        [["0.2", "0.2", "0.2"]],
        [[True, False, True]],
    ],
)
def test_risk_decision_rejects_lossy_or_unrepresentable_coercions(scores):
    with pytest.raises(ValueError):
        bounded_block_risk_decision(scores)


def test_decision_rejects_nonfinite_or_out_of_support_scores():
    with pytest.raises(ValueError, match=r"finite and lie in \[0, 1\]"):
        bounded_block_risk_decision(np.full((10, 3), np.nan))
    with pytest.raises(ValueError, match=r"finite and lie in \[0, 1\]"):
        bounded_block_risk_decision(np.full((10, 3), 1.1))


def test_small_report_has_full_denominator_and_iid_plus_dependence_cells(tmp_path):
    out = tmp_path / "bounded-risk-report"
    protocol = build(out, replicates=100, dependence_replicates=100,
                     seed=71, batch_size=16)
    assert protocol["iid_stress_design"]["panel_denominator_per_method"] == 3 * 3 * 4 * 100
    assert protocol["dependence_negative_control"]["panel_denominator_per_method"] == 6 * 100
    assert protocol["physical_score"] is None
    assert (out / "coverage_release_power.png").is_file()
    assert (out / "artifact_hashes.json").is_file()


def test_interval_hoeffding_pushes_score_boxes_through_both_d06_contrasts():
    n = 10_000
    score_intervals = np.empty((n, 3, 2), dtype=object)
    score_intervals[:, 0, :] = [Fraction(8, 100), Fraction(8, 100)]
    score_intervals[:, 1, :] = [Fraction(18, 100), Fraction(18, 100)]
    score_intervals[:, 2, :] = [Fraction(20, 100), Fraction(20, 100)]
    result = bounded_block_risk_interval_hoeffding_decision(score_intervals)
    assert result["status"] == "D06_INTERVAL_HOEFFDING_PASS_BOTH_EFFECT_THRESHOLDS_ARRAY_ONLY"
    assert result["planned_blocks"] == result["valid_blocks"] == n
    assert result["abstained_blocks"] == 0
    assert result["trainable_w"]["denominator_proved_positive"]
    assert result["comparisons"]["same_budget_slsqp"]["threshold_pass"]
    assert result["comparisons"]["degree4_chebyshev"]["threshold_pass"]
    assert result["physical_score"] is None
    assert result["alpha_per_bound_exact"] == "1/60"
    assert result["hoeffding_log_inverse_delta_upper"] == "5, since log(60)<5"

    custom_ledger = {
        "alpha_box": "1/200",
        "alpha_path": "1/200",
        "alpha_events": {
            "trainable_w": "1/200",
            "same_budget_slsqp": "1/200",
            "degree4_chebyshev": "1/400",
        },
    }
    custom = bounded_block_risk_interval_hoeffding_decision(
        score_intervals, alpha_ledger=custom_ledger,
    )
    assert custom["alpha_per_bound_exact"] is None
    assert custom["alpha_ledger"]["alpha_unallocated_exact"] == "11/400"
    assert custom["alpha_ledger"]["alpha_box_exact"] == "1/200"
    assert custom["alpha_ledger"]["alpha_path_exact"] == "1/200"
    assert custom["alpha_ledger"]["alpha_events_exact"] == {
        "degree4_chebyshev": "1/400",
        "same_budget_slsqp": "1/200",
        "trainable_w": "1/200",
    }
    assert Fraction(custom["comparisons"]["same_budget_slsqp"][
        "hoeffding_radius_upper_exact"
    ]) > Fraction(result["comparisons"]["same_budget_slsqp"][
        "hoeffding_radius_upper_exact"
    ])
    assert Fraction(custom["comparisons"]["degree4_chebyshev"][
        "hoeffding_radius_upper_exact"
    ]) > Fraction(custom["comparisons"]["same_budget_slsqp"][
        "hoeffding_radius_upper_exact"
    ])
    over_budget = {
        "alpha_box": "1/20",
        "alpha_path": "0",
        "alpha_events": {
            "trainable_w": "1/60",
            "same_budget_slsqp": "1/60",
            "degree4_chebyshev": "1/60",
        },
    }
    with pytest.raises(ValueError, match="exceed"):
        bounded_block_risk_interval_hoeffding_decision(
            score_intervals, alpha_ledger=over_budget,
        )

    tv_adjusted = bounded_block_risk_interval_hoeffding_decision(
        score_intervals,
        initial_tv_bounds_by_block=[Fraction(1, 100)] * n,
    )
    assert tv_adjusted["initial_tv_bounds_status"] == "CALLER_SUPPLIED_UNAUTHENTICATED"
    assert tv_adjusted["initial_tv_mean_upper_exact"] == "1/100"
    assert tv_adjusted["trainable_w"]["finite_plan_bias_bound_exact"] == "1/100"
    assert tv_adjusted["comparisons"]["same_budget_slsqp"][
        "finite_plan_bias_bound_exact"
    ] == "19/900"
    assert Fraction(tv_adjusted["trainable_w"]["positive_lower_bound_exact"]) == (
        Fraction(result["trainable_w"]["positive_lower_bound_exact"]) - Fraction(1, 100)
    )


def test_dependency_chromatic_bound_withdraws_release_as_assumed_dependence_grows():
    n = 10_000
    score_intervals = np.empty((n, 3, 2), dtype=object)
    score_intervals[:, 0, :] = [Fraction(8, 100), Fraction(8, 100)]
    score_intervals[:, 1, :] = [Fraction(18, 100), Fraction(18, 100)]
    score_intervals[:, 2, :] = [Fraction(20, 100), Fraction(20, 100)]
    independent = bounded_block_risk_interval_hoeffding_decision(score_intervals)
    moderate = bounded_block_risk_interval_hoeffding_decision(
        score_intervals, dependency_chromatic_number_upper_bound=6,
    )
    dependent = bounded_block_risk_interval_hoeffding_decision(
        score_intervals, dependency_chromatic_number_upper_bound=8,
    )
    assert independent["status"] == (
        "D06_INTERVAL_HOEFFDING_PASS_BOTH_EFFECT_THRESHOLDS_ARRAY_ONLY"
    )
    assert moderate["status"] == (
        "D06_INTERVAL_HOEFFDING_PASS_BOTH_EFFECT_THRESHOLDS_ARRAY_ONLY_DEPENDENCE_ASSUMPTION"
    )
    assert dependent["status"] == "D06_INTERVAL_HOEFFDING_NO_FAMILYWISE_RELEASE"
    assert independent["input_score_intervals_sha256"] == (
        dependent["input_score_intervals_sha256"]
    )
    assert dependent["dependency_chromatic_number_upper_bound"] == 8
    assert dependent["dependency_graph_receipt_status"] == "NOT_VERIFIED_BY_HELPER"
    assert dependent["dependency_graph_color_assumption"]["receipt_verified"] is False
    assert Fraction(dependent["comparisons"]["same_budget_slsqp"][
        "contrast_lower_bound_exact"
    ]) < 0
    assert dependent["trainable_w"]["denominator_proved_positive"]
    assert dependent["physical_score"] is None


def test_dependency_chromatic_bound_rejects_unattested_invalid_counts():
    scores = np.zeros((2, 3, 2), dtype=object)
    for invalid in (0, -1, True, 1.5, "2"):
        with pytest.raises(ValueError, match="positive integer"):
            bounded_block_risk_interval_hoeffding_decision(
                scores, dependency_chromatic_number_upper_bound=invalid,
            )
    with pytest.raises(ValueError, match="cannot exceed planned blocks"):
        bounded_block_risk_interval_hoeffding_decision(
            scores, dependency_chromatic_number_upper_bound=3,
        )


def _seal_dependency_graph_receipt(payload):
    sealed = dict(payload)
    sealed["receipt_sha256"] = hashlib.sha256(json.dumps(
        payload, sort_keys=True, separators=(",", ":"), ensure_ascii=False,
    ).encode()).hexdigest()
    return sealed


def test_dependency_graph_receipt_checks_order_hash_and_proper_coloring_only():
    n = 4
    score_intervals = np.empty((n, 3, 2), dtype=object)
    score_intervals[:, 0, :] = [Fraction(8, 100), Fraction(8, 100)]
    score_intervals[:, 1, :] = [Fraction(18, 100), Fraction(18, 100)]
    score_intervals[:, 2, :] = [Fraction(20, 100), Fraction(20, 100)]
    failures = np.zeros((n, 3), dtype=bool)
    array_only = bounded_block_risk_interval_hoeffding_decision(
        score_intervals, dependency_chromatic_number_upper_bound=2,
    )
    failure_hash = hashlib.sha256(json.dumps(
        failures.astype(np.uint8).tolist(), separators=(",", ":"),
    ).encode()).hexdigest()
    payload = {
        "schema": "optimize-d06-dependency-graph-receipt-v1",
        "ordered_block_ids": [f"block-{index:03d}" for index in range(n)],
        "score_intervals_sha256": array_only["input_score_intervals_sha256"],
        "failure_mask_sha256": failure_hash,
        "arm_order": ["trainable_w", "same_budget_slsqp", "degree4_chebyshev"],
        "joint_score_vector": "one block vector in canonical arm order",
        "target_distribution_id": "synthetic-fixed-target-v1",
        "source_snapshot_sha256": "a" * 64,
        "dependency_method": "synthetic path graph for reader test only",
        "edges": [[0, 1], [1, 2], [2, 3]],
        "color_by_block": [0, 1, 0, 1],
        "chromatic_number_upper_bound": 2,
    }
    receipt = _seal_dependency_graph_receipt(payload)
    result = bounded_block_risk_interval_hoeffding_decision(
        score_intervals,
        arm_failure_mask=failures,
        dependency_chromatic_number_upper_bound=2,
        dependency_graph_receipt=receipt,
    )
    assert result["dependency_graph_receipt_status"] == (
        "STRUCTURE_HASH_VALID_GRAPH_ASSUMPTION_UNAUTHENTICATED"
    )
    assert result["dependency_graph_model_authenticated"] is False
    assert result["dependency_graph_color_assumption"]["receipt_structure_validated"] is True
    assert result["dependency_graph_color_assumption"]["receipt_verified"] is False
    assert result["certified"] is False
    assert result["physical_score"] is None

    improper_payload = dict(payload)
    improper_payload["color_by_block"] = [0, 0, 1, 0]
    improper = _seal_dependency_graph_receipt(improper_payload)
    with pytest.raises(ValueError, match="not proper"):
        bounded_block_risk_interval_hoeffding_decision(
            score_intervals,
            dependency_chromatic_number_upper_bound=2,
            dependency_graph_receipt=improper,
        )

    stale_payload = dict(payload)
    stale_payload["score_intervals_sha256"] = "0" * 64
    stale = _seal_dependency_graph_receipt(stale_payload)
    with pytest.raises(ValueError, match="score interval hash"):
        bounded_block_risk_interval_hoeffding_decision(
            score_intervals,
            dependency_chromatic_number_upper_bound=2,
            dependency_graph_receipt=stale,
        )


def test_interval_uncertainty_can_remove_release_and_zero_denominator_abstains():
    n = 10_000
    score_intervals = np.empty((n, 3, 2), dtype=object)
    score_intervals[:, 0, :] = [Fraction(1, 20), Fraction(3, 20)]
    score_intervals[:, 1, :] = [Fraction(3, 20), Fraction(23, 100)]
    score_intervals[:, 2, :] = [Fraction(17, 100), Fraction(27, 100)]
    result = bounded_block_risk_interval_hoeffding_decision(score_intervals)
    assert result["status"] == "D06_INTERVAL_HOEFFDING_NO_FAMILYWISE_RELEASE"
    assert result["valid_blocks"] == n
    assert Fraction(
        result["comparisons"]["same_budget_slsqp"]["contrast_lower_bound_exact"]
    ) < 0

    unresolved = np.tile(
        np.asarray([[[0, 0], [1, 1], [1, 1]]], dtype=object), (2, 1, 1),
    )
    abstained = bounded_block_risk_interval_hoeffding_decision(unresolved)
    assert abstained["status"] == "ABSTAIN_TRAINABLE_RISK_NOT_SEPARATED_FROM_ZERO"
    assert abstained["valid_blocks"] == 0
    assert abstained["abstained_blocks"] == 2


def test_interval_hoeffding_validates_exact_score_boxes_and_failure_outcome():
    with pytest.raises(ValueError, match="shape"):
        bounded_block_risk_interval_hoeffding_decision(np.ones((3, 3)))
    with pytest.raises(ValueError, match="ordered subsets"):
        bounded_block_risk_interval_hoeffding_decision(
            np.asarray([[[Fraction(1, 2), Fraction(1, 3)]] * 3] * 2, dtype=object),
        )
    one_block = np.tile(
        np.asarray([[[0, 0], [1, 1], [0, 1]]], dtype=object), (1, 1, 1),
    )
    one = bounded_block_risk_interval_hoeffding_decision(one_block)
    assert one["status"] == "ABSTAIN_INSUFFICIENT_INDEPENDENT_BLOCKS"

    failures = np.zeros((2, 3), dtype=bool)
    failures[0, 1] = True
    wrong_failed_score = np.tile(
        np.asarray([[[0, 0], [0, 1], [0, 0]]], dtype=object), (2, 1, 1),
    )
    with pytest.raises(ValueError, match=r"\[1,1\]"):
        bounded_block_risk_interval_hoeffding_decision(
            wrong_failed_score, arm_failure_mask=failures,
        )
    right_failed_score = wrong_failed_score.copy()
    right_failed_score[0, 1] = [1, 1]
    failed = bounded_block_risk_interval_hoeffding_decision(
        right_failed_score, arm_failure_mask=failures,
    )
    assert failed["score_endpoint_failure_counts"]["same_budget_slsqp"] == 1


def test_interval_hoeffding_accepts_the_d06_numeric_bound_score_rows():
    rows = []
    for block in range(2):
        for arm, low, high in (
            ("trainable_w", "1/20", "3/50"),
            ("same_budget_slsqp", "1/5", "21/100"),
            ("degree4_chebyshev", "1/4", "13/50"),
        ):
            rows.append({
                "block_index": block,
                "arm": arm,
                "failure_override": False,
                "exact_score_lower_fraction": low,
                "exact_score_upper_fraction": high,
            })
    payload = {"score_interval_rows": rows}
    mapped = bounded_block_risk_interval_hoeffding_decision(payload)
    array = np.asarray([
        [[Fraction(1, 20), Fraction(3, 50)],
         [Fraction(1, 5), Fraction(21, 100)],
         [Fraction(1, 4), Fraction(13, 50)]]
    ] * 2, dtype=object)
    direct = bounded_block_risk_interval_hoeffding_decision(array)
    assert mapped["input_score_intervals_sha256"] == direct["input_score_intervals_sha256"]
    assert mapped["status"] == direct["status"]

    missing = {"score_interval_rows": rows[:-1]}
    with pytest.raises(ValueError, match="three rows per block"):
        bounded_block_risk_interval_hoeffding_decision(missing)


def test_dependency_chromatic_diagnostic_writes_hashed_text_and_figure(tmp_path):
    output = tmp_path / "dependency-chromatic"
    summary = run_dependency_chromatic_diagnostic(output)
    saved = json.loads((output / "summary.json").read_text(encoding="utf-8"))
    assert summary["status"] == saved["status"] == "CONDITIONAL_NOT_CERTIFIED"
    assert saved["dependency_graph_receipt_verified"] is False
    rows = {row["chromatic_number_upper_bound"]: row for row in saved["rows"]}
    assert rows[1]["familywise_release"] is True
    assert rows[8]["familywise_release"] is False
    assert rows[8]["trainable_w_denominator_lcb"] > 0
    assert (output / "chromatic_bound_sensitivity.png").stat().st_size > 5_000
    for name, digest in json.loads(
        (output / "artifact_hashes.json").read_text(encoding="utf-8")
    ).items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == digest
