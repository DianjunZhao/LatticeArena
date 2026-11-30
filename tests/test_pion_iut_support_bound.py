import pytest

from tasks.pion_projection.bounded_block_risk_iut_support_bound import (
    iut_best_case_support_bound,
    minimum_blocks_for_adaptive_support_feasibility,
    target_score_support,
)


DOMAIN = [0.1, 3.0]
COMMON = {
    "target": 1.55,
    "prediction_domain": DOMAIN,
    "score_scale_R": 2.9,
    "gamma_ps_lower": 0.20,
    "alpha_score": 0.04,
    "initial_law_tv_bound": 0.001,
}


def test_target_specific_score_support_is_sharp_at_endpoints_and_center():
    lower = target_score_support(DOMAIN[0], prediction_domain=DOMAIN,
                                score_scale_R=2.9)
    center = target_score_support(1.55, prediction_domain=DOMAIN,
                                 score_scale_R=2.9)
    upper = target_score_support(DOMAIN[1], prediction_domain=DOMAIN,
                                score_scale_R=2.9)

    assert lower["valid_score_abs_bound"] == 1.0
    assert upper["valid_score_abs_bound"] == 1.0
    assert center["normalized_target"] == pytest.approx(0.5)
    assert center["valid_score_abs_bound"] == pytest.approx(0.25)
    assert center["score_affine_rescale"] == pytest.approx(0.625)


def test_best_case_screen_detects_4000_block_midpoint_impossibility_and_minimum():
    at_4000 = iut_best_case_support_bound(blocks=4000, **COMMON)
    at_4035 = iut_best_case_support_bound(blocks=4035, **COMMON)
    at_4036 = iut_best_case_support_bound(blocks=4036, **COMMON)

    assert at_4000["legacy_support_only_lcb_ceiling"] == pytest.approx(-0.0720230947)
    assert at_4000["target_adaptive_support_lcb_ceiling"] == pytest.approx(0.0487355658)
    assert at_4000["target_adaptive_can_pass_at_target"] is False
    assert at_4035["target_adaptive_can_pass_at_target"] is False
    assert at_4036["target_adaptive_support_lcb_ceiling"] > 0.05
    assert at_4036["target_adaptive_can_pass_at_target"] is True
    assert minimum_blocks_for_adaptive_support_feasibility(**COMMON) == 4036


def test_failures_and_anchor_shift_can_only_lower_the_best_case_ceiling():
    ideal = iut_best_case_support_bound(blocks=4036, **COMMON)
    failed = iut_best_case_support_bound(
        blocks=4036, failed_fraction=0.01, **COMMON,
    )
    shifted = iut_best_case_support_bound(
        blocks=4036, anchor_score_shift_bound=0.01, **COMMON,
    )

    assert failed["target_adaptive_support_lcb_ceiling"] < ideal["target_adaptive_support_lcb_ceiling"]
    assert shifted["target_adaptive_support_lcb_ceiling"] == pytest.approx(
        ideal["target_adaptive_support_lcb_ceiling"] - 0.01,
    )
    assert failed["physical_measurements"] == 0
    assert failed["physical_score"] is None


def test_target_support_screen_rejects_out_of_domain_and_inconsistent_scale():
    with pytest.raises(ValueError, match="inside prediction_domain"):
        target_score_support(3.1, prediction_domain=DOMAIN, score_scale_R=2.9)
    with pytest.raises(ValueError, match="width must not exceed"):
        target_score_support(1.55, prediction_domain=DOMAIN, score_scale_R=2.0)
