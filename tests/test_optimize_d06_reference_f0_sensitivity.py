import pytest

from tasks.optimize_gaussian.d06_reference_f0_sensitivity import (
    ROBUST_HALF_WIDTHS,
    evaluate_shared_f0_scale,
    profile,
)


def test_shared_reference_profile_uses_bounded_score_and_joint_contrast():
    at_reference = evaluate_shared_f0_scale(1.0)
    assert at_reference["risk_trainable_w"] == pytest.approx(0.02084166666666666)
    assert at_reference["risk_same_budget_slsqp"] == pytest.approx(0.2421333333333333)
    assert at_reference["risk_degree4_chebyshev"] == pytest.approx(0.17015833333333333)
    assert at_reference["contrast_chebyshev"] == pytest.approx(
        at_reference["risk_degree4_chebyshev"]
        - (10.0 / 9.0) * at_reference["risk_trainable_w"]
    )


def test_robust_joint_margin_is_nonincreasing_as_reference_set_widens():
    _, robust = profile()
    margins = [row["robust_joint_margin"] for row in robust]
    assert [row["relative_half_width"] for row in robust] == list(ROBUST_HALF_WIDTHS)
    assert all(right <= left + 1e-14 for left, right in zip(margins, margins[1:]))
    assert robust[0]["robust_joint_margin"] > 0.0
    assert robust[-1]["robust_joint_margin"] < 0.0


def test_f0_scale_must_be_positive():
    with pytest.raises(ValueError, match="strictly positive"):
        evaluate_shared_f0_scale(0.0)
