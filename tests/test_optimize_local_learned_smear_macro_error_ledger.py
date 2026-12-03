from fractions import Fraction

from tasks.optimize_gaussian.local_learned_smear_macro_error_ledger import (
    evaluate_macro_error_ledger,
)


def test_macro_error_ledger_recomposes_exactly_and_matches_runtime_path() -> None:
    summary = evaluate_macro_error_ledger()

    assert summary["production_status"] == "NOT_READY/UNCERTIFIED"
    assert summary["physical_score"] is None
    assert len(summary["rows"]) == 2
    for row in summary["rows"]:
        assert row["y_action_calls"] == 36
        assert row["production_path_byte_equal"] is True
        assert row["macro_identity_exact_zero"] is True
        assert row["negative_controls"]["omitted_right_detected"] is True
        assert row["negative_controls"]["wrong_left_propagation_detected"] is True
        assert Fraction(
            row["negative_controls"]["omitted_right_residual_remainder_squared_exact"],
        ) > 0
        assert Fraction(
            row["negative_controls"]["wrong_left_propagation_remainder_squared_exact"],
        ) > 0
        assert row["norms"]["identity_remainder"]["norm_squared_exact"] == "0/1"
        assert row["norms"]["total_error"]["norm_squared_exact"] != "0/1"
        assert Fraction(row["triangle_upper_exact"]) >= Fraction(
            row["total_error_l2_upper_exact"],
        )
        for name in (
            "delta_left_local",
            "delta_middle_local",
            "delta_right_local",
            "left_error_after_P_and_right_G2",
            "middle_error_after_right_G2",
            "right_error",
            "total_error",
        ):
            assert len(row["norms"][name]["vector_sha256"]) == 64
