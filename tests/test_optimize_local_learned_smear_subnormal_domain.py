from fractions import Fraction

import pytest

from tasks.optimize_gaussian.local_learned_smear_subnormal_domain_diagnostic import (
    evaluate_exponent,
    evaluate_full_smear_subnormal,
)


def test_smallest_subnormal_pointwise_residual_hits_binary64_floor() -> None:
    row = evaluate_exponent(-1074)

    assert row["expected_support_size"] == 7
    assert row["expected_support_coefficients_over_input"] == [
        "1/2", "1/12", "1/12", "1/12", "1/12", "1/12", "1/12",
    ]
    assert Fraction(row["squared_residual_over_input_norm_exact"]) >= Fraction(7, 24)
    assert row["quantization_floor_over_input_norm"] == pytest.approx(
        (7 / 24) ** 0.5, rel=0.0, abs=1e-15,
    )


def test_subnormal_probe_is_pointwise_and_rejects_unfrozen_exponents() -> None:
    row = evaluate_exponent(-1022)

    assert row["at_smallest_subnormal"] is False
    assert row["expected_support_size"] == 7
    with pytest.raises(ValueError, match="outside frozen scan"):
        evaluate_exponent(-1008)


def test_full_smear_subnormal_probe_uses_exact_method_specific_targets() -> None:
    rows = evaluate_full_smear_subnormal()

    assert [(row["rhs_name"], row["method"]) for row in rows] == [
        ("minimum_subnormal_onehot", "fixed_neumann"),
        ("minimum_subnormal_onehot", "bernstein"),
        ("normal_complex_multicomponent", "fixed_neumann"),
        ("normal_complex_multicomponent", "bernstein"),
    ]
    assert all(row["y_action_calls"] == 36 for row in rows)
    assert all(Fraction(row["absolute_residual_squared_exact"]) > 0 for row in rows)
    assert all(row["relative_output_error"] > 0 for row in rows)
    for rhs_name in {row["rhs_name"] for row in rows}:
        paired = [row for row in rows if row["rhs_name"] == rhs_name]
        assert paired[0]["named_input_sha256"] == paired[1]["named_input_sha256"]
        assert paired[0]["controls_sha256"] == paired[1]["controls_sha256"]
    for row in rows:
        assert len(row["y_action_trace"]) == 36
        assert len(row["g_action_trace"]) == 4
        assert len(row["g_term_trace"]) == 16
        assert all(len(stage["input_sha256"]) == 64 for stage in row["y_action_trace"])
        assert all(len(stage["output_sha256"]) == 64 for stage in row["g_action_trace"])
        assert all(0 <= stage["nested_y_action_index"] < 36
                   for stage in row["g_action_trace"])
        if row["rhs_name"] == "minimum_subnormal_onehot":
            first_g_terms = [stage for stage in row["g_term_trace"]
                             if stage["stage_index"] == 0]
            residuals = {
                stage["action"]: stage["residual_over_initial_rhs_norm"]
                for stage in first_g_terms
            }
            assert residuals[
                "G component 2/5*x versus exact rational term"
            ] == pytest.approx(0.4, rel=0.0, abs=1e-15)
            assert residuals[
                "G component 6/5*Y(x) versus exact rational term"
            ] == pytest.approx((0.42) ** 0.5, rel=0.0, abs=1e-15)
            assert residuals["G local scale 6/5 on actual Y output"] == 0.0
            assert residuals["G addition rounding on the two rounded terms"] == 0.0
            assert row["g_action_trace"][0]["residual_over_initial_rhs_norm"] == pytest.approx(
                (1.06) ** 0.5, rel=0.0, abs=1e-15,
            )
            assert row["g_action_trace"][0]["output_sha256"] == row[
                "y_action_trace"][0]["output_sha256"]
        else:
            assert row["actual_nonzero_output_count"] > 0
            assert row["max_y_action_residual_over_initial_rhs_norm"] > 0
            assert row["max_g_action_residual_over_initial_rhs_norm"] > 0
