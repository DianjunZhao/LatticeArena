import pytest

from tasks.pion_projection.anchor_bias_feasibility_diagnostic import selected_inputs


def test_selected_anchor_bridge_is_inside_the_necessary_best_case_ceiling():
    inputs = selected_inputs()
    assert inputs["anchor_method"] == "markov_pseudo_gap_bernstein"
    assert inputs["n_anchor"] == 4000
    assert inputs["anchor_gamma_ps_lower_assumed"] == pytest.approx(0.20)
    assert inputs["anchor_burn_in_units_assumed"] == 8
    assert inputs["anchor_tv_bound_assumed"] == pytest.approx(0.001)
    assert inputs["anchor_stationary_alpha_after_tv"] == pytest.approx(0.009)
    assert inputs["anchor_random_radius_over_R"] == pytest.approx(0.2020396155)
    assert inputs["selected_C_over_R"] < inputs["C_over_R_max_for_any_best_case_pass"]
    assert inputs["best_case_lcb_before_C"] - 2 * inputs["selected_C_over_R"] > (
        inputs["delta_star_over_R2"]
    )


def test_range_only_common_bias_bound_cannot_reach_positive_effect_threshold():
    inputs = selected_inputs()
    best_case = inputs["best_case_lcb_before_C"] - 2 * inputs["trivial_range_only_C_over_R"]
    assert best_case < inputs["delta_star_over_R2"]
    assert inputs["trivial_range_only_C_over_R"] == pytest.approx(1.0)
