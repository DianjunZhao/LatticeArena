import math

import pytest

from tasks.wilson_loop.c_lane_ratio_of_means_regression import run_diagnostic


def test_ratio_of_means_is_primary_and_mean_of_logs_is_a_distinguishable_negative_control():
    result = run_diagnostic()

    assert result["primary_ratio_exact"] == "14/11"
    assert result["primary_chi"] == pytest.approx(math.log(14 / 11), abs=1e-15)
    assert result["mean_of_row_logs"] == pytest.approx(math.log(2) / 2, abs=1e-15)
    assert abs(result["wrong_aggregation_delta"]) > 0.1
    assert result["paired_draws"] == {
        "planned": 2, "valid": 2, "failed": 0, "abstained": 0,
    }
    assert result["paired_index_sha256"]
    assert len(result["source_sha256"]) == 64
    assert result["paired_ratio_exact"] == ["2/1", "1/1"]


def test_positive_separable_factors_preserve_each_paired_creutz_ratio():
    result = run_diagnostic()

    assert result["separable_factor_panel"]["all_paired_ratios_unchanged"] is True
    assert result["separable_factor_panel"]["ratio_exact"] == ["2/1", "1/1"]


def test_single_corner_mutation_is_a_live_negative_control():
    result = run_diagnostic()
    control = result["single_corner_negative_control"]

    assert control["corner"] == "W36"
    assert control["moves_estimator"] is True
    assert control["delta_chi_by_paired_draw"] == pytest.approx(
        [-math.log(2), -math.log(2)], abs=1e-15,
    )
    assert result["certified"] is False
    assert result["physical_score"] is None
