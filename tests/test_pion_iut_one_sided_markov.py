import math

import pytest

from tasks.pion_projection.bounded_block_risk_iut_one_sided_diagnostic import (
    _count_threshold,
    exact_markov_positive_count_tail,
    first_feasible_blocks,
    lcb_ceiling,
    radius,
)
from tasks.pion_projection.bounded_block_risk_markov_varying import (
    time_varying_markov_radius_from_gap_bound,
)


def test_upper_tail_radius_reduces_log_factor_without_changing_other_inputs():
    old = time_varying_markov_radius_from_gap_bound(
        blocks=4000, gamma_ps_lower=0.2, family=1,
        alpha_stationary=0.039,
    )
    upper = time_varying_markov_radius_from_gap_bound(
        blocks=4000, gamma_ps_lower=0.2, family=1,
        alpha_stationary=0.039, deviation_tail="upper",
    )
    assert old["deviation_tail"] == "two_sided"
    assert upper["deviation_tail"] == "upper"
    assert upper["log_tail"] == pytest.approx(old["log_tail"] - math.log(2))
    assert upper["radius"] < old["radius"]


def test_midpoint_ceilings_and_first_strict_feasible_block_counts():
    assert radius(4000, "two_sided") == pytest.approx(0.3200230947016618)
    assert radius(4000, "upper") == pytest.approx(0.2787215746, abs=1e-9)
    assert lcb_ceiling(4000, "two_sided") == pytest.approx(0.04873556581146138)
    assert lcb_ceiling(4000, "upper") == pytest.approx(0.0745490159, abs=1e-9)
    assert first_feasible_blocks("two_sided") == 4036
    assert first_feasible_blocks("upper") == 3326


def test_failed_blocks_and_anchor_shift_remain_in_raw_score_units():
    assert lcb_ceiling(
        4000, "upper", failed_fraction=0.01, anchor_shift=0.002,
    ) == pytest.approx(0.0600490159, abs=1e-9)
    assert lcb_ceiling(
        4000, "two_sided", failed_fraction=0.01, anchor_shift=0.002,
    ) == pytest.approx(0.0342355658, abs=1e-9)


def test_exact_two_state_dp_mass_and_required_count_negative_control():
    assert _count_threshold("two_sided") == 4011
    assert _count_threshold("upper") == 3804
    assert _count_threshold("two_sided") > 4000
    for initial in (0.599, 0.600, 0.601):
        result = exact_markov_positive_count_tail(
            initial_positive=initial,
            minimum_positive_count=_count_threshold("upper"),
        )
        assert result["total_probability_mass"] == pytest.approx(1.0, abs=3e-15)
        assert result["tail_probability"] == pytest.approx(1.77e-78, rel=0.003)


def test_tail_option_rejects_unknown_values():
    with pytest.raises(ValueError, match="deviation_tail"):
        time_varying_markov_radius_from_gap_bound(
            blocks=100, gamma_ps_lower=0.2, family=1,
            alpha_stationary=0.039, deviation_tail="lower",
        )
