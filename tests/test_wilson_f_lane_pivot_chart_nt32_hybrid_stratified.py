from __future__ import annotations

import math

import numpy as np

from tasks.wilson_loop import f_lane_pivot_chart_nt32_hybrid_stratified_screen as screen
from tasks.wilson_loop import f_lane_pivot_chart_exact_zero_screen as exact_zero
from tasks.wilson_loop import f_lane_two_sector_fit_candidate as two_state


def test_overlap_and_spacing_strata_preserve_anchor_and_ground_force_contract():
    strata = screen._strata()
    assert len(strata) == 6
    by_name = {row["stratum"]: row for row in strata}
    target = exact_zero.ZERO_TRANSITION
    floor = math.exp(screen.LOG_BOUND)

    expected = {
        "exact_zero": 0.0,
        "below_fixed_bound_e_minus_13": math.exp(-13.0),
        "above_fixed_bound_e_minus_11": math.exp(-11.0),
    }
    for overlap_key, amplitude in expected.items():
        nominal = by_name[f"{overlap_key}__nominal_spacing"]
        compressed = by_name[f"{overlap_key}__compressed_spacing"]
        static_n, overlaps_n, epsilon_n = screen._truth(nominal)
        static_c, overlaps_c, epsilon_c = screen._truth(compressed)
        assert abs(overlaps_n[target][0]) == amplitude
        assert abs(overlaps_c[target][0]) == amplitude
        assert abs(overlaps_n[target][1]) > 0.0
        assert abs(overlaps_n[target][2]) > 0.0
        assert epsilon_n == epsilon_c
        np.testing.assert_array_equal(static_n[:, 0], static_c[:, 0])
        np.testing.assert_array_equal(static_n[:, 1], static_c[:, 1])
        assert math.isclose(static_n[0, 2] - static_n[0, 1],
                            nominal["target_excited_state_gap"], rel_tol=0.0, abs_tol=1e-14)
        assert math.isclose(static_c[0, 2] - static_c[0, 1],
                            compressed["target_excited_state_gap"], rel_tol=0.0, abs_tol=1e-14)
        assert static_n[1, 0] - static_n[0, 0] == static_c[1, 0] - static_c[0, 0]

    assert expected["below_fixed_bound_e_minus_13"] < floor
    assert expected["above_fixed_bound_e_minus_11"] > floor


def test_stratified_panels_are_deterministic_finite_and_hermitian():
    strata = screen._strata()
    nominal_zero = next(row for row in strata if row["stratum"] == "exact_zero__nominal_spacing")
    nominal_below = next(row for row in strata
                         if row["stratum"] == "below_fixed_bound_e_minus_13__nominal_spacing")
    first, first_design = screen._generate_panel(nominal_zero, 202611281701)
    repeated, _ = screen._generate_panel(nominal_zero, 202611281701)
    below, below_design = screen._generate_panel(nominal_below, 202611281701)

    assert first.shape == (96, len(two_state.NT_VALUES), len(two_state.R_VALUES),
                           len(two_state.T_VALUES), 3, 3)
    assert np.isfinite(first).all()
    np.testing.assert_array_equal(first, repeated)
    np.testing.assert_allclose(first, first.swapaxes(-1, -2).conj(), atol=2e-15, rtol=0.0)
    np.testing.assert_allclose(below, below.swapaxes(-1, -2).conj(), atol=2e-15, rtol=0.0)
    assert not np.array_equal(first, below)
    assert first_design["target_overlap_operator0_abs"] == 0.0
    assert below_design["target_overlap_operator0_abs"] == math.exp(-13.0)
    assert first_design["phase_anchor_operator1_abs"] > 0.0
    assert first_design["phase_anchor_operator2_abs"] > 0.0
