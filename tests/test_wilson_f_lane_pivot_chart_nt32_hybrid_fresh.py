from __future__ import annotations

import numpy as np

from tasks.wilson_loop import f_lane_pivot_chart_nt32_hybrid_fresh_screen as fresh
from tasks.wilson_loop import f_lane_pivot_chart_exact_zero_screen as exact_zero


def test_boundary_and_safe_control_change_only_target_operator0_truth():
    boundary_static, boundary_overlaps, boundary_epsilon = fresh._dgp_truth(
        "exact_zero_boundary",
    )
    control_static, control_overlaps, control_epsilon = fresh._dgp_truth(
        "safe_op0_control",
    )
    target = exact_zero.ZERO_TRANSITION

    assert boundary_overlaps[target][0] == 0j
    assert control_overlaps[target][0] == 0.05 + 0j
    np.testing.assert_array_equal(boundary_static, control_static)
    assert boundary_epsilon == control_epsilon
    boundary_overlaps[target][0] = control_overlaps[target][0]
    np.testing.assert_array_equal(boundary_overlaps, control_overlaps)


def test_fresh_synthetic_panels_are_deterministic_hermitian_and_stratum_distinct():
    boundary, boundary_design = fresh._generate_panel("exact_zero_boundary", 202611281501)
    repeated, _ = fresh._generate_panel("exact_zero_boundary", 202611281501)
    control, control_design = fresh._generate_panel("safe_op0_control", 202611281501)

    assert boundary.shape == (96, 2, 2, 5, 3, 3)
    np.testing.assert_array_equal(boundary, repeated)
    assert not np.array_equal(boundary, control)
    np.testing.assert_allclose(boundary, boundary.swapaxes(-1, -2).conj(), atol=2e-15, rtol=0.0)
    np.testing.assert_allclose(control, control.swapaxes(-1, -2).conj(), atol=2e-15, rtol=0.0)
    assert boundary_design["target_operator0_overlap"] == 0.0
    assert control_design["target_operator0_overlap"] == 0.05
