from __future__ import annotations

import pytest

from tasks.wilson_loop import f_lane_pivot_chart_nt32_hybrid_activation_screen as activation


def test_initializer_floor_hit_tolerance_is_narrow_and_fail_closed():
    assert activation._is_initializer_floor_hit(1e-8)
    assert activation._is_initializer_floor_hit(1e-8 * (1.0 + 5e-7))
    assert not activation._is_initializer_floor_hit(1e-8 * (1.0 + 2e-6))
    assert not activation._is_initializer_floor_hit(2e-8)
    assert not activation._is_initializer_floor_hit(None)


def test_wilson_interval_for_zero_of_twelve_is_bounded_and_rejects_bad_denominator():
    lower, upper = activation._wilson_interval(0, 12)
    assert lower < 1e-12
    assert 0.20 < upper < 0.25
    with pytest.raises(ValueError):
        activation._wilson_interval(1, 0)
    with pytest.raises(ValueError):
        activation._wilson_interval(3, 2)


def test_plot_accepts_csv_serialized_numeric_fields(tmp_path):
    rows = [
        {"relative_noise": "0.0003", "seed": str(activation.SEEDS[0]),
         "initializer_status": "VALID", "initializer_target_operator0_abs": "1e-8"},
        {"relative_noise": "0.003", "seed": str(activation.SEEDS[1]),
         "initializer_status": "VALID", "initializer_target_operator0_abs": "0.02"},
    ]
    summary = {
        "0.0003": {"fixed_out_of_bounds": 1, "hybrid_alternate_pivot_starts": 1},
        "0.003": {"fixed_out_of_bounds": 0, "hybrid_alternate_pivot_starts": 0},
    }
    destination = tmp_path / "activation.png"

    activation._plot(destination, rows, [], summary)

    assert destination.is_file()
    assert destination.stat().st_size > 0
