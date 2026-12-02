import math

import numpy as np
import pytest

from tasks.wilson_loop.c_lane_finite_precision_support import (
    CORNER_LENGTHS,
    canonical_mean_enclosure,
    dyadic_mean_enclosures,
    factor_polar_su3_distance,
    rectangle_canonical_transfer_bound,
    rectangle_path_error_bound,
    signed_log_shift_bound,
    transfer_mean_box_to_canonical,
)


def test_exact_dyadic_mean_enclosure_catches_numpy_positive_cancellation_artifact():
    values = np.asarray([0.5, -(2.0**-55), -0.5, 2.0**-55], dtype=np.float64)
    assert values.mean() == 2.0**-57
    lower, upper = dyadic_mean_enclosures(values, np.arange(values.size)[None, :])
    assert lower.tolist() == [0.0]
    assert upper.tolist() == [0.0]
    assert canonical_mean_enclosure(lower[0], upper[0], 0.0) == (0.0, 0.0)


def test_exact_dyadic_mean_enclosure_retains_small_positive_cancellation_residual():
    values = np.asarray([0.5, 2.0**-55, -0.5], dtype=np.float64)
    assert values.mean() == 0.0
    lower, upper = dyadic_mean_enclosures(values, np.arange(values.size)[None, :])
    assert 0.0 < lower[0] <= upper[0]


def test_canonical_mean_interval_classifies_positive_negative_and_ambiguous_bounds():
    assert canonical_mean_enclosure(0.25, 0.25, 0.01)[0] > 0.0
    assert canonical_mean_enclosure(-0.25, -0.25, 0.01)[1] < 0.0
    lower, upper = canonical_mean_enclosure(0.005, 0.02, 0.01)
    assert lower < 0.0 < upper


def test_exact_su3_factor_bound_has_zero_path_expansion():
    factor = factor_polar_su3_distance(gram_defect=0.0, determinant_phase=0.0)
    assert factor == {
        "gram_distance_upper": 0.0,
        "phase_distance_upper": 0.0,
        "factor_distance_upper": 0.0,
    }
    for length in CORNER_LENGTHS.values():
        result = rectangle_path_error_bound(
            gram_defect=0.0, determinant_phase=0.0, factor_count=length,
        )
        assert result["total_error_upper"] == 0.0
        assert result["computed_trace_support"] == [-0.5, 1.0]


def test_gram_distance_uses_larger_singular_value_displacement():
    epsilon = 0.01
    result = factor_polar_su3_distance(
        gram_defect=epsilon, determinant_phase=0.0,
    )
    expected = 1.0 - math.sqrt(1.0 - epsilon)
    assert result["gram_distance_upper"] == pytest.approx(expected)
    assert expected == pytest.approx(epsilon / (1.0 + math.sqrt(1.0 - epsilon)))
    assert expected >= math.sqrt(1.0 + epsilon) - 1.0


def test_determinant_phase_is_needed_even_when_gram_defect_is_zero():
    # A unitary factor can have det phase pi; Gram defect alone says nothing
    # about membership in SU(3). This is the matrix -I_3 counterexample.
    result = factor_polar_su3_distance(
        gram_defect=0.0, determinant_phase=math.pi,
    )
    assert result["gram_distance_upper"] == 0.0
    assert result["phase_distance_upper"] == pytest.approx(1.0)


def test_telescoping_path_bound_is_monotone_in_length_and_arithmetic_error():
    kwargs = dict(gram_defect=1e-3, determinant_phase=1e-3)
    short = rectangle_path_error_bound(**kwargs, factor_count=14)
    long = rectangle_path_error_bound(**kwargs, factor_count=18)
    with_arithmetic = rectangle_path_error_bound(
        **kwargs, factor_count=18, loop_arithmetic_error=1e-12,
    )
    assert short["factor_only_error_upper"] < long["factor_only_error_upper"]
    assert with_arithmetic["total_error_upper"] == pytest.approx(
        long["factor_only_error_upper"] + 1e-12,
    )
    assert with_arithmetic["computed_trace_support"][0] < long["computed_trace_support"][0]


def test_canonical_transfer_bound_is_outward_and_exact_at_zero_error():
    zero = rectangle_canonical_transfer_bound(
        gram_defect=0.0, determinant_phase=0.0,
        canonical_factor_error=0.0, factor_count=18,
        loop_arithmetic_error=0.0,
    )
    assert zero["total_error_upper"] == 0.0
    assert zero["computed_trace_support"][0] < -0.5
    assert zero["computed_trace_support"][1] > 1.0

    short = rectangle_canonical_transfer_bound(
        gram_defect=1e-10, determinant_phase=0.0,
        canonical_factor_error=0.0, factor_count=14,
        loop_arithmetic_error=1e-12,
    )
    long = rectangle_canonical_transfer_bound(
        gram_defect=1e-10, determinant_phase=0.0,
        canonical_factor_error=0.0, factor_count=18,
        loop_arithmetic_error=1e-12,
    )
    assert short["total_error_upper"] < long["total_error_upper"]
    assert short["computed_trace_support"][0] > long["computed_trace_support"][0]


def test_canonical_transfer_includes_determinant_phase_and_canonical_map_error():
    phase_only = rectangle_canonical_transfer_bound(
        gram_defect=0.0, determinant_phase=1e-6,
        canonical_factor_error=0.0, factor_count=1,
        loop_arithmetic_error=0.0,
    )
    map_only = rectangle_canonical_transfer_bound(
        gram_defect=0.0, determinant_phase=0.0,
        canonical_factor_error=1e-6, factor_count=1,
        loop_arithmetic_error=0.0,
    )
    assert phase_only["phase_distance_upper"] > 0.0
    assert phase_only["total_error_upper"] > 0.0
    assert map_only["polar_to_canonical_factor_error_upper"] == 1e-6
    assert map_only["total_error_upper"] > 1e-6


@pytest.mark.parametrize(
    "kwargs",
    [
        {"gram_defect": 1.0},
        {"determinant_phase": math.pi + 1e-8},
        {"canonical_factor_error": -1e-8},
        {"loop_arithmetic_error": -1e-8},
        {"factor_count": 0},
    ],
)
def test_canonical_transfer_rejects_invalid_receipt_values(kwargs):
    values = {
        "gram_defect": 0.0,
        "determinant_phase": 0.0,
        "canonical_factor_error": 0.0,
        "factor_count": 18,
        "loop_arithmetic_error": 0.0,
    }
    values.update(kwargs)
    with pytest.raises(ValueError):
        rectangle_canonical_transfer_bound(**values)


def test_deterministic_mean_box_transfer_keeps_same_event_and_requires_positive_lcb():
    transferred = transfer_mean_box_to_canonical(
        computed_lower=0.2, computed_upper=0.3, pointwise_error=0.01,
    )
    assert transferred == {
        "status": "CONDITIONAL_SAME_EVENT_TRANSFER",
        "lower": pytest.approx(0.19),
        "upper": pytest.approx(0.31),
    }
    assert transfer_mean_box_to_canonical(
        computed_lower=0.005, computed_upper=0.2, pointwise_error=0.01,
    )["status"] == "ABSTAIN_CANONICAL_MEAN_NOT_POSITIVE"


def test_signed_log_shift_bound_requires_mean_floor_above_error():
    lower, upper = signed_log_shift_bound(mean_lower=0.2, pointwise_error=0.01)
    assert lower == pytest.approx(math.log(0.95))
    assert upper == pytest.approx(math.log(1.05))
    with pytest.raises(ValueError, match="strictly larger"):
        signed_log_shift_bound(mean_lower=0.01, pointwise_error=0.01)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"gram_defect": 1.0, "determinant_phase": 0.0},
        {"gram_defect": -0.1, "determinant_phase": 0.0},
        {"gram_defect": 0.0, "determinant_phase": math.pi + 0.1},
        {"gram_defect": True, "determinant_phase": 0.0},
    ],
)
def test_invalid_factor_bounds_fail_closed(kwargs):
    with pytest.raises(ValueError):
        factor_polar_su3_distance(**kwargs)
