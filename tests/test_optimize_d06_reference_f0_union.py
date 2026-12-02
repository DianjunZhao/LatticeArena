"""Synthetic coverage checks for periodic-mass F0 union-box outer bounds."""
import math

import numpy as np
import pytest

from tasks.optimize_gaussian.d06_reference_f0_robust import (
    reference_box_block_lower_envelopes,
    reference_box_shared_mean_envelopes,
)
from tasks.optimize_gaussian.d06_reference_f0_union import (
    periodic_pp_mass_subinterval_scale_box,
    union_box_reference_envelopes,
)


TIMES = np.asarray([2, 3, 4, 5])
DISCREPANCY = np.tile([0.98, 1.02], (4, 1))
F0_HAT = np.asarray([
    math.exp(-0.2 * int(t)) + math.exp(-0.2 * (16 - int(t))) for t in TIMES
])


def _boxes(n):
    edges = np.linspace(0.1, 0.3, n + 1)
    return [periodic_pp_mass_subinterval_scale_box(
        [edges[i], edges[i + 1]], nt=16, times=TIMES,
        f0_hat=F0_HAT, discrepancy_multipliers=DISCREPANCY,
    ) for i in range(n)]


def _synthetic_q():
    rng = np.random.default_rng(313)
    return rng.uniform(0.65, 1.9, size=(6, 3, 4))


def test_pp_mass_subinterval_boxes_cover_dense_mass_profile_with_discrepancy():
    boxes = _boxes(8)
    for mass in np.linspace(0.1, 0.3, 401):
        index = min(int((mass - 0.1) / 0.2 * len(boxes)), len(boxes) - 1)
        true_shape = np.asarray([
            math.exp(-mass * int(t)) + math.exp(-mass * (16 - int(t)))
            for t in TIMES
        ]) / F0_HAT
        scale = true_shape * np.asarray([1.0, 0.98, 1.02, 1.0])
        assert np.all(scale >= boxes[index][:, 0])
        assert np.all(scale <= boxes[index][:, 1])


def test_union_envelope_is_minimum_of_box_envelopes_and_preserves_denominator():
    q = _synthetic_q()
    boxes = _boxes(4)
    actual = union_box_reference_envelopes(q, f0_scale_boxes=boxes)
    per_box_shared = [reference_box_shared_mean_envelopes(q, f0_scale_bounds=box)
                      for box in boxes]
    per_box_block = [reference_box_block_lower_envelopes(q, f0_scale_bounds=box)
                     for box in boxes]
    assert actual["box_count"] == 4
    for arm in ("same_budget_slsqp", "degree4_chebyshev"):
        assert actual["shared_reference_contrast_lower"][arm] == min(
            row["shared_reference_contrast_lower"][arm] for row in per_box_shared
        )
        np.testing.assert_allclose(
            actual["union_blockwise_contrast_lower"][arm],
            np.min(np.asarray([row["blockwise_contrast_lower"][arm]
                               for row in per_box_block]), axis=0),
            rtol=0.0, atol=0.0,
        )
    np.testing.assert_allclose(
        actual["union_blockwise_trainable_risk_lower"],
        np.min(np.asarray([row["blockwise_trainable_risk_lower"]
                           for row in per_box_block]), axis=0),
        rtol=0.0, atol=0.0,
    )
    assert actual["certified"] is False
    assert actual["physical_score"] is None


def test_mass_partition_union_is_no_more_conservative_than_its_hull_box():
    q = _synthetic_q()
    boxes = _boxes(8)
    hull = np.column_stack((
        np.min(np.asarray([box[:, 0] for box in boxes]), axis=0),
        np.max(np.asarray([box[:, 1] for box in boxes]), axis=0),
    ))
    union = union_box_reference_envelopes(q, f0_scale_boxes=boxes)
    coarse = reference_box_shared_mean_envelopes(q, f0_scale_bounds=hull)
    for arm in ("same_budget_slsqp", "degree4_chebyshev"):
        # The hull contains every segment box, so its infimum cannot be larger.
        assert (union["shared_reference_contrast_lower"][arm]
                >= coarse["shared_reference_contrast_lower"][arm] - 2e-15)


def test_nested_mass_partition_refinement_does_not_lower_envelope():
    q = _synthetic_q()
    results = [union_box_reference_envelopes(q, f0_scale_boxes=_boxes(n))
               for n in (1, 2, 4, 8)]
    for arm in ("same_budget_slsqp", "degree4_chebyshev"):
        lower = [row["shared_reference_contrast_lower"][arm] for row in results]
        assert lower == sorted(lower)


def test_union_rejects_empty_or_malformed_mass_subintervals():
    with pytest.raises(ValueError, match="at least one"):
        union_box_reference_envelopes(_synthetic_q(), f0_scale_boxes=[])
    with pytest.raises(ValueError, match="0 < lower"):
        periodic_pp_mass_subinterval_scale_box(
            [0.0, 0.2], nt=16, times=TIMES, f0_hat=F0_HAT,
            discrepancy_multipliers=DISCREPANCY,
        )
    with pytest.raises(ValueError, match="ordered intervals"):
        periodic_pp_mass_subinterval_scale_box(
            [0.1, 0.2], nt=16, times=TIMES, f0_hat=F0_HAT,
            discrepancy_multipliers=np.tile([1.1, 1.0], (4, 1)),
        )
