from fractions import Fraction
from itertools import product
import math

from tasks.wilson_loop.c_lane_exact_box_projection import (
    creutz_log_extrema_over_box_projection,
)
from tasks.wilson_loop.c_lane_interval_branch_bound import (
    interval_branch_bound_creutz_extrema,
)


def test_slab_aware_affine_root_enclosure_contains_active_face_extrema():
    boxes = [[0.24, 0.29], [0.18, 0.25], [0.20, 0.27], [0.17, 0.23]]
    g = [-4.0, 4.0, 4.0, -4.0]
    slab = [-0.075, -0.045]
    active = creutz_log_extrema_over_box_projection(
        loop_mean_bounds=boxes, g_projection=g,
        projected_mean_interval=slab,
    )
    natural = interval_branch_bound_creutz_extrema(
        loop_mean_bounds=boxes, g_projection=g,
        projected_mean_interval=slab, max_subdivisions=0,
        precision_dps=60, objective_bound="natural",
    )
    affine = interval_branch_bound_creutz_extrema(
        loop_mean_bounds=boxes, g_projection=g,
        projected_mean_interval=slab, max_subdivisions=0,
        precision_dps=60, objective_bound="affine_intersection",
    )
    assert natural["status"] == affine["status"] == "ABSTAIN_SUBDIVISION_BUDGET"
    assert affine["extrema_interval"][0] >= natural["extrema_interval"][0]
    assert affine["extrema_interval"][1] <= natural["extrema_interval"][1]
    assert affine["extrema_interval"][0] < active["interval"][0]
    assert active["interval"][1] < affine["extrema_interval"][1]


def test_affine_intersection_reduces_pilot_splits_and_contains_kkt_extrema():
    boxes = [[0.24, 0.29], [0.18, 0.25], [0.20, 0.27], [0.17, 0.23]]
    g = [-4.0, 4.0, 4.0, -4.0]
    slab = [-0.075, -0.045]
    active = creutz_log_extrema_over_box_projection(
        loop_mean_bounds=boxes, g_projection=g,
        projected_mean_interval=slab,
    )
    result = interval_branch_bound_creutz_extrema(
        loop_mean_bounds=boxes, g_projection=g,
        projected_mean_interval=slab, tolerance=Fraction(3, 100),
        max_subdivisions=100, precision_dps=60,
        objective_bound="affine_intersection",
    )
    assert result["status"] == "CONDITIONAL_INTERVAL_BNB_EXTREMA"
    assert result["subdivisions"] <= 100
    assert result["subdivisions"] < 3948
    assert result["minimum_extremum_bracket"][0] <= active["interval"][0]
    assert active["interval"][0] <= result["minimum_extremum_bracket"][1]
    assert result["maximum_extremum_bracket"][0] <= active["interval"][1]
    assert active["interval"][1] <= result["maximum_extremum_bracket"][1]


def test_affine_root_enclosure_contains_exact_rational_grid_points():
    boxes = [[0.24, 0.29], [0.18, 0.25], [0.20, 0.27], [0.17, 0.23]]
    g = [-4.0, 4.0, 4.0, -4.0]
    slab = [-0.075, -0.045]
    result = interval_branch_bound_creutz_extrema(
        loop_mean_bounds=boxes, g_projection=g,
        projected_mean_interval=slab, max_subdivisions=0,
        precision_dps=60, objective_bound="affine_intersection",
    )
    rational_boxes = tuple((Fraction.from_float(lo), Fraction.from_float(hi))
                           for lo, hi in boxes)
    rational_g = tuple(Fraction.from_float(value) for value in g)
    rational_slab = tuple(Fraction.from_float(value) for value in slab)
    grid = tuple(range(5))
    checked = 0
    for indices in product(grid, repeat=4):
        point = tuple(lo + Fraction(index, 4) * (hi - lo)
                      for index, (lo, hi) in zip(indices, rational_boxes))
        projection = sum((weight * value for weight, value in zip(rational_g, point)), Fraction(0))
        if not rational_slab[0] <= projection <= rational_slab[1]:
            continue
        value = sum(sign * math.log(float(coordinate))
                    for sign, coordinate in zip((-1, 1, 1, -1), point))
        assert result["extrema_interval"][0] - 1e-12 <= value
        assert value <= result["extrema_interval"][1] + 1e-12
        checked += 1
    assert checked > 0
