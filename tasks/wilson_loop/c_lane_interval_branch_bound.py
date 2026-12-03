"""Independent interval branch-and-bound check for C-lane box/slab extrema.

This verifier does not enumerate active faces or solve KKT equations. It
bisects rational mean boxes, prunes only boxes whose exact linear projection
range misses the slab, and encloses the signed log objective with interval
arithmetic. Remaining feasible boxes are retained in the result.
"""
from __future__ import annotations

from fractions import Fraction
from itertools import product
import math
from typing import Any

import numpy as np


_SIGNS = (-1, 1, 1, -1)


def _as_fraction(value: object, name: str) -> Fraction:
    if isinstance(value, bool):
        raise ValueError(f"{name} must be a finite real scalar")
    if isinstance(value, Fraction):
        return value
    if isinstance(value, int):
        return Fraction(value)
    if isinstance(value, float) and math.isfinite(value):
        return Fraction.from_float(value)
    raise ValueError(f"{name} must be a finite real scalar")


def _outward_float_lower(value: Any) -> float:
    return math.nextafter(float(value), -math.inf)


def _outward_float_upper(value: Any) -> float:
    return math.nextafter(float(value), math.inf)


def _projection_range(
    bounds: tuple[tuple[Fraction, Fraction], ...],
    g: tuple[Fraction, ...],
) -> tuple[Fraction, Fraction]:
    lower = Fraction(0)
    upper = Fraction(0)
    for (lo, hi), coefficient in zip(bounds, g):
        first, second = coefficient * lo, coefficient * hi
        lower += min(first, second)
        upper += max(first, second)
    return lower, upper


def _tighten_to_slab(
    bounds: tuple[tuple[Fraction, Fraction], ...],
    g: tuple[Fraction, ...],
    slab: tuple[Fraction, Fraction],
) -> tuple[tuple[Fraction, Fraction], ...] | None:
    """Apply exact interval-consistency updates for the single slab constraint."""
    tightened = [list(pair) for pair in bounds]
    for _ in range(8):
        changed = False
        for axis, coefficient in enumerate(g):
            other_min = Fraction(0)
            other_max = Fraction(0)
            for index, other_g in enumerate(g):
                if index == axis:
                    continue
                lo, hi = tightened[index]
                first, second = other_g * lo, other_g * hi
                other_min += min(first, second)
                other_max += max(first, second)
            lo, hi = tightened[axis]
            contribution_lo = min(coefficient * lo, coefficient * hi)
            contribution_hi = max(coefficient * lo, coefficient * hi)
            possible_lo = max(contribution_lo, slab[0] - other_max)
            possible_hi = min(contribution_hi, slab[1] - other_min)
            if possible_lo > possible_hi:
                return None
            if coefficient > 0:
                new_lo, new_hi = possible_lo / coefficient, possible_hi / coefficient
            else:
                new_lo, new_hi = possible_hi / coefficient, possible_lo / coefficient
            new_lo, new_hi = max(lo, new_lo), min(hi, new_hi)
            if new_lo > new_hi:
                return None
            if new_lo != lo or new_hi != hi:
                tightened[axis] = [new_lo, new_hi]
                changed = True
        if not changed:
            break
    return tuple((pair[0], pair[1]) for pair in tightened)


def _feasible_witness(
    bounds: tuple[tuple[Fraction, Fraction], ...],
    g: tuple[Fraction, ...],
    slab: tuple[Fraction, Fraction],
) -> tuple[Fraction, ...] | None:
    projection_lo, projection_hi = _projection_range(bounds, g)
    target_lo = max(projection_lo, slab[0])
    target_hi = min(projection_hi, slab[1])
    if target_lo > target_hi:
        return None
    target = (target_lo + target_hi) / 2

    point: list[Fraction] = []
    remaining = target - projection_lo
    for (lo, hi), coefficient in zip(bounds, g):
        if coefficient > 0:
            start, end = lo, hi
        elif coefficient < 0:
            start, end = hi, lo
        else:
            point.append(lo)
            continue
        capacity = abs(coefficient) * (hi - lo)
        increment = min(remaining, capacity)
        point.append(start + increment / coefficient)
        remaining -= increment
    witness = tuple(point)
    if remaining != 0 or not slab[0] <= sum(
        coefficient * value for coefficient, value in zip(g, witness)
    ) <= slab[1]:
        raise ArithmeticError("exact feasible-point construction failed")
    return witness


def _objective_interval(
    bounds: tuple[tuple[Fraction, Fraction], ...], ctx: Any,
) -> tuple[float, float]:
    # The signed monotone endpoint formula is tighter and easier to audit:
    # lower = -log(U0)+log(L1)+log(L2)-log(U3), upper analogously.
    lo_terms = (bounds[0][1], bounds[1][0], bounds[2][0], bounds[3][1])
    hi_terms = (bounds[0][0], bounds[1][1], bounds[2][1], bounds[3][0])
    lower_value = ctx.mpf(0)
    upper_value = ctx.mpf(0)
    for sign, value in zip(_SIGNS, lo_terms):
        interval_value = ctx.mpf(value.numerator) / value.denominator
        lower_value += sign * ctx.ln(interval_value)
    for sign, value in zip(_SIGNS, hi_terms):
        interval_value = ctx.mpf(value.numerator) / value.denominator
        upper_value += sign * ctx.ln(interval_value)
    return (_outward_float_lower(lower_value.a),
            _outward_float_upper(upper_value.b))


def _linear_extrema_box_slab(
    bounds: tuple[tuple[Fraction, Fraction], ...],
    g: tuple[Fraction, ...],
    slab: tuple[Fraction, Fraction],
    coefficients: tuple[Fraction, ...],
) -> tuple[Fraction, Fraction]:
    """Optimize a rational linear form over a box intersected with one slab.

    A vertex is either a box vertex or lies on one slab face with at most one
    coordinate not fixed to a box endpoint. Enumerating those exact rational
    candidates covers degenerate faces as well as ordinary vertices.
    """
    dimension = len(bounds)
    values: list[Fraction] = []

    def add(point: tuple[Fraction, ...]) -> None:
        if any(not lo <= value <= hi for (lo, hi), value in zip(bounds, point)):
            return
        projection = sum((weight * value for weight, value in zip(g, point)), Fraction(0))
        if slab[0] <= projection <= slab[1]:
            values.append(sum((coefficient * value for coefficient, value
                               in zip(coefficients, point)), Fraction(0)))

    for endpoint_bits in product((0, 1), repeat=dimension):
        add(tuple(bounds[axis][bit] for axis, bit in enumerate(endpoint_bits)))

    for target in dict.fromkeys(slab):
        for free_axis in range(dimension):
            fixed_axes = [axis for axis in range(dimension) if axis != free_axis]
            for endpoint_bits in product((0, 1), repeat=len(fixed_axes)):
                point: list[Fraction | None] = [None] * dimension
                for axis, bit in zip(fixed_axes, endpoint_bits):
                    point[axis] = bounds[axis][bit]
                remainder = target - sum(
                    (g[axis] * point[axis] for axis in fixed_axes), Fraction(0),
                )
                if g[free_axis] == 0:
                    continue
                point[free_axis] = remainder / g[free_axis]
                add(tuple(value for value in point if value is not None))

    if not values:
        raise ArithmeticError("feasible box/slab intersection has no enumerated vertex")
    return min(values), max(values)


def _mp_fraction(ctx: Any, value: Fraction) -> Any:
    return ctx.mpf(value.numerator) / value.denominator


def _mpf_dyadic_fraction(value: tuple[Any, Any, int, int]) -> Fraction:
    """Convert one finite mpmath binary endpoint to its exact rational value."""
    sign, mantissa, exponent, bit_count = value
    if bit_count < 0:
        raise ArithmeticError("non-finite mpmath endpoint cannot form a rational bound")
    integer = int(mantissa)
    if sign:
        integer = -integer
    if exponent >= 0:
        return Fraction(integer << exponent, 1)
    return Fraction(integer, 1 << (-exponent))


def _mp_interval_fractions(ctx: Any, value: Any) -> tuple[Fraction, Fraction]:
    """Convert outward mpmath interval endpoints without binary64 overflow."""
    lower, upper = value._mpi_
    return _mpf_dyadic_fraction(lower), _mpf_dyadic_fraction(upper)


def _affine_concavity_objective_interval(
    bounds: tuple[tuple[Fraction, Fraction], ...],
    g: tuple[Fraction, ...],
    slab: tuple[Fraction, Fraction],
    ctx: Any,
) -> tuple[float, float]:
    """Bound signed logs by affine tangents/secants and exact slab LP extrema.

    For ``+log`` the secant is a lower affine bound and a midpoint tangent is
    an upper bound. For ``-log`` the midpoint tangent is a lower bound and the
    negated secant is an upper bound. Transcendental secant slopes are enclosed
    with ``mpmath.iv``, replaced by dyadic rational centers, and their uniform
    coefficient errors are bounded over the positive coordinate box.
    """
    lower_coefficients_iv: list[Any] = []
    upper_coefficients_iv: list[Any] = []
    lower_intercept = ctx.mpf(0)
    upper_intercept = ctx.mpf(0)

    for sign, (lo, hi) in zip(_SIGNS, bounds):
        log_lo = ctx.ln(_mp_fraction(ctx, lo))
        if lo == hi:
            constant = sign * log_lo
            lower_intercept += constant
            upper_intercept += constant
            lower_coefficients_iv.append(ctx.mpf(0))
            upper_coefficients_iv.append(ctx.mpf(0))
            continue

        log_hi = ctx.ln(_mp_fraction(ctx, hi))
        width = _mp_fraction(ctx, hi - lo)
        secant_slope = (log_hi - log_lo) / width
        midpoint = (lo + hi) / 2
        log_midpoint = ctx.ln(_mp_fraction(ctx, midpoint))

        if sign > 0:
            lower_coefficients_iv.append(secant_slope)
            lower_intercept += log_lo - secant_slope * _mp_fraction(ctx, lo)
            upper_slope = Fraction(1, 1) / midpoint
            upper_coefficients_iv.append(_mp_fraction(ctx, upper_slope))
            upper_intercept += log_midpoint - 1
        else:
            lower_slope = -Fraction(1, 1) / midpoint
            lower_coefficients_iv.append(_mp_fraction(ctx, lower_slope))
            lower_intercept += -log_midpoint + 1
            upper_coefficients_iv.append(-secant_slope)
            upper_intercept += -log_lo + secant_slope * _mp_fraction(ctx, lo)

    lower_intercept_lo, _ = _mp_interval_fractions(ctx, lower_intercept)
    _, upper_intercept_hi = _mp_interval_fractions(ctx, upper_intercept)

    def rational_center_and_error(interval: Any) -> tuple[Fraction, Fraction]:
        lo, hi = _mp_interval_fractions(ctx, interval)
        center = (lo + hi) / 2
        return center, max(center - lo, hi - center)

    lower_coefficients = []
    lower_error = Fraction(0)
    for interval, (lo, hi) in zip(lower_coefficients_iv, bounds):
        center, error = rational_center_and_error(interval)
        lower_coefficients.append(center)
        lower_error += error * hi
    upper_coefficients = []
    upper_error = Fraction(0)
    for interval, (lo, hi) in zip(upper_coefficients_iv, bounds):
        center, error = rational_center_and_error(interval)
        upper_coefficients.append(center)
        upper_error += error * hi

    lower_linear, _ = _linear_extrema_box_slab(
        bounds, g, slab, tuple(lower_coefficients),
    )
    _, upper_linear = _linear_extrema_box_slab(
        bounds, g, slab, tuple(upper_coefficients),
    )
    lower_exact = lower_intercept_lo + lower_linear - lower_error
    upper_exact = upper_intercept_hi + upper_linear + upper_error
    return _outward_float_lower(lower_exact), _outward_float_upper(upper_exact)


def _witness_interval(point: tuple[Fraction, ...], ctx: Any) -> tuple[float, float]:
    value = ctx.mpf(0)
    for sign, coordinate in zip(_SIGNS, point):
        interval_coordinate = ctx.mpf(coordinate.numerator) / coordinate.denominator
        value += sign * ctx.ln(interval_coordinate)
    return _outward_float_lower(value.a), _outward_float_upper(value.b)


def interval_branch_bound_creutz_extrema(
    *,
    loop_mean_bounds: object,
    g_projection: object,
    projected_mean_interval: object,
    tolerance: object = Fraction(1, 1000),
    max_subdivisions: int = 20_000,
    precision_dps: int = 100,
    objective_bound: str = "natural",
) -> dict[str, Any]:
    """Enclose global Creutz-log extrema on a positive mean box intersected with a slab.

    The exact Fraction projection test is used only to reject infeasible cells.
    ``objective_bound='natural'`` uses monotone endpoint intervals;
    ``'affine_intersection'`` intersects them with tangent/secant affine bounds
    optimized exactly on the box/slab polytope. Both are sound. The final
    interval brackets both global extrema; subdivision-budget exits keep every
    feasible leaf cell in the returned ledger.
    """
    raw_boxes = np.asarray(loop_mean_bounds)
    raw_g = np.asarray(g_projection)
    raw_slab = np.asarray(projected_mean_interval)
    if (raw_boxes.dtype.kind not in "iuf" or np.iscomplexobj(raw_boxes)
            or raw_boxes.shape != (4, 2) or not np.isfinite(raw_boxes).all()):
        raise ValueError("loop_mean_bounds must be finite real shape (4,2)")
    if (raw_g.dtype.kind not in "iuf" or np.iscomplexobj(raw_g)
            or raw_g.shape != (4,) or not np.isfinite(raw_g).all()):
        raise ValueError("g_projection must be finite real shape (4,)")
    if (raw_slab.dtype.kind not in "iuf" or np.iscomplexobj(raw_slab)
            or raw_slab.shape != (2,) or not np.isfinite(raw_slab).all()):
        raise ValueError("projected_mean_interval must be finite real shape (2,)")
    if isinstance(max_subdivisions, bool) or not isinstance(max_subdivisions, int) or max_subdivisions < 0:
        raise ValueError("max_subdivisions must be an integer >= 0")
    if isinstance(precision_dps, bool) or not isinstance(precision_dps, int) or precision_dps < 50:
        raise ValueError("precision_dps must be an integer >= 50")
    if objective_bound not in {"natural", "affine_intersection"}:
        raise ValueError("objective_bound must be 'natural' or 'affine_intersection'")

    tol = _as_fraction(tolerance, "tolerance")
    if tol <= 0:
        raise ValueError("tolerance must be positive")
    boxes_float = raw_boxes.astype(np.float64, copy=False)
    g_float = raw_g.astype(np.float64, copy=False)
    slab_float = raw_slab.astype(np.float64, copy=False)
    if np.any(boxes_float[:, 1] < boxes_float[:, 0]):
        raise ValueError("each loop mean upper bound must be >= its lower bound")
    if slab_float[1] < slab_float[0]:
        raise ValueError("projected interval upper must be >= lower")
    if not np.all(g_float * np.asarray(_SIGNS) > 0):
        raise ValueError("each projection coefficient must have the Creutz sign")
    if np.any(boxes_float[:, 0] <= 0):
        return {
            "status": "ABSTAIN_NONPOSITIVE_MEAN_LCB",
            "extrema_interval": None,
            "leaf_cells": [],
            "subdivisions": 0,
        }

    root_bounds = tuple(
        (_as_fraction(row[0], "mean_lower"), _as_fraction(row[1], "mean_upper"))
        for row in boxes_float
    )
    g = tuple(_as_fraction(value, "g_projection") for value in g_float)
    slab = tuple(_as_fraction(value, "projection_endpoint") for value in slab_float)
    from mpmath.ctx_iv import MPIntervalContext

    ctx = MPIntervalContext()
    ctx.dps = precision_dps

    def make_cell(bounds: tuple[tuple[Fraction, Fraction], ...], cell_id: int) -> dict[str, Any] | None:
        bounds = _tighten_to_slab(bounds, g, slab)
        if bounds is None:
            return None
        witness = _feasible_witness(bounds, g, slab)
        if witness is None:
            return None
        lower, upper = _objective_interval(bounds, ctx)
        if objective_bound == "affine_intersection":
            affine_lower, affine_upper = _affine_concavity_objective_interval(
                bounds, g, slab, ctx,
            )
            lower = max(lower, affine_lower)
            upper = min(upper, affine_upper)
            if lower > upper:
                raise ArithmeticError("natural and affine objective enclosures do not intersect")
        witness_lower, witness_upper = _witness_interval(witness, ctx)
        return {
            "cell_id": cell_id,
            "bounds": bounds,
            "objective_lower": lower,
            "objective_upper": upper,
            "witness": witness,
            "witness_lower": witness_lower,
            "witness_upper": witness_upper,
        }

    root_cell = make_cell(root_bounds, 0)
    if root_cell is None:
        return {
            "status": "ABSTAIN_EMPTY_BOX_PROJECTION_INTERSECTION",
            "extrema_interval": None,
            "leaf_cells": [],
            "subdivisions": 0,
            "pruned_infeasible_cells": 1,
        }
    leaves = {0: root_cell}
    witnesses = [root_cell]
    split_events = []
    next_id = 1
    subdivisions = 0
    pruned_infeasible = 0
    root_widths = tuple(hi - lo for lo, hi in root_bounds)

    def current_bounds() -> tuple[float, float, float, float]:
        global_min_lower = min(cell["objective_lower"] for cell in leaves.values())
        min_witness_upper = min(cell["witness_upper"] for cell in witnesses)
        max_witness_lower = max(cell["witness_lower"] for cell in witnesses)
        global_max_upper = max(cell["objective_upper"] for cell in leaves.values())
        return global_min_lower, min_witness_upper, max_witness_lower, global_max_upper

    def exact_gap(upper: float, lower: float) -> Fraction:
        return Fraction.from_float(upper) - Fraction.from_float(lower)

    converged = False
    stop_reason = "subdivision_budget"
    while True:
        min_lower, min_upper, max_lower, max_upper = current_bounds()
        min_gap = exact_gap(min_upper, min_lower)
        max_gap = exact_gap(max_upper, max_lower)
        if min_gap <= tol and max_gap <= tol:
            converged = True
            stop_reason = "tolerance"
            break
        if subdivisions >= max_subdivisions:
            break

        refine_min = min_gap >= max_gap
        if refine_min:
            parent = min(leaves.values(), key=lambda cell: cell["objective_lower"])
        else:
            parent = max(leaves.values(), key=lambda cell: cell["objective_upper"])
        bounds = parent["bounds"]
        splittable = [
            index for index, ((lo, hi), total_width) in enumerate(zip(bounds, root_widths))
            if hi > lo and total_width > 0
        ]
        if not splittable:
            stop_reason = "numeric_or_interval_floor"
            break
        axis = max(splittable, key=lambda index:
                   (bounds[index][1] - bounds[index][0]) / root_widths[index])
        midpoint = (bounds[axis][0] + bounds[axis][1]) / 2
        child_bounds = []
        left = list(bounds)
        right = list(bounds)
        left[axis] = (bounds[axis][0], midpoint)
        right[axis] = (midpoint, bounds[axis][1])
        child_bounds.extend((tuple(left), tuple(right)))
        del leaves[parent["cell_id"]]
        children = []
        for child_box in child_bounds:
            child = make_cell(child_box, next_id)
            next_id += 1
            if child is None:
                pruned_infeasible += 1
                children.append({
                    "status": "PRUNED_EXACT_PROJECTION_DISJOINT",
                    "mean_bounds": [[str(lo), str(hi)] for lo, hi in child_box],
                })
            else:
                leaves[child["cell_id"]] = child
                witnesses.append(child)
                children.append({
                    "status": "RETAINED",
                    "cell_id": child["cell_id"],
                    "raw_mean_bounds": [[str(lo), str(hi)] for lo, hi in child_box],
                    "effective_mean_bounds": [[str(lo), str(hi)]
                                              for lo, hi in child["bounds"]],
                })
        split_events.append({
            "parent_cell_id": parent["cell_id"],
            "axis": axis,
            "midpoint": str(midpoint),
            "parent_bounds": [[str(lo), str(hi)] for lo, hi in bounds],
            "children": children,
        })
        subdivisions += 1

    min_lower, min_upper, max_lower, max_upper = current_bounds()
    min_witness = min(witnesses, key=lambda cell: cell["witness_upper"])
    max_witness = max(witnesses, key=lambda cell: cell["witness_lower"])
    output_cells = []
    for cell in sorted(leaves.values(), key=lambda row: row["cell_id"]):
        projection_lo, projection_hi = _projection_range(cell["bounds"], g)
        output_cells.append({
            "cell_id": cell["cell_id"],
            "mean_bounds": [[str(lo), str(hi)] for lo, hi in cell["bounds"]],
            "projection_range": [str(projection_lo), str(projection_hi)],
            "objective_interval": [cell["objective_lower"], cell["objective_upper"]],
            "feasible_witness": [str(value) for value in cell["witness"]],
        })
    return {
        "status": "CONDITIONAL_INTERVAL_BNB_EXTREMA" if converged else "ABSTAIN_SUBDIVISION_BUDGET",
        "stop_reason": stop_reason,
        "extrema_interval": [min_lower, max_upper],
        "minimum_extremum_bracket": [min_lower, min_upper],
        "maximum_extremum_bracket": [max_lower, max_upper],
        "minimum_witness": {
            "cell_id": min_witness["cell_id"],
            "mean": [str(value) for value in min_witness["witness"]],
            "objective_interval": [min_witness["witness_lower"],
                                   min_witness["witness_upper"]],
        },
        "maximum_witness": {
            "cell_id": max_witness["cell_id"],
            "mean": [str(value) for value in max_witness["witness"]],
            "objective_interval": [max_witness["witness_lower"],
                                   max_witness["witness_upper"]],
        },
        "input_mean_bounds": [[str(lo), str(hi)] for lo, hi in root_bounds],
        "g_projection": [str(value) for value in g],
        "projected_mean_interval": [str(value) for value in slab],
        "tolerance": str(tol),
        "subdivisions": subdivisions,
        "max_subdivisions": max_subdivisions,
        "pruned_infeasible_cells": pruned_infeasible,
        "retained_leaf_count": len(output_cells),
        "objective_bound": objective_bound,
        "leaf_cells": output_cells,
        "split_events": split_events,
        "arithmetic": "exact dyadic/Fraction slab feasibility and bisection; mpmath.iv natural signed-log enclosure; optional mpmath.iv tangent/secant affine enclosure with exact rational box/slab linear extrema; outward binary64 endpoints",
        "scope": "stored float means/projection interpreted as exact dyadics; positive four-mean box intersected with fixed linear slab",
    }
