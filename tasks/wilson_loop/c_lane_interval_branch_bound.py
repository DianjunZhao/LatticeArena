"""Independent interval branch-and-bound check for C-lane box/slab extrema.

This verifier does not enumerate active faces or solve KKT equations. It
bisects rational mean boxes, prunes only boxes whose exact linear projection
range misses the slab, and encloses the signed log objective with interval
arithmetic. Remaining feasible boxes are retained in the result.
"""
from __future__ import annotations

from fractions import Fraction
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
) -> dict[str, Any]:
    """Enclose global Creutz-log extrema on a positive mean box intersected with a slab.

    The exact Fraction projection test is used only to reject infeasible cells.
    The natural signed-log interval bound may be loose, but it is sound. The
    final interval brackets both global extrema; subdivision-budget exits keep
    every feasible leaf cell in the returned ledger.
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
        "leaf_cells": output_cells,
        "split_events": split_events,
        "arithmetic": "exact dyadic/Fraction slab feasibility and bisection; mpmath.iv natural signed-log enclosure; outward binary64 endpoints",
        "scope": "stored float means/projection interpreted as exact dyadics; positive four-mean box intersected with fixed linear slab",
    }
