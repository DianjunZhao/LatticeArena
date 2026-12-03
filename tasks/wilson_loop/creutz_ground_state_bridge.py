"""Conditional log-residual envelope linking finite-T Creutz to ground-state force."""
from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from decimal import Decimal, InvalidOperation
from fractions import Fraction
from itertools import combinations, permutations
from typing import Any

from core.numerics import as_finite_real


def _exact_fraction(value: Any, *, name: str) -> Fraction:
    """Parse an exact rational; Python floats mean their exact binary64 value."""
    if isinstance(value, bool):
        raise ValueError(f"{name} must be a finite rational, not bool")
    if isinstance(value, Fraction):
        return value
    if isinstance(value, int):
        return Fraction(value)
    if isinstance(value, float):
        if not math.isfinite(value):
            raise ValueError(f"{name} must be finite")
        return Fraction.from_float(value)
    if isinstance(value, Decimal):
        if not value.is_finite():
            raise ValueError(f"{name} must be finite")
        return Fraction(value)
    if isinstance(value, str):
        text = value.strip()
        try:
            if "/" in text:
                return Fraction(text)
            decimal = Decimal(text)
            if not decimal.is_finite():
                raise ValueError(f"{name} must be finite")
            return Fraction(decimal)
        except (InvalidOperation, ZeroDivisionError) as exc:
            raise ValueError(f"{name} must be an exact decimal or fraction") from exc
    raise TypeError(f"{name} must be int, float, Decimal, Fraction, or str")


def _fraction_json(value: Fraction) -> dict[str, int]:
    return {"numerator": value.numerator, "denominator": value.denominator}


def _fraction_text(value: Fraction) -> str:
    return str(value.numerator) if value.denominator == 1 else f"{value.numerator}/{value.denominator}"


def _fraction_outward_float(value: Fraction, *, lower: bool) -> float:
    """Convert an exact endpoint to binary64 in the requested outward direction."""
    try:
        nearest = float(value)
    except OverflowError as exc:
        raise ArithmeticError("exact rational endpoint is outside finite binary64 range") from exc
    if not math.isfinite(nearest):
        raise ArithmeticError("exact rational endpoint is outside finite binary64 range")
    represented = Fraction.from_float(nearest)
    if lower and represented > value:
        nearest = math.nextafter(nearest, -math.inf)
    elif not lower and represented < value:
        nearest = math.nextafter(nearest, math.inf)
    return nearest


def _solve_fraction_square(matrix: Sequence[Sequence[Fraction]],
                           rhs: Sequence[Fraction]) -> tuple[Fraction, ...] | None:
    """Exact Gauss-Jordan solve; return None for singular active-row choices."""
    size = len(rhs)
    augmented = [list(matrix[row]) + [rhs[row]] for row in range(size)]
    for column in range(size):
        pivot = next((row for row in range(column, size)
                      if augmented[row][column] != 0), None)
        if pivot is None:
            return None
        augmented[column], augmented[pivot] = augmented[pivot], augmented[column]
        divisor = augmented[column][column]
        augmented[column] = [entry / divisor for entry in augmented[column]]
        for row in range(size):
            if row == column:
                continue
            factor = augmented[row][column]
            if factor:
                augmented[row] = [
                    left - factor * right
                    for left, right in zip(augmented[row], augmented[column])
                ]
    return tuple(augmented[row][-1] for row in range(size))


def _solve_fraction_linear_system(matrix: Sequence[Sequence[Fraction]],
                                  rhs: Sequence[Fraction]
                                  ) -> tuple[Fraction, ...] | None:
    """Return one exact solution to a possibly singular square system."""
    size = len(rhs)
    augmented = [list(matrix[row]) + [rhs[row]] for row in range(size)]
    pivot_columns: list[int] = []
    pivot_row = 0
    for column in range(size):
        selected = next((row for row in range(pivot_row, size)
                         if augmented[row][column] != 0), None)
        if selected is None:
            continue
        augmented[pivot_row], augmented[selected] = (
            augmented[selected], augmented[pivot_row]
        )
        divisor = augmented[pivot_row][column]
        augmented[pivot_row] = [value / divisor for value in augmented[pivot_row]]
        for row in range(size):
            if row == pivot_row:
                continue
            factor = augmented[row][column]
            if factor:
                augmented[row] = [
                    left - factor * right
                    for left, right in zip(augmented[row], augmented[pivot_row])
                ]
        pivot_columns.append(column)
        pivot_row += 1
        if pivot_row == size:
            break
    for row in range(pivot_row, size):
        if all(augmented[row][column] == 0 for column in range(size)) \
                and augmented[row][-1] != 0:
            return None
    solution = [Fraction(0) for _ in range(size)]
    for row, column in enumerate(pivot_columns):
        solution[column] = augmented[row][-1]
    return tuple(solution)


def _fraction_nullspace_basis(
    matrix: Sequence[Sequence[Fraction]],
) -> tuple[tuple[Fraction, ...], ...]:
    """Return an exact rational basis for the null space of a square matrix."""
    size = len(matrix)
    reduced = [list(row) for row in matrix]
    pivot_columns: list[int] = []
    pivot_row = 0
    for column in range(size):
        selected = next((row for row in range(pivot_row, size)
                         if reduced[row][column] != 0), None)
        if selected is None:
            continue
        reduced[pivot_row], reduced[selected] = reduced[selected], reduced[pivot_row]
        divisor = reduced[pivot_row][column]
        reduced[pivot_row] = [value / divisor for value in reduced[pivot_row]]
        for row in range(size):
            if row == pivot_row:
                continue
            factor = reduced[row][column]
            if factor:
                reduced[row] = [
                    left - factor * right
                    for left, right in zip(reduced[row], reduced[pivot_row])
                ]
        pivot_columns.append(column)
        pivot_row += 1
        if pivot_row == size:
            break
    free_columns = [column for column in range(size) if column not in pivot_columns]
    basis: list[tuple[Fraction, ...]] = []
    for free_column in free_columns:
        vector = [Fraction(0) for _ in range(size)]
        vector[free_column] = Fraction(1)
        for row, pivot_column in enumerate(pivot_columns):
            vector[pivot_column] = -reduced[row][free_column]
        basis.append(tuple(vector))
    return tuple(basis)


def _canonical_support_direction(
    values: Sequence[Fraction],
) -> tuple[Fraction, ...]:
    """Normalize a rational direction up to nonzero scale and sign."""
    common_denominator = math.lcm(*(value.denominator for value in values))
    integers = [value.numerator * (common_denominator // value.denominator)
                for value in values]
    divisor = math.gcd(*(abs(value) for value in integers))
    if divisor == 0:
        raise ValueError("support direction must be nonzero")
    primitive = [value // divisor for value in integers]
    first_nonzero = next(value for value in primitive if value)
    if first_nonzero < 0:
        primitive = [-value for value in primitive]
    return tuple(Fraction(value) for value in primitive)


def _ellipsoid_point_separation(
    displacement: Sequence[Fraction],
    shape: Sequence[Sequence[Fraction]],
) -> tuple[Fraction | None, tuple[Fraction, ...] | None, str | None]:
    """Classify a point and return an exact support separator when outside."""
    solution = _solve_fraction_linear_system(shape, displacement)
    if solution is None:
        for null_direction in _fraction_nullspace_basis(shape):
            projection = sum((a * b for a, b in zip(null_direction, displacement)),
                             Fraction(0))
            if projection != 0:
                return None, null_direction, "outside_ellipsoid_range"
        raise ArithmeticError("inconsistent exact solve had no null-space separator")
    quadratic_form = sum((a * b for a, b in zip(displacement, solution)), Fraction(0))
    if quadratic_form < 0:
        raise ArithmeticError("PSD ellipsoid produced a negative exact quadratic form")
    if quadratic_form <= 1:
        return quadratic_form, None, None
    # In direction Q^-1 x, the candidate projection is x^T Q^-1 x,
    # whereas the ellipsoid support is sqrt(x^T Q^-1 x).
    for precision_bits in (192, 256, 384, 512, 768, 1024):
        radius_upper = _sqrt_fraction_bracket(
            quadratic_form, precision_bits=precision_bits,
        )[1]
        if quadratic_form > radius_upper:
            return quadratic_form, solution, "outside_ellipsoid"
    return quadratic_form, None, "separation_below_support_rounding"


def refine_ellipsoid_polytope_creutz_stencil_extrema(
    center: Sequence[Any],
    shape_matrix: Sequence[Sequence[Any]],
    delta_intervals: Sequence[Sequence[Any]],
    *,
    constraints: Sequence[Mapping[str, Any]] = (),
    support_directions: Sequence[Sequence[Any]] = (),
    feasibility_witness: Sequence[Any] | None = None,
    max_rounds: int = 8,
    gap_tolerance: Any = "0",
    line_search_bits: int = 96,
) -> dict[str, Any]:
    """Tighten an ellipsoid-box-slab outer LP using exact separating supports.

    Each round checks the exact centroid of each current objective face against
    the ellipsoid. An outside point supplies a rational separating direction:
    ``Q^-1 (x-mu)`` for a point in the ellipsoid range, or an exact null-space
    direction otherwise. A feasible witness and the extremal vertex also give
    a rational feasible point by exact bisection along their convex segment.
    The returned outer interval is valid even when the round or halfspace budget
    stops before ``gap_tolerance`` is reached.
    """
    if (isinstance(max_rounds, bool) or not isinstance(max_rounds, int)
            or not 0 <= max_rounds <= 16):
        raise ValueError("max_rounds must be an integer in [0, 16]")
    if (isinstance(line_search_bits, bool) or not isinstance(line_search_bits, int)
            or not 8 <= line_search_bits <= 256):
        raise ValueError("line_search_bits must be an integer in [8, 256]")
    if isinstance(constraints, (str, bytes)) or len(constraints) > 8:
        raise ValueError("constraints must contain at most eight two-sided slabs")
    tolerance = _exact_fraction(gap_tolerance, name="gap_tolerance")
    if tolerance < 0:
        raise ValueError("gap_tolerance must be nonnegative")

    objective = (Fraction(1), Fraction(-1), Fraction(-1), Fraction(1))
    raw_directions: Sequence[Sequence[Any]] = support_directions or (objective,)
    if isinstance(raw_directions, (str, bytes)) or not raw_directions:
        raise ValueError("support_directions must be a nonempty sequence")
    directions: list[tuple[Fraction, ...]] = []
    for index, raw in enumerate(raw_directions):
        if isinstance(raw, (str, bytes)) or len(raw) != 4:
            raise ValueError(f"support_directions[{index}] must contain four entries")
        exact = tuple(_exact_fraction(value, name=f"support_directions[{index}]")
                      for value in raw)
        canonical = _canonical_support_direction(exact)
        if canonical not in directions:
            directions.append(canonical)
    initial_direction_count = len(directions)
    direction_capacity = 16 - len(constraints)
    if len(directions) > direction_capacity:
        raise ValueError("initial support directions exceed the 40-halfspace budget")

    mu = tuple(_exact_fraction(value, name=f"center[{index}]")
               for index, value in enumerate(center))
    shape = tuple(tuple(_exact_fraction(value,
                                        name=f"shape_matrix[{row}][{column}]")
                        for column, value in enumerate(row_values))
                  for row, row_values in enumerate(shape_matrix))
    witness = None
    if feasibility_witness is not None:
        if isinstance(feasibility_witness, (str, bytes)) or len(feasibility_witness) != 4:
            raise ValueError("feasibility_witness must contain four coordinates")
        witness = tuple(_exact_fraction(value, name=f"feasibility_witness[{index}]")
                        for index, value in enumerate(feasibility_witness))

    generated: list[dict[str, Any]] = []
    round_summaries: list[dict[str, Any]] = []
    anchor_points: list[tuple[Fraction, ...]] = []
    if witness is not None:
        anchor_points.append(witness)
    status = "ROUND_BUDGET_EXHAUSTED"
    outer_result: dict[str, Any]
    lower_gap: Fraction | None = None
    upper_gap: Fraction | None = None
    feasible_min: Fraction | None = None
    feasible_max: Fraction | None = None
    rounds_used = 0

    for round_index in range(max_rounds + 1):
        outer_result = exact_ellipsoid_polytope_creutz_stencil_extrema(
            center, shape_matrix, delta_intervals,
            constraints=constraints,
            support_directions=directions,
            feasibility_witness=feasibility_witness,
            collect_objective_face_vertices=True,
        )
        rounds_used = round_index + 1
        if outer_result["status"] == "ABSTAIN_EMPTY_OUTER_POLYTOPE":
            status = "EMPTY_OUTER_POLYTOPE"
            break
        outer_lower, outer_upper = (
            _exact_fraction(value, name="outer endpoint")
            for value in outer_result["exact_interval_text"]
        )
        separator_candidates: dict[tuple[Fraction, ...], dict[str, Any]] = {}
        line_search_done: set[str] = set()
        face_candidates: list[tuple[str, tuple[Fraction, ...], int]] = []
        for side, field in (
                ("lower", "minimum_outer_face_witnesses_exact"),
                ("upper", "maximum_outer_face_witnesses_exact")):
            face = outer_result[field]
            if not face:
                continue
            exact_face = [
                tuple(_exact_fraction(value, name=f"{side} face vertex")
                      for value in raw_point)
                for raw_point in face
            ]
            centroid = tuple(
                sum((point[index] for point in exact_face), Fraction(0))
                / len(exact_face)
                for index in range(4)
            )
            face_candidates.append((side, centroid, len(exact_face)))
        for side, point, face_vertex_count in face_candidates:
            displacement = tuple(point[index] - mu[index] for index in range(4))
            qform, separator, separation_kind = _ellipsoid_point_separation(
                displacement, shape,
            )
            if separator is None and separation_kind is None:
                anchor_points.append(point)
            elif anchor_points and side not in line_search_done:
                line_search_done.add(side)
                # The segment stays inside the box and every affine slab by
                # convexity. Bisection retains only exact ellipsoid-feasible points.
                anchor = anchor_points[0]
                anchor_displacement = tuple(anchor[index] - mu[index]
                                            for index in range(4))
                anchor_qform, _, anchor_issue = _ellipsoid_point_separation(
                    anchor_displacement, shape,
                )
                if anchor_issue is not None or anchor_qform is None or anchor_qform > 1:
                    raise ArithmeticError("stored feasible anchor failed exact ellipsoid check")
                low, high = Fraction(0), Fraction(1)
                for _ in range(line_search_bits):
                    fraction = (low + high) / 2
                    trial = tuple(anchor[index] + fraction * (point[index] - anchor[index])
                                  for index in range(4))
                    trial_displacement = tuple(trial[index] - mu[index]
                                               for index in range(4))
                    trial_qform, _, trial_issue = _ellipsoid_point_separation(
                        trial_displacement, shape,
                    )
                    if trial_issue is None and trial_qform is not None and trial_qform <= 1:
                        low = fraction
                    else:
                        high = fraction
                feasible_point = tuple(
                    anchor[index] + low * (point[index] - anchor[index])
                    for index in range(4)
                )
                anchor_points.append(feasible_point)

            if separator is not None:
                canonical = _canonical_support_direction(separator)
                if canonical not in directions:
                    projection = sum(
                        (canonical[index] * displacement[index]
                         for index in range(4)), Fraction(0),
                    )
                    support_squared = sum(
                        (canonical[row] * shape[row][column] * canonical[column]
                         for row in range(4) for column in range(4)),
                        Fraction(0),
                    )
                    margin = Fraction(-1)
                    support_radius = Fraction(0)
                    for precision_bits in (192, 256, 384, 512, 768, 1024):
                        support_radius = _sqrt_fraction_bracket(
                            support_squared, precision_bits=precision_bits,
                        )[1]
                        margin = abs(projection) - support_radius
                        if margin > 0:
                            break
                    if margin <= 0:
                        raise ArithmeticError("exact ellipsoid separator is not strict")
                    euclidean_norm_squared = sum(
                        (value * value for value in canonical), Fraction(0),
                    )
                    normalized_margin_squared = (
                        margin * margin / euclidean_norm_squared
                    )
                    if canonical not in separator_candidates:
                        separator_candidates[canonical] = {
                            "round": round_index,
                            "side": side,
                            "objective_face_vertex_count": face_vertex_count,
                            "direction_exact": [_fraction_text(value) for value in canonical],
                            "separation_kind": separation_kind,
                            "quadratic_form_exact": (
                                _fraction_text(qform) if qform is not None else None
                            ),
                            "separation_margin_exact": _fraction_text(margin),
                            "normalized_separation_distance_squared_exact": (
                                _fraction_text(normalized_margin_squared)
                            ),
                        }

        feasible_objectives = [
            sum((objective[index] * point[index] for index in range(4)), Fraction(0))
            for point in anchor_points
        ]
        if feasible_objectives:
            feasible_min, feasible_max = min(feasible_objectives), max(feasible_objectives)
            lower_gap = feasible_min - outer_lower
            upper_gap = outer_upper - feasible_max
            if lower_gap < 0 or upper_gap < 0:
                raise ArithmeticError("feasible objective witness falls outside outer LP interval")
        else:
            feasible_min = feasible_max = lower_gap = upper_gap = None
        round_summaries.append({
            "round": round_index,
            "support_direction_count": len(directions),
            "basis_combinations_examined": outer_result["basis_combinations_examined"],
            "objective_face_candidate_count": len(face_candidates),
            "objective_face_vertex_count": sum(
                face_vertex_count for _, _, face_vertex_count in face_candidates
            ),
            "distinct_separator_candidate_count": len(separator_candidates),
            "outer_interval_exact": [_fraction_text(outer_lower), _fraction_text(outer_upper)],
            "inner_feasible_objective_range_exact": (
                [_fraction_text(feasible_min), _fraction_text(feasible_max)]
                if feasible_min is not None and feasible_max is not None else None
            ),
            "lower_gap_exact": _fraction_text(lower_gap) if lower_gap is not None else None,
            "upper_gap_exact": _fraction_text(upper_gap) if upper_gap is not None else None,
        })
        if (lower_gap is not None and upper_gap is not None
                and lower_gap <= tolerance and upper_gap <= tolerance):
            status = "TOLERANCE_MET"
            break
        if not separator_candidates:
            status = (
                "DIRECTION_BUDGET_EXHAUSTED"
                if len(directions) >= direction_capacity else "SEPARATION_STALLED"
            )
            break
        remaining_capacity = direction_capacity - len(directions)
        if remaining_capacity <= 0:
            status = "DIRECTION_BUDGET_EXHAUSTED"
            break
        if round_index == max_rounds:
            status = "ROUND_BUDGET_EXHAUSTED"
            break
        ranked_candidates = sorted(
            separator_candidates.items(),
            key=lambda item: (_exact_fraction(
                item[1]["normalized_separation_distance_squared_exact"],
                name="normalized separation distance squared"),
                item[0]),
        )
        selected = ranked_candidates[:remaining_capacity]
        directions.extend(direction for direction, _ in selected)
        generated.extend(record for _, record in selected)

    internal_vertex_fields = {
        "minimum_outer_face_witnesses_exact",
        "maximum_outer_face_witnesses_exact",
    }
    public_outer_result = {
        key: value for key, value in outer_result.items()
        if key not in internal_vertex_fields
    }
    return {
        **public_outer_result,
        "adaptive_refinement": {
            "status": status,
            "tolerance_met": status == "TOLERANCE_MET",
            "max_rounds": max_rounds,
            "rounds_used": rounds_used,
            "line_search_bits": line_search_bits,
            "gap_tolerance_exact": _fraction_text(tolerance),
            "support_direction_count_initial": initial_direction_count,
            "support_direction_count_final": len(directions),
            "support_directions_final_exact": [
                [_fraction_text(value) for value in direction] for direction in directions
            ],
            "generated_separators": generated,
            "rounds": round_summaries,
            "lower_gap_exact": _fraction_text(lower_gap) if lower_gap is not None else None,
            "upper_gap_exact": _fraction_text(upper_gap) if upper_gap is not None else None,
            "inner_feasible_objective_range_exact": (
                [_fraction_text(feasible_min), _fraction_text(feasible_max)]
                if feasible_min is not None and feasible_max is not None else None
            ),
            "interpretation": (
                "Every generated halfspace is an outward ellipsoid support cut; the "
                "current exact outer interval remains valid when refinement stops. "
                "The reported inner points prove geometry feasibility only, not source "
                "identity, coverage, or a physical result."
            ),
        },
    }


def exact_joint_creutz_stencil_extrema(
    delta_intervals: Sequence[Sequence[Any]],
    *,
    constraints: Sequence[Mapping[str, Any]] = (),
) -> dict[str, Any]:
    """Optimize (+,-,-,+) over a bounded four-dimensional rational polytope.

    Each constraint is a mapping with ``coefficients`` (four entries),
    ``lower``, and ``upper``, representing lower <= a.delta <= upper. At most
    eight such two-sided slabs are accepted. Floats are interpreted as their
    exact dyadic binary64 values; decimal strings and Decimal inputs retain
    exact decimal meaning. The routine certifies only the supplied polytope,
    not the source, physical meaning, or simultaneous coverage of its bounds.
    """
    if isinstance(delta_intervals, (str, bytes)) or len(delta_intervals) != 4:
        raise ValueError("delta_intervals must contain four closed intervals")
    box: list[tuple[Fraction, Fraction]] = []
    for index, pair in enumerate(delta_intervals):
        if isinstance(pair, (str, bytes)) or len(pair) != 2:
            raise ValueError(f"delta_intervals[{index}] must contain lower and upper")
        lower = _exact_fraction(pair[0], name=f"delta_intervals[{index}].lower")
        upper = _exact_fraction(pair[1], name=f"delta_intervals[{index}].upper")
        if lower > upper:
            raise ValueError(f"delta_intervals[{index}] lower exceeds upper")
        box.append((lower, upper))
    if isinstance(constraints, (str, bytes)) or len(constraints) > 8:
        raise ValueError("constraints must contain at most eight two-sided slabs")

    # Each row is an exact half-space a.delta <= b. Retain zero-width box and
    # slab faces: they encode valid lower-dimensional and singleton polytopes.
    halfspaces: list[tuple[tuple[Fraction, ...], Fraction]] = []
    for index, (lower, upper) in enumerate(box):
        unit = tuple(Fraction(int(column == index)) for column in range(4))
        halfspaces.append((unit, upper))
        halfspaces.append((tuple(-value for value in unit), -lower))
    normalized_constraints: list[dict[str, Any]] = []
    for index, constraint in enumerate(constraints):
        if not isinstance(constraint, Mapping):
            raise ValueError(f"constraints[{index}] must be a mapping")
        if set(constraint) != {"coefficients", "lower", "upper"}:
            raise ValueError(
                f"constraints[{index}] must have only coefficients, lower, upper"
            )
        raw_coefficients = constraint["coefficients"]
        if isinstance(raw_coefficients, (str, bytes)) or len(raw_coefficients) != 4:
            raise ValueError(f"constraints[{index}].coefficients must contain four entries")
        coefficients = tuple(
            _exact_fraction(value, name=f"constraints[{index}].coefficients[{column}]")
            for column, value in enumerate(raw_coefficients)
        )
        lower = _exact_fraction(constraint["lower"], name=f"constraints[{index}].lower")
        upper = _exact_fraction(constraint["upper"], name=f"constraints[{index}].upper")
        if lower > upper:
            raise ValueError(f"constraints[{index}] lower exceeds upper")
        halfspaces.append((coefficients, upper))
        halfspaces.append((tuple(-value for value in coefficients), -lower))
        normalized_constraints.append({
            "coefficients": [_fraction_text(value) for value in coefficients],
            "lower": _fraction_text(lower),
            "upper": _fraction_text(upper),
        })

    # A nonempty compact polytope always has an extreme point, including when
    # it lies in a lower-dimensional affine subspace. At every such point the
    # active normals span R^4, so one nonsingular four-row subset represents it.
    vertices: set[tuple[Fraction, ...]] = set()
    for active_rows in combinations(range(len(halfspaces)), 4):
        matrix = [halfspaces[row][0] for row in active_rows]
        rhs = [halfspaces[row][1] for row in active_rows]
        point = _solve_fraction_square(matrix, rhs)
        if point is None:
            continue
        if all(sum(coefficient * coordinate
                   for coefficient, coordinate in zip(row, point)) <= bound
               for row, bound in halfspaces):
            vertices.add(point)

    if not vertices:
        return {
            "schema": "wilson-exact-joint-creutz-stencil-lp-v1",
            "status": "ABSTAIN_EMPTY_JOINT_LOG_RESIDUAL_SET",
            "physical_score": None,
            "delta_intervals_exact": [[_fraction_text(lo), _fraction_text(hi)]
                                      for lo, hi in box],
            "constraints_exact": normalized_constraints,
            "objective_coefficients": [1, -1, -1, 1],
            "exact_interval": None,
            "outward_float_interval": None,
            "minimum_witness_exact": None,
            "maximum_witness_exact": None,
            "feasible_vertex_count": 0,
            "basis_combinations_examined": math.comb(len(halfspaces), 4),
            "float_output_status": "NO_INTERVAL_EMPTY_FEASIBLE_SET",
            "interpretation": (
                "The exact rational constraints have empty intersection with the box; "
                "no joint interval is returned. This is not evidence that any supplied "
                "receipt is physically valid."
            ),
        }

    objective = (Fraction(1), Fraction(-1), Fraction(-1), Fraction(1))
    objective_values = {
        point: sum(coefficient * coordinate
                   for coefficient, coordinate in zip(objective, point))
        for point in vertices
    }
    minimum_point = min(vertices, key=objective_values.__getitem__)
    maximum_point = max(vertices, key=objective_values.__getitem__)
    minimum = objective_values[minimum_point]
    maximum = objective_values[maximum_point]
    try:
        outward_float_interval = [
            _fraction_outward_float(minimum, lower=True),
            _fraction_outward_float(maximum, lower=False),
        ]
        float_output_status = "OUTWARD_BINARY64_AVAILABLE"
    except ArithmeticError:
        outward_float_interval = None
        float_output_status = "EXACT_RATIONAL_ONLY_OUTSIDE_FINITE_BINARY64"
    return {
        "schema": "wilson-exact-joint-creutz-stencil-lp-v1",
        "status": "CONDITIONAL_NOT_CERTIFIED",
        "physical_score": None,
        "delta_intervals_exact": [[_fraction_text(lo), _fraction_text(hi)]
                                  for lo, hi in box],
        "constraints_exact": normalized_constraints,
        "objective_coefficients": [1, -1, -1, 1],
        "exact_interval": [_fraction_json(minimum), _fraction_json(maximum)],
        "outward_float_interval": outward_float_interval,
        "minimum_witness_exact": [_fraction_text(value) for value in minimum_point],
        "maximum_witness_exact": [_fraction_text(value) for value in maximum_point],
        "feasible_vertex_count": len(vertices),
        "basis_combinations_examined": math.comb(len(halfspaces), 4),
        "float_output_status": float_output_status,
        "interpretation": (
            "Exact extrema over the supplied closed rational polytope only. "
            "A joint producer/source receipt and simultaneous coverage proof are "
            "external prerequisites; no correlations or coverage are inferred here."
        ),
    }


def _determinant_fraction(matrix: Sequence[Sequence[Fraction]]) -> Fraction:
    """Small exact determinant used to validate all principal minors."""
    size = len(matrix)
    if size == 0:
        return Fraction(1)
    total = Fraction(0)
    for permutation in permutations(range(size)):
        inversions = sum(
            permutation[left] > permutation[right]
            for left in range(size) for right in range(left + 1, size)
        )
        term = Fraction(-1 if inversions % 2 else 1)
        for row, column in enumerate(permutation):
            term *= matrix[row][column]
        total += term
    return total


def _sqrt_fraction_bracket(value: Fraction, *, precision_bits: int = 192
                           ) -> tuple[Fraction, Fraction, bool]:
    """Return an exact dyadic lower/upper bracket for sqrt(value)."""
    if value < 0:
        raise ValueError("square-root input must be nonnegative")
    if value == 0:
        return Fraction(0), Fraction(0), True
    numerator, denominator = value.numerator, value.denominator
    exponent = numerator.bit_length() - denominator.bit_length()
    if ((numerator < (denominator << exponent)) if exponent >= 0
            else ((numerator << -exponent) < denominator)):
        exponent -= 1
    scale = precision_bits - exponent // 2
    if scale >= 0:
        scaled_numerator = numerator << (2 * scale)
        root = math.isqrt(scaled_numerator // denominator)
        exact = root * root * denominator == scaled_numerator
        divisor = 1 << scale
        return (Fraction(root, divisor),
                Fraction(root if exact else root + 1, divisor), exact)
    shift = -scale
    scaled_denominator = denominator << (2 * shift)
    root = math.isqrt(numerator // scaled_denominator)
    exact = root * root * scaled_denominator == numerator
    lower = Fraction(root << shift)
    upper = Fraction((root if exact else root + 1) << shift)
    return lower, upper, exact


def exact_ellipsoid_creutz_stencil_extrema(
    center: Sequence[Any],
    shape_matrix: Sequence[Sequence[Any]],
    *,
    intersect_intervals: Sequence[Sequence[Any]] = (),
) -> dict[str, Any]:
    """Bound the signed Creutz stencil over an exact rational ellipsoid.

    ``shape_matrix`` is Q in ``delta = center + Q**(1/2) z, ||z||_2 <= 1``;
    it is a shape matrix, not a covariance matrix. Any confidence multiplier
    must already be included in Q. The support interval is exact up to a
    certified dyadic bracket for ``sqrt(c.T @ Q @ c)``. Optional intervals
    are independently valid outer enclosures and can safely be intersected;
    their source, coverage, and joint validity are not checked here.
    """
    if isinstance(center, (str, bytes)) or len(center) != 4:
        raise ValueError("center must contain four entries")
    if isinstance(shape_matrix, (str, bytes)) or len(shape_matrix) != 4:
        raise ValueError("shape_matrix must be 4 by 4")
    mu = tuple(_exact_fraction(value, name=f"center[{index}]")
               for index, value in enumerate(center))
    matrix: list[tuple[Fraction, ...]] = []
    for row_index, row in enumerate(shape_matrix):
        if isinstance(row, (str, bytes)) or len(row) != 4:
            raise ValueError(f"shape_matrix[{row_index}] must contain four entries")
        matrix.append(tuple(
            _exact_fraction(value, name=f"shape_matrix[{row_index}][{column}]")
            for column, value in enumerate(row)
        ))
    if any(matrix[row][column] != matrix[column][row]
           for row in range(4) for column in range(4)):
        raise ValueError("shape_matrix must be exactly symmetric")

    # For a real symmetric matrix, nonnegative principal minors are necessary
    # and sufficient for positive semidefiniteness, including singular cases.
    principal_minors: list[Fraction] = []
    for size in range(1, 5):
        for indices in combinations(range(4), size):
            minor = [[matrix[row][column] for column in indices] for row in indices]
            determinant = _determinant_fraction(minor)
            principal_minors.append(determinant)
            if determinant < 0:
                raise ValueError("shape_matrix must be positive semidefinite")

    objective = (Fraction(1), Fraction(-1), Fraction(-1), Fraction(1))
    mean = sum((objective[index] * mu[index] for index in range(4)), Fraction(0))
    radius_squared = sum((objective[row] * matrix[row][column] * objective[column]
                          for row in range(4) for column in range(4)), Fraction(0))
    radius_lower, radius_upper, radius_exact = _sqrt_fraction_bracket(radius_squared)
    ellipsoid_outer = (mean - radius_upper, mean + radius_upper)

    outer_intervals: list[tuple[Fraction, Fraction]] = [ellipsoid_outer]
    for index, pair in enumerate(intersect_intervals):
        if isinstance(pair, (str, bytes)) or len(pair) != 2:
            raise ValueError(f"intersect_intervals[{index}] must contain two endpoints")
        lower = _exact_fraction(pair[0], name=f"intersect_intervals[{index}].lower")
        upper = _exact_fraction(pair[1], name=f"intersect_intervals[{index}].upper")
        if lower > upper:
            raise ValueError(f"intersect_intervals[{index}] lower exceeds upper")
        outer_intervals.append((lower, upper))
    combined = (max(interval[0] for interval in outer_intervals),
                min(interval[1] for interval in outer_intervals))
    has_intersection = combined[0] <= combined[1]
    combined_outward = None
    if has_intersection:
        try:
            combined_outward = [
                _fraction_outward_float(combined[0], lower=True),
                _fraction_outward_float(combined[1], lower=False),
            ]
        except ArithmeticError:
            combined_outward = None
    try:
        ellipsoid_outward = [
            _fraction_outward_float(ellipsoid_outer[0], lower=True),
            _fraction_outward_float(ellipsoid_outer[1], lower=False),
        ]
    except ArithmeticError:
        ellipsoid_outward = None
    return {
        "schema": "wilson-exact-ellipsoid-creutz-stencil-v1",
        "status": ("CONDITIONAL_NOT_CERTIFIED" if has_intersection
                   else "ABSTAIN_DISJOINT_OBJECTIVE_OUTERS"),
        "physical_score": None,
        "geometry": "delta = center + shape_matrix^(1/2) z, ||z||_2 <= 1",
        "shape_matrix_semantics": "exact rational ellipsoid shape; not covariance",
        "center_exact": [_fraction_text(value) for value in mu],
        "shape_matrix_exact": [[_fraction_text(value) for value in row]
                                for row in matrix],
        "principal_minor_count": len(principal_minors),
        "positive_semidefinite_exact": True,
        "objective_coefficients": [1, -1, -1, 1],
        "objective_center_exact": _fraction_text(mean),
        "support_radius_squared_exact": _fraction_text(radius_squared),
        "support_radius_exact_if_dyadic": (
            _fraction_text(radius_lower) if radius_exact else None
        ),
        "support_radius_dyadic_bracket_exact": [
            _fraction_text(radius_lower), _fraction_text(radius_upper),
        ],
        "ellipsoid_outer_interval_exact": [
            _fraction_text(ellipsoid_outer[0]), _fraction_text(ellipsoid_outer[1]),
        ],
        "ellipsoid_outer_interval_float": ellipsoid_outward,
        "intersected_outer_interval_exact": (
            [_fraction_text(combined[0]), _fraction_text(combined[1])]
            if has_intersection else None
        ),
        "intersected_outer_interval_float": combined_outward,
        "intersection_count": len(intersect_intervals),
        "intersection_feasibility_checked": False,
        "coverage_status": "NOT_ASSESSED",
        "interpretation": (
            "The ellipsoid support function is an exact conditional outer bound. "
            "Intersecting independently valid objective enclosures remains an "
            "outer bound, but does not prove the underlying sets intersect or "
            "establish their simultaneous coverage."
        ),
    }


def exact_ellipsoid_polytope_creutz_stencil_extrema(
    center: Sequence[Any],
    shape_matrix: Sequence[Sequence[Any]],
    delta_intervals: Sequence[Sequence[Any]],
    *,
    constraints: Sequence[Mapping[str, Any]] = (),
    support_directions: Sequence[Sequence[Any]] = (),
    feasibility_witness: Sequence[Any] | None = None,
    collect_objective_face_vertices: bool = False,
) -> dict[str, Any]:
    """Enclose an ellipsoid-box-slab intersection with rational support cuts.

    For each rational direction ``v``, the two cuts use a certified outward
    bracket on ``sqrt(v.T @ Q @ v)``. Their intersection with the supplied
    box and affine slabs is therefore a rational polytope containing the true
    ellipsoid intersection. Exact vertex enumeration bounds the signed Creutz
    stencil over that outer polytope. A supplied rational witness is checked
    exactly against the box, slabs, and ellipsoid; without one, non-emptiness
    remains unverified. This is a conditional geometry tool, not a coverage or
    source-validity certificate. When requested, all vertices on both objective
    faces are also returned for adaptive cut generation; they remain vertices
    of the outer polytope, not feasible ellipsoid points.
    """
    if not isinstance(collect_objective_face_vertices, bool):
        raise TypeError("collect_objective_face_vertices must be bool")
    base = exact_ellipsoid_creutz_stencil_extrema(center, shape_matrix)
    if isinstance(delta_intervals, (str, bytes)) or len(delta_intervals) != 4:
        raise ValueError("delta_intervals must contain four closed intervals")
    box: list[tuple[Fraction, Fraction]] = []
    for index, pair in enumerate(delta_intervals):
        if isinstance(pair, (str, bytes)) or len(pair) != 2:
            raise ValueError(f"delta_intervals[{index}] must contain lower and upper")
        lower = _exact_fraction(pair[0], name=f"delta_intervals[{index}].lower")
        upper = _exact_fraction(pair[1], name=f"delta_intervals[{index}].upper")
        if lower > upper:
            raise ValueError(f"delta_intervals[{index}] lower exceeds upper")
        box.append((lower, upper))

    mu = tuple(_exact_fraction(value, name=f"center[{index}]")
               for index, value in enumerate(center))
    shape = tuple(tuple(_exact_fraction(value,
                                        name=f"shape_matrix[{row}][{column}]")
                        for column, value in enumerate(row_values))
                  for row, row_values in enumerate(shape_matrix))
    if isinstance(constraints, (str, bytes)) or len(constraints) > 8:
        raise ValueError("constraints must contain at most eight two-sided slabs")
    normalized_constraints: list[tuple[tuple[Fraction, ...], Fraction, Fraction]] = []
    for index, constraint in enumerate(constraints):
        if not isinstance(constraint, Mapping) or set(constraint) != {
                "coefficients", "lower", "upper"}:
            raise ValueError(
                f"constraints[{index}] must contain coefficients, lower, upper"
            )
        raw = constraint["coefficients"]
        if isinstance(raw, (str, bytes)) or len(raw) != 4:
            raise ValueError(f"constraints[{index}].coefficients must contain four entries")
        coefficients = tuple(
            _exact_fraction(value, name=f"constraints[{index}].coefficients[{column}]")
            for column, value in enumerate(raw)
        )
        lower = _exact_fraction(constraint["lower"], name=f"constraints[{index}].lower")
        upper = _exact_fraction(constraint["upper"], name=f"constraints[{index}].upper")
        if lower > upper:
            raise ValueError(f"constraints[{index}] lower exceeds upper")
        normalized_constraints.append((coefficients, lower, upper))

    objective = (Fraction(1), Fraction(-1), Fraction(-1), Fraction(1))
    raw_directions = support_directions or (objective,)
    if isinstance(raw_directions, (str, bytes)) or len(raw_directions) == 0:
        raise ValueError("support_directions must contain at least one direction")
    directions: list[tuple[Fraction, ...]] = []
    for index, raw in enumerate(raw_directions):
        if isinstance(raw, (str, bytes)) or len(raw) != 4:
            raise ValueError(f"support_directions[{index}] must contain four entries")
        direction = tuple(
            _exact_fraction(value, name=f"support_directions[{index}][{column}]")
            for column, value in enumerate(raw)
        )
        if not any(direction):
            raise ValueError(f"support_directions[{index}] must be nonzero")
        directions.append(direction)

    # Keep exact active-set enumeration bounded and deterministic. In four
    # dimensions, 40 halfspaces require at most C(40,4)=91,390 bases.
    halfspace_count = 8 + 2 * len(normalized_constraints) + 2 * len(directions)
    if halfspace_count > 40:
        raise ValueError("box, slab, and support cuts may contain at most 40 halfspaces")

    halfspaces: list[tuple[tuple[Fraction, ...], Fraction]] = []
    for index, (lower, upper) in enumerate(box):
        unit = tuple(Fraction(int(column == index)) for column in range(4))
        halfspaces.append((unit, upper))
        halfspaces.append((tuple(-value for value in unit), -lower))
    for coefficients, lower, upper in normalized_constraints:
        halfspaces.append((coefficients, upper))
        halfspaces.append((tuple(-value for value in coefficients), -lower))

    support_brackets: list[dict[str, Any]] = []
    for index, direction in enumerate(directions):
        radius_squared = sum(
            (direction[row] * shape[row][column] * direction[column]
             for row in range(4) for column in range(4)),
            Fraction(0),
        )
        if radius_squared < 0:
            raise ArithmeticError("PSD shape produced a negative support radius squared")
        _, radius_upper, _ = _sqrt_fraction_bracket(radius_squared)
        projection = sum((direction[row] * mu[row] for row in range(4)), Fraction(0))
        upper = projection + radius_upper
        lower = projection - radius_upper
        halfspaces.append((direction, upper))
        halfspaces.append((tuple(-value for value in direction), -lower))
        support_brackets.append({
            "direction_exact": [_fraction_text(value) for value in direction],
            "center_projection_exact": _fraction_text(projection),
            "radius_squared_exact": _fraction_text(radius_squared),
            "radius_upper_exact": _fraction_text(radius_upper),
            "support_interval_exact": [_fraction_text(lower), _fraction_text(upper)],
        })

    vertices: set[tuple[Fraction, ...]] = set()
    for active_rows in combinations(range(len(halfspaces)), 4):
        point = _solve_fraction_square(
            [halfspaces[row][0] for row in active_rows],
            [halfspaces[row][1] for row in active_rows],
        )
        if point is not None and all(
                sum(coefficient * coordinate
                    for coefficient, coordinate in zip(row, point)) <= bound
                for row, bound in halfspaces):
            vertices.add(point)

    common_witness = None
    if feasibility_witness is not None:
        if isinstance(feasibility_witness, (str, bytes)) or len(feasibility_witness) != 4:
            raise ValueError("feasibility_witness must contain four coordinates")
        witness = tuple(
            _exact_fraction(value, name=f"feasibility_witness[{index}]")
            for index, value in enumerate(feasibility_witness)
        )
        if any(not lower <= value <= upper
               for value, (lower, upper) in zip(witness, box)):
            raise ValueError("feasibility_witness lies outside delta_intervals")
        if any(not lower <= sum(a * x for a, x in zip(coefficients, witness)) <= upper
               for coefficients, lower, upper in normalized_constraints):
            raise ValueError("feasibility_witness violates an affine slab")
        displacement = tuple(value - mu[index] for index, value in enumerate(witness))
        solution = _solve_fraction_linear_system(shape, displacement)
        if solution is None:
            raise ValueError("feasibility_witness is outside the ellipsoid range")
        mahalanobis_squared = sum(
            (displacement[index] * solution[index] for index in range(4)),
            Fraction(0),
        )
        if mahalanobis_squared > 1:
            raise ValueError("feasibility_witness lies outside the ellipsoid")
        common_witness = {
            "coordinates_exact": [_fraction_text(value) for value in witness],
            "ellipsoid_quadratic_form_exact": _fraction_text(mahalanobis_squared),
            "status": "EXACT_COMMON_FEASIBILITY_WITNESS",
        }

    base_result: dict[str, Any] = {
        "schema": "wilson-exact-ellipsoid-polytope-creutz-stencil-v1",
        "shape_matrix_semantics": base["shape_matrix_semantics"],
        "center_exact": base["center_exact"],
        "shape_matrix_exact": base["shape_matrix_exact"],
        "delta_intervals_exact": [
            [_fraction_text(lower), _fraction_text(upper)] for lower, upper in box
        ],
        "constraints_exact": [
            {"coefficients": [_fraction_text(value) for value in row],
             "lower": _fraction_text(lower), "upper": _fraction_text(upper)}
            for row, lower, upper in normalized_constraints
        ],
        "support_cuts": support_brackets,
        "halfspace_count": len(halfspaces),
        "basis_combinations_examined": math.comb(len(halfspaces), 4),
        "common_feasibility_witness": common_witness,
        "feasibility_status": (
            "WITNESS_VERIFIED" if common_witness is not None else "NOT_CHECKED"
        ),
        "coverage_status": "NOT_ASSESSED",
        "physical_score": None,
    }
    if not vertices:
        result = {
            **base_result,
            "status": "ABSTAIN_EMPTY_OUTER_POLYTOPE",
            "exact_interval": None,
            "exact_interval_text": None,
            "outward_float_interval": None,
            "feasible_vertex_count": 0,
            "interpretation": (
                "Even the rational outer polytope is empty, so the supplied box, "
                "slabs, and ellipsoid cannot share a point under these inputs. "
                "This is an input-consistency diagnostic, not a physical failure."
            ),
        }
        if collect_objective_face_vertices:
            result["minimum_outer_face_witnesses_exact"] = []
            result["maximum_outer_face_witnesses_exact"] = []
        return result
    values = {
        point: sum((objective[index] * point[index] for index in range(4)), Fraction(0))
        for point in vertices
    }
    minimum_point = min(vertices, key=values.__getitem__)
    maximum_point = max(vertices, key=values.__getitem__)
    minimum, maximum = values[minimum_point], values[maximum_point]
    try:
        outward = [
            _fraction_outward_float(minimum, lower=True),
            _fraction_outward_float(maximum, lower=False),
        ]
        float_status = "OUTWARD_BINARY64_AVAILABLE"
    except ArithmeticError:
        outward = None
        float_status = "EXACT_RATIONAL_ONLY_OUTSIDE_FINITE_BINARY64"
    result = {
        **base_result,
        "status": "CONDITIONAL_OUTER_BOUND",
        "exact_interval": [_fraction_json(minimum), _fraction_json(maximum)],
        "exact_interval_text": [_fraction_text(minimum), _fraction_text(maximum)],
        "outward_float_interval": outward,
        "float_output_status": float_status,
        "minimum_outer_witness_exact": [_fraction_text(value) for value in minimum_point],
        "maximum_outer_witness_exact": [_fraction_text(value) for value in maximum_point],
        "feasible_vertex_count": len(vertices),
        "interpretation": (
            "The signed objective interval is exact over a rational support-cut "
            "outer polytope, hence encloses the ellipsoid-box-slab intersection. "
            "A common witness proves non-emptiness only for these supplied sets; "
            "source identity, simultaneous coverage, and physical validity remain external."
        ),
    }
    if collect_objective_face_vertices:
        result["minimum_outer_face_witnesses_exact"] = [
            [_fraction_text(value) for value in point]
            for point in sorted(point for point, value in values.items()
                                if value == minimum)
        ]
        result["maximum_outer_face_witnesses_exact"] = [
            [_fraction_text(value) for value in point]
            for point in sorted(point for point, value in values.items()
                                if value == maximum)
        ]
    return result
def creutz_ground_state_log_residual_bound(
    relative_error_bounds: Sequence[float],
    *,
    reference_force_lower: float | None = None,
    joint_delta_constraints: Sequence[Mapping[str, Any]] | None = None,
    joint_delta_ellipsoid: Mapping[str, Any] | None = None,
    joint_delta_ellipsoid_intersection: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    """Bound four-cell Creutz bias given |W/W_ground - 1| <= epsilon.

    This is a deterministic algebra helper. It does not establish the four
    relative-error bounds, their simultaneous coverage, or a production force.
    If only ``reference_force_lower`` is known, the signed relative interval
    covers every positive reference force at or above that lower bound; the
    ``*_at_reference_lower`` field shows the narrower normalization at L itself.
    ``joint_delta_ellipsoid_intersection`` adds a rational outer-polytope
    tightening to the optional ellipsoid. A supplied feasibility witness is
    accepted only when it lies inside an inward sub-box certified within the
    computed log-residual intervals as well as the requested box/slabs/ellipsoid.
    """
    if isinstance(relative_error_bounds, (str, bytes)) or len(relative_error_bounds) != 4:
        raise ValueError("relative_error_bounds must contain the four signed-log cells")
    epsilon: list[float] = []
    for index, value in enumerate(relative_error_bounds):
        bound = as_finite_real(value, name=f"relative_error_bounds[{index}]")
        if bound < 0 or bound >= 1:
            raise ValueError("each relative-error bound must lie in [0, 1)")
        epsilon.append(bound)

    # Preserve the sign asymmetry of log(1+r): for |r|<=eps,
    # delta=log(1+r) lies in [log(1-eps), log(1+eps)]. The signed Creutz
    # stencil can therefore be enclosed more tightly than a symmetric sum of
    # four identical per-cell absolute bounds.
    from mpmath.ctx_iv import MPIntervalContext

    ctx = MPIntervalContext()
    ctx.dps = 80
    signs = (1, -1, -1, 1)
    delta_intervals = []
    delta_inner_intervals = []
    signed_stencil = ctx.mpf(0)
    symmetric_stencil_bound = ctx.mpf(0)

    def outward_float(endpoint: Any, direction: float) -> float:
        if endpoint == 0:
            return 0.0
        value = float(endpoint)
        if not math.isfinite(value):
            raise ArithmeticError("finite log-residual endpoint did not convert to binary64")
        return math.nextafter(value, direction)

    for bound, sign in zip(epsilon, signs):
        numerator, denominator = bound.as_integer_ratio()
        bound_iv = ctx.mpf(numerator) / denominator
        lower_iv = ctx.ln(1 - bound_iv)
        upper_iv = ctx.ln(1 + bound_iv)
        delta_iv = ctx.mpf([lower_iv.a, upper_iv.b])
        delta_intervals.append(delta_iv)
        # A rational inner box is used only to prove that the supplied joint
        # slabs are not feasible solely in the outward-rounding fringe.
        delta_inner_intervals.append([
            outward_float(lower_iv.b, math.inf),
            outward_float(upper_iv.a, -math.inf),
        ])
        signed_stencil += sign * delta_iv
        symmetric_stencil_bound += -lower_iv

    signed_interval = [
        outward_float(signed_stencil.a, -math.inf),
        outward_float(signed_stencil.b, math.inf),
    ]
    signed_absolute = max(abs(signed_interval[0]), abs(signed_interval[1]))
    if signed_absolute > 0.0:
        signed_absolute = math.nextafter(signed_absolute, math.inf)
    symmetric_outward = outward_float(symmetric_stencil_bound.b, math.inf)
    if symmetric_outward > 0.0:
        symmetric_outward = math.nextafter(symmetric_outward, math.inf)
    per_corner_intervals = [
        [outward_float(delta.a, -math.inf), outward_float(delta.b, math.inf)]
        for delta in delta_intervals
    ]
    per_corner_bounds = []
    for lower, upper in per_corner_intervals:
        bound = max(abs(lower), abs(upper))
        per_corner_bounds.append(math.nextafter(bound, math.inf) if bound > 0.0 else 0.0)
    absolute = symmetric_outward
    joint_extrema = None
    joint_relative = None
    if joint_delta_constraints is not None:
        joint_extrema = exact_joint_creutz_stencil_extrema(
            per_corner_intervals, constraints=joint_delta_constraints,
        )
        if joint_extrema["status"] == "CONDITIONAL_NOT_CERTIFIED":
            inner_witness = None
            if all(lower <= upper for lower, upper in delta_inner_intervals):
                inner_witness = exact_joint_creutz_stencil_extrema(
                    delta_inner_intervals, constraints=joint_delta_constraints,
                )
            if (inner_witness is not None
                    and inner_witness["status"] == "CONDITIONAL_NOT_CERTIFIED"):
                joint_extrema["log_box_inner_feasibility"] = {
                    "status": "INWARD_RATIONAL_WITNESS_FOUND",
                    "witness_exact": inner_witness["minimum_witness_exact"],
                    "meaning": (
                        "At least one point satisfies the slabs inside a rational "
                        "sub-box known to lie within all four exact log intervals."
                    ),
                }
            else:
                joint_extrema = {
                    "schema": joint_extrema["schema"],
                    "status": "ABSTAIN_JOINT_FEASIBILITY_NOT_ESTABLISHED",
                    "physical_score": None,
                    "outer_candidate_exact_interval": joint_extrema["exact_interval"],
                    "outer_candidate_float_interval": joint_extrema["outward_float_interval"],
                    "constraints_exact": joint_extrema["constraints_exact"],
                    "log_box_inner_feasibility": (
                        "NO_RATIONAL_WITNESS_IN_INWARD_LOG_SUBBOX"
                    ),
                    "interpretation": (
                        "The outward-rounded rational box admits a candidate, but no "
                        "feasible witness was found in a certified inward sub-box. "
                        "This may be a boundary-only feasible set or a conflict; do "
                        "not use the candidate joint interval as a tightening."
                    ),
                }
    ellipsoid_extrema = None
    ellipsoid_relative = None
    ellipsoid_polytope = None
    if joint_delta_ellipsoid_intersection is not None and joint_delta_ellipsoid is None:
        raise ValueError(
            "joint_delta_ellipsoid_intersection requires joint_delta_ellipsoid"
        )
    if joint_delta_ellipsoid is not None:
        if (not isinstance(joint_delta_ellipsoid, Mapping)
                or set(joint_delta_ellipsoid) != {"center", "shape_matrix"}):
            raise ValueError("joint_delta_ellipsoid must contain center and shape_matrix")
        intersection_intervals: list[Sequence[Any]] = [signed_interval]
        if (joint_extrema is not None
                and joint_extrema.get("status") == "CONDITIONAL_NOT_CERTIFIED"):
            intersection_intervals.append([
                Fraction(item["numerator"], item["denominator"])
                for item in joint_extrema["exact_interval"]
            ])
        if joint_delta_ellipsoid_intersection is not None:
            if not isinstance(joint_delta_ellipsoid_intersection, Mapping):
                raise ValueError("joint_delta_ellipsoid_intersection must be a mapping")
            allowed = {
                "delta_intervals", "constraints", "support_directions",
                "feasibility_witness", "adaptive_refinement",
            }
            if not set(joint_delta_ellipsoid_intersection).issubset(allowed):
                raise ValueError(
                    "joint_delta_ellipsoid_intersection has unsupported fields"
                )
            intersection_constraints = list(joint_delta_constraints or ())
            intersection_constraints.extend(
                joint_delta_ellipsoid_intersection.get("constraints", ())
            )
            if len(intersection_constraints) > 8:
                raise ValueError("combined joint delta constraints exceed eight slabs")
            feasibility_witness = joint_delta_ellipsoid_intersection.get(
                "feasibility_witness",
            )
            adaptive_refinement = joint_delta_ellipsoid_intersection.get(
                "adaptive_refinement",
            )
            if adaptive_refinement is not None:
                if not isinstance(adaptive_refinement, Mapping):
                    raise ValueError("adaptive_refinement must be a mapping")
                if not set(adaptive_refinement).issubset({
                        "max_rounds", "gap_tolerance", "line_search_bits"}):
                    raise ValueError("adaptive_refinement has unsupported fields")
            if feasibility_witness is not None:
                if (isinstance(feasibility_witness, (str, bytes))
                        or len(feasibility_witness) != 4):
                    raise ValueError("feasibility_witness must contain four coordinates")
                exact_witness = tuple(
                    _exact_fraction(value, name=f"feasibility_witness[{index}]")
                    for index, value in enumerate(feasibility_witness)
                )
                if any(
                        value < Fraction.from_float(inner[0])
                        or value > Fraction.from_float(inner[1])
                        for value, inner in zip(exact_witness, delta_inner_intervals)
                ):
                    raise ValueError(
                        "feasibility_witness is outside the certified inward log box"
                    )
            polytope_arguments = {
                "center": joint_delta_ellipsoid["center"],
                "shape_matrix": joint_delta_ellipsoid["shape_matrix"],
                "delta_intervals": joint_delta_ellipsoid_intersection.get(
                    "delta_intervals", per_corner_intervals,
                ),
                "constraints": intersection_constraints,
                "support_directions": joint_delta_ellipsoid_intersection.get(
                    "support_directions", (),
                ),
                "feasibility_witness": feasibility_witness,
            }
            if adaptive_refinement is None:
                ellipsoid_polytope = exact_ellipsoid_polytope_creutz_stencil_extrema(
                    **polytope_arguments,
                )
            else:
                ellipsoid_polytope = refine_ellipsoid_polytope_creutz_stencil_extrema(
                    **polytope_arguments,
                    **adaptive_refinement,
                )
            if ellipsoid_polytope["status"] == "CONDITIONAL_OUTER_BOUND":
                intersection_intervals.append(ellipsoid_polytope["exact_interval_text"])
        ellipsoid_extrema = exact_ellipsoid_creutz_stencil_extrema(
            joint_delta_ellipsoid["center"],
            joint_delta_ellipsoid["shape_matrix"],
            intersect_intervals=intersection_intervals,
        )
        if ellipsoid_polytope is not None:
            ellipsoid_extrema["delta_polytope_outer"] = ellipsoid_polytope
            if ellipsoid_polytope["status"] == "ABSTAIN_EMPTY_OUTER_POLYTOPE":
                ellipsoid_extrema["status"] = "ABSTAIN_EMPTY_JOINT_DELTA_ELLIPSOID_OUTER"
                ellipsoid_extrema["intersected_outer_interval_exact"] = None
                ellipsoid_extrema["intersected_outer_interval_float"] = None
            elif ellipsoid_polytope["common_feasibility_witness"] is not None:
                ellipsoid_extrema["intersection_feasibility_checked"] = True
                ellipsoid_extrema["feasibility_witness_status"] = "WITNESS_VERIFIED"
    if reference_force_lower is None:
        reference = None
        relative = None
        signed_relative_interval = None
        signed_relative_absolute = None
        symmetric_relative_outward = None
    else:
        reference = as_finite_real(reference_force_lower, name="reference_force_lower")
        if reference <= 0:
            raise ValueError("reference_force_lower must be finite and positive")
        relative = math.nextafter(absolute / reference, math.inf) if absolute > 0.0 else 0.0
        ref_num, ref_den = reference.as_integer_ratio()
        reference_iv = ctx.mpf(ref_num) / ref_den
        relative_iv = signed_stencil / reference_iv
        signed_relative_at_lcb = [
            outward_float(relative_iv.a, -math.inf),
            outward_float(relative_iv.b, math.inf),
        ]
        # If F_ref is known only to exceed L, scaling by F_ref can move any
        # signed endpoint continuously toward zero. Preserve that uncertainty.
        signed_relative_interval = [
            min(0.0, signed_relative_at_lcb[0]),
            max(0.0, signed_relative_at_lcb[1]),
        ]
        signed_relative_absolute = max(abs(signed_relative_interval[0]),
                                       abs(signed_relative_interval[1]))
        if signed_relative_absolute > 0.0:
            signed_relative_absolute = math.nextafter(signed_relative_absolute, math.inf)
        symmetric_relative_outward = outward_float(
            (symmetric_stencil_bound / reference_iv).b, math.inf,
        )
        if symmetric_relative_outward > 0.0:
            symmetric_relative_outward = math.nextafter(symmetric_relative_outward, math.inf)
    if (joint_extrema is not None
            and joint_extrema["status"] == "CONDITIONAL_NOT_CERTIFIED"
            and reference is not None):
        joint_lower, joint_upper = (
            Fraction(item["numerator"], item["denominator"])
            for item in joint_extrema["exact_interval"]
        )
        reference_fraction = Fraction.from_float(reference)
        lower_at_lcb = joint_lower / reference_fraction
        upper_at_lcb = joint_upper / reference_fraction
        joint_relative = {
            "status": "CONDITIONAL_NOT_CERTIFIED",
            "interval_at_reference_lower_exact": [
                _fraction_json(lower_at_lcb), _fraction_json(upper_at_lcb),
            ],
            "interval_at_reference_lower_outward": [
                _fraction_outward_float(lower_at_lcb, lower=True),
                _fraction_outward_float(upper_at_lcb, lower=False),
            ],
            "all_reference_forces_ge_lower_exact": [
                _fraction_json(min(Fraction(0), lower_at_lcb)),
                _fraction_json(max(Fraction(0), upper_at_lcb)),
            ],
            "all_reference_forces_ge_lower_outward": [
                _fraction_outward_float(min(Fraction(0), lower_at_lcb), lower=True),
                _fraction_outward_float(max(Fraction(0), upper_at_lcb), lower=False),
            ],
            "absolute_bias_bound": _fraction_outward_float(
                max(abs(joint_lower), abs(joint_upper)) / reference_fraction,
                lower=False,
            ),
            "interpretation": (
                "The at-L interval is the normalization at F_ref=L. If only "
                "F_ref>=L is known, the signed interval also includes zero."
            ),
        }
    if (ellipsoid_extrema is not None
            and ellipsoid_extrema["status"] == "CONDITIONAL_NOT_CERTIFIED"
            and reference is not None):
        ellipsoid_lower, ellipsoid_upper = (
            Fraction(value) for value in ellipsoid_extrema[
                "intersected_outer_interval_exact"]
        )
        reference_fraction = Fraction.from_float(reference)
        lower_at_lcb = ellipsoid_lower / reference_fraction
        upper_at_lcb = ellipsoid_upper / reference_fraction
        try:
            at_lcb_float = [
                _fraction_outward_float(lower_at_lcb, lower=True),
                _fraction_outward_float(upper_at_lcb, lower=False),
            ]
            all_reference_float = [
                _fraction_outward_float(min(Fraction(0), lower_at_lcb), lower=True),
                _fraction_outward_float(max(Fraction(0), upper_at_lcb), lower=False),
            ]
            relative_float_status = "OUTWARD_BINARY64_AVAILABLE"
        except ArithmeticError:
            at_lcb_float = None
            all_reference_float = None
            relative_float_status = "EXACT_RATIONAL_ONLY_OUTSIDE_FINITE_BINARY64"
        ellipsoid_relative = {
            "status": "CONDITIONAL_NOT_CERTIFIED",
            "interval_at_reference_lower_exact": [
                _fraction_json(lower_at_lcb), _fraction_json(upper_at_lcb),
            ],
            "interval_at_reference_lower_outward": at_lcb_float,
            "all_reference_forces_ge_lower_outward": all_reference_float,
            "float_output_status": relative_float_status,
            "interpretation": (
                "Conditional normalization only; the source and simultaneous "
                "coverage of both intersected enclosures are external premises."
            ),
        }
    return {
        "schema": "wilson-creutz-ground-state-log-residual-bound-v1",
        "status": "CONDITIONAL_NOT_CERTIFIED",
        "corner_order": ["Rplus_T", "Rplus_Tplus1", "R_T", "R_Tplus1"],
        "relative_error_bounds": epsilon,
        "per_corner_log_residual_bounds": per_corner_bounds,
        "absolute_force_bias_bound": absolute,
        "symmetric_force_bias_bound_outward": symmetric_outward,
        "per_corner_signed_log_residual_intervals": per_corner_intervals,
        "signed_stencil_coefficients": list(signs),
        "signed_force_bias_interval": signed_interval,
        "signed_force_absolute_bias_bound": signed_absolute,
        "reference_force_lower": reference,
        "relative_force_bias_bound": relative,
        "signed_relative_force_bias_interval": signed_relative_interval,
        "signed_relative_force_bias_interval_at_reference_lower": (
            None if reference_force_lower is None else signed_relative_at_lcb
        ),
        "signed_relative_force_absolute_bias_bound": signed_relative_absolute,
        "symmetric_relative_force_bias_bound_outward": symmetric_relative_outward,
        "physical_score": None,
        "assumptions": [
            "all four loop means and ground-state correlators are positive",
            "the supplied four relative-error bounds hold simultaneously",
            "ground-state amplitude is time independent across each adjacent T pair",
            "the source/sink, boundary, and force conventions match the signed Creutz stencil",
        ],
        "text_flow": (
            "four paired loop means -> positive ground-state normalization -> "
            "four relative residual bounds -> asymmetric log intervals [log(1-epsilon),log(1+epsilon)] -> "
            "signed Creutz stencil (+,-,-,+) -> outward bias interval and symmetric fallback bound -> "
            "optional positive-reference normalization"
        ),
        "joint_signed_stencil_extrema": joint_extrema,
        "joint_signed_relative_force_bias": joint_relative,
        "ellipsoid_signed_stencil_extrema": ellipsoid_extrema,
        "ellipsoid_signed_relative_force_bias": ellipsoid_relative,
        "ellipsoid_delta_polytope_outer": ellipsoid_polytope,
    }
