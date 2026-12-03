"""Conditional log-residual envelope linking finite-T Creutz to ground-state force."""
from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from decimal import Decimal, InvalidOperation
from fractions import Fraction
from itertools import combinations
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


def creutz_ground_state_log_residual_bound(
    relative_error_bounds: Sequence[float],
    *,
    reference_force_lower: float | None = None,
    joint_delta_constraints: Sequence[Mapping[str, Any]] | None = None,
) -> dict[str, Any]:
    """Bound four-cell Creutz bias given |W/W_ground - 1| <= epsilon.

    This is a deterministic algebra helper. It does not establish the four
    relative-error bounds, their simultaneous coverage, or a production force.
    If only ``reference_force_lower`` is known, the signed relative interval
    covers every positive reference force at or above that lower bound; the
    ``*_at_reference_lower`` field shows the narrower normalization at L itself.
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
    }
