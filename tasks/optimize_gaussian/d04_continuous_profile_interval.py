"""Interval lower bounds for small continuous D04 mass/nuisance boxes.

This helper excludes individual rectangular boxes from the stored Hotelling
ellipsoid. It deliberately does not claim a global mass-profile enclosure.
"""
from __future__ import annotations

import math
from pathlib import Path
from typing import Any

import numpy as np

from tasks.optimize_gaussian import d04_raw_reference as reader
from tasks.optimize_gaussian.d04_matrix_normal_hotelling import (
    fit_known_row_covariance,
    hotelling_cutoff_interval,
)
from tasks.optimize_gaussian.d04_hotelling_known_r_diagnostic import (
    ALPHA,
    PROFILE_SEED,
    _draw_matrix_normal,
)


def synthetic_profile_region():
    """Recreate the exact stored synthetic region used by the D04 report."""
    truth_masses = np.array([0.31, 0.95])
    design, labels = reader._design(truth_masses, nstates=2, tmin=2)
    amplitudes = np.array([0.80, 0.08, 1.00, 0.12, 0.60, 0.05, 0.40, -0.03])
    mean = design @ amplitudes
    dimension, row_count, rho = len(mean), 64, 0.4
    row_covariance = rho ** np.abs(np.subtract.outer(np.arange(row_count),
                                                      np.arange(row_count)))
    scales = np.maximum(0.08 * np.abs(mean), 0.0025)
    correlation = 0.30 ** np.abs(np.subtract.outer(np.arange(dimension),
                                                    np.arange(dimension)))
    feature_covariance = scales[:, None] * correlation * scales[None, :]
    sample = _draw_matrix_normal(
        np.random.default_rng(PROFILE_SEED), 1, row_count, mean, rho,
        feature_covariance,
    )[0]
    return fit_known_row_covariance(sample, row_covariance, alpha=ALPHA), labels


def _exact_binary64(ctx: Any, value: float) -> Any:
    numeric = float(value)
    if not math.isfinite(numeric):
        raise ValueError("stored interval-bound input must be finite")
    numerator, denominator = numeric.as_integer_ratio()
    return ctx.mpf(numerator) / denominator


def _upper_float(value: Any) -> float:
    return float(np.nextafter(float(value.b), math.inf))


def _lower_float(value: Any) -> float:
    return float(np.nextafter(float(value.a), -math.inf))


def _design_interval(ctx: Any, box: tuple[float, float, float, float]) -> Any:
    m0_lo, m0_hi, m1_lo, m1_hi = box
    masses = [ctx.mpf([m0_lo, m0_hi]), ctx.mpf([m1_lo, m1_hi])]
    result = [[ctx.mpf(0) for _ in range(8)] for _ in range(27)]
    times_pp = range(2, 9)
    times_a4p = range(2, 8)
    row = 0
    column = 0
    for _channel in range(3):
        for time in times_pp:
            for state, mass in enumerate(masses):
                result[row][column + state] = (
                    ctx.exp(-mass * time) + ctx.exp(-mass * (16 - time))
                )
            row += 1
        column += 2
    for time in times_a4p:
        for state, mass in enumerate(masses):
            result[row][column + state] = (
                ctx.exp(-mass * time) - ctx.exp(-mass * (16 - time))
            )
        row += 1
    return ctx.matrix(result)


def _feasible_box_center(box: tuple[float, float, float, float]) -> tuple[float, float]:
    """Choose a deterministic point in the ordered-mass part of a rectangle."""
    m0_lo, m0_hi, m1_lo, m1_hi = box
    feasible_m0_hi = min(m0_hi, m1_hi - 0.08)
    if feasible_m0_hi < m0_lo:
        raise ValueError("box has no positive-area ordered-mass intersection")
    m0 = 0.5 * (m0_lo + feasible_m0_hi)
    feasible_m1_lo = max(m1_lo, m0 + 0.08)
    if feasible_m1_lo > m1_hi:
        raise ValueError("box has no feasible ordered-mass center")
    m1 = 0.5 * (feasible_m1_lo + m1_hi)
    return float(m0), float(m1)


def _design_divided_difference_float(
    masses: tuple[float, float],
) -> tuple[np.ndarray, list[tuple[str, int]]]:
    """Return the same column spaces in a stable two-mass basis.

    For PP channels, columns are ``f(m0)`` and
    ``(f(m1)-f(m0))/(m1-m0)``. For A4P, the first column is the analytic
    continuation of ``f(m0)/m0`` at zero and the second is the same divided
    difference. For positive masses these span the original columns exactly;
    at ``m0=0`` the continued A4P basis conservatively enlarges the original
    lower-rank span. ``expm1`` avoids subtracting near-equal exponentials.
    """
    m0, m1 = map(float, masses)
    gap = m1 - m0
    if not math.isfinite(gap) or gap <= 0.0:
        raise ValueError("divided-difference basis requires a positive mass gap")

    def phi(value: float) -> float:
        return 1.0 if value == 0.0 else math.expm1(value) / value

    rows: list[list[float]] = []
    labels: list[tuple[str, int]] = []
    for channel in ("PP0", "PP1", "PP2"):
        for time in range(2, 9):
            backward_time = 16 - time
            base = math.exp(-m0 * time) + math.exp(-m0 * backward_time)
            divided = (
                -time * math.exp(-m0 * time) * phi(-gap * time)
                -backward_time * math.exp(-m0 * backward_time)
                * phi(-gap * backward_time)
            )
            rows.append([base, divided])
            labels.append((channel, time))
    for time in range(2, 8):
        backward_time = 16 - time
        separation = backward_time - time
        base = (
            math.exp(-m0 * time) * separation
            * phi(-m0 * separation)
        )
        divided = (
            -time * math.exp(-m0 * time) * phi(-gap * time)
            +backward_time * math.exp(-m0 * backward_time)
            * phi(-gap * backward_time)
        )
        rows.append([base, divided])
        labels.append(("A4P", time))

    matrix = np.zeros((27, 8), dtype=float)
    for channel_index in range(4):
        row_start = 7 * channel_index if channel_index < 3 else 21
        row_count = 7 if channel_index < 3 else 6
        column_start = 2 * channel_index
        matrix[row_start:row_start + row_count, column_start:column_start + 2] = (
            np.asarray(rows[row_start:row_start + row_count], dtype=float)
        )
    return matrix, labels


def _exprel_derivative_interval(ctx: Any, value: Any, order: int = 0) -> Any:
    """Enclose derivatives of ``exprel(z)=(exp(z)-1)/z`` for ``z<=0``."""
    if order not in (0, 1, 2):
        raise ValueError("exprel derivative order must be 0, 1, or 2")
    lo, hi = value.a, value.b
    if bool(hi > 0):
        raise ValueError("exprel derivative interval must be nonpositive")

    def at(point: Any) -> Any:
        if bool(point == 0):
            return ctx.mpf(1) / (order + 1)
        exponential = ctx.exp(point)
        if order == 0:
            return (exponential - 1) / point
        if order == 1:
            return (exponential * (point - 1) + 1) / (point * point)
        return (exponential * (point * point - 2 * point + 2) - 2) / (point ** 3)

    lower = at(lo).a
    upper = at(hi).b
    # Each derivative is the positive integral int_0^1 t^order exp(t*z) dt,
    # hence monotone increasing in z and bounded by its endpoint values.
    return ctx.mpf([lower, upper])


def _design_divided_difference_interval(
    ctx: Any, box: tuple[float, float, float, float],
) -> Any:
    """Outward interval enclosure for the divided-difference design basis."""
    m0_lo, m0_hi, m1_lo, m1_hi = box
    feasible_m0_hi = min(m0_hi, m1_hi - 0.08)
    if feasible_m0_hi < m0_lo:
        raise ValueError("box has no ordered-mass intersection")
    gap_lo = max(0.08, m1_lo - m0_hi)
    gap_hi = m1_hi - m0_lo
    if gap_hi < gap_lo:
        raise ValueError("box has no ordered-mass intersection")
    m0 = ctx.mpf([m0_lo, feasible_m0_hi])
    gap = ctx.mpf([gap_lo, gap_hi])
    result = [[ctx.mpf(0) for _ in range(8)] for _ in range(27)]

    def phi(value: Any) -> Any:
        return _exprel_derivative_interval(ctx, value, 0)

    row = 0
    for channel in range(3):
        column = 2 * channel
        for time in range(2, 9):
            backward_time = 16 - time
            forward = ctx.exp(-m0 * time)
            backward = ctx.exp(-m0 * backward_time)
            result[row][column] = forward + backward
            result[row][column + 1] = (
                -time * forward * phi(-gap * time)
                - backward_time * backward * phi(-gap * backward_time)
            )
            row += 1
    for time in range(2, 8):
        backward_time = 16 - time
        forward = ctx.exp(-m0 * time)
        backward = ctx.exp(-m0 * backward_time)
        separation = backward_time - time
        result[row][6] = (
            forward * separation * phi(-m0 * separation)
        )
        result[row][7] = (
            -time * forward * phi(-gap * time)
            + backward_time * backward * phi(-gap * backward_time)
        )
        row += 1
    return ctx.matrix(result)


def _mass_derivative_intervals(
    ctx: Any,
    mass_center: float,
    mass_interval: tuple[float, float],
    state: int,
) -> tuple[Any, Any]:
    """Return one center first derivative and box-wide second derivative.

    The 27-by-8 layout mirrors ``reader._design(..., nstates=2, tmin=2)``.
    Each column depends on only one mass, so there are no mixed-mass terms.
    """
    if state not in (0, 1):
        raise ValueError("state must be 0 or 1")
    mass = _exact_binary64(ctx, mass_center)
    mass_box = ctx.mpf([mass_interval[0], mass_interval[1]])
    first = ctx.matrix([[ctx.mpf(0) for _ in range(8)] for _ in range(27)])
    second = ctx.matrix([[ctx.mpf(0) for _ in range(8)] for _ in range(27)])
    row = 0
    for channel in range(3):
        column = 2 * channel + state
        for time in range(2, 9):
            forward = ctx.exp(-mass * time)
            backward = ctx.exp(-mass * (16 - time))
            first[row, column] = -time * forward - (16 - time) * backward
            forward_box = ctx.exp(-mass_box * time)
            backward_box = ctx.exp(-mass_box * (16 - time))
            second[row, column] = (
                time * time * forward_box
                + (16 - time) * (16 - time) * backward_box
            )
            row += 1
    column = 6 + state
    for time in range(2, 8):
        forward = ctx.exp(-mass * time)
        backward = ctx.exp(-mass * (16 - time))
        first[row, column] = -time * forward + (16 - time) * backward
        forward_box = ctx.exp(-mass_box * time)
        backward_box = ctx.exp(-mass_box * (16 - time))
        second[row, column] = (
            time * time * forward_box
            - (16 - time) * (16 - time) * backward_box
        )
        row += 1
    return first, second


def _divided_difference_derivative_intervals(
    ctx: Any,
    m0_interval: tuple[float, float],
    gap_interval: tuple[float, float],
) -> tuple[Any, Any, Any, Any, Any]:
    """Enclose first and second derivatives in ``(m0, gap)`` coordinates.

    For ``g(m0,gap)=int_0^1 f'(m0+s*gap) ds``, derivatives of order two
    are bounded by the corresponding suprema of ``f'''`` with weights
    ``1``, ``1/2`` and ``1/3``. The A4P scaled ground column
    ``f(m0)/m0=int_0^1 f'(s*m0) ds`` uses the same integral argument.
    """
    m0_lo, m0_hi = m0_interval
    gap_lo, gap_hi = gap_interval
    m0 = ctx.mpf([m0_lo, m0_hi])
    gap = ctx.mpf([gap_lo, gap_hi])
    union_mass = ctx.mpf([m0_lo, m0_hi + gap_hi])
    first_m0 = ctx.matrix([[ctx.mpf(0) for _ in range(8)] for _ in range(27)])
    first_gap = ctx.matrix([[ctx.mpf(0) for _ in range(8)] for _ in range(27)])
    second_m0_m0 = ctx.matrix([[ctx.mpf(0) for _ in range(8)] for _ in range(27)])
    second_m0_gap = ctx.matrix([[ctx.mpf(0) for _ in range(8)] for _ in range(27)])
    second_gap_gap = ctx.matrix([[ctx.mpf(0) for _ in range(8)] for _ in range(27)])

    def derivative(terms: tuple[tuple[float, int], ...], mass: Any, order: int) -> Any:
        value = ctx.mpf(0)
        for coefficient, time in terms:
            value += coefficient * ((-time) ** order) * ctx.exp(-mass * time)
        return value

    def derivative_sup(terms: tuple[tuple[float, int], ...], mass: Any,
                       order: int) -> Any:
        return ctx.fabs(derivative(terms, mass, order)).b

    def first_derivative_divided_difference(
        terms: tuple[tuple[float, int], ...],
    ) -> Any:
        value = ctx.mpf(0)
        for coefficient, time in terms:
            value += (coefficient * (time ** 2) * ctx.exp(-m0 * time)
                      * ((ctx.exp(-gap * time) - 1) / (-gap * time)))
        return value

    def symmetric(radius: Any) -> Any:
        return ctx.mpf([-radius, radius])

    row = 0
    for channel in range(4):
        channel_is_a4p = channel == 3
        times = range(2, 8) if channel_is_a4p else range(2, 9)
        column = 2 * channel
        for time in times:
            backward_time = 16 - time
            terms = ((1.0, time),
                     ((-1.0 if channel_is_a4p else 1.0), backward_time))
            # Ground column: PP uses f(m0), while A4P uses its analytic
            # f(m0)/m0 continuation, which removes the exact zero at m0=0.
            if channel_is_a4p:
                separation = backward_time - time
                z = -m0 * separation
                phi0 = _exprel_derivative_interval(ctx, z, 0)
                phi1 = _exprel_derivative_interval(ctx, z, 1)
                phi2 = _exprel_derivative_interval(ctx, z, 2)
                exp_forward = ctx.exp(-m0 * time)
                first_m0[row, column] = (
                    exp_forward * separation * (-time * phi0 - separation * phi1)
                )
                second_m0_m0[row, column] = (
                    exp_forward * separation
                    * (time * time * phi0
                       + 2 * time * separation * phi1
                       + separation * separation * phi2)
                )
            else:
                first_m0[row, column] = derivative(terms, m0, 1)
                second_m0_m0[row, column] = derivative(terms, m0, 2)

            # Divided-difference column and its derivatives.
            first_m0[row, column + 1] = first_derivative_divided_difference(terms)
            first_gap[row, column + 1] = symmetric(
                derivative_sup(terms, union_mass, 2) / 2
            )
            third_sup = derivative_sup(terms, union_mass, 3)
            second_m0_m0[row, column + 1] = symmetric(third_sup)
            second_m0_gap[row, column + 1] = symmetric(third_sup / 2)
            second_gap_gap[row, column + 1] = symmetric(third_sup / 3)
            row += 1

    return first_m0, first_gap, second_m0_m0, second_m0_gap, second_gap_gap


def _frobenius_upper(ctx: Any, matrix: Any) -> Any:
    squared = ctx.mpf(0)
    for row in range(matrix.rows):
        for column in range(matrix.cols):
            magnitude = ctx.fabs(matrix[row, column]).b
            squared += magnitude * magnitude
    return ctx.sqrt(squared).b


def continuous_profile_box_lower_bound(
    region: Any,
    box: tuple[float, float, float, float],
    *,
    precision_dps: int = 60,
    projector_gap_mode: str = "legacy_symmetric_2x",
    column_scale_mode: str = "identity",
    dual_witness_mode: str = "off",
    basis_mode: str = "original",
    sigma_bound_mode: str = "inverse_frobenius",
) -> dict[str, Any]:
    """Bound the profiled Hotelling Q below for every mass pair in one box.

    The proof uses a fixed transform ``B`` from a binary64 Cholesky factor and
    bounds its metric residual, interval exponential design variation, a
    singular-value perturbation bound for the design column space, and the
    interval inverse of the center Gram matrix. Binary64 outputs are expanded
    by one ulp. A result only excludes this one box; callers must cover every
    feasible box to make a global claim. ``legacy_symmetric_2x`` preserves
    the original conservative perturbation factor. ``equal_rank_wedin_1x``
    uses the equal-column-rank projector-gap inequality below.
    ``column_scale_mode="center_unit_norm"`` applies a fixed positive
    diagonal rescaling based on center column norms. It preserves the exact
    column space, and the scaling factors are treated as exact dyadic inputs
    by interval arithmetic.
    ``dual_witness_mode="fixed_center_residual"`` adds an opt-in direction-
    specific dual residual bound; it is disabled by default.
    ``basis_mode="state_divided_difference"`` changes each two-state channel
    basis to a ground-state column and a divided-difference column. For A4P,
    the ground column is analytically scaled by ``1/m0`` to remove its zero at
    ``m0=0``; the limiting basis only enlarges the model span at that boundary.
    ``sigma_bound_mode="inverse_induced_norm"`` also bounds the center Gram
    inverse through its interval induced 1/∞ norm; the default preserves the
    prior Frobenius-based singular-value certificate.
    """
    from mpmath.ctx_iv import MPIntervalContext

    if not hasattr(region, "feature_scatter") or region.n_features != 27:
        raise ValueError("continuous profile helper expects the D04 27-feature region")
    if len(box) != 4 or not all(math.isfinite(float(x)) for x in box):
        raise ValueError("box must be finite (m0_lo,m0_hi,m1_lo,m1_hi)")
    m0_lo, m0_hi, m1_lo, m1_hi = map(float, box)
    if (m0_lo < 0 or m1_lo < 0 or m0_lo > m0_hi or m1_lo > m1_hi
            or m1_hi <= m0_lo + 0.08):
        raise ValueError("box must intersect the ordered nonnegative mass domain")
    if isinstance(precision_dps, bool) or not isinstance(precision_dps, int) or precision_dps < 40:
        raise ValueError("precision_dps must be an integer of at least 40")
    supported_gap_modes = {
        "legacy_symmetric_2x", "equal_rank_wedin_1x",
        "taylor_tangent_wedin_1x",
    }
    if projector_gap_mode not in supported_gap_modes:
        raise ValueError("unsupported projector_gap_mode")
    if column_scale_mode not in {"identity", "center_unit_norm"}:
        raise ValueError("unsupported column_scale_mode")
    if dual_witness_mode not in {"off", "fixed_center_residual"}:
        raise ValueError("unsupported dual_witness_mode")
    if (dual_witness_mode == "fixed_center_residual"
            and projector_gap_mode != "taylor_tangent_wedin_1x"):
        raise ValueError("fixed_center_residual requires taylor_tangent_wedin_1x")
    if basis_mode not in {"original", "state_divided_difference"}:
        raise ValueError("unsupported basis_mode")
    if sigma_bound_mode not in {"inverse_frobenius", "inverse_induced_norm"}:
        raise ValueError("unsupported sigma_bound_mode")

    ctx = MPIntervalContext()
    ctx.dps = precision_dps
    scatter_float = np.asarray(region.feature_scatter, dtype=float)
    lower = np.linalg.cholesky(scatter_float)
    transform = np.linalg.solve(lower, np.eye(region.n_features))
    b_iv = ctx.matrix([[_exact_binary64(ctx, value) for value in row]
                       for row in transform])
    scatter_iv = ctx.matrix([[_exact_binary64(ctx, value) for value in row]
                             for row in scatter_float])
    metric_error = b_iv * scatter_iv * b_iv.T - ctx.eye(region.n_features)
    metric_norm_sq = ctx.mpf(0)
    for row in range(region.n_features):
        for column in range(region.n_features):
            mag_upper = ctx.fabs(metric_error[row, column]).b
            metric_norm_sq += mag_upper * mag_upper
    metric_error_upper = ctx.sqrt(metric_norm_sq).b
    if not bool(metric_error_upper < 1):
        return {
            "status": "UNRESOLVED_METRIC_TRANSFORM",
            "quadratic_lower": 0.0,
            "stored_cutoff": float(region.quadratic_cutoff),
            "box": list(box),
            "precision_dps": precision_dps,
        }

    if basis_mode == "state_divided_difference":
        center_masses = np.asarray(_feasible_box_center((m0_lo, m0_hi, m1_lo, m1_hi)))
        center_design, labels = _design_divided_difference_float(tuple(center_masses))
    else:
        center_masses = np.array([(m0_lo + m0_hi) / 2.0,
                                  (m1_lo + m1_hi) / 2.0])
        center_design, labels = reader._design(center_masses, nstates=2, tmin=2)
    expected_labels = [(channel, time) for channel in ("PP0", "PP1", "PP2")
                       for time in range(2, 9)] + [
                           ("A4P", time) for time in range(2, 8)
                       ]
    if labels != expected_labels:
        raise ValueError("D04 profile feature order changed")
    center_whitened_unscaled = transform @ center_design
    if column_scale_mode == "center_unit_norm":
        column_scales = 1.0 / np.linalg.norm(center_whitened_unscaled, axis=0)
    else:
        column_scales = np.ones(center_whitened_unscaled.shape[1], dtype=float)
    scale_iv = ctx.matrix([
        [_exact_binary64(ctx, column_scales[row]) if row == column else ctx.mpf(0)
         for column in range(len(column_scales))]
        for row in range(len(column_scales))
    ])
    center_whitened = center_whitened_unscaled * column_scales
    center_iv = ctx.matrix([[_exact_binary64(ctx, value) for value in row]
                            for row in center_whitened])
    gram_iv = center_iv.T * center_iv
    try:
        gram_inverse = gram_iv ** -1
    except (ArithmeticError, ValueError, ZeroDivisionError):
        return {
            "status": "UNRESOLVED_CENTER_GRAM",
            "quadratic_lower": 0.0,
            "stored_cutoff": float(region.quadratic_cutoff),
            "box": list(box),
            "precision_dps": precision_dps,
        }

    inverse_frobenius_sq = ctx.mpf(0)
    inverse_row_sums = [ctx.mpf(0) for _ in range(8)]
    inverse_column_sums = [ctx.mpf(0) for _ in range(8)]
    for row in range(8):
        for column in range(8):
            mag_upper = ctx.fabs(gram_inverse[row, column]).b
            inverse_frobenius_sq += mag_upper * mag_upper
            inverse_row_sums[row] += mag_upper
            inverse_column_sums[column] += mag_upper
    inverse_frobenius_upper = ctx.sqrt(inverse_frobenius_sq).b
    inverse_induced_upper = ctx.sqrt(
        max(inverse_row_sums) * max(inverse_column_sums)
    ).b
    inverse_operator_upper = (
        min(inverse_frobenius_upper, inverse_induced_upper)
        if sigma_bound_mode == "inverse_induced_norm"
        else inverse_frobenius_upper
    )
    sigma_min_lower = (1 / ctx.sqrt(inverse_operator_upper)).a

    mean_vector_iv = ctx.matrix([_exact_binary64(ctx, value)
                                 for value in region.mean])
    center_vector = b_iv * mean_vector_iv
    residual = center_vector - center_iv * (
        gram_inverse * (center_iv.T * center_vector)
    )
    residual_lower_sq = ctx.mpf(0)
    center_norm_upper_sq = ctx.mpf(0)
    for index in range(region.n_features):
        residual_min = ctx.fabs(residual[index]).a
        residual_lower_sq += residual_min * residual_min
        center_max = ctx.fabs(center_vector[index]).b
        center_norm_upper_sq += center_max * center_max
    residual_lower = ctx.sqrt(residual_lower_sq).a
    center_norm_upper = ctx.sqrt(center_norm_upper_sq).b

    if basis_mode == "state_divided_difference":
        design_box = _design_divided_difference_interval(ctx, box)
    else:
        design_box = _design_interval(ctx, (m0_lo, m0_hi, m1_lo, m1_hi))
    whitened_box = (b_iv * design_box) * scale_iv
    delta_frobenius_sq = ctx.mpf(0)
    for row in range(region.n_features):
        for column in range(8):
            difference = whitened_box[row, column] - center_iv[row, column]
            delta_upper = ctx.fabs(difference).b
            delta_frobenius_sq += delta_upper * delta_upper
    delta_interval_upper = ctx.sqrt(delta_frobenius_sq).b

    taylor_delta_upper = None
    tangent_delta_upper = None
    derivative_norms = None
    second_derivative_norms = None
    if projector_gap_mode == "taylor_tangent_wedin_1x":
        # Bound A(m)-A0 with a center Taylor expansion. This avoids the large
        # dependency overestimate from independently ranging every exponential
        # entry. The point mismatch between the binary64 center design and the
        # interval-evaluated real design is included explicitly.
        m0_center, m1_center = map(float, center_masses)
        center_box = (m0_center, m0_center, m1_center, m1_center)
        if basis_mode == "state_divided_difference":
            center_model_interval = b_iv * _design_divided_difference_interval(
                ctx, center_box,
            )
        else:
            center_model_interval = b_iv * _design_interval(ctx, center_box)
        center_model_interval = center_model_interval * scale_iv
        center_mismatch_upper = _frobenius_upper(
            ctx, center_model_interval - center_iv,
        )
        projector_center = ctx.eye(region.n_features) - (
            center_iv * gram_inverse * center_iv.T
        )
        if basis_mode == "state_divided_difference":
            feasible_m0_hi = min(m0_hi, m1_hi - 0.08)
            m0_interval = (m0_lo, feasible_m0_hi)
            gap_interval = (max(0.08, m1_lo - m0_hi), m1_hi - m0_lo)
            center_gap = m1_center - m0_center
            half_widths = tuple(
                float(np.nextafter(max(center - lower, upper - center), math.inf))
                for center, (lower, upper) in zip(
                    (m0_center, center_gap), (m0_interval, gap_interval),
                )
            )
            derivative_designs = _divided_difference_derivative_intervals(
                ctx, m0_interval, gap_interval,
            )
            first_designs = derivative_designs[:2]
            second_designs = derivative_designs[2:]
            first_whitened = [(b_iv * matrix) * scale_iv for matrix in first_designs]
            second_whitened = [(b_iv * matrix) * scale_iv for matrix in second_designs]
            first_norms = [_frobenius_upper(ctx, matrix) for matrix in first_whitened]
            projected_first_norms = [
                _frobenius_upper(ctx, projector_center * matrix)
                for matrix in first_whitened
            ]
            second_norms = [_frobenius_upper(ctx, matrix) for matrix in second_whitened]
            h0, h1 = map(lambda value: _exact_binary64(ctx, value), half_widths)
            remainder = (
                h0 * h0 * second_norms[0] / 2
                + h0 * h1 * second_norms[1]
                + h1 * h1 * second_norms[2] / 2
            )
            full_linear = h0 * first_norms[0] + h1 * first_norms[1]
            projected_linear = (
                h0 * projected_first_norms[0]
                + h1 * projected_first_norms[1]
            )
            full_terms = [full_linear + remainder]
            projected_terms = [projected_linear + remainder]
            derivative_norms = {
                "full_first_derivative_frobenius_upper": [
                    _upper_float(value) for value in first_norms
                ],
                "projected_first_derivative_frobenius_upper": [
                    _upper_float(value) for value in projected_first_norms
                ],
                "second_derivative_frobenius_upper": [
                    _upper_float(value) for value in second_norms
                ],
            }
            second_derivative_norms = derivative_norms[
                "second_derivative_frobenius_upper"
            ]
        else:
            half_widths = tuple(
                float(np.nextafter(max(center - lower, upper - center), math.inf))
                for center, lower, upper in (
                    (m0_center, m0_lo, m0_hi),
                    (m1_center, m1_lo, m1_hi),
                )
            )
            mass_centers = (center_masses[0], center_masses[1])
            mass_intervals = ((m0_lo, m0_hi), (m1_lo, m1_hi))
            full_terms = []
            projected_terms = []
            derivative_norms = []
            projected_derivative_norms = []
            second_derivative_norms = []
            for state in (0, 1):
                first_design, second_design = _mass_derivative_intervals(
                    ctx, mass_centers[state], mass_intervals[state], state,
                )
                first_whitened = (b_iv * first_design) * scale_iv
                second_whitened = (b_iv * second_design) * scale_iv
                first_norm = _frobenius_upper(ctx, first_whitened)
                projected_first_norm = _frobenius_upper(
                    ctx, projector_center * first_whitened,
                )
                second_norm = _frobenius_upper(ctx, second_whitened)
                half_width = _exact_binary64(ctx, half_widths[state])
                remainder = half_width * half_width * second_norm / 2
                full_terms.append(half_width * first_norm + remainder)
                projected_terms.append(half_width * projected_first_norm + remainder)
                derivative_norms.append(_upper_float(first_norm))
                projected_derivative_norms.append(_upper_float(projected_first_norm))
                second_derivative_norms.append(_upper_float(second_norm))
            derivative_norms = {
                "full_first_derivative_frobenius_upper": derivative_norms,
                "projected_first_derivative_frobenius_upper": projected_derivative_norms,
                "second_derivative_frobenius_upper": second_derivative_norms,
            }
        taylor_delta_upper = center_mismatch_upper + sum(full_terms, ctx.mpf(0))
        tangent_delta_upper = center_mismatch_upper + sum(projected_terms, ctx.mpf(0))
        derivative_norms = {
            **derivative_norms,
            "center_model_mismatch_frobenius_upper": _upper_float(
                center_mismatch_upper,
            ),
        }
        # Both are valid upper bounds for ||A(m)-A0||F. Their minimum remains
        # an upper bound and is used in Weyl's denominator.
        delta_upper = min(delta_interval_upper, taylor_delta_upper)
    else:
        delta_upper = delta_interval_upper

    if not bool(delta_upper < sigma_min_lower):
        projector_error_upper = ctx.mpf(1)
        full_rank_certified = False
    else:
        # Let A0 be the center design and A=A0+E any design in the box.
        # Weyl gives sigma_min(A) >= sigma_min(A0)-||E||2. For equal column
        # ranks, ||P_A-P_A0||2 is the largest sine of a principal angle, and
        # ||(I-P_A0)P_A||2 <= ||E||2/sigma_min(A). Since ||E||2 <= ||E||F,
        # delta/(sigma0-delta) is an outward upper bound. The legacy route
        # keeps its previous factor-two envelope for artifact reproducibility.
        if projector_gap_mode == "taylor_tangent_wedin_1x":
            # Taylor's projected perturbation bounds ||(I-P0)E||F, while the
            # full perturbation controls sigma_min(A) by Weyl.
            ratio_upper = (
                tangent_delta_upper / (sigma_min_lower - delta_upper)
            ).b
        else:
            factor = 1 if projector_gap_mode == "equal_rank_wedin_1x" else 2
            ratio_upper = (factor * delta_upper / (sigma_min_lower - delta_upper)).b
        projector_error_upper = (ctx.mpf(1) if not bool(ratio_upper < 1)
                                 else ratio_upper)
        full_rank_certified = True

    residual_after_rotation_lower = (
        residual_lower - projector_error_upper * center_norm_upper
    ).a
    residual_after_complement_lower = None
    coefficient_norm_upper = None
    residual_after_coefficient_stability_lower = None
    residual_after_dual_witness_lower = None
    dual_witness_norm_upper = None
    dual_witness_inner_product_lower = None
    dual_witness_projected_norm_upper = None
    dual_witness_used = False
    coefficient_stability_radius_upper = None
    normal_equation_contraction_upper = None
    if (projector_gap_mode == "taylor_tangent_wedin_1x"
            and full_rank_certified):
        # For the boxwise least-squares coefficient c=A^+y,
        # ||c|| <= ||A^T y|| / sigma_min(A)^2. Also
        # ||A^T y|| <= ||A0^T y|| + ||E|| ||y||. Projecting the residual
        # onto the fixed complement of A0 removes A0(c-c0) exactly:
        # (I-P0)(y-Ac) = r0 - (I-P0)E c. This gives a second valid
        # residual lower bound which may be sharper than projector rotation.
        center_transpose_mean = center_iv.T * center_vector
        center_transpose_mean_norm_upper = _frobenius_upper(
            ctx, center_transpose_mean,
        )
        sigma_gap_lower = sigma_min_lower - delta_upper
        coefficient_norm_upper = (
            center_transpose_mean_norm_upper
            + delta_upper * center_norm_upper
        ) / (sigma_gap_lower * sigma_gap_lower)
        coefficient_norm_upper = coefficient_norm_upper.b
        residual_after_complement_lower = (
            residual_lower - tangent_delta_upper * coefficient_norm_upper
        ).a
        # A second coefficient enclosure uses the perturbation equation for
        # normal equations. With G=A^T A, b=A^T y and center solution c0,
        # c-c0=G0^-1[(b-b0)-(G-G0)c]. If ||G0^-1|| ||G-G0||<1, this is a
        # contraction ball around c0 and gives a direct residual enclosure.
        gram_box = whitened_box.T * whitened_box
        gram_variation_upper = _frobenius_upper(ctx, gram_box - gram_iv)
        box_transpose_mean = whitened_box.T * center_vector
        transpose_mean_variation_upper = _frobenius_upper(
            ctx, box_transpose_mean - center_transpose_mean,
        )
        center_coefficient = gram_inverse * center_transpose_mean
        center_coefficient_norm_upper = _frobenius_upper(
            ctx, center_coefficient,
        )
        normal_equation_contraction_upper = (
            inverse_frobenius_upper * gram_variation_upper
        ).b
        if bool(normal_equation_contraction_upper < 1):
            contraction_margin_lower = (
                ctx.mpf(1) - normal_equation_contraction_upper
            ).a
            coefficient_stability_radius_upper = (
                inverse_frobenius_upper
                * (transpose_mean_variation_upper
                   + gram_variation_upper * center_coefficient_norm_upper)
                / contraction_margin_lower
            ).b
            center_design_norm_upper = _frobenius_upper(ctx, center_iv)
            coefficient_stability_error_upper = (
                delta_upper * center_coefficient_norm_upper
                + (center_design_norm_upper + delta_upper)
                * coefficient_stability_radius_upper
            )
            residual_after_coefficient_stability_lower = (
                residual_lower - coefficient_stability_error_upper
            ).a

        if dual_witness_mode == "fixed_center_residual":
            # A fixed dual witness u gives another residual lower bound:
            # ||P_perp(A)y|| >= |u^T y|/||u|| - ||P_A u|| ||y||/||u||.
            # Since ||P_A u|| <= ||A^T u||/sigma_min(A), interval bounds on the
            # eight components of A^T u can be sharper than a global projector
            # rotation bound. The binary64 center residual only proposes u; all
            # subsequent dot products and norms are enclosed by interval arithmetic.
            center_vector_np = transform @ np.asarray(region.mean, dtype=float)
            center_coefficients, *_ = np.linalg.lstsq(
                center_whitened, center_vector_np, rcond=None,
            )
            dual_witness_float = center_vector_np - center_whitened @ center_coefficients
            dual_witness_iv = ctx.matrix([
                _exact_binary64(ctx, float(value)) for value in dual_witness_float
            ])
            witness_norm_sq = ctx.mpf(0)
            for index in range(region.n_features):
                witness_norm_sq += dual_witness_iv[index] * dual_witness_iv[index]
            dual_witness_norm_upper = ctx.sqrt(witness_norm_sq).b
            if bool(dual_witness_norm_upper > 0):
                witness_inner = (dual_witness_iv.T * center_vector)[0]
                dual_witness_inner_product_lower = ctx.fabs(witness_inner).a
                design_transpose_witness = whitened_box.T * dual_witness_iv
                dual_witness_projected_norm_upper = (
                    _frobenius_upper(ctx, design_transpose_witness)
                    / sigma_gap_lower
                ).b
                residual_after_dual_witness_lower = (
                    (dual_witness_inner_product_lower
                     - dual_witness_projected_norm_upper * center_norm_upper).a
                    / dual_witness_norm_upper
                ).a
                dual_witness_used = True
            else:
                dual_witness_inner_product_lower = ctx.mpf(0)
                residual_after_dual_witness_lower = ctx.mpf(0)
        residual_bounds = [
            residual_after_rotation_lower, residual_after_complement_lower,
        ]
        if residual_after_coefficient_stability_lower is not None:
            residual_bounds.append(residual_after_coefficient_stability_lower)
        residual_lower_without_dual_witness = max(residual_bounds)
        if dual_witness_used:
            residual_bounds.append(residual_after_dual_witness_lower)
        residual_after_projection_lower = max(residual_bounds)
    else:
        residual_after_projection_lower = residual_after_rotation_lower
        residual_lower_without_dual_witness = residual_after_projection_lower
    if not bool(residual_after_projection_lower > 0):
        residual_after_projection_lower = ctx.mpf(0)
    q_lower_interval = (
        _exact_binary64(ctx, region.gls_information)
        * residual_after_projection_lower**2
        / (1 + metric_error_upper)
    )
    q_lower = max(0.0, _lower_float(q_lower_interval))
    cutoff = hotelling_cutoff_interval(
        region, precision_dps=max(80, precision_dps),
    )
    cutoff_upper = float(cutoff["cutoff_upper"])
    status = ("BOX_CERTIFIED_OUTSIDE_STORED_HOTELLING_ELLIPSOID"
              if q_lower > cutoff_upper else "UNRESOLVED_BOX_NOT_EXCLUDED")
    return {
        "status": status,
        "box": [m0_lo, m0_hi, m1_lo, m1_hi],
        "center_masses": [float(value) for value in center_masses],
        "quadratic_lower": q_lower,
        "cutoff_upper": cutoff_upper,
        "delta_design_frobenius_upper": _upper_float(delta_upper),
        "delta_design_interval_frobenius_upper": _upper_float(delta_interval_upper),
        "delta_design_taylor_frobenius_upper": (
            None if taylor_delta_upper is None else _upper_float(taylor_delta_upper)
        ),
        "delta_projected_taylor_frobenius_upper": (
            None if tangent_delta_upper is None else _upper_float(tangent_delta_upper)
        ),
        "taylor_derivative_norms": derivative_norms,
        "center_design_sigma_min_lower": _lower_float(sigma_min_lower),
        "center_gram_inverse_frobenius_upper": _upper_float(inverse_frobenius_upper),
        "center_gram_inverse_induced_upper": _upper_float(inverse_induced_upper),
        "sigma_bound_mode": sigma_bound_mode,
        "projector_difference_upper": _upper_float(projector_error_upper),
        "center_residual_norm_lower": _lower_float(residual_lower),
        "center_vector_norm_upper": _upper_float(center_norm_upper),
        "residual_lower_projector_rotation": _lower_float(
            max(ctx.mpf(0), residual_after_rotation_lower),
        ),
        "residual_lower_fixed_center_complement": (
            None if residual_after_complement_lower is None else _lower_float(
                max(ctx.mpf(0), residual_after_complement_lower),
            )
        ),
        "residual_lower_coefficient_stability": (
            None if residual_after_coefficient_stability_lower is None else _lower_float(
                max(ctx.mpf(0), residual_after_coefficient_stability_lower),
            )
        ),
        "residual_lower_dual_witness": (
            None if residual_after_dual_witness_lower is None else _lower_float(
                max(ctx.mpf(0), residual_after_dual_witness_lower),
            )
        ),
        "residual_lower_without_dual_witness": _lower_float(
            max(ctx.mpf(0), residual_lower_without_dual_witness),
        ),
        "dual_witness_norm_upper": (
            None if dual_witness_norm_upper is None else _upper_float(
                dual_witness_norm_upper,
            )
        ),
        "dual_witness_inner_product_lower": (
            None if dual_witness_inner_product_lower is None else _lower_float(
                max(ctx.mpf(0), dual_witness_inner_product_lower),
            )
        ),
        "dual_witness_projected_norm_upper": (
            None if dual_witness_projected_norm_upper is None else _upper_float(
                dual_witness_projected_norm_upper,
            )
        ),
        "residual_lower_combined": _lower_float(residual_after_projection_lower),
        "coefficient_norm_upper_from_normal_equations": (
            None if coefficient_norm_upper is None else _upper_float(
                coefficient_norm_upper,
            )
        ),
        "coefficient_stability_radius_upper": (
            None if coefficient_stability_radius_upper is None else _upper_float(
                coefficient_stability_radius_upper,
            )
        ),
        "normal_equation_contraction_upper": (
            None if normal_equation_contraction_upper is None else _upper_float(
                normal_equation_contraction_upper,
            )
        ),
        "metric_relative_error_frobenius_upper": _upper_float(metric_error_upper),
        "full_rank_certified_for_box": full_rank_certified,
        "projector_gap_mode": projector_gap_mode,
        "column_scale_mode": column_scale_mode,
        "basis_mode": basis_mode,
        "dual_witness_mode": dual_witness_mode,
        "dual_witness_used": dual_witness_used,
        "column_scales": [float(value) for value in column_scales],
        "precision_dps": precision_dps,
        "scope": "one-box arithmetic enclosure only; no continuous global mass projection or statistical-assumption certificate",
    }
