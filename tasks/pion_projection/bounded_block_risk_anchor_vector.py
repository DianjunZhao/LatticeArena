"""Conditional simultaneous Markov confidence boxes for vector anchor means.

This is an optional bridge for a nonlinear ensemble-level fit: it bounds the
mean of each predeclared bounded per-state feature, but does not claim that a
nonlinear fitted mass is itself a per-state scalar. A separate certified
range-propagation step is still required to map the vector box to that fit.
"""
from __future__ import annotations

import math
from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR, ROUND_HALF_EVEN, localcontext
from fractions import Fraction
from numbers import Real
from typing import Any

import numpy as np

_DECIMAL_PRECISION = 120


def _fraction_interval(value: Fraction) -> tuple[Decimal, Decimal]:
    with localcontext(Context(prec=_DECIMAL_PRECISION, rounding=ROUND_FLOOR)) as ctx:
        lower = ctx.divide(Decimal(value.numerator), Decimal(value.denominator))
    with localcontext(Context(prec=_DECIMAL_PRECISION, rounding=ROUND_CEILING)) as ctx:
        upper = ctx.divide(Decimal(value.numerator), Decimal(value.denominator))
    return lower, upper


def _decimal_binary(left: Decimal, right: Decimal, operation, rounding: str) -> Decimal:
    with localcontext(Context(prec=_DECIMAL_PRECISION, rounding=rounding)) as ctx:
        return operation(left, right)


def _decimal_add(
    left: tuple[Decimal, Decimal], right: tuple[Decimal, Decimal],
) -> tuple[Decimal, Decimal]:
    return (
        _decimal_binary(left[0], right[0], lambda x, y: x + y, ROUND_FLOOR),
        _decimal_binary(left[1], right[1], lambda x, y: x + y, ROUND_CEILING),
    )


def _decimal_sub(
    left: tuple[Decimal, Decimal], right: tuple[Decimal, Decimal],
) -> tuple[Decimal, Decimal]:
    return (
        _decimal_binary(left[0], right[1], lambda x, y: x - y, ROUND_FLOOR),
        _decimal_binary(left[1], right[0], lambda x, y: x - y, ROUND_CEILING),
    )


def _decimal_mul(
    left: tuple[Decimal, Decimal], right: tuple[Decimal, Decimal],
) -> tuple[Decimal, Decimal]:
    lower = [
        _decimal_binary(x, y, lambda a, b: a * b, ROUND_FLOOR)
        for x in left for y in right
    ]
    upper = [
        _decimal_binary(x, y, lambda a, b: a * b, ROUND_CEILING)
        for x in left for y in right
    ]
    return min(lower), max(upper)


def _decimal_div(
    left: tuple[Decimal, Decimal], right: tuple[Decimal, Decimal],
) -> tuple[Decimal, Decimal]:
    if right[0] <= 0 <= right[1]:
        raise ValueError("directed Decimal denominator must exclude zero")
    lower = [
        _decimal_binary(x, y, lambda a, b: a / b, ROUND_FLOOR)
        for x in left for y in right
    ]
    upper = [
        _decimal_binary(x, y, lambda a, b: a / b, ROUND_CEILING)
        for x in left for y in right
    ]
    return min(lower), max(upper)


def _decimal_sqrt(
    value: tuple[Decimal, Decimal],
) -> tuple[Decimal, Decimal]:
    if value[0] < 0:
        raise ValueError("directed square-root interval must be nonnegative")

    def enclose(endpoint: Decimal) -> tuple[Decimal, Decimal]:
        nearest = endpoint.sqrt(
            context=Context(prec=_DECIMAL_PRECISION, rounding=ROUND_HALF_EVEN)
        )
        lower = nearest.next_minus(
            context=Context(prec=_DECIMAL_PRECISION, rounding=ROUND_FLOOR)
        )
        upper = nearest.next_plus(
            context=Context(prec=_DECIMAL_PRECISION, rounding=ROUND_CEILING)
        )
        return max(Decimal(0), lower), upper

    return enclose(value[0])[0], enclose(value[1])[1]


def _decimal_ln(value: tuple[Decimal, Decimal]) -> tuple[Decimal, Decimal]:
    if value[0] <= 0:
        raise ValueError("directed logarithm interval must be positive")

    def enclose(endpoint: Decimal) -> tuple[Decimal, Decimal]:
        nearest = endpoint.ln(
            context=Context(prec=_DECIMAL_PRECISION, rounding=ROUND_HALF_EVEN)
        )
        lower = nearest.next_minus(
            context=Context(prec=_DECIMAL_PRECISION, rounding=ROUND_FLOOR)
        )
        upper = nearest.next_plus(
            context=Context(prec=_DECIMAL_PRECISION, rounding=ROUND_CEILING)
        )
        return lower, upper

    return enclose(value[0])[0], enclose(value[1])[1]


def _fraction_float_outward(value: Fraction, direction: str) -> float:
    if direction not in {"down", "up"}:
        raise ValueError("direction must be 'down' or 'up'")
    interval = _fraction_interval(value)
    endpoint = interval[0] if direction == "down" else interval[1]
    try:
        result = float(endpoint)
    except (OverflowError, ValueError) as exc:
        raise ValueError("outward binary64 conversion overflowed") from exc
    if not math.isfinite(result):
        raise ValueError("outward binary64 conversion overflowed")
    represented = Decimal.from_float(result)
    if direction == "down" and represented > endpoint:
        result = math.nextafter(result, -math.inf)
    elif direction == "up" and represented < endpoint:
        result = math.nextafter(result, math.inf)
    if not math.isfinite(result):
        raise ValueError("outward binary64 conversion overflowed")
    return result


def _decimal_float_outward(value: Decimal, direction: str) -> float:
    if direction not in {"down", "up"}:
        raise ValueError("direction must be 'down' or 'up'")
    try:
        result = float(value)
    except (OverflowError, ValueError) as exc:
        raise ValueError("outward binary64 conversion overflowed") from exc
    if not math.isfinite(result):
        raise ValueError("outward binary64 conversion overflowed")
    represented = Decimal.from_float(result)
    if direction == "down" and represented > value:
        result = math.nextafter(result, -math.inf)
    elif direction == "up" and represented < value:
        result = math.nextafter(result, math.inf)
    if not math.isfinite(result):
        raise ValueError("outward binary64 conversion overflowed")
    return result


def _markov_radius_interval(
    *,
    blocks: int,
    family: int,
    gamma: Fraction,
    alpha: Fraction,
    width: Fraction,
) -> tuple[Decimal, Decimal]:
    log_argument = Fraction(2 * family, 1) / alpha
    log_tail = _decimal_ln(_fraction_interval(log_argument))
    gamma_interval = _fraction_interval(gamma)
    variance_bound = width * width / 4
    linear_factor = Fraction(20, 1) * width
    linear = _decimal_mul(
        _fraction_interval(linear_factor),
        log_tail,
    )
    variance_factor = (
        Fraction(8, 1)
        * (Fraction(blocks, 1) + Fraction(1, 1) / gamma)
        * variance_bound
    )
    variance = _decimal_mul(
        _fraction_interval(variance_factor),
        log_tail,
    )
    discriminant = _decimal_add(
        _decimal_mul(linear, linear),
        _decimal_mul(
            _fraction_interval(Fraction(4, 1)),
            _decimal_mul(gamma_interval, variance),
        ),
    )
    root = _decimal_sqrt(discriminant)
    numerator = _decimal_add(linear, root)
    denominator = _decimal_mul(
        _fraction_interval(Fraction(2, 1)),
        gamma_interval,
    )
    sum_deviation = _decimal_div(numerator, denominator)
    return _decimal_div(
        sum_deviation,
        _fraction_interval(Fraction(blocks, 1)),
    )


def _finite_real(value: object) -> bool:
    if not isinstance(value, Real) or isinstance(value, bool):
        return False
    try:
        return math.isfinite(float(value))
    except (OverflowError, TypeError, ValueError):
        return False


def markov_anchor_mean_box(
    samples: object,
    *,
    support_bounds: object,
    gamma_ps_lower: float,
    alpha_anchor: float,
    initial_law_tv_bound: float = 0.0,
    burn_in_units: int = 0,
    stationary_start: bool = True,
) -> dict[str, Any]:
    """Bound a vector of anchor-chain feature means simultaneously.

    ``samples`` has shape ``(n_anchor_states, n_features)``; all columns must
    be fixed measurable functions of the same chain state at every retained
    post-burn-in state. ``support_bounds[j]`` is a pre-established finite
    interval for feature ``j``. A common pseudo-gap lower bound applies to the
    same anchor chain for all coordinates.

    The corrected scalar Bernstein inequality is applied componentwise with
    family size ``n_features``. A single path-level initial-law TV budget is
    subtracted once from ``alpha_anchor`` before the union bound. The result
    covers the vector mean; it does not propagate the box through a nonlinear
    fit or establish the required correspondence to ``m_star``. Input values
    are first canonicalized to binary64; exact dyadic fractions then represent
    those values exactly for the mean, support width and alpha/TV subtraction.
    Invalid rows fail the whole call and are never silently removed.
    """
    raw = np.asarray(samples)
    if raw.ndim != 2 or min(raw.shape) < 1:
        raise ValueError("samples must have shape (n_anchor_states, n_features)")
    if np.iscomplexobj(raw):
        if np.any(np.imag(raw) != 0):
            raise ValueError("samples must be real-valued features")
        raw = np.real(raw)
    if not np.issubdtype(raw.dtype, np.number):
        raise ValueError("samples must be numeric")
    try:
        values = raw.astype(float, copy=False)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError("samples must be finite real numbers") from exc
    if not np.isfinite(values).all():
        raise ValueError("samples must be finite real numbers")

    raw_bounds = np.asarray(support_bounds)
    if (raw_bounds.shape != (values.shape[1], 2)
            or np.iscomplexobj(raw_bounds)
            or not np.issubdtype(raw_bounds.dtype, np.number)):
        raise ValueError("support_bounds must have shape (n_features, 2) and be real numeric")
    bounds = raw_bounds.astype(float, copy=False)
    if (not np.isfinite(bounds).all()
            or np.any(bounds[:, 0] >= bounds[:, 1])):
        raise ValueError("each support interval must be finite and increasing")

    if np.any(values < bounds[:, 0]) or np.any(values > bounds[:, 1]):
        raise ValueError("samples fall outside the predeclared feature support")
    if not _finite_real(gamma_ps_lower) or not 0 < gamma_ps_lower <= 1:
        raise ValueError("gamma_ps_lower must be finite and in (0, 1]")
    if not _finite_real(alpha_anchor) or not 0 < alpha_anchor < 1:
        raise ValueError("alpha_anchor must be finite and in (0, 1)")
    if (not _finite_real(initial_law_tv_bound)
            or not 0 <= initial_law_tv_bound < alpha_anchor):
        raise ValueError("initial_law_tv_bound must be in [0, alpha_anchor)")
    if (isinstance(burn_in_units, (bool, np.bool_))
            or not isinstance(burn_in_units, (int, np.integer))
            or burn_in_units < 0):
        raise ValueError("burn_in_units must be a nonnegative integer")
    if not isinstance(stationary_start, (bool, np.bool_)):
        raise ValueError("stationary_start must be boolean")
    if stationary_start and (burn_in_units != 0 or initial_law_tv_bound != 0):
        raise ValueError("stationary start requires zero burn-in and zero TV bound")
    if not stationary_start and burn_in_units < 1:
        raise ValueError("post-burn-in start requires a positive burn-in count")

    n_states, n_features = values.shape
    gamma_fraction = Fraction.from_float(float(gamma_ps_lower))
    alpha_fraction = Fraction.from_float(float(alpha_anchor))
    tv_fraction = Fraction.from_float(float(initial_law_tv_bound))
    alpha_stationary_fraction = alpha_fraction - tv_fraction
    if alpha_stationary_fraction <= 0:
        raise ValueError("initial_law_tv_bound must be smaller than alpha_anchor")
    alpha_stationary_lower = _fraction_float_outward(
        alpha_stationary_fraction, "down",
    )
    coverage_lower = _fraction_float_outward(Fraction(1, 1) - alpha_fraction, "down")
    feature_bounds = []
    for j in range(n_features):
        lower, upper = map(float, bounds[j])
        lower_fraction = Fraction.from_float(lower)
        upper_fraction = Fraction.from_float(upper)
        width_fraction = upper_fraction - lower_fraction
        mean_fraction = sum(
            (Fraction.from_float(float(value)) for value in values[:, j]),
            Fraction(0, 1),
        ) / n_states
        mean_interval = _fraction_interval(mean_fraction)
        radius_interval = _markov_radius_interval(
            blocks=n_states,
            gamma=gamma_fraction,
            family=n_features,
            alpha=alpha_stationary_fraction,
            width=width_fraction,
        )
        raw_radius_interval_outward = [
            _decimal_float_outward(radius_interval[0], "down"),
            _decimal_float_outward(radius_interval[1], "up"),
        ]
        raw_radius_upper = radius_interval[1]
        if Fraction(raw_radius_upper) >= width_fraction:
            capped_radius_fraction = width_fraction
        else:
            capped_radius_fraction = Fraction(raw_radius_upper)
        capped_radius_interval = _fraction_interval(capped_radius_fraction)
        capped_radius = _fraction_float_outward(capped_radius_fraction, "up")
        confidence_lower_decimal = _decimal_sub(
            mean_interval, capped_radius_interval,
        )[0]
        confidence_upper_decimal = _decimal_add(
            mean_interval, capped_radius_interval,
        )[1]
        if Fraction(confidence_lower_decimal) <= lower_fraction:
            confidence_lower = lower
        else:
            confidence_lower = _decimal_float_outward(
                confidence_lower_decimal, "down",
            )
        if Fraction(confidence_upper_decimal) >= upper_fraction:
            confidence_upper = upper
        else:
            confidence_upper = _decimal_float_outward(
                confidence_upper_decimal, "up",
            )
        try:
            sample_mean = float(mean_fraction)
        except OverflowError as exc:
            raise ValueError("sample mean is not representable in binary64") from exc
        if not math.isfinite(sample_mean):
            raise ValueError("sample mean is not representable in binary64")
        feature_bounds.append({
            "feature_index": j,
            "support": [lower, upper],
            "sample_mean": sample_mean,
            "sample_mean_interval_outward": [
                _fraction_float_outward(mean_fraction, "down"),
                _fraction_float_outward(mean_fraction, "up"),
            ],
            "raw_bernstein_radius": raw_radius_interval_outward[1],
            "raw_bernstein_radius_interval_outward": raw_radius_interval_outward,
            "capped_radius": capped_radius,
            "confidence_interval": [
                confidence_lower,
                confidence_upper,
            ],
            "coordinate_family_size": n_features,
            "stationary_alpha": alpha_stationary_lower,
            "stationary_alpha_interval_outward": [
                _fraction_float_outward(alpha_stationary_fraction, "down"),
                _fraction_float_outward(alpha_stationary_fraction, "up"),
            ],
        })

    return {
        "status": "CONDITIONAL_MARKOV_VECTOR_MEAN_BOX_ONLY",
        "method": "componentwise corrected Markov Bernstein with a Bonferroni union bound",
        "sample_count_n_A": n_states,
        "feature_count": n_features,
        "gamma_ps_lower_assumed": float(gamma_ps_lower),
        "alpha_anchor": float(alpha_anchor),
        "initial_law_tv_bound": float(initial_law_tv_bound),
        "stationary_alpha_after_tv": alpha_stationary_lower,
        "stationary_alpha_after_tv_interval_outward": [
            _fraction_float_outward(alpha_stationary_fraction, "down"),
            _fraction_float_outward(alpha_stationary_fraction, "up"),
        ],
        "burn_in_units": int(burn_in_units),
        "stationary_start": bool(stationary_start),
        "input_numeric_contract": (
            "finite real inputs are canonicalized to binary64; exact dyadic "
            "reductions enclose the resulting values"
        ),
        "feature_intervals": feature_bounds,
        "denominators": {
            "vector_box": {"planned": 1, "valid": 1, "failed": 0, "abstained": 0},
            "anchor_state_rows": {
                "planned": n_states, "valid": n_states,
                "failed": 0, "abstained": 0,
            },
            "feature_coordinates": {
                "planned": n_features, "valid": n_features,
                "failed": 0, "abstained": 0,
            },
        },
        "joint_coverage_probability_lower_bound": coverage_lower,
        "coverage_status": "conditional on all stated chain, support and receipt assumptions",
        "fit_target_interval": None,
        "common_bias_bound_C": None,
        "certified": False,
        "physical_score": None,
        "data_access": "in_memory_argument_only",
        "required_assumptions": [
            "each feature is a fixed measurable scalar of the same anchor-chain state",
            "all retained rows use the same time-homogeneous anchor chain",
            "all planned rows are present and valid; invalid or missing rows are not dropped",
            "each feature support is established independently of the observed sample values",
            "gamma_ps_lower is justified for this anchor chain",
            "stationary start or the post-burn-in path law has the declared TV bound",
            "alpha_anchor covers the single joint vector box and is not reused as per-coordinate alpha",
            "a separately certified fit-range map is required to connect this box to m_star",
        ],
    }
