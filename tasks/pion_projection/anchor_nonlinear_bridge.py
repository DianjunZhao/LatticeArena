"""Conditional four-moment bridge from a per-state PP map to its ensemble map.

This module propagates a simultaneous confidence box for
``(E[C4], E[(C3+C5)/2], E[r], E[r**2])`` through the denominator-weight and
Jensen-curvature terms of ``g(r)=acosh(r)``. It does not authenticate the
feature supports, Markov receipts, positive-spectrum premise, spectral bias,
or target alignment; consequently it never certifies a physical score.
"""
from __future__ import annotations

from hashlib import sha256
from decimal import (
    Context,
    Decimal,
    ROUND_CEILING,
    ROUND_FLOOR,
    ROUND_HALF_EVEN,
    localcontext,
)
from fractions import Fraction
import json
import math
from numbers import Real
from typing import Any

import numpy as np

from core.source_integrity import SourceByteSnapshot
from .anchor_scalar_reader import (
    FEATURE_VECTOR_RESULT_SCHEMA,
    MAP_ID,
    SCALAR_RATIO_ROUNDING_ABS_UPPER,
    SCALAR_MAP_ROUNDING_ABS_UPPER,
    SUPPORT as SCALAR_SUPPORT,
    anchor_scalar_features,
    read_anchor_scalar_snapshot,
)
from .bounded_block_risk_anchor_vector import markov_anchor_mean_box


SCHEMA = "pion-anchor-nonlinear-bridge-v1"
SUPPORT_RECEIPT_SCHEMA = "pion-anchor-feature-support-receipt-v1"
SUPPORT_RECEIPT_NAME = "anchor_feature_support_receipt"
FEATURE_ORDER = ("u_C4", "v_half_C3_plus_C5", "r_v_over_u", "r_squared")
R_SUPPORT = (math.cosh(SCALAR_SUPPORT[0]), math.cosh(SCALAR_SUPPORT[1]))
_INTERVAL_FIELDS = ("u_C4", "v_half_C3_plus_C5", "r_v_over_u", "r_squared")


def _finite_real(value: object, label: str) -> float:
    if not isinstance(value, Real) or isinstance(value, (bool, np.bool_)):
        raise ValueError(f"{label} must be a finite real number")
    try:
        result = float(value)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(f"{label} must be a finite real number") from exc
    if not math.isfinite(result):
        raise ValueError(f"{label} must be a finite real number")
    return result


def _interval(value: object, label: str, *, allow_point: bool = True) -> tuple[float, float]:
    if not isinstance(value, (list, tuple, np.ndarray)) or len(value) != 2:
        raise ValueError(f"{label} must be a two-element interval")
    lower = _finite_real(value[0], f"{label}.lower")
    upper = _finite_real(value[1], f"{label}.upper")
    if lower > upper or (not allow_point and lower == upper):
        raise ValueError(f"{label} endpoints are not increasing")
    return lower, upper


def _read_support_receipt(
    snapshot: SourceByteSnapshot, name: str, source: dict[str, Any],
) -> tuple[dict[str, Any], str]:
    payload = snapshot.read_bytes(name)
    digest = sha256(payload).hexdigest()
    if digest != snapshot.expected_hashes.get(name):
        raise ValueError("support receipt bytes do not match the captured snapshot hash")

    def no_duplicates(pairs):
        result = {}
        for key, value in pairs:
            if key in result:
                raise ValueError(f"duplicate support receipt key: {key}")
            result[key] = value
        return result

    try:
        receipt = json.loads(
            payload.decode("utf-8"), object_pairs_hook=no_duplicates,
            parse_constant=lambda token: (_ for _ in ()).throw(
                ValueError(f"non-finite support receipt value {token}")),
        )
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise ValueError("support receipt must be valid UTF-8 JSON") from exc
    expected_keys = {
        "schema", "receipt_id", "feature_order", "feature_support_bounds",
        "scalar_map_id", "split_id", "chain_id", "source_protocol_sha256",
        "state_ids_sha256", "correlator_data_sha256", "derivation",
        "independent_of_observed_samples",
    }
    if not isinstance(receipt, dict) or set(receipt) != expected_keys:
        raise ValueError("support receipt fields do not match the frozen schema")
    if receipt["schema"] != SUPPORT_RECEIPT_SCHEMA:
        raise ValueError("support receipt schema mismatch")
    if receipt["feature_order"] != list(FEATURE_ORDER):
        raise ValueError("support receipt feature order mismatch")
    if (not isinstance(receipt["receipt_id"], str) or not receipt["receipt_id"].strip()
            or not isinstance(receipt["derivation"], str) or not receipt["derivation"].strip()
            or receipt["independent_of_observed_samples"] is not True):
        raise ValueError("support receipt requires ID, derivation, and predeclared support flag")
    state_ids = np.asarray(source["state_ids"], dtype="<i8")
    expected_ids_hash = sha256(np.ascontiguousarray(state_ids).tobytes()).hexdigest()
    expected_binding = {
        "scalar_map_id": MAP_ID,
        "split_id": source["split_id"],
        "chain_id": source["chain_id"],
        "source_protocol_sha256": source["source_hashes"]["anchor_protocol"],
        "state_ids_sha256": expected_ids_hash,
        "correlator_data_sha256": source["source_hashes"]["anchor_correlator_data"],
    }
    if any(receipt[key] != value for key, value in expected_binding.items()):
        raise ValueError("support receipt source/map binding does not match the captured anchor snapshot")
    bounds = np.asarray(receipt["feature_support_bounds"])
    if (bounds.shape != (4, 2) or np.iscomplexobj(bounds)
            or not np.issubdtype(bounds.dtype, np.number)):
        raise ValueError("support receipt bounds must be a real (4,2) array")
    bounds = bounds.astype(float, copy=False)
    if not np.isfinite(bounds).all() or np.any(bounds[:, 0] >= bounds[:, 1]):
        raise ValueError("support receipt bounds must be finite increasing intervals")
    if np.any(bounds[:2, 0] <= 0.0):
        raise ValueError("support receipt must prove statewise u,v positivity")
    r_support = _interval(bounds[2], "support receipt r interval", allow_point=False)
    if r_support[0] < R_SUPPORT[0] or r_support[1] > R_SUPPORT[1]:
        raise ValueError("support receipt r range exceeds the frozen scalar-map support")
    if not _r_squared_support_is_outward(r_support, tuple(bounds[3])):
        raise ValueError("support receipt r_squared range does not outwardly enclose its r range")
    receipt["feature_support_bounds"] = bounds.tolist()
    return receipt, digest


_DECIMAL_PRECISION = 100


def _decimal_context(rounding: str) -> Context:
    return Context(prec=_DECIMAL_PRECISION, rounding=rounding)


def _decimal_exact(value: float) -> Decimal:
    """Represent a binary64 endpoint exactly, not through a decimal string."""
    return Decimal.from_float(float(value))


def _decimal_binary(left: Decimal, right: Decimal, operation, rounding: str) -> Decimal:
    with localcontext(_decimal_context(rounding)) as context:
        return operation(left, right)


def _decimal_add(a: tuple[Decimal, Decimal], b: tuple[Decimal, Decimal]):
    return (
        _decimal_binary(a[0], b[0], lambda x, y: x + y, ROUND_FLOOR),
        _decimal_binary(a[1], b[1], lambda x, y: x + y, ROUND_CEILING),
    )


def _decimal_sub(a: tuple[Decimal, Decimal], b: tuple[Decimal, Decimal]):
    return (
        _decimal_binary(a[0], b[1], lambda x, y: x - y, ROUND_FLOOR),
        _decimal_binary(a[1], b[0], lambda x, y: x - y, ROUND_CEILING),
    )


def _decimal_mul(a: tuple[Decimal, Decimal], b: tuple[Decimal, Decimal]):
    lower_products = [
        _decimal_binary(x, y, lambda p, q: p * q, ROUND_FLOOR)
        for x in a for y in b
    ]
    upper_products = [
        _decimal_binary(x, y, lambda p, q: p * q, ROUND_CEILING)
        for x in a for y in b
    ]
    return min(lower_products), max(upper_products)


def _decimal_div(a: tuple[Decimal, Decimal], b: tuple[Decimal, Decimal]):
    if b[0] <= 0 <= b[1]:
        raise ValueError("decimal interval denominator must exclude zero")
    lower_quotients = [
        _decimal_binary(x, y, lambda p, q: p / q, ROUND_FLOOR)
        for x in a for y in b
    ]
    upper_quotients = [
        _decimal_binary(x, y, lambda p, q: p / q, ROUND_CEILING)
        for x in a for y in b
    ]
    return min(lower_quotients), max(upper_quotients)


def _decimal_sqrt(value: tuple[Decimal, Decimal]):
    if value[0] < 0:
        raise ValueError("decimal square-root interval must be nonnegative")

    def one(endpoint: Decimal) -> tuple[Decimal, Decimal]:
        context = _decimal_context(ROUND_HALF_EVEN)
        nearest = endpoint.sqrt(context=context)
        # Decimal.sqrt is correctly rounded to nearest; adjacent context values
        # therefore enclose the exact root even when the nearest value is exact.
        return max(Decimal(0), nearest.next_minus(context=context)), nearest.next_plus(context=context)

    return one(value[0])[0], one(value[1])[1]


def _decimal_ln_point(value: Decimal) -> tuple[Decimal, Decimal]:
    if value <= 0:
        raise ValueError("decimal logarithm argument must be positive")
    context = _decimal_context(ROUND_HALF_EVEN)
    nearest = value.ln(context=context)
    return nearest.next_minus(context=context), nearest.next_plus(context=context)


def _decimal_acosh_interval(value: tuple[Decimal, Decimal]) -> tuple[Decimal, Decimal]:
    """Enclose acosh on an interval strictly above one using directed operations."""
    if value[0] <= 1 or value[0] > value[1]:
        raise ValueError("acosh interval must be ordered and strictly above one")
    one = (Decimal(1), Decimal(1))
    radical = _decimal_sqrt(_decimal_mul(
        _decimal_sub(value, one), _decimal_add(value, one),
    ))
    logarithm_argument = _decimal_add(value, radical)
    return (
        _decimal_ln_point(logarithm_argument[0])[0],
        _decimal_ln_point(logarithm_argument[1])[1],
    )


def _support_jensen_difference_interval(
    mean_r: tuple[Decimal, Decimal],
    weighted_r: tuple[Decimal, Decimal],
    support: tuple[float, float],
) -> tuple[Decimal, Decimal]:
    """Bound E[acosh(r)]-acosh(E[u*r]/E[u]) from support and E[r].

    Concavity gives the secant/chord lower bound and Jensen's upper bound.
    The endpoints are sharp for the stated support and first moment alone:
    endpoint mixtures attain the chord and a point mass attains Jensen.
    """
    a, b = map(_decimal_exact, support)
    ga = _decimal_acosh_interval((a, a))
    gb = _decimal_acosh_interval((b, b))
    width = _decimal_sub((b, b), (a, a))
    slope = _decimal_div(_decimal_sub(gb, ga), width)

    def chord_at(point: Decimal) -> tuple[Decimal, Decimal]:
        offset = _decimal_sub((point, point), (a, a))
        return _decimal_add(ga, _decimal_mul(slope, offset))

    lower_chord = chord_at(mean_r[0])
    lower_g_weighted = _decimal_acosh_interval((weighted_r[1], weighted_r[1]))
    upper_g_mean = _decimal_acosh_interval((mean_r[1], mean_r[1]))
    upper_g_weighted = _decimal_acosh_interval((weighted_r[0], weighted_r[0]))
    lower = _decimal_sub(lower_chord, lower_g_weighted)[0]
    upper = _decimal_sub(upper_g_mean, upper_g_weighted)[1]
    return lower, upper


def _float_outward(value: Decimal, *, direction: str) -> float:
    result = float(value)
    if math.isinf(result):
        if direction == "down" and result > 0:
            return math.nextafter(result, -math.inf)
        if direction == "up" and result < 0:
            return math.nextafter(result, math.inf)
        raise ValueError("decimal interval endpoint overflows binary64")
    represented = Decimal.from_float(result)
    if direction == "down" and represented > value:
        result = math.nextafter(result, -math.inf)
    elif direction == "up" and represented < value:
        result = math.nextafter(result, math.inf)
    elif direction not in {"down", "up"}:
        raise ValueError("direction must be 'down' or 'up'")
    return result


def _float_outward_fraction(value: Fraction, *, lower: bool) -> float:
    result = float(value)
    represented = Fraction.from_float(result)
    if lower and represented > value:
        result = math.nextafter(result, -math.inf)
    elif not lower and represented < value:
        result = math.nextafter(result, math.inf)
    return result


def _float_interval_outward(value: tuple[Decimal, Decimal]) -> list[float]:
    return [
        _float_outward(value[0], direction="down"),
        _float_outward(value[1], direction="up"),
    ]


def _r_squared_support_bounds(r_support: tuple[float, float]) -> list[float]:
    interval = (_decimal_exact(r_support[0]), _decimal_exact(r_support[1]))
    return _float_interval_outward(_decimal_mul(interval, interval))


def _r_squared_support_is_outward(
    r_support: tuple[float, float], squared_support: tuple[float, float],
) -> bool:
    exact_outer = _decimal_mul(
        (_decimal_exact(r_support[0]), _decimal_exact(r_support[1])),
        (_decimal_exact(r_support[0]), _decimal_exact(r_support[1])),
    )
    return (_decimal_exact(squared_support[0]) <= exact_outer[0]
            and _decimal_exact(squared_support[1]) >= exact_outer[1])


def propagate_anchor_bridge_from_mean_box(
    mean_intervals: dict[str, object],
    *,
    r_support_interval: object = R_SUPPORT,
    spectral_bias_interval: object,
    target_alignment_abs_bound: float,
    score_scale_R: float,
) -> dict[str, Any]:
    """Outward-propagate a simultaneous four-feature box with Decimal bounds.

    Every supplied binary64 interval endpoint is treated as its exact dyadic
    value. The algebraic bridge operations use 100-digit Decimal contexts with
    floor/ceiling rounding; square roots use Decimal's correctly rounded
    nearest result expanded by adjacent context values. Final binary64 values
    are rounded outward after an exact Decimal comparison. Input interval
    coverage, support receipts, Markov coverage, and scientific bounds remain
    caller obligations, so ``certified`` remains false.
    """
    if not isinstance(mean_intervals, dict) or set(mean_intervals) != set(_INTERVAL_FIELDS):
        raise ValueError(f"mean_intervals keys must be exactly {list(_INTERVAL_FIELDS)!r}")
    intervals = {name: _interval(mean_intervals[name], name) for name in _INTERVAL_FIELDS}
    u_float = intervals["u_C4"]
    v_float = intervals["v_half_C3_plus_C5"]
    c_float = intervals["r_v_over_u"]
    d_float = intervals["r_squared"]
    if u_float[0] <= 0.0:
        raise ValueError("E[u_C4] lower endpoint must be strictly positive")
    if v_float[0] <= 0.0:
        raise ValueError("E[v] lower endpoint must be strictly positive")

    r_lo, r_hi = _interval(r_support_interval, "r_support_interval", allow_point=False)
    if r_lo < R_SUPPORT[0] or r_hi > R_SUPPORT[1] or r_lo <= 1.0:
        raise ValueError("r_support_interval must be a nontrivial subset of the frozen t=4 map support")

    r_support_d = (_decimal_exact(r_lo), _decimal_exact(r_hi))
    r2_support_d = _decimal_mul(r_support_d, r_support_d)
    c = (max(_decimal_exact(r_lo), _decimal_exact(c_float[0])),
         min(_decimal_exact(r_hi), _decimal_exact(c_float[1])))
    d = (max(r2_support_d[0], _decimal_exact(d_float[0])),
         min(r2_support_d[1], _decimal_exact(d_float[1])))
    if c[0] > c[1] or d[0] > d[1]:
        raise ValueError("mean box is incompatible with the frozen per-state r support")

    u = (_decimal_exact(u_float[0]), _decimal_exact(u_float[1]))
    v = (_decimal_exact(v_float[0]), _decimal_exact(v_float[1]))
    ratio = _decimal_div(v, u)
    s = (max(_decimal_exact(r_lo), ratio[0]),
         min(_decimal_exact(r_hi), ratio[1]))
    if s[0] > s[1] or s[0] <= 1:
        raise ValueError("weighted ratio interval is empty or reaches the acosh singularity")

    one = (Decimal(1), Decimal(1))
    two = (Decimal(2), Decimal(2))
    s_squared = _decimal_mul(s, s)
    derivative_argument = _decimal_sub(s_squared, one)
    if derivative_argument[0] <= 0:
        raise ValueError("weighted ratio interval reaches the acosh singularity")
    derivative_sqrt = _decimal_sqrt(derivative_argument)
    gprime = _decimal_div(one, derivative_sqrt)
    # g'(s) decreases for s>1, so ordered interval arithmetic already gives
    # the correct monotone enclosure; retain it as an interval for h.
    delta = _decimal_sub(c, (s[0], s[1]))
    h = _decimal_mul(gprime, delta)

    # For a fixed s, d - 2*s*c + s^2 increases with d and decreases with c.
    # With those endpoints fixed the remaining quadratic is convex in s, so
    # its maximum on the complete s interval occurs at an endpoint.
    variance_upper_candidates = []
    for endpoint in s:
        s_point = (endpoint, endpoint)
        product = _decimal_mul(_decimal_mul(two, s_point), (c[0], c[0]))
        square = _decimal_mul(s_point, s_point)
        expression = _decimal_add(
            _decimal_sub((d[1], d[1]), product), square,
        )
        variance_upper_candidates.append(expression[1])
    variance_upper = max(Decimal(0), *variance_upper_candidates)

    r_point = (_decimal_exact(r_lo), _decimal_exact(r_lo))
    r_squared = _decimal_mul(r_point, r_point)
    curvature_argument = _decimal_sub(r_squared, one)
    if curvature_argument[0] <= 0:
        raise ValueError("support lower endpoint reaches the acosh curvature singularity")
    curvature_root = _decimal_sqrt(curvature_argument)
    curvature_three_halves = _decimal_mul(curvature_argument, curvature_root)
    denominator = _decimal_mul(two, curvature_three_halves)
    curvature_factor = _decimal_div(r_point, denominator)
    j = _decimal_mul(curvature_factor, (Decimal(0), variance_upper))[1]

    spectral_float = _interval(spectral_bias_interval, "spectral_bias_interval")
    if spectral_float[0] < 0.0:
        raise ValueError("spectral_bias_interval must be nonnegative")
    alignment_float = _finite_real(target_alignment_abs_bound, "target_alignment_abs_bound")
    scale_float = _finite_real(score_scale_R, "score_scale_R")
    if alignment_float < 0.0 or scale_float <= 0.0:
        raise ValueError("alignment bound must be nonnegative and score scale positive")
    spectral = (_decimal_exact(spectral_float[0]), _decimal_exact(spectral_float[1]))
    alignment = _decimal_exact(alignment_float)
    scale = _decimal_exact(scale_float)

    nonlinear = _decimal_sub((h[0], h[1]), (Decimal(0), j))
    support_nonlinear = _support_jensen_difference_interval(c, s, (r_lo, r_hi))
    nonlinear = (
        max(nonlinear[0], support_nonlinear[0]),
        min(nonlinear[1], support_nonlinear[1]),
    )
    if nonlinear[0] > nonlinear[1]:
        raise ValueError("four-moment box conflicts with the support-based Jensen enclosure")
    base_total = _decimal_add(nonlinear, spectral)
    ideal_total = (
        _decimal_binary(base_total[0], alignment, lambda x, y: x - y, ROUND_FLOOR),
        _decimal_binary(base_total[1], alignment, lambda x, y: x + y, ROUND_CEILING),
    )
    scalar_map_error = Decimal.from_float(SCALAR_MAP_ROUNDING_ABS_UPPER)
    total = _decimal_add(ideal_total, (scalar_map_error.copy_negate(), scalar_map_error))
    # Decimal.__abs__ is context-rounded; copy_abs preserves the exact endpoint
    # before the final directed conversion to binary64.
    common_bias = max(total[0].copy_abs(), total[1].copy_abs())
    ratio_c = _decimal_div((common_bias, common_bias), (scale, scale))[1]
    passes = ratio_c <= Decimal("0.01")

    return {
        "schema": SCHEMA,
        "status": "CONDITIONAL_BRIDGE_WITHIN_BUDGET" if passes
                 else "CONDITIONAL_BRIDGE_EXCEEDS_BUDGET",
        "feature_order": list(FEATURE_ORDER),
        "per_state_r_support": [r_lo, r_hi],
        "frozen_scalar_map_r_support": list(R_SUPPORT),
        "mean_intervals": {name: list(intervals[name]) for name in _INTERVAL_FIELDS},
        "weighted_ratio_interval_s": _float_interval_outward(s),
        "unweighted_r_mean_interval": _float_interval_outward(c),
        "r_second_moment_interval": _float_interval_outward(d),
        "weight_shift_h_interval": _float_interval_outward(h),
        "jensen_remainder_interval": [
            _float_outward(j.copy_negate(), direction="down"), 0.0,
        ],
        "support_jensen_difference_interval": _float_interval_outward(support_nonlinear),
        "nonlinear_map_difference_interval": _float_interval_outward(nonlinear),
        "spectral_bias_interval": list(spectral_float),
        "target_alignment_interval": [-alignment_float, alignment_float],
        "ideal_anchor_to_target_bias_interval": _float_interval_outward(ideal_total),
        "anchor_to_target_bias_interval": _float_interval_outward(total),
        "scalar_map_rounding_abs_upper": SCALAR_MAP_ROUNDING_ABS_UPPER,
        "common_bias_upper_C": _float_outward(common_bias, direction="up"),
        "score_scale_R": scale_float,
        "common_bias_over_R": _float_outward(ratio_c, direction="up"),
        "required_C_over_R": 0.01,
        "joint_box_coverage": "conditional; caller must supply simultaneous intervals",
        "additional_bound_coverage_rule": (
            "spectral-bias and target-alignment bounds must be deterministic or included in the same alpha ledger"
        ),
        "arithmetic_status": (
            "100-digit Decimal floor/ceiling propagation; scalar-map rounding allowance included; "
            "correctly-rounded sqrt expanded to adjacent Decimal values; "
            "binary64 output conversion directed outward; input interval coverage remains unauthenticated"
        ),
        "support_authenticated": False,
        "spectral_bias_authenticated": False,
        "target_alignment_authenticated": False,
        "certified": False,
        "physical_score": None,
    }


def analyze_anchor_feature_samples(
    samples: object,
    *,
    r_support_interval: object = R_SUPPORT,
    feature_support_bounds: object,
    gamma_ps_lower: float,
    alpha_anchor: float,
    initial_law_tv_bound: float = 0.0,
    burn_in_units: int = 0,
    stationary_start: bool = True,
    spectral_bias_interval: object,
    target_alignment_abs_bound: float,
    score_scale_R: float = 2.9,
) -> dict[str, Any]:
    """Build a conditional Markov box from ordered ``(u,v,r,r²)`` rows.

    This in-memory helper does not authenticate the supplied support. A real
    source path must bind an independently derived support receipt to the same
    immutable snapshot.
    """
    raw = np.asarray(samples)
    if raw.ndim != 2 or raw.shape[0] < 1 or raw.shape[1] != 4:
        raise ValueError("samples must have shape (planned_states, 4) in frozen feature order")
    if np.iscomplexobj(raw) or not np.issubdtype(raw.dtype, np.number):
        raise ValueError("anchor bridge samples must be real numeric features")
    values = raw.astype(float, copy=False)
    if not np.isfinite(values).all():
        raise ValueError("anchor bridge samples must be finite; failed rows cannot be dropped")
    u, v, r, r2 = values.T
    if np.any(u <= 0.0) or np.any(v <= 0.0) or np.any(r <= 1.0):
        raise ValueError("every planned state must have positive u,v and r>1")
    expected_v = np.asarray([
        float(Fraction.from_float(float(ui)) * Fraction.from_float(float(ri)))
        for ui, ri in zip(u, r)
    ])
    expected_r2 = np.asarray([
        float(Fraction.from_float(float(ri)) ** 2) for ri in r
    ])
    if not np.array_equal(v, expected_v):
        raise ValueError("v values must be the nearest-binary64 product of statewise u*r")
    if not np.array_equal(r2, expected_r2):
        raise ValueError("r_squared values must be the nearest-binary64 square of statewise r")

    support = np.asarray(feature_support_bounds)
    if support.shape != (4, 2) or np.iscomplexobj(support) or not np.issubdtype(support.dtype, np.number):
        raise ValueError("feature_support_bounds must have shape (4,2) in frozen feature order")
    support = support.astype(float, copy=False)
    if not np.isfinite(support).all() or np.any(support[:, 0] > support[:, 1]):
        raise ValueError("feature support endpoints must be finite and ordered")
    if np.any(support[:2, 0] <= 0.0):
        raise ValueError("u and v supports must prove statewise positivity for the weighted-ratio identity")
    r_support = _interval(r_support_interval, "r_support_interval", allow_point=False)
    if (r_support[0] < R_SUPPORT[0] or r_support[1] > R_SUPPORT[1]
            or r_support[0] <= 1.0):
        raise ValueError("r_support_interval must be a nontrivial subset of the frozen t=4 map support")
    if (not np.array_equal(support[2], np.asarray(r_support))
            or not _r_squared_support_is_outward(r_support, tuple(support[3]))):
        raise ValueError("r and r_squared support must outwardly match the frozen t=4 scalar map")

    u_upper = Fraction.from_float(float(support[0, 1]))
    r_upper = Fraction.from_float(float(r_support[1]))
    half_min_subnormal = Fraction(1, 2**1075)
    ratio_rounding = Fraction.from_float(SCALAR_RATIO_ROUNDING_ABS_UPPER)
    v_product_rounding = (
        u_upper * r_upper * Fraction(1, 2**53) + half_min_subnormal
    )
    v_feature_support_error = u_upper * ratio_rounding + v_product_rounding
    r2_rounding = r_upper * r_upper * Fraction(1, 2**53) + half_min_subnormal
    bridge_support = support.copy()
    bridge_support[1] = [
        _float_outward_fraction(
            Fraction.from_float(float(support[1, 0])) - v_feature_support_error,
            lower=True,
        ),
        _float_outward_fraction(
            Fraction.from_float(float(support[1, 1])) + v_feature_support_error,
            lower=False,
        ),
    ]
    bridge_support[3] = [
        _float_outward_fraction(
            Fraction.from_float(float(support[3, 0])) - r2_rounding, lower=True,
        ),
        _float_outward_fraction(
            Fraction.from_float(float(support[3, 1])) + r2_rounding, lower=False,
        ),
    ]
    if bridge_support[1, 0] <= 0.0:
        raise ValueError("rounded v feature support no longer proves positivity")

    box = markov_anchor_mean_box(
        values,
        support_bounds=bridge_support,
        gamma_ps_lower=gamma_ps_lower,
        alpha_anchor=alpha_anchor,
        initial_law_tv_bound=initial_law_tv_bound,
        burn_in_units=burn_in_units,
        stationary_start=stationary_start,
    )
    intervals = {
        name: box["feature_intervals"][index]["confidence_interval"]
        for index, name in enumerate(_INTERVAL_FIELDS)
    }
    v_interval = intervals["v_half_C3_plus_C5"]
    intervals["v_half_C3_plus_C5"] = [
        _float_outward_fraction(
            Fraction.from_float(float(v_interval[0])) - v_product_rounding,
            lower=True,
        ),
        _float_outward_fraction(
            Fraction.from_float(float(v_interval[1])) + v_product_rounding,
            lower=False,
        ),
    ]
    r2_interval = intervals["r_squared"]
    intervals["r_squared"] = [
        _float_outward_fraction(
            Fraction.from_float(float(r2_interval[0])) - r2_rounding, lower=True,
        ),
        _float_outward_fraction(
            Fraction.from_float(float(r2_interval[1])) + r2_rounding, lower=False,
        ),
    ]
    bridge = propagate_anchor_bridge_from_mean_box(
        intervals,
        r_support_interval=r_support,
        spectral_bias_interval=spectral_bias_interval,
        target_alignment_abs_bound=target_alignment_abs_bound,
        score_scale_R=score_scale_R,
    )
    bridge.update({
        "markov_mean_box": box,
        "feature_rounding_bridge_bounds": {
            "ratio_rounding_abs_upper": SCALAR_RATIO_ROUNDING_ABS_UPPER,
            "v_support_expansion": str(v_feature_support_error),
            "v_mean_expansion": str(v_product_rounding),
            "r_squared_support_and_mean_expansion": str(r2_rounding),
        },
        "support_authenticated": False,
        "chain_receipts_authenticated": False,
        "denominator": {
            "unit": "same ordered anchor-chain state",
            "planned": int(values.shape[0]),
            "valid": int(values.shape[0]),
            "failed": 0,
            "abstained": 0,
        },
        "assumptions": [
            "the same frozen anchor chain supplies all four state features",
            "the support receipt covers every planned state and was not estimated from observed extrema",
            "any narrower r support is covered by that external receipt for all planned states",
            "the Markov pseudo-gap, start and TV inputs are externally audited",
            "the positive periodic PP spectral representation holds",
            "spectral-bias and target-alignment bounds cover their stated targets and are included in the alpha ledger if random",
        ],
    })
    return bridge


def read_anchor_nonlinear_bridge_snapshot(
    snapshot: SourceByteSnapshot,
    *,
    support_receipt_name: str = SUPPORT_RECEIPT_NAME,
    gamma_ps_lower: float,
    alpha_anchor: float,
    initial_law_tv_bound: float = 0.0,
    burn_in_units: int = 0,
    stationary_start: bool = True,
    spectral_bias_interval: object,
    target_alignment_abs_bound: float,
    score_scale_R: float = 2.9,
    expected_states: int | None = None,
) -> dict[str, Any]:
    """Read one captured open-anchor snapshot and fail closed on any bad row."""
    source = read_anchor_scalar_snapshot(
        snapshot, expected_states=expected_states, include_feature_vector=True,
    )
    if source["schema"] != FEATURE_VECTOR_RESULT_SCHEMA:
        raise ValueError("anchor snapshot did not return the frozen PP feature-vector schema")
    denominator = source["state_denominator"]
    try:
        support_receipt, support_digest = _read_support_receipt(
            snapshot, support_receipt_name, source,
        )
    except (KeyError, ValueError) as exc:
        hashes = dict(source["source_hashes"])
        expected = snapshot.expected_hashes.get(support_receipt_name)
        if isinstance(expected, str):
            hashes[support_receipt_name] = expected
        return {
            "schema": SCHEMA,
            "status": "ABSTAIN_SUPPORT_RECEIPT",
            "reason": str(exc),
            "source_read_mode": "immutable_snapshot",
            "source_hashes": hashes,
            "split_id": source["split_id"],
            "chain_id": source["chain_id"],
            "state_ids": source["state_ids"],
            "state_denominator": denominator,
            "support_authenticated": False,
            "certified": False,
            "physical_score": None,
        }
    source_hashes = {**source["source_hashes"], support_receipt_name: support_digest}
    support_bounds = support_receipt["feature_support_bounds"]
    r_support = support_bounds[2]
    if denominator["failed"] != 0 or denominator["valid"] != denominator["planned"]:
        return {
            "schema": SCHEMA,
            "status": "ABSTAIN_INVALID_ANCHOR_STATES",
            "source_read_mode": "immutable_snapshot",
            "source_hashes": source_hashes,
            "split_id": source["split_id"],
            "chain_id": source["chain_id"],
            "state_ids": source["state_ids"],
            "state_denominator": denominator,
            "failure_reasons": source["failure_reasons"],
            "support_receipt": {
                "receipt_id": support_receipt["receipt_id"],
                "sha256": support_digest,
                "authenticated": False,
            },
            "support_authenticated": False,
            "certified": False,
            "physical_score": None,
        }
    matrix = np.asarray(source["feature_vector"]["matrix"], dtype=float)
    feature_rows = []
    for c3, c4, c5 in matrix:
        u, v, r = anchor_scalar_features(c3, c4, c5)
        feature_rows.append((u, v, r, r * r))
    rows = np.asarray(feature_rows, dtype=np.float64)
    try:
        result = analyze_anchor_feature_samples(
            rows,
            r_support_interval=r_support,
            feature_support_bounds=support_bounds,
            gamma_ps_lower=gamma_ps_lower,
            alpha_anchor=alpha_anchor,
            initial_law_tv_bound=initial_law_tv_bound,
            burn_in_units=burn_in_units,
            stationary_start=stationary_start,
            spectral_bias_interval=spectral_bias_interval,
            target_alignment_abs_bound=target_alignment_abs_bound,
            score_scale_R=score_scale_R,
        )
    except ValueError as exc:
        return {
            "schema": SCHEMA,
            "status": "ABSTAIN_FEATURE_SUPPORT_OR_BRIDGE",
            "reason": str(exc),
            "source_read_mode": "immutable_snapshot",
            "source_hashes": source_hashes,
            "split_id": source["split_id"],
            "chain_id": source["chain_id"],
            "state_ids": source["state_ids"],
            "state_denominator": denominator,
            "support_authenticated": False,
            "certified": False,
            "physical_score": None,
        }
    result.update({
        "source_read_mode": "immutable_snapshot",
        "source_hashes": source_hashes,
        "split_id": source["split_id"],
        "chain_id": source["chain_id"],
        "state_ids": source["state_ids"],
        "state_denominator": denominator,
        "support_receipt": {
            "receipt_id": support_receipt["receipt_id"],
            "sha256": support_digest,
            "derivation": support_receipt["derivation"],
            "source_bound": True,
            "authenticated": False,
        },
    })
    return result
