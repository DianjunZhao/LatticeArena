"""Algebraic propagation for a paired Creutz log-projection candidate.

The caller supplies six already constructed event summaries: four positive
loop-mean boxes, one interval for the signed linear projection, and one upper
bound on the projection second moment. This module checks and propagates those
objects; it does not establish their statistical coverage.
"""
from __future__ import annotations

import math
import re
from typing import Any

import numpy as np

from core.numerics import as_finite_real, as_real_float_array


CORNER_ORDER = ("W25", "W26", "W35", "W36")
SIGNS = np.asarray([-1.0, 1.0, 1.0, -1.0])
LOOP_SUPPORT = (-0.5, 1.0)
FIXED_MIDPOINT_PILOT = (0.25, 0.25, 0.25, 0.25)
_SHA256_RE = re.compile(r"^[0-9a-f]{64}$")


def _sha(value: object, name: str) -> str:
    if not isinstance(value, str) or not _SHA256_RE.fullmatch(value):
        raise ValueError(f"{name} must be a lowercase SHA-256")
    return value


def _finite_array(value: object, shape: tuple[int, ...], name: str) -> np.ndarray:
    try:
        array = as_real_float_array(value, name=name)
    except ValueError as exc:
        raise ValueError(f"{name} must be real-valued numeric data with shape {shape}") from exc
    if array.shape != shape:
        raise ValueError(f"{name} must be real-valued numeric data with shape {shape}")
    if not np.isfinite(array).all():
        raise ValueError(f"{name} must be finite")
    return array


def _exact_binary64_interval(ctx: Any, value: float) -> Any:
    """Enclose the exact dyadic value represented by a finite binary64."""
    number = float(value)
    if not math.isfinite(number):
        raise ValueError("interval input must be finite")
    numerator, denominator = number.as_integer_ratio()
    return ctx.mpf(numerator) / denominator


def _interval_lower_float(value: Any) -> float:
    return float(np.nextafter(float(value.a), -math.inf))


def _interval_upper_float(value: Any) -> float:
    return float(np.nextafter(float(value.b), math.inf))


def _creutz_log_ratio(ctx: Any, corners: list[Any]) -> Any:
    w25, w26, w35, w36 = corners
    return ctx.ln((w26 * w35) / (w25 * w36))


def _log_correction_range(ctx: Any, ratios: Any, slope: Any) -> Any:
    """Enclose log(z) - slope*(z - 1) over a positive ratio interval."""
    lower_value = ctx.ln(ratios.a) - slope * (ratios.a - 1)
    upper_value = ctx.ln(ratios.b) - slope * (ratios.b - 1)
    lower = min(lower_value.a, upper_value.a)
    upper = max(lower_value.b, upper_value.b)
    # This is a concave function. The only possible interior extremum
    # is its maximum at z=1/slope. Include it if its enclosure overlaps.
    stationary = 1 / slope
    if not (stationary.b < ratios.a or stationary.a > ratios.b):
        stationary_value = ctx.ln(stationary) + slope - 1
        upper = max(upper, stationary_value.b)
    return ctx.mpf([lower, upper])


def _markov_radius_with_bounds(*, blocks: int, gamma_ps_lower: float,
                               alpha: float, variance_upper: float,
                               centered_abs_bound: float) -> float:
    """Invert corrected Paulin Eq. (3.25) with supplied variance and C bounds."""
    log_tail = math.log(2.0 / alpha)
    linear = 20.0 * centered_abs_bound * log_tail
    variance_term = 8.0 * log_tail * (blocks + 1.0 / gamma_ps_lower) * variance_upper
    radius = (
        linear + math.sqrt(linear * linear + 4.0 * gamma_ps_lower * variance_term)
    ) / (2.0 * gamma_ps_lower * blocks)
    if not math.isfinite(radius):
        return math.inf
    return float(np.nextafter(radius, math.inf))


def markov_projection_summary_from_moments(
    *,
    pilot: object,
    projected_sample_mean: float,
    projected_second_moment_sample_mean: float,
    blocks: int,
    gamma_ps_lower: float,
    alpha_stationary_per_event: float,
) -> dict[str, Any]:
    """Build a projection CI and ``E_pi[f**2]`` upper event from one path.

    For fixed ``f=g dot W``, the SU(3) trace support bounds ``|f-Ef|`` and
    ``f**2``. The second-moment upper event uses a support-only Paulin bound;
    on that event, ``Var_pi(f) <= E_pi[f**2] <= U2``. The inverted Eq. (3.25)
    radius is monotone in its variance argument, so plugging U2 into the
    projection radius is valid even when both summaries use the same path.
    This returns conditional bounds only; chain-gap and same-path source
    receipts remain external inputs.
    """
    p = _finite_array(pilot, (4,), "pilot")
    if np.any(p <= 0.0) or np.any(p > LOOP_SUPPORT[1]):
        raise ValueError("pilot values must be positive and no larger than 1")
    if isinstance(blocks, bool) or not isinstance(blocks, int) or blocks < 1:
        raise ValueError("blocks must be a positive integer")
    if (isinstance(gamma_ps_lower, (bool, np.bool_))
            or not isinstance(gamma_ps_lower, (int, float, np.number))
            or not np.isfinite(gamma_ps_lower)
            or not 0.0 < float(gamma_ps_lower) <= 1.0):
        raise ValueError("gamma_ps_lower must be finite and in (0, 1]")
    if (isinstance(alpha_stationary_per_event, (bool, np.bool_))
            or not isinstance(alpha_stationary_per_event, (int, float, np.number))
            or not np.isfinite(alpha_stationary_per_event)
            or not 0.0 < float(alpha_stationary_per_event) < 1.0):
        raise ValueError("alpha_stationary_per_event must be finite and in (0, 1)")
    for value, name in ((projected_sample_mean, "projected_sample_mean"),
                        (projected_second_moment_sample_mean,
                         "projected_second_moment_sample_mean")):
        if (isinstance(value, (bool, np.bool_))
                or not isinstance(value, (int, float, np.number))
                or not np.isrealobj(value)):
            raise ValueError(f"{name} must be a real scalar")
    sample_mean = float(projected_sample_mean)
    sample_second = float(projected_second_moment_sample_mean)
    if not math.isfinite(sample_mean) or not math.isfinite(sample_second) or sample_second < 0.0:
        raise ValueError("projected sample moments must be finite and second moment nonnegative")
    moment_slack = 16.0 * np.finfo(float).eps * max(1.0, sample_mean * sample_mean)
    if sample_second + moment_slack < sample_mean * sample_mean:
        return {
            "status": "ABSTAIN_PROJECTED_MOMENT_INCONSISTENT",
            "g_projection": None,
            "projected_mean_interval": None,
            "projected_second_moment_upper": None,
        }
    with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
        g = SIGNS / p
    if not np.isfinite(g).all():
        return {
            "status": "ABSTAIN_PILOT_NUMERIC_RANGE",
            "g_projection": None,
            "projected_mean_interval": None,
            "projected_second_moment_upper": None,
        }
    with np.errstate(over="ignore", invalid="ignore"):
        lower_terms = np.where(g >= 0.0, g * LOOP_SUPPORT[0], g * LOOP_SUPPORT[1])
        upper_terms = np.where(g >= 0.0, g * LOOP_SUPPORT[1], g * LOOP_SUPPORT[0])
    try:
        f_lower, f_upper = float(math.fsum(lower_terms)), float(math.fsum(upper_terms))
    except OverflowError:
        f_lower = f_upper = math.inf
    width = f_upper - f_lower
    max_abs = max(abs(f_lower), abs(f_upper))
    with np.errstate(over="ignore", invalid="ignore"):
        max_second = float(max_abs * max_abs)
    if not all(math.isfinite(x) for x in (f_lower, f_upper, width, max_second)):
        return {
            "status": "ABSTAIN_PILOT_NUMERIC_RANGE",
            "g_projection": g.tolist(),
            "projected_mean_interval": None,
            "projected_second_moment_upper": None,
        }
    support_slack = 16.0 * np.finfo(float).eps * max(1.0, max_second)
    if (sample_mean < f_lower - support_slack or sample_mean > f_upper + support_slack
            or sample_second > max_second + support_slack):
        return {
            "status": "ABSTAIN_PROJECTED_MOMENT_OUTSIDE_SUPPORT",
            "g_projection": g.tolist(),
            "projected_mean_interval": None,
            "projected_second_moment_upper": None,
        }
    gamma = float(gamma_ps_lower)
    alpha = float(alpha_stationary_per_event)
    u2_radius = _markov_radius_with_bounds(
        blocks=blocks,
        gamma_ps_lower=gamma,
        alpha=alpha,
        variance_upper=max_second * max_second / 4.0,
        centered_abs_bound=max_second,
    )
    if not math.isfinite(u2_radius):
        return {
            "status": "ABSTAIN_PILOT_NUMERIC_RANGE",
            "g_projection": g.tolist(),
            "projected_mean_interval": None,
            "projected_second_moment_upper": None,
        }
    u2_upper = min(max_second, float(np.nextafter(sample_second + u2_radius, math.inf)))
    projection_radius = _markov_radius_with_bounds(
        blocks=blocks,
        gamma_ps_lower=gamma,
        alpha=alpha,
        variance_upper=u2_upper,
        centered_abs_bound=width,
    )
    if not math.isfinite(projection_radius):
        return {
            "status": "ABSTAIN_PILOT_NUMERIC_RANGE",
            "g_projection": g.tolist(),
            "projected_mean_interval": None,
            "projected_second_moment_upper": u2_upper,
        }
    interval = [
        float(np.nextafter(sample_mean - projection_radius, -math.inf)),
        float(np.nextafter(sample_mean + projection_radius, math.inf)),
    ]
    if not all(math.isfinite(x) for x in interval):
        return {
            "status": "ABSTAIN_PILOT_NUMERIC_RANGE",
            "g_projection": g.tolist(),
            "projected_mean_interval": None,
            "projected_second_moment_upper": u2_upper,
        }
    return {
        "status": "CONDITIONAL_MARKOV_PROJECTION_SUMMARY",
        "g_projection": g.tolist(),
        "projected_support": [f_lower, f_upper],
        "projected_centered_abs_bound": width,
        "projected_sample_mean": sample_mean,
        "projected_mean_radius": projection_radius,
        "projected_mean_interval": interval,
        "second_moment_sample_mean": sample_second,
        "second_moment_support": [0.0, max_second],
        "second_moment_radius": u2_radius,
        "projected_second_moment_upper": u2_upper,
        "blocks": blocks,
        "gamma_ps_lower_assumed": gamma,
        "alpha_per_two_sided_event": alpha,
        "event_logic": "same-path U2 event plus monotone fixed-variance Bernstein radius; no independence between the two events is assumed",
        "coverage_verified": False,
    }


def creutz_projection_taylor_interval(
    *,
    pilot: object,
    loop_mean_bounds: object,
    projected_mean_interval: object,
    projected_second_moment_upper: float,
    mean_path_sha256: str,
    projection_path_sha256: str,
    second_moment_path_sha256: str,
    second_moment_receipt_sha256: str,
    pilot_independent_from_scored_path: bool,
    alpha_lane: float = 0.025,
    initial_law_tv_bound: float = 0.0,
    projected_sample_mean: float | None = None,
    projected_second_moment_sample_mean: float | None = None,
    projected_blocks: int | None = None,
    gamma_ps_lower: float | None = None,
    precision_dps: int = 100,
) -> dict[str, Any]:
    """Map supplied pointwise summaries to a Creutz interval.

    For ordered corners ``(W25,W26,W35,W36)`` and signs ``(-,+,+,-)``, let
    ``g_i=s_i/p_i`` with a fixed positive independent pilot ``p``. For each
    mean ``mu_i``,

    ``s_i log(mu_i)=s_i log(p_i)+g_i (mu_i-p_i)+c_i``

    where ``c_i=s_i[log(z_i)-|g_i|p_i(z_i-1)]`` and ``z_i=mu_i/p_i``.
    Bound the concave bracket by evaluating its endpoints and any interior
    maximum. Using the stored binary64 coefficients and removing
    ``sum(g_i p_i)`` accounts for reciprocal rounding. Intersect the resulting
    projection interval with the log of the outward Creutz ratio box.

    The equal six-event ledger is reported as metadata. The supplied chain
    receipts and statistical coverage are not verified here. In moment mode,
    U2 has its own support-based Markov event; on that event
    ``Var_pi(f)<=E_pi(f**2)<=U2``, so the projection radius may use U2 by
    monotonicity without assuming independence between the mean and U2 events.
    """
    p = _finite_array(pilot, (4,), "pilot")
    boxes = _finite_array(loop_mean_bounds, (4, 2), "loop_mean_bounds")
    projected = (None if projected_mean_interval is None else
                 _finite_array(projected_mean_interval, (2,), "projected_mean_interval"))
    if np.any(p <= 0.0) or np.any(p > LOOP_SUPPORT[1]):
        raise ValueError("pilot values must be positive and no larger than 1")
    if np.any(boxes[:, 1] < boxes[:, 0]):
        raise ValueError("loop mean upper bounds must be >= lower bounds")
    if np.any(boxes < LOOP_SUPPORT[0]) or np.any(boxes > LOOP_SUPPORT[1]):
        raise ValueError("loop mean boxes must lie inside the SU(3) trace support")
    if projected is not None and projected[1] < projected[0]:
        raise ValueError("projected_mean_interval upper must be >= lower")
    u2 = None
    if projected_second_moment_upper is not None:
        try:
            u2 = as_finite_real(
                projected_second_moment_upper,
                name="projected_second_moment_upper",
            )
        except ValueError as exc:
            raise ValueError("projected_second_moment_upper must be a finite real scalar") from exc
        if u2 < 0.0:
            raise ValueError("projected_second_moment_upper must be finite and nonnegative")
    moment_values = (projected_sample_mean, projected_second_moment_sample_mean,
                     projected_blocks, gamma_ps_lower)
    sample_mode = any(value is not None for value in moment_values)
    if sample_mode and any(value is None for value in moment_values):
        raise ValueError("all raw projected-moment inputs must be supplied together")
    if sample_mode and (projected is not None or u2 is not None):
        raise ValueError("supply raw projected moments or precomputed interval/U2, not both")
    if not sample_mode and (projected is None or u2 is None):
        raise ValueError("precomputed projection interval and second-moment upper are required")
    if (isinstance(precision_dps, bool) or not isinstance(precision_dps, int)
            or precision_dps < 50):
        raise ValueError("precision_dps must be an integer of at least 50")
    if (isinstance(alpha_lane, (bool, np.bool_))
            or not isinstance(alpha_lane, (int, float, np.number))
            or not np.isrealobj(alpha_lane)):
        raise ValueError("alpha_lane must be a real scalar")
    if (isinstance(initial_law_tv_bound, (bool, np.bool_))
            or not isinstance(initial_law_tv_bound, (int, float, np.number))
            or not np.isrealobj(initial_law_tv_bound)):
        raise ValueError("initial_law_tv_bound must be a real scalar")
    alpha = float(alpha_lane)
    tv = float(initial_law_tv_bound)
    if not math.isfinite(alpha) or not 0.0 < alpha < 1.0:
        raise ValueError("alpha_lane must be finite and in (0, 1)")
    if not math.isfinite(tv) or not 0.0 <= tv < alpha:
        raise ValueError("initial_law_tv_bound must be finite and smaller than alpha_lane")
    mean_path = _sha(mean_path_sha256, "mean_path_sha256")
    projection_path = _sha(projection_path_sha256, "projection_path_sha256")
    second_path = _sha(second_moment_path_sha256, "second_moment_path_sha256")
    u2_receipt = _sha(second_moment_receipt_sha256, "second_moment_receipt_sha256")
    path_match = mean_path == projection_path == second_path
    event_denominator = {"planned": 6, "valid": 6 if path_match else 0,
                         "failed": 0, "abstained": 0 if path_match else 6}
    with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
        g = SIGNS / p
    g_finite = bool(np.isfinite(g).all())
    base = {
        "schema": "wilson-c-creutz-projection-taylor-v1",
        "corner_order": list(CORNER_ORDER),
        "signs": SIGNS.astype(int).tolist(),
        "pilot": p.tolist(),
        "g_projection": g.tolist() if g_finite else None,
        "g_dot_p": None,
        "g_dot_p_interval": None,
        "projected_mean_interval": None if projected is None else projected.tolist(),
        "projected_second_moment_upper": u2,
        "second_moment_receipt_sha256": u2_receipt,
        "same_scored_path_hashes": {
            "mean": mean_path, "projection": projection_path,
            "second_moment": second_path,
        },
        "six_event_alpha_ledger": {
            "lane_alpha": alpha,
            "initial_path_tv_cost_once": tv,
            "stationary_family_alpha": alpha - tv,
            "events": 6,
            "two_sided_total_alpha_per_event": (alpha - tv) / 6.0,
            "one_tail_alpha_if_needed": (alpha - tv) / 12.0,
            "coverage_verified": False,
        },
        "summary_event_input_denominator": event_denominator,
        "confidence_coverage": None,
        "certified": False,
        "physical_score": None,
        "data_access": "caller-supplied intervals and hashes only; no loop files read",
        "arithmetic_enclosure": "mpmath.iv at the requested precision, conditional on exact stored binary64 endpoints",
        "arithmetic_precision_dps": precision_dps,
    }
    if not path_match:
        return {
            **base,
            "status": "ABSTAIN_PATH_ID_MISMATCH",
            "log_box_interval": None,
            "projection_taylor_interval": None,
            "intersection_interval": None,
            "physical_evidence_denominator": {
                "planned": 1, "valid": 0, "failed": 0, "abstained": 1,
            },
        }
    if not isinstance(pilot_independent_from_scored_path, bool):
        raise ValueError("pilot_independent_from_scored_path must be boolean")
    if not pilot_independent_from_scored_path:
        return {
            **base,
            "status": "ABSTAIN_PILOT_NOT_INDEPENDENT",
            "log_box_interval": None,
            "projection_taylor_interval": None,
            "intersection_interval": None,
            "physical_evidence_denominator": {
                "planned": 1, "valid": 0, "failed": 0, "abstained": 1,
            },
        }
    if not g_finite:
        return {
            **base,
            "status": "ABSTAIN_PILOT_NUMERIC_RANGE",
            "log_box_interval": None,
            "projection_taylor_interval": None,
            "intersection_interval": None,
            "physical_evidence_denominator": {
                "planned": 1, "valid": 0, "failed": 0, "abstained": 1,
            },
        }
    moment_summary = None
    if sample_mode:
        moment_summary = markov_projection_summary_from_moments(
            pilot=p,
            projected_sample_mean=projected_sample_mean,
            projected_second_moment_sample_mean=projected_second_moment_sample_mean,
            blocks=projected_blocks,
            gamma_ps_lower=gamma_ps_lower,
            alpha_stationary_per_event=(alpha - tv) / 6.0,
        )
        if moment_summary["status"] != "CONDITIONAL_MARKOV_PROJECTION_SUMMARY":
            invalid_moment_denominator = {
                "planned": 6, "valid": 0, "failed": 0, "abstained": 6,
            }
            return {
                **base,
                "status": moment_summary["status"],
                "summary_event_input_denominator": invalid_moment_denominator,
                "projection_moment_summary": moment_summary,
                "log_box_interval": None,
                "projection_taylor_interval": None,
                "intersection_interval": None,
                "physical_evidence_denominator": {
                    "planned": 1, "valid": 0, "failed": 0, "abstained": 1,
                },
            }
        projected = np.asarray(moment_summary["projected_mean_interval"], dtype=float)
        u2 = float(moment_summary["projected_second_moment_upper"])
        base.update({
            "projected_mean_interval": projected.tolist(),
            "projected_second_moment_upper": u2,
            "projection_moment_summary": moment_summary,
        })
    else:
        base["projection_interval_source"] = "caller-supplied interval; statistical construction not checked"
    if np.any(boxes[:, 0] <= 0.0):
        return {
            **base,
            "status": "ABSTAIN_NONPOSITIVE_LOOP_LCB",
            "loop_mean_bounds": boxes.tolist(),
            "log_box_interval": None,
            "projection_taylor_interval": None,
            "intersection_interval": None,
            "physical_evidence_denominator": {
                "planned": 1, "valid": 0, "failed": 0, "abstained": 1,
            },
        }

    from mpmath.ctx_iv import MPIntervalContext

    ctx = MPIntervalContext()
    ctx.dps = precision_dps
    mean_boxes_iv = [ctx.mpf([float(lower), float(upper)]) for lower, upper in boxes]
    pilot_iv = [_exact_binary64_interval(ctx, value) for value in p]
    log_box_iv = _creutz_log_ratio(ctx, mean_boxes_iv)
    center_iv = _creutz_log_ratio(ctx, pilot_iv)
    g_dot_p_iv = ctx.mpf(0)
    correction_sum_iv = ctx.mpf(0)
    correction_intervals = []
    for sign, coefficient, mean_box, pilot_corner in zip(SIGNS, g, mean_boxes_iv, pilot_iv):
        scaled_coefficient = _exact_binary64_interval(ctx, coefficient) * pilot_corner
        g_dot_p_iv += scaled_coefficient
        correction_iv = float(sign) * _log_correction_range(
            ctx, mean_box / pilot_corner, abs(scaled_coefficient),
        )
        correction_sum_iv += correction_iv
        correction_intervals.append([
            _interval_lower_float(correction_iv),
            _interval_upper_float(correction_iv),
        ])
    log_box_lower = _interval_lower_float(log_box_iv)
    log_box_upper = _interval_upper_float(log_box_iv)
    base["g_dot_p_interval"] = [
        _interval_lower_float(g_dot_p_iv),
        _interval_upper_float(g_dot_p_iv),
    ]
    base["g_dot_p"] = float((g_dot_p_iv.a + g_dot_p_iv.b) / 2)
    remainders = [max(abs(lower), abs(upper)) for lower, upper in correction_intervals]
    remainder_lower = _interval_lower_float(correction_sum_iv)
    remainder_upper = _interval_upper_float(correction_sum_iv)
    projected_iv = ctx.mpf([float(projected[0]), float(projected[1])])
    projection_iv = center_iv + projected_iv - g_dot_p_iv + correction_sum_iv
    projection_lower = _interval_lower_float(projection_iv)
    projection_upper = _interval_upper_float(projection_iv)
    if not all(math.isfinite(value) for value in (
        log_box_lower, log_box_upper, projection_lower, projection_upper,
    )):
        return {
            **base,
            "status": "ABSTAIN_PILOT_NUMERIC_RANGE",
            "loop_mean_bounds": boxes.tolist(),
            "log_box_interval": None,
            "projection_taylor_interval": None,
            "intersection_interval": None,
            "physical_evidence_denominator": {
                "planned": 1, "valid": 0, "failed": 0, "abstained": 1,
            },
        }
    intersection = [max(log_box_lower, float(projection_lower)),
                    min(log_box_upper, float(projection_upper))]
    if intersection[0] > intersection[1]:
        status = "ABSTAIN_DISJOINT_INTERVALS"
        intersection_payload = None
        evidence_denominator = {"planned": 1, "valid": 0, "failed": 0, "abstained": 1}
    else:
        status = "CONDITIONAL_PROJECTION_LOGBOX_INTERSECTION"
        intersection_payload = intersection
        evidence_denominator = {"planned": 1, "valid": 1, "failed": 0, "abstained": 0}
    return {
        **base,
        "status": status,
        "loop_mean_bounds": boxes.tolist(),
        "linearization_correction_abs_upper_by_corner": remainders,
        "linearization_correction_interval_by_corner": correction_intervals,
        "remainder_interval": [remainder_lower, remainder_upper],
        "log_box_interval": [log_box_lower, log_box_upper],
        "projection_taylor_interval": [float(projection_lower), float(projection_upper)],
        "intersection_interval": intersection_payload,
        "physical_evidence_denominator": evidence_denominator,
        "assumptions": [
            "the four loop mean boxes are simultaneous and strictly positive",
            "the projection interval and U2 event are valid for the same immutable scored path",
            "the projection interval covers the linear functional with the reported stored binary64 coefficients",
            "when raw projected moments are provided, the fixed-variance radius uses Var_pi(f)<=E_pi(f^2)<=U2 and spends a separate U2 event",
            "the pilot was frozen independently of that scored path",
            "the Markov-chain gap, initial TV, and any adaptive variance calibration are independently justified",
        ],
    }


def creutz_projection_taylor_interval_fixed_midpoint_pilot(**kwargs) -> dict[str, Any]:
    """Use the protocol-fixed midpoint of the normalized loop support as pilot.

    Since ``LOOP_SUPPORT=(-1/2,1)``, its midpoint is ``1/4`` for all four
    corners. This deterministic convention requires no pilot observations and
    is independent of the scored path by construction. It does not make the
    supplied loop/projection/U2 intervals statistically valid.
    """
    if "pilot" in kwargs or "pilot_independent_from_scored_path" in kwargs:
        raise ValueError("the fixed midpoint wrapper does not accept pilot overrides")
    result = creutz_projection_taylor_interval(
        pilot=FIXED_MIDPOINT_PILOT,
        pilot_independent_from_scored_path=True,
        **kwargs,
    )
    return {
        **result,
        "pilot_policy": "predeclared_midpoint_of_normalized_SU3_trace_support",
        "pilot_support": list(LOOP_SUPPORT),
        "pilot_observations_used": 0,
    }
