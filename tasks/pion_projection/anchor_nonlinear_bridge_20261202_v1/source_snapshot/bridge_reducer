"""Conditional four-moment bridge from a per-state PP map to its ensemble map.

This module propagates a simultaneous confidence box for
``(E[C4], E[(C3+C5)/2], E[r], E[r**2])`` through the denominator-weight and
Jensen-curvature terms of ``g(r)=acosh(r)``. It does not authenticate the
feature supports, Markov receipts, positive-spectrum premise, spectral bias,
or target alignment; consequently it never certifies a physical score.
"""
from __future__ import annotations

from hashlib import sha256
import json
import math
from numbers import Real
from typing import Any

import numpy as np

from core.source_integrity import SourceByteSnapshot
from .anchor_scalar_reader import (
    FEATURE_VECTOR_RESULT_SCHEMA,
    MAP_ID,
    SUPPORT as SCALAR_SUPPORT,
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


def _down(value: float) -> float:
    return math.nextafter(value, -math.inf)


def _up(value: float) -> float:
    return math.nextafter(value, math.inf)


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
    expected_r2 = np.asarray([[r_support[0] ** 2, r_support[1] ** 2]])
    if not np.allclose(bounds[3:4], expected_r2, rtol=0.0, atol=0.0):
        raise ValueError("support receipt r_squared range does not match its r range")
    receipt["feature_support_bounds"] = bounds.tolist()
    return receipt, digest


def _pair_products(a: tuple[float, float], b: tuple[float, float]) -> tuple[float, float]:
    products = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    if not all(math.isfinite(value) for value in products):
        raise ValueError("interval product overflowed")
    return _down(min(products)), _up(max(products))


def propagate_anchor_bridge_from_mean_box(
    mean_intervals: dict[str, object],
    *,
    r_support_interval: object = R_SUPPORT,
    spectral_bias_interval: object,
    target_alignment_abs_bound: float,
    score_scale_R: float,
) -> dict[str, Any]:
    """Propagate a simultaneous four-feature box into an anchor/target bias bound.

    ``u=C_fold(4)``, ``v=(C_fold(3)+C_fold(5))/2`` and ``r=v/u`` are evaluated
    on each same saved gauge state. The caller supplies simultaneous intervals
    for the four expectations ``E[u], E[v], E[r], E[r**2]``. The intervals
    form a (possibly conservative) box enclosing the joint confidence set.
    A narrower ``r_support_interval`` is accepted only as an explicit caller
    input backed by an external support receipt; the default is the complete
    frozen scalar-map support.

    The derived remainder is

    ``h-J <= E[acosh(r)] - acosh(E[v]/E[u]) <= h``

    with ``h=g'(s)(E[r]-s)``, ``s=E[v]/E[u]`` and
    ``J=r_L E[(r-s)^2]/(2(r_L**2-1)**(3/2))``. The output adds an externally
    justified positive-spectrum bias interval and a symmetric target-alignment
    bound. Any confidence interpretation remains conditional on the supplied
    simultaneous box and all external theorem/model receipts.
    """
    if not isinstance(mean_intervals, dict) or set(mean_intervals) != set(_INTERVAL_FIELDS):
        raise ValueError(f"mean_intervals keys must be exactly {list(_INTERVAL_FIELDS)!r}")
    intervals = {name: _interval(mean_intervals[name], name) for name in _INTERVAL_FIELDS}
    u_lo, u_hi = intervals["u_C4"]
    v_lo, v_hi = intervals["v_half_C3_plus_C5"]
    r_mean_raw = intervals["r_v_over_u"]
    r2_mean_raw = intervals["r_squared"]
    if u_lo <= 0.0:
        raise ValueError("E[u_C4] lower endpoint must be strictly positive")
    if v_lo <= 0.0:
        raise ValueError("E[v] lower endpoint must be strictly positive")

    r_lo, r_hi = _interval(r_support_interval, "r_support_interval", allow_point=False)
    if r_lo < R_SUPPORT[0] or r_hi > R_SUPPORT[1] or r_lo <= 1.0:
        raise ValueError("r_support_interval must be a nontrivial subset of the frozen t=4 map support")
    c_lo, c_hi = max(r_lo, r_mean_raw[0]), min(r_hi, r_mean_raw[1])
    d_lo, d_hi = max(r_lo * r_lo, r2_mean_raw[0]), min(r_hi * r_hi, r2_mean_raw[1])
    if c_lo > c_hi or d_lo > d_hi:
        raise ValueError("mean box is incompatible with the frozen per-state r support")

    # Since u is positive statewise, E[v]/E[u] is a u-weighted mean of r.
    ratio_lo = _down(v_lo / u_hi)
    ratio_hi = _up(v_hi / u_lo)
    s_lo, s_hi = max(r_lo, ratio_lo), min(r_hi, ratio_hi)
    if not (r_lo <= s_lo <= s_hi <= r_hi) or s_lo <= 1.0:
        raise ValueError("weighted ratio interval is empty or reaches the acosh singularity")

    gprime = (1.0 / math.sqrt(s_hi * s_hi - 1.0),
              1.0 / math.sqrt(s_lo * s_lo - 1.0))
    delta = (_down(c_lo - s_hi), _up(c_hi - s_lo))
    h_lo, h_hi = _pair_products(gprime, delta)

    # For fixed s, the remainder variance increases with d and decreases with c.
    # Its dependence on s is convex, so its maximum on [s_lo,s_hi] is at an end.
    variance_upper = max(
        d_hi - 2.0 * s * c_lo + s * s for s in (s_lo, s_hi)
    )
    variance_upper = max(0.0, _up(variance_upper))
    curvature_factor = r_lo / (2.0 * (r_lo * r_lo - 1.0) ** 1.5)
    j_upper = _up(curvature_factor * variance_upper)
    if not math.isfinite(j_upper):
        raise ValueError("Jensen remainder bound overflowed")

    spectral_lo, spectral_hi = _interval(spectral_bias_interval, "spectral_bias_interval")
    if spectral_lo < 0.0:
        raise ValueError("spectral_bias_interval must be nonnegative")
    alignment = _finite_real(target_alignment_abs_bound, "target_alignment_abs_bound")
    scale = _finite_real(score_scale_R, "score_scale_R")
    if alignment < 0.0 or scale <= 0.0:
        raise ValueError("alignment bound must be nonnegative and score scale positive")

    nonlinear_lo = _down(h_lo - j_upper)
    nonlinear_hi = h_hi
    total_lo = _down(nonlinear_lo + spectral_lo - alignment)
    total_hi = _up(nonlinear_hi + spectral_hi + alignment)
    common_bias_upper = max(abs(total_lo), abs(total_hi))
    return {
        "schema": SCHEMA,
        "status": "CONDITIONAL_BRIDGE_WITHIN_BUDGET" if common_bias_upper / scale <= 0.01
                 else "CONDITIONAL_BRIDGE_EXCEEDS_BUDGET",
        "feature_order": list(FEATURE_ORDER),
        "per_state_r_support": [r_lo, r_hi],
        "frozen_scalar_map_r_support": list(R_SUPPORT),
        "mean_intervals": {name: list(intervals[name]) for name in _INTERVAL_FIELDS},
        "weighted_ratio_interval_s": [s_lo, s_hi],
        "unweighted_r_mean_interval": [c_lo, c_hi],
        "r_second_moment_interval": [d_lo, d_hi],
        "weight_shift_h_interval": [h_lo, h_hi],
        "jensen_remainder_interval": [-j_upper, 0.0],
        "nonlinear_map_difference_interval": [nonlinear_lo, nonlinear_hi],
        "spectral_bias_interval": [spectral_lo, spectral_hi],
        "target_alignment_interval": [-alignment, alignment],
        "anchor_to_target_bias_interval": [total_lo, total_hi],
        "common_bias_upper_C": common_bias_upper,
        "score_scale_R": scale,
        "common_bias_over_R": common_bias_upper / scale,
        "required_C_over_R": 0.01,
        "joint_box_coverage": "conditional; caller must supply simultaneous intervals",
        "additional_bound_coverage_rule": (
            "spectral-bias and target-alignment bounds must be deterministic or included in the same alpha ledger"
        ),
        "arithmetic_status": (
            "binary64 diagnostic with nextafter expansion at selected operations; not a correctly-rounded interval certificate"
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
    if not np.allclose(v / u, r, rtol=2e-12, atol=2e-12):
        raise ValueError("r values must be derived statewise from v/u")
    if not np.allclose(r * r, r2, rtol=2e-12, atol=2e-12):
        raise ValueError("r_squared values must be derived statewise from r")

    support = np.asarray(feature_support_bounds)
    if support.shape != (4, 2) or np.iscomplexobj(support) or not np.issubdtype(support.dtype, np.number):
        raise ValueError("feature_support_bounds must have shape (4,2) in frozen feature order")
    support = support.astype(float, copy=False)
    if np.any(support[:2, 0] <= 0.0):
        raise ValueError("u and v supports must prove statewise positivity for the weighted-ratio identity")
    r_support = _interval(r_support_interval, "r_support_interval", allow_point=False)
    if (r_support[0] < R_SUPPORT[0] or r_support[1] > R_SUPPORT[1]
            or r_support[0] <= 1.0):
        raise ValueError("r_support_interval must be a nontrivial subset of the frozen t=4 map support")
    expected_fixed = np.asarray([r_support, (r_support[0] ** 2, r_support[1] ** 2)])
    if not np.allclose(support[2:4], expected_fixed, rtol=0.0, atol=0.0):
        raise ValueError("r and r_squared support must match the frozen t=4 scalar map")

    box = markov_anchor_mean_box(
        values,
        support_bounds=support,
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
    bridge = propagate_anchor_bridge_from_mean_box(
        intervals,
        r_support_interval=r_support,
        spectral_bias_interval=spectral_bias_interval,
        target_alignment_abs_bound=target_alignment_abs_bound,
        score_scale_R=score_scale_R,
    )
    bridge.update({
        "markov_mean_box": box,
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
    c3, c4, c5 = matrix.T
    u = c4
    v = (c3 + c5) / 2.0
    r = v / u
    rows = np.column_stack((u, v, r, r * r))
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
