from __future__ import annotations

from io import BytesIO
from decimal import Decimal
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pytest

from core.source_integrity import capture_source_snapshot
from tasks.pion_projection.anchor_nonlinear_bridge import (
    FEATURE_ORDER,
    R_SUPPORT,
    SUPPORT_RECEIPT_NAME,
    SUPPORT_RECEIPT_SCHEMA,
    _r_squared_support_bounds,
    _decimal_div,
    _decimal_sqrt,
    _float_outward,
    analyze_anchor_feature_samples,
    propagate_anchor_bridge_from_mean_box,
    read_anchor_nonlinear_bridge_snapshot,
)
from tasks.pion_projection.anchor_scalar_reader import (
    CORRELATOR_SCHEMA,
    MAP_ID,
    MANIFEST_SCHEMA,
)


def _point_box(u, v, c, d):
    # Preserve exact-feasibility of the binary64 moment box at a point-mass
    # boundary: the rounded product c*c can sit one ulp below its exact square.
    d_upper = max(float(d), math.nextafter(float(c) * float(c), math.inf))
    return {
        "u_C4": (u, u),
        "v_half_C3_plus_C5": (v, v),
        "r_v_over_u": (c, c),
        "r_squared": (d, d_upper),
    }


def _snapshot(tmp_path: Path, *, n=32, invalid=False, bad_support_binding=False,
              bad_r2_support=False):
    digest = lambda payload: hashlib.sha256(payload).hexdigest()
    protocol = (Path(__file__).resolve().parents[1]
                / "tasks/pion_projection/protocol.json").read_bytes()
    ids = np.arange(700, 700 + n, dtype=np.int64)
    times = np.arange(16, dtype=float)
    mass = 0.5
    correlator = np.exp(-mass * times) + np.exp(-mass * (16 - times))
    correlators = np.broadcast_to(correlator, (n, 16)).copy()
    if invalid:
        correlators[-1] = 1.0
    buffer = BytesIO()
    np.savez_compressed(buffer, schema=np.asarray(CORRELATOR_SCHEMA),
                        state_ids=ids, pp_correlators=correlators)
    payload = buffer.getvalue()
    c4 = float(correlator[4])
    v = c4 * float(np.cosh(mass))
    r2_support = _r_squared_support_bounds(R_SUPPORT)
    if bad_r2_support:
        exact_r2_lower = Fraction.from_float(R_SUPPORT[0]) ** 2
        while Fraction.from_float(r2_support[0]) <= exact_r2_lower:
            r2_support[0] = math.nextafter(r2_support[0], math.inf)
    support_receipt = {
        "schema": SUPPORT_RECEIPT_SCHEMA,
        "receipt_id": "synthetic-predeclared-anchor-support-v1",
        "feature_order": list(FEATURE_ORDER),
        "scalar_map_id": MAP_ID,
        "split_id": "anchor-open-nonlinear-bridge-fixture",
        "chain_id": "anchor-nonlinear-bridge-fixture",
        "source_protocol_sha256": digest(protocol),
        "state_ids_sha256": digest(np.ascontiguousarray(ids.astype("<i8")).tobytes()),
        "correlator_data_sha256": digest(payload),
        "feature_support_bounds": [
            [c4 * 0.99, c4 * 1.01],
            [v * 0.99, v * 1.01],
            list(R_SUPPORT),
            r2_support,
        ],
        "derivation": "analytic one-state periodic cosh fixture; independent of fixture state rows",
        "independent_of_observed_samples": True,
    }
    if bad_support_binding:
        support_receipt["chain_id"] = "different-chain"
    support_bytes = json.dumps(support_receipt, sort_keys=True).encode()
    manifest = {
        "schema": MANIFEST_SCHEMA,
        "split_id": "anchor-open-nonlinear-bridge-fixture",
        "chain_id": "anchor-nonlinear-bridge-fixture",
        "state_unit": "saved gauge configuration",
        "geometry": "S16T16",
        "kappa": 0.14,
        "temporal_extent": 16,
        "source_protocol_sha256": digest(protocol),
        "state_ids_sha256": digest(np.ascontiguousarray(ids.astype("<i8")).tobytes()),
        "correlator_data_sha256": digest(payload),
    }
    encoded = json.dumps(manifest, sort_keys=True).encode()
    (tmp_path / "manifest.json").write_bytes(encoded)
    (tmp_path / "anchor.npz").write_bytes(payload)
    (tmp_path / "support.json").write_bytes(support_bytes)
    (tmp_path / "protocol.json").write_bytes(protocol)
    return capture_source_snapshot(
        tmp_path,
        {"anchor_manifest": digest(encoded), "anchor_correlator_data": digest(payload),
         "anchor_protocol": digest(protocol), SUPPORT_RECEIPT_NAME: digest(support_bytes)},
        {"anchor_manifest": "manifest.json", "anchor_correlator_data": "anchor.npz",
         "anchor_protocol": "protocol.json", SUPPORT_RECEIPT_NAME: "support.json"},
    )


def test_four_moment_bridge_contains_exact_two_state_nonlinear_difference():
    # Equal state probabilities, but the denominator u reweights r from 1.2/2.0
    # to s=1.8. This exercises the anchor-weight term and the Jensen remainder.
    u = np.asarray([1.0, 3.0])
    r = np.asarray([1.2, 2.0])
    v = u * r
    a, b = float(u.mean()), float(v.mean())
    c, d = float(r.mean()), float((r * r).mean())
    result = propagate_anchor_bridge_from_mean_box(
        _point_box(a, b, c, d),
        spectral_bias_interval=(0.0, 0.0),
        target_alignment_abs_bound=0.0,
        score_scale_R=2.9,
    )
    exact = float(np.arccosh(r).mean() - np.arccosh(b / a))
    lower, upper = result["nonlinear_map_difference_interval"]
    support_lower, support_upper = result["support_jensen_difference_interval"]

    assert lower <= exact <= upper
    assert support_lower <= exact <= support_upper
    assert lower >= support_lower and upper <= support_upper
    assert result["weighted_ratio_interval_s"][0] <= b / a <= result["weighted_ratio_interval_s"][1]
    assert result["weight_shift_h_interval"][0] < 0.0
    assert result["jensen_remainder_interval"][0] < 0.0
    assert result["physical_score"] is None and not result["certified"]
    assert "Decimal floor/ceiling" in result["arithmetic_status"]


def test_decimal_bias_magnitude_keeps_sub_precision_alignment_margin():
    alignment = 2.0**-100
    result = propagate_anchor_bridge_from_mean_box(
        _point_box(1.0, 1.5, 1.5, 2.25),
        spectral_bias_interval=(1.0, 1.0),
        target_alignment_abs_bound=alignment,
        score_scale_R=1.0,
    )

    # Decimal.__abs__ used the default 28-digit context and rounded 1+2^-100
    # inward to 1. The exact absolute endpoint must survive until outward float conversion.
    assert result["common_bias_upper_C"] >= math.nextafter(1.0, math.inf)
    assert result["common_bias_over_R"] >= math.nextafter(1.0, math.inf)


def test_decimal_interval_operations_and_binary64_conversion_are_outward():
    quotient = _decimal_div((Decimal(1), Decimal(1)), (Decimal(3), Decimal(3)))
    assert Fraction(quotient[0]) <= Fraction(1, 3) <= Fraction(quotient[1])
    root = _decimal_sqrt((Decimal(2), Decimal(2)))
    assert Fraction(root[0]) ** 2 <= 2 <= Fraction(root[1]) ** 2
    exact = Decimal("0.1")
    lower = _float_outward(exact, direction="down")
    upper = _float_outward(exact, direction="up")
    assert Fraction.from_float(lower) <= Fraction(exact) <= Fraction.from_float(upper)


def test_squared_support_bounds_are_outward_for_exact_binary64_r_endpoints():
    lower, upper = _r_squared_support_bounds(R_SUPPORT)
    assert Fraction.from_float(lower) <= Fraction.from_float(R_SUPPORT[0]) ** 2
    assert Fraction.from_float(upper) >= Fraction.from_float(R_SUPPORT[1]) ** 2


def test_constant_ratio_has_zero_weight_and_jensen_terms_up_to_roundoff():
    u = np.asarray([0.7, 1.0, 2.3, 5.0])
    r = np.full_like(u, 1.7)
    result = propagate_anchor_bridge_from_mean_box(
        _point_box(float(u.mean()), float((u * r).mean()), 1.7, 1.7**2),
        spectral_bias_interval=(0.0, 0.0),
        target_alignment_abs_bound=0.0,
        score_scale_R=2.9,
    )
    assert result["weight_shift_h_interval"] == pytest.approx([0.0, 0.0], abs=2e-13)
    assert result["jensen_remainder_interval"] == pytest.approx([0.0, 0.0], abs=2e-13)
    assert result["anchor_to_target_bias_interval"] == pytest.approx([0.0, 0.0], abs=3e-13)
    assert result["scalar_map_rounding_abs_upper"] == 2.0**-50
    assert result["ideal_anchor_to_target_bias_interval"][0] <= 0.0


def test_target_alignment_bound_expands_both_total_interval_sides():
    inputs = _point_box(1.0, 1.6, 1.6, 2.72)
    base = propagate_anchor_bridge_from_mean_box(
        inputs,
        r_support_interval=(1.2, 2.0),
        spectral_bias_interval=(0.0, 0.01),
        target_alignment_abs_bound=0.0,
        score_scale_R=2.9,
    )
    expanded = propagate_anchor_bridge_from_mean_box(
        inputs,
        r_support_interval=(1.2, 2.0),
        spectral_bias_interval=(0.0, 0.01),
        target_alignment_abs_bound=0.005,
        score_scale_R=2.9,
    )
    assert expanded["anchor_to_target_bias_interval"][0] < base["anchor_to_target_bias_interval"][0]
    assert expanded["anchor_to_target_bias_interval"][1] > base["anchor_to_target_bias_interval"][1]
    assert expanded["anchor_to_target_bias_interval"][0] == pytest.approx(
        base["anchor_to_target_bias_interval"][0] - 0.005, abs=2e-15,
    )
    assert expanded["anchor_to_target_bias_interval"][1] == pytest.approx(
        base["anchor_to_target_bias_interval"][1] + 0.005, abs=2e-15,
    )


def test_swapping_denominator_weights_reverses_the_weight_shift_term():
    r = np.asarray([1.2, 2.0])
    low_r_heavy = np.asarray([3.0, 1.0])
    high_r_heavy = low_r_heavy[::-1]

    def get_h(u):
        v = u * r
        return propagate_anchor_bridge_from_mean_box(
            _point_box(float(u.mean()), float(v.mean()), float(r.mean()), float((r * r).mean())),
            spectral_bias_interval=(0.0, 0.0),
            target_alignment_abs_bound=0.0,
            score_scale_R=2.9,
        )["weight_shift_h_interval"]

    h_low = get_h(low_r_heavy)
    h_high = get_h(high_r_heavy)
    assert h_low[0] > 0.0
    assert h_high[1] < 0.0


def test_interval_bridge_fails_closed_for_nonpositive_denominator_or_bad_support():
    with pytest.raises(ValueError, match="strictly positive"):
        propagate_anchor_bridge_from_mean_box(
            {**_point_box(1.0, 1.5, 1.5, 2.25), "u_C4": (0.0, 1.0)},
            spectral_bias_interval=(0.0, 0.01),
            target_alignment_abs_bound=0.0,
            score_scale_R=2.9,
        )

    support = np.asarray([
        [0.9, 1.1], [1.2, 2.0], [R_SUPPORT[0], R_SUPPORT[1]],
        _r_squared_support_bounds(R_SUPPORT),
    ])
    bad_rows = np.asarray([[1.0, 0.8, 0.8, 0.64]])
    with pytest.raises(ValueError, match="positive u,v and r>1"):
        analyze_anchor_feature_samples(
            bad_rows,
            feature_support_bounds=support,
            gamma_ps_lower=1.0,
            alpha_anchor=0.01,
            spectral_bias_interval=(0.0, 0.0),
            target_alignment_abs_bound=0.0,
        )


def test_markov_feature_route_reports_joint_box_but_never_certifies():
    mass = 0.5
    r_value = float(np.cosh(mass))
    c4 = float(np.cosh(4 * mass))
    v = c4 * r_value
    rows = np.tile([c4, v, r_value, r_value**2], (4000, 1))
    support = np.asarray([
        [c4 * 0.999, c4 * 1.001], [v * 0.999, v * 1.001],
        [R_SUPPORT[0], R_SUPPORT[1]],
        _r_squared_support_bounds(R_SUPPORT),
    ])
    result = analyze_anchor_feature_samples(
        rows,
        feature_support_bounds=support,
        gamma_ps_lower=0.2,
        alpha_anchor=0.01,
        spectral_bias_interval=(0.0, 0.005),
        target_alignment_abs_bound=0.002,
    )
    assert result["markov_mean_box"]["feature_count"] == 4
    assert result["markov_mean_box"]["joint_coverage_probability_lower_bound"] == pytest.approx(0.99)
    assert result["support_authenticated"] is False
    assert result["chain_receipts_authenticated"] is False
    assert result["physical_score"] is None and result["certified"] is False
    assert result["denominator"] == {
        "unit": "same ordered anchor-chain state",
        "planned": 4000, "valid": 4000, "failed": 0, "abstained": 0,
    }
    assert result["feature_order"] == list(FEATURE_ORDER)


def test_snapshot_bridge_retains_invalid_anchor_state_and_source_hashes(tmp_path):
    snapshot = _snapshot(tmp_path, n=16, invalid=True)
    result = read_anchor_nonlinear_bridge_snapshot(
        snapshot,
        gamma_ps_lower=0.2,
        alpha_anchor=0.01,
        spectral_bias_interval=(0.0, 0.01),
        target_alignment_abs_bound=0.001,
        expected_states=16,
    )
    assert result["status"] == "ABSTAIN_INVALID_ANCHOR_STATES"
    assert result["state_denominator"] == {
        "unit": "anchor_chain_state", "planned": 16,
        "valid": 15, "failed": 1, "abstained": 0,
    }
    assert set(result["source_hashes"]) == {
        "anchor_manifest", "anchor_correlator_data", "anchor_protocol", SUPPORT_RECEIPT_NAME,
    }
    assert result["physical_score"] is None


def test_snapshot_bridge_rejects_support_receipt_bound_to_another_chain(tmp_path):
    snapshot = _snapshot(tmp_path, n=16, bad_support_binding=True)
    result = read_anchor_nonlinear_bridge_snapshot(
        snapshot,
        gamma_ps_lower=0.2,
        alpha_anchor=0.01,
        spectral_bias_interval=(0.0, 0.01),
        target_alignment_abs_bound=0.001,
        expected_states=16,
    )
    assert result["status"] == "ABSTAIN_SUPPORT_RECEIPT"
    assert "binding" in result["reason"]
    assert result["state_denominator"]["planned"] == 16
    assert result["physical_score"] is None


def test_snapshot_bridge_rejects_inward_rounded_r_squared_support(tmp_path):
    snapshot = _snapshot(tmp_path, n=16, bad_r2_support=True)
    result = read_anchor_nonlinear_bridge_snapshot(
        snapshot,
        gamma_ps_lower=0.2,
        alpha_anchor=0.01,
        spectral_bias_interval=(0.0, 0.01),
        target_alignment_abs_bound=0.001,
        expected_states=16,
    )
    assert result["status"] == "ABSTAIN_SUPPORT_RECEIPT"
    assert "outwardly enclose" in result["reason"]


def test_snapshot_bridge_uses_immutable_source_and_records_support_receipt(tmp_path):
    snapshot = _snapshot(tmp_path, n=4000)
    (tmp_path / "anchor.npz").write_bytes(b"changed after capture")
    (tmp_path / "support.json").write_text("changed after capture", encoding="utf-8")
    result = read_anchor_nonlinear_bridge_snapshot(
        snapshot,
        gamma_ps_lower=0.2,
        alpha_anchor=0.01,
        spectral_bias_interval=(0.0, 0.005),
        target_alignment_abs_bound=0.002,
        expected_states=4000,
    )
    assert result["source_read_mode"] == "immutable_snapshot"
    assert result["split_id"] == "anchor-open-nonlinear-bridge-fixture"
    assert result["support_authenticated"] is False
    assert result["support_receipt"]["authenticated"] is False
    assert result["common_bias_upper_C"] is not None
    assert SUPPORT_RECEIPT_NAME in result["source_hashes"]
    assert result["physical_score"] is None and result["certified"] is False
