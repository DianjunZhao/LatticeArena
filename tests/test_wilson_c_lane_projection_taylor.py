from __future__ import annotations

import hashlib
import json
from decimal import Decimal, localcontext
from pathlib import Path

import numpy as np
import pytest

from tasks.wilson_loop.c_lane_projection_taylor import (
    CORNER_ORDER,
    SIGNS,
    creutz_projection_taylor_interval,
    markov_projection_summary_from_moments,
)
from tasks.wilson_loop.c_lane_projection_taylor_diagnostic import (
    build as build_diagnostic,
)


PILOT = np.asarray([0.24, 0.19, 0.21, 0.17])
PATH_HASH = hashlib.sha256(b"same scored path").hexdigest()
RECEIPT_HASH = hashlib.sha256(b"synthetic U2 receipt").hexdigest()


def _decimal_creutz(values):
    with localcontext() as context:
        context.prec = 100
        return sum(
            int(sign) * Decimal.from_float(float(value)).ln()
            for sign, value in zip(SIGNS, values)
        )


def _call(*, means=None, boxes=None, projected=None, **overrides):
    mu = np.asarray([0.238, 0.194, 0.213, 0.169] if means is None else means)
    mean_boxes = np.column_stack((mu - 0.003, mu + 0.003)) if boxes is None else boxes
    pilot = np.asarray(overrides.get("pilot", PILOT))
    with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
        g = SIGNS / pilot
    projection = float(np.dot(g, mu)) if np.isfinite(g).all() else 0.0
    projection_interval = [projection - 0.002, projection + 0.002] if projected is None else projected
    kwargs = dict(
        pilot=PILOT,
        loop_mean_bounds=mean_boxes,
        projected_mean_interval=projection_interval,
        projected_second_moment_upper=0.02,
        mean_path_sha256=PATH_HASH,
        projection_path_sha256=PATH_HASH,
        second_moment_path_sha256=PATH_HASH,
        second_moment_receipt_sha256=RECEIPT_HASH,
        pilot_independent_from_scored_path=True,
        alpha_lane=0.025,
        initial_law_tv_bound=0.001,
    )
    kwargs.update(overrides)
    return creutz_projection_taylor_interval(**kwargs)


def test_projection_taylor_and_logbox_both_enclose_fixed_positive_means():
    means = np.asarray([0.238, 0.194, 0.213, 0.169])
    chi = float(np.dot(SIGNS, np.log(means)))
    result = _call(means=means)
    assert result["status"] == "CONDITIONAL_PROJECTION_LOGBOX_INTERSECTION"
    assert result["log_box_interval"][0] <= chi <= result["log_box_interval"][1]
    assert result["projection_taylor_interval"][0] <= chi <= result["projection_taylor_interval"][1]
    assert result["intersection_interval"][0] <= chi <= result["intersection_interval"][1]
    assert result["six_event_alpha_ledger"]["two_sided_total_alpha_per_event"] == pytest.approx(0.004)
    assert result["six_event_alpha_ledger"]["one_tail_alpha_if_needed"] == pytest.approx(0.002)
    assert result["confidence_coverage"] is None and result["physical_score"] is None


def test_common_multiplicative_shift_cancels_in_signed_log_stencil():
    pilot = np.asarray([0.20, 0.15, 0.17, 0.18])
    means = 1.1 * pilot
    projection = float(np.dot(SIGNS / pilot, means))
    chi = float(np.dot(SIGNS, np.log(means)))
    result = creutz_projection_taylor_interval(
        pilot=pilot,
        loop_mean_bounds=np.column_stack((means - 1e-5, means + 1e-5)),
        projected_mean_interval=[projection - 1e-6, projection + 1e-6],
        projected_second_moment_upper=0.001,
        mean_path_sha256=PATH_HASH,
        projection_path_sha256=PATH_HASH,
        second_moment_path_sha256=PATH_HASH,
        second_moment_receipt_sha256=RECEIPT_HASH,
        pilot_independent_from_scored_path=True,
    )
    expected_pilot = float(np.dot(SIGNS, np.log(pilot)))
    assert chi == pytest.approx(expected_pilot)
    exact_chi = _decimal_creutz(means)
    lower, upper = result["intersection_interval"]
    assert Decimal.from_float(lower) <= exact_chi <= Decimal.from_float(upper)


def test_outward_log_interval_survives_cancellation_of_adjacent_binary64_values():
    pilot = np.asarray([0.8, np.nextafter(0.8, np.inf), 0.8, 0.8])
    boxes = np.column_stack((pilot, pilot))
    result = _call(
        boxes=boxes,
        projected=[-1.0, 1.0],
        projected_second_moment_upper=2.0,
        pilot=pilot,
    )
    with localcontext() as context:
        context.prec = 100
        exact_chi = (
            Decimal.from_float(float(pilot[1]))
            / Decimal.from_float(float(pilot[0]))
        ).ln()
    lower, upper = result["intersection_interval"]
    assert Decimal.from_float(lower) <= exact_chi <= Decimal.from_float(upper)
    assert float(exact_chi) > 1.3e-16
    assert result["arithmetic_precision_dps"] == 100


def test_positive_tiny_mean_box_does_not_round_relative_ratio_to_minus_one():
    pilot = np.full(4, 0.5)
    boxes = np.full((4, 2), 1.0e-100)
    result = _call(
        boxes=boxes,
        projected=[-1.0, 1.0],
        projected_second_moment_upper=2.0,
        pilot=pilot,
    )
    assert result["status"] == "CONDITIONAL_PROJECTION_LOGBOX_INTERSECTION"
    assert result["intersection_interval"][0] <= 0.0 <= result["intersection_interval"][1]


def test_projection_interval_uses_second_order_correction_width():
    pilot = np.full(4, 0.5)
    widths = []
    for half_width in (0.004, 0.002):
        result = _call(
            pilot=pilot,
            boxes=np.tile([0.5 - half_width, 0.5 + half_width], (4, 1)),
            projected=[0.0, 0.0],
        )
        assert result["status"] == "CONDITIONAL_PROJECTION_LOGBOX_INTERSECTION"
        lower, upper = result["projection_taylor_interval"]
        assert lower <= 0.0 <= upper
        assert upper - lower < np.ptp(result["log_box_interval"]) / 100
        widths.append(upper - lower)
    assert 3.9 < widths[0] / widths[1] < 4.1


def test_correction_bounds_include_interior_extremum_for_stored_projection_coefficients():
    pilot = np.asarray([0.8, 0.7, 0.62, 0.5])
    boxes = np.column_stack((pilot - 0.001, pilot + 0.002))
    result = _call(pilot=pilot, boxes=boxes, projected=[-1.0, 1.0])
    assert result["status"] == "CONDITIONAL_PROJECTION_LOGBOX_INTERSECTION"
    with localcontext() as context:
        context.prec = 100
        for sign, p, g, box, bounds in zip(
                SIGNS, pilot, result["g_projection"], boxes,
                result["linearization_correction_interval_by_corner"]):
            p_exact, g_exact = Decimal.from_float(p), Decimal.from_float(g)
            critical = 1 / abs(g_exact)
            assert Decimal.from_float(box[0]) < critical < Decimal.from_float(box[1])
            for mean in (Decimal.from_float(box[0]), critical, Decimal.from_float(box[1])):
                correction = int(sign) * (mean / p_exact).ln() - g_exact * (mean - p_exact)
                assert Decimal.from_float(bounds[0]) <= correction <= Decimal.from_float(bounds[1])


def test_full_positive_box_with_very_small_lower_endpoint_stays_finite():
    result = _call(
        pilot=np.full(4, 0.5),
        boxes=np.tile([1.0e-100, 0.5], (4, 1)),
        projected=[-1.0, 1.0],
    )
    assert result["status"] == "CONDITIONAL_PROJECTION_LOGBOX_INTERSECTION"
    assert np.isfinite(result["projection_taylor_interval"]).all()
    assert result["intersection_interval"][0] <= 0.0 <= result["intersection_interval"][1]


@pytest.mark.parametrize("projected", ([1.0, 0.0], [0.0, np.inf]))
def test_invalid_projection_endpoints_are_rejected(projected):
    with pytest.raises(ValueError, match="projected_mean_interval"):
        _call(projected=projected)


def test_nonpositive_mean_bound_abstains_before_any_log_propagation():
    boxes = np.column_stack((np.asarray([-0.01, 0.18, 0.19, 0.16]),
                             np.asarray([0.02, 0.22, 0.23, 0.20])))
    result = _call(boxes=boxes)
    assert result["status"] == "ABSTAIN_NONPOSITIVE_LOOP_LCB"
    assert result["log_box_interval"] is None


def test_path_mismatch_and_nonindependent_pilot_abstain():
    mismatch = _call(projection_path_sha256=hashlib.sha256(b"other path").hexdigest())
    assert mismatch["status"] == "ABSTAIN_PATH_ID_MISMATCH"
    assert mismatch["summary_event_input_denominator"] == {
        "planned": 6, "valid": 0, "failed": 0, "abstained": 6,
    }
    dependent_pilot = _call(pilot_independent_from_scored_path=False)
    assert dependent_pilot["status"] == "ABSTAIN_PILOT_NOT_INDEPENDENT"


def test_disjoint_projection_and_logbox_events_abstain():
    result = _call(projected=[1.0, 1.1])
    assert result["status"] == "ABSTAIN_DISJOINT_INTERVALS"
    assert result["intersection_interval"] is None


def test_bad_second_moment_and_boolean_pilot_inputs_fail_closed():
    with pytest.raises(ValueError, match="second_moment_upper"):
        _call(projected_second_moment_upper=-0.1)
    with pytest.raises(ValueError, match="finite real scalar"):
        _call(projected_second_moment_upper="0.02")
    with pytest.raises(ValueError, match="real-valued"):
        _call(pilot=np.asarray([True, False, True, False]))


@pytest.mark.parametrize(
    "pilot",
    [
        ["0.24", "0.19", "0.21", "0.17"],
        np.asarray([2**53 + 1, 1, 1, 1], dtype=np.int64),
    ],
)
def test_text_and_inexact_integer_pilot_inputs_are_rejected(pilot):
    with pytest.raises(ValueError, match="real-valued numeric"):
        creutz_projection_taylor_interval(
            pilot=pilot,
            loop_mean_bounds=np.asarray([[0.20, 0.25]] * 4),
            projected_mean_interval=[-0.1, 0.1],
            projected_second_moment_upper=0.02,
            mean_path_sha256=PATH_HASH,
            projection_path_sha256=PATH_HASH,
            second_moment_path_sha256=PATH_HASH,
            second_moment_receipt_sha256=RECEIPT_HASH,
            pilot_independent_from_scored_path=True,
        )


def test_subnormal_positive_pilot_abstains_instead_of_returning_nan_interval():
    tiny = np.full(4, np.nextafter(0.0, 1.0))
    result = _call(pilot=tiny)
    assert result["status"] == "ABSTAIN_PILOT_NUMERIC_RANGE"
    assert result["g_projection"] is None
    assert result["projection_taylor_interval"] is None
    assert result["intersection_interval"] is None


def test_same_path_second_moment_event_can_supply_monotone_variance_bound():
    pilot = np.asarray([0.20, 0.15, 0.17, 0.18])
    means = 1.1 * pilot
    projected_mean = float(np.dot(SIGNS / pilot, means))
    summary = markov_projection_summary_from_moments(
        pilot=pilot,
        projected_sample_mean=projected_mean,
        projected_second_moment_sample_mean=0.0,
        blocks=1_000_000,
        gamma_ps_lower=1.0,
        alpha_stationary_per_event=0.004,
    )
    assert summary["status"] == "CONDITIONAL_MARKOV_PROJECTION_SUMMARY"
    assert summary["projected_second_moment_upper"] >= 0.0
    assert summary["projected_mean_interval"][0] <= projected_mean <= summary["projected_mean_interval"][1]
    assert summary["alpha_per_two_sided_event"] == pytest.approx(0.004)
    assert summary["coverage_verified"] is False

    result = creutz_projection_taylor_interval(
        pilot=pilot,
        loop_mean_bounds=np.column_stack((means - 0.004, means + 0.004)),
        projected_mean_interval=None,
        projected_second_moment_upper=None,
        projected_sample_mean=projected_mean,
        projected_second_moment_sample_mean=0.0,
        projected_blocks=1_000_000,
        gamma_ps_lower=1.0,
        mean_path_sha256=PATH_HASH,
        projection_path_sha256=PATH_HASH,
        second_moment_path_sha256=PATH_HASH,
        second_moment_receipt_sha256=RECEIPT_HASH,
        pilot_independent_from_scored_path=True,
        initial_law_tv_bound=0.001,
    )
    assert result["status"] == "CONDITIONAL_PROJECTION_LOGBOX_INTERSECTION"
    assert result["projection_moment_summary"]["projected_second_moment_upper"] >= 0.0
    exact_chi = _decimal_creutz(means)
    lower, upper = result["intersection_interval"]
    assert Decimal.from_float(lower) <= exact_chi <= Decimal.from_float(upper)


def test_inconsistent_projected_sample_moments_abstain():
    summary = markov_projection_summary_from_moments(
        pilot=PILOT,
        projected_sample_mean=0.25,
        projected_second_moment_sample_mean=0.0,
        blocks=100,
        gamma_ps_lower=1.0,
        alpha_stationary_per_event=0.004,
    )
    assert summary["status"] == "ABSTAIN_PROJECTED_MOMENT_INCONSISTENT"
    assert summary["projected_mean_interval"] is None
    assert summary["projected_second_moment_upper"] is None
    result = creutz_projection_taylor_interval(
        pilot=PILOT,
        loop_mean_bounds=np.asarray([[0.23, 0.25], [0.18, 0.20],
                                     [0.20, 0.22], [0.16, 0.18]]),
        projected_mean_interval=None,
        projected_second_moment_upper=None,
        projected_sample_mean=0.25,
        projected_second_moment_sample_mean=0.0,
        projected_blocks=100,
        gamma_ps_lower=1.0,
        mean_path_sha256=PATH_HASH,
        projection_path_sha256=PATH_HASH,
        second_moment_path_sha256=PATH_HASH,
        second_moment_receipt_sha256=RECEIPT_HASH,
        pilot_independent_from_scored_path=True,
    )
    assert result["summary_event_input_denominator"] == {
        "planned": 6, "valid": 0, "failed": 0, "abstained": 6,
    }


def test_projection_diagnostic_hashes_and_denominators(tmp_path):
    output = tmp_path / "c-projection"
    summary = build_diagnostic(output)
    assert summary["status"] == "SYNTHETIC_INTERVAL_AND_MARKOV_RADIUS_DIAGNOSTIC_ONLY"
    assert summary["scenario_denominator"]["planned"] == 8
    assert summary["scenario_denominator"]["valid"] == 3
    assert summary["scenario_denominator"]["abstained"] == 5
    assert summary["cases"][-1]["summary_event_input_denominator"] == {
        "planned": 6, "valid": 0, "failed": 0, "abstained": 6,
    }
    protocol = json.loads((output / "protocol.json").read_text())
    root = Path(__file__).resolve().parents[1]
    assert all(
        hashlib.sha256((root / relative).read_bytes()).hexdigest() == expected
        for relative, expected in protocol["source_hashes"].items()
    )
    artifacts = json.loads((output / "artifact_hashes.json").read_text())
    assert all(
        hashlib.sha256((output / name).read_bytes()).hexdigest() == expected
        for name, expected in artifacts.items()
    )
