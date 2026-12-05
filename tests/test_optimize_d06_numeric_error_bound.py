from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import numpy as np

from tasks.optimize_gaussian.bounded_block_risk import (
    bounded_block_risk_interval_hoeffding_decision,
    bounded_block_scores,
)
from tasks.optimize_gaussian.d06_numeric_error_bound import (
    bound_bounded_score_roundoff,
    build_q_to_score_error_bound,
    derive_bilinear_form_error_bound,
    derive_neumann_solution_error_bound,
    derive_q_interval_bounds,
    derive_weighted_schur_contraction,
)
from tasks.optimize_gaussian.d06_numeric_error_bound_diagnostic import build


def _fraction(value: float) -> Fraction:
    return Fraction.from_float(float(value))


def _loss(value: Fraction) -> Fraction:
    return min((value - 1) ** 2, Fraction(1))


def test_neumann_residual_and_bilinear_bounds_propagate_exactly_outward():
    solution = derive_neumann_solution_error_bound(0.25, 0.75)
    assert solution["status"] == "CONDITIONAL_SOLUTION_ERROR_BOUND_DERIVED"
    assert solution["norm_contract"] == "complex_euclidean_2"
    assert solution["solution_error_norm_upper_exact_fraction"] == "1/1"
    assert Fraction.from_float(solution["solution_error_norm_upper"]) >= 1

    bilinear = derive_bilinear_form_error_bound(4.0, 2.0, 3.0, 0.1, 0.2)
    x_error = _fraction(0.1)
    y_error = _fraction(0.2)
    exact = Fraction(4) * (x_error * 3 + 2 * y_error + x_error * y_error)
    assert bilinear["status"] == "CONDITIONAL_BILINEAR_ERROR_BOUND_DERIVED"
    assert bilinear["norm_contract"] == "complex_euclidean_2; induced_spectral_2_for_operator"
    assert Fraction(bilinear["bilinear_error_abs_upper_exact_fraction"]) == exact
    assert Fraction.from_float(bilinear["bilinear_error_abs_upper"]) >= exact
    assert bilinear["inputs_authenticated"] is False

    with np.testing.assert_raises(ValueError):
        derive_neumann_solution_error_bound(1.0, 0.1)

    overflow = derive_neumann_solution_error_bound(
        np.nextafter(1.0, 0.0), np.finfo(np.float64).max,
    )
    assert overflow["status"] == "ABSTAIN_SOLUTION_ERROR_BOUND_OUTSIDE_BINARY64"
    assert overflow["solution_error_norm_upper"] is None

    schur = derive_weighted_schur_contraction(
        [[0.5, 0.0], [0.0, 0.5]], [1.0, 1.0], [1.0, 1.0],
        0.5, 0.5, 0.5,
    )
    assert schur["status"] == "CONDITIONAL_WEIGHTED_SCHUR_CONTRACTION_DERIVED"
    assert schur["operator_norm_upper_exact"] == "1/2"
    assert schur["source_inputs_authenticated"] is False

    # Row sums alone would suggest 3/4, while this non-Hermitian matrix has
    # ||B||_2^2 = 9/8 and cannot support any theta < 1.
    with np.testing.assert_raises(ValueError):
        derive_weighted_schur_contraction(
            [[0.75, 0.0], [0.75, 0.0]], [1.0, 1.0], [1.0, 1.0],
            0.75, 1.5, 0.99,
        )


def test_q_ratio_bounds_outward_enclose_exact_box_corners_and_bind_inputs():
    c = np.broadcast_to(np.asarray([0.4, 0.6]), (1, 3, 4, 2)).copy()
    a = np.broadcast_to(np.asarray([0.9, 1.1]), c.shape).copy()
    f0 = np.broadcast_to(np.asarray([0.8, 1.2]), c.shape).copy()
    nominal = np.full((1, 3, 4), 0.9, dtype=np.float64)

    result = derive_q_interval_bounds(c, a, f0, nominal_q=nominal)

    assert result["status"] == "OUTWARD_Q_INTERVALS_DERIVED"
    assert result["input_bytes_authenticated"] is False
    for index in np.ndindex((1, 3, 4)):
        low = _fraction(result["q_interval_bounds"][index + (0,)])
        high = _fraction(result["q_interval_bounds"][index + (1,)])
        assert low <= _fraction(nominal[index]) <= high
        for cv in c[index]:
            for av in a[index]:
                for fv in f0[index]:
                    exact = _fraction(cv) / (_fraction(av) * _fraction(fv))
                    assert low <= exact <= high
    assert all(row["observed_q_added_to_box"] for row in result["q_interval_exact_fractions"])
    expected_input_hash = hashlib.sha256(
        json.dumps({
            "c_bounds": c.tolist(), "a_bounds": a.tolist(),
            "f0_bounds": f0.tolist(), "nominal_q": nominal.tolist(),
        }, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()
    assert result["input_sha256"] == expected_input_hash


def test_score_error_cap_covers_exact_loss_values_through_clipping():
    q = np.asarray([[
        [0.97, 1.0, 1.04, 1.20],
        [0.25, 0.80, 1.60, 2.10],
        [-0.20, 0.40, 1.10, 2.50],
    ]], dtype=np.float64)
    radii = np.asarray([[
        [0.01, 0.02, 0.03, 0.04],
        [0.05, 0.06, 0.07, 0.08],
        [0.09, 0.10, 0.11, 0.12],
    ]], dtype=np.float64)
    bounds = np.stack((q - radii, q + radii), axis=-1)

    result = bound_bounded_score_roundoff(q, bounds)

    assert result["status"] == "CONDITIONAL_SCORE_ERROR_BOUND_DERIVED"
    epsilon = Fraction(result["epsilon_num_exact_fraction"])
    computed = [_fraction(value) for value in bounded_block_scores(q)[0]]
    assert result["global_lipschitz_plus_evaluation_error_upper"] >= result["epsilon_num"]
    for arm in range(3):
        # The 3^4 endpoint/center grid checks nonlinear and clipped parts of the
        # exact score image without treating the four times as independent data.
        for selectors in np.ndindex((3, 3, 3, 3)):
            exact_score = Fraction(0)
            for time, selector in enumerate(selectors):
                value = (bounds[0, arm, time, 0], q[0, arm, time],
                         bounds[0, arm, time, 1])[selector]
                exact_score += _loss(_fraction(value)) / 4
            assert abs(computed[arm] - exact_score) <= epsilon


def test_failure_override_has_exact_score_one_and_is_retained_in_denominator():
    q = np.full((1, 3, 4), 1.2, dtype=np.float64)
    c = np.full((1, 3, 4, 2), 1.2, dtype=np.float64)
    a = np.ones_like(c)
    f0 = np.ones_like(c)
    failures = np.zeros((1, 3), dtype=bool)
    failures[0, 1] = True
    q[0, 1, :] = np.nan
    c[0, 1, :, :] = np.nan
    a[0, 1, :, :] = np.nan
    f0[0, 1, :, :] = np.nan

    result = build_q_to_score_error_bound(c, a, f0, q, arm_failure_mask=failures)
    score_result = result["score_error_bound"]
    failed_q_bounds = result["q_interval_derivation"]["q_interval_bounds"][0, 1]
    failed_q_rows = [
        row for row in result["q_interval_derivation"]["q_interval_exact_fractions"]
        if row["index"][1] == 1
    ]

    row = next(row for row in score_result["score_interval_rows"]
               if row["arm"] == "same_budget_slsqp")
    assert row["failure_override"] is True
    assert row["exact_score_lower_fraction"] == "1/1"
    assert row["exact_score_upper_fraction"] == "1/1"
    assert row["absolute_error_upper_fraction"] == "0/1"
    assert score_result["denominators"] == {
        "planned_arm_block_scores": 3,
        "valid": 3,
        "failed_score_overrides": 1,
        "abstained": 0,
    }
    assert result["failure_mask_authenticated"] is False
    assert np.isnan(failed_q_bounds).all()
    assert all(row["q_lower_fraction"] is None and row["q_upper_fraction"] is None
               for row in failed_q_rows)
    assert result["q_interval_derivation"]["masked_failure_values_are_not_operand_enclosures"] is True


def test_numeric_score_interval_rows_feed_the_d06_risk_unit_reader():
    q = np.empty((4, 3, 4), dtype=np.float64)
    q[:, 0, :] = 0.72
    q[:, 1, :] = 0.54
    q[:, 2, :] = 0.48
    radii = np.full_like(q, 0.005)
    bounds = np.stack((q - radii, q + radii), axis=-1)
    numeric = bound_bounded_score_roundoff(q, bounds)

    decision = bounded_block_risk_interval_hoeffding_decision(numeric)

    assert decision["planned_blocks"] == 4
    assert decision["status"] == "ABSTAIN_TRAINABLE_RISK_NOT_SEPARATED_FROM_ZERO"
    assert decision["abstained_blocks"] == 4
    assert decision["input_score_intervals_sha256"]
    assert decision["schema"] == "optimize-bounded-block-risk-interval-hoeffding-v1"
    assert decision["physical_score"] is None


def test_ratio_and_empty_inputs_abstain_or_reject_fail_closed():
    c = np.ones((1, 3, 4, 2), dtype=np.float64)
    a = np.ones_like(c)
    f0 = np.ones_like(c)
    nominal = np.ones((1, 3, 4), dtype=np.float64)
    a[0, 0, 0, 0] = 0.0
    result = build_q_to_score_error_bound(c, a, f0, nominal)
    assert result["status"] == "ABSTAIN_DENOMINATOR_BOX_NOT_STRICTLY_POSITIVE"
    assert result["epsilon_num"] is None
    assert result["physical_score"] is None

    with np.testing.assert_raises(ValueError):
        derive_q_interval_bounds(c[:0], a[:0], f0[:0])
    with np.testing.assert_raises(ValueError):
        bound_bounded_score_roundoff(nominal[:0], np.empty((0, 3, 4, 2)))


def test_report_and_plot_bind_current_sources_and_complete_denominators(tmp_path):
    output = tmp_path / "d06-numeric-error-bound"
    result = build(output)

    assert result["status"] == "SYNTHETIC_CONDITIONAL_CPU_DIAGNOSTIC_ONLY"
    assert result["denominators"]["scenario_calls"] == {
        "planned": 5, "valid": 4, "failed": 0, "abstained": 1,
        "unit": "one constructed method-diagnostic scenario",
    }
    assert result["denominators"]["score_cells"]["planned"] == 12
    assert result["denominators"]["score_cells"]["scored"] == 12
    assert result["denominators"]["score_cells"]["failed_score_overrides"] == 1
    assert result["denominators"]["q_operand_cells"] == {
        "planned": 48, "valid": 48, "failed": 0, "abstained": 0,
        "unit": "one arm-by-time C/A/f0 operand box across non-abstaining scenarios",
    }
    assert result["denominator_crossing_probe"]["epsilon_num"] is None
    protocol = json.loads((output / "protocol.json").read_text())
    for relative, digest in protocol["source_hashes"].items():
        source = Path(__file__).resolve().parents[1] / relative
        assert hashlib.sha256(source.read_bytes()).hexdigest() == digest
        snapshot = output / ("snapshot_" + source.name)
        assert hashlib.sha256(snapshot.read_bytes()).hexdigest() == digest
    artifacts = json.loads((output / "artifact_hashes.json").read_text())
    for name, digest in artifacts.items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == digest
