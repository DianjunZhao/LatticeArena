"""Synthetic equal-call-budget operator-mimic comparison for learned smear."""
import hashlib
import json
from pathlib import Path

import numpy as np

from tasks.optimize_gaussian.local_learned_smear_training_diagnostic import (
    TEACHER,
    _feature_standardization,
    _fit_global_slsqp,
    _fit_local_slsqp,
    _local_objective,
    _local_objective_and_gradient,
    _make_links,
    _prepare,
    _project_monotone_controls,
    run,
)


def test_same_budget_local_smear_vs_global_slsqp_report(tmp_path):
    output = tmp_path / "learned-smear-comparison"
    summary = run(output)

    assert summary["schema"] == "optimize-local-learned-smear-training-diagnostic-v3"
    assert summary["classification"] == "SYNTHETIC_SUPERVISED_OPERATOR_MIMIC_ONLY"
    assert summary["physical_score"] is None
    assert summary["protocol"]["objective_callback_budget_per_optimized_arm"] == 160
    assert summary["protocol"]["budget_unit"].startswith("objective callbacks")
    assert summary["protocol"]["train_count"] == 12
    assert summary["protocol"]["heldout_count"] == 64
    assert summary["denominators"] == {
        "planned": 76,
        "valid": 76,
        "failed": 0,
        "abstained": 0,
        "unit": "synthetic gauge configuration; optimizer callback counts are separately recorded per arm",
    }

    rows = {row["arm"]: row for row in summary["arm_rows"]}
    learned = rows["local_learned_sigmoid"]
    slsqp = rows["same_budget_global_slsqp"]
    fixed = rows["fixed_degree4_chebyshev"]
    assert learned["total_optimizer_calls"] <= 160
    assert slsqp["total_optimizer_calls"] <= 160
    assert learned["objective_calls"] == learned["solver_nfev"]
    assert learned["gradient_calls"] == learned["solver_njev"]
    assert learned["total_optimizer_calls"] == learned["objective_calls"] + learned["gradient_calls"]
    assert slsqp["objective_calls"] == slsqp["solver_nfev"]
    assert slsqp["native_counter_reconciled"] is True
    assert learned["parameter_count"] == 8
    assert slsqp["parameter_count"] == 4
    assert np.isfinite([learned["heldout_loss_mean"], slsqp["heldout_loss_mean"],
                        fixed["heldout_loss_mean"]]).all()
    # This is the fixed synthetic in-family teacher check, not a physical GO.
    assert learned["heldout_loss_mean"] < slsqp["heldout_loss_mean"] < fixed["heldout_loss_mean"]
    assert learned["status"] == "SLSQP_SUCCESS"
    assert slsqp["status"] == "SLSQP_SUCCESS"
    assert learned["projected_gradient_inf_norm"] < 1e-5
    assert slsqp["projected_gradient_inf_norm"] < 1e-4
    assert summary["solver_outcome_denominators"] == {
        "local_slsqp": {
            "planned": 1, "valid": 1, "failed": 0, "abstained": 0,
            "status": "SLSQP_SUCCESS",
            "selected_point_role": "converged_slsqp_solution",
        },
        "global_slsqp": {
            "planned": 1, "valid": 1, "failed": 0, "abstained": 0,
            "status": "SLSQP_SUCCESS",
            "selected_point_role": "converged_slsqp_solution",
        },
    }
    assert summary["optimizer_call_denominator"]["local_slsqp"]["valid"] == 132
    assert len(summary["heldout_loss_by_configuration"]["local_learned_sigmoid"]) == 64
    assert len(summary["heldout_loss_by_configuration"]["same_budget_global_slsqp"]) == 64
    assert "analytic-gradient" in (output / "README.md").read_text()

    local_ranges = summary["heldout_local_control_ranges"]
    assert len(local_ranges) == 64
    assert max(
        upper - lower
        for row in local_ranges
        for lower, upper in row["per_degree_spatial_range"]
    ) > 0.01
    assert (output / "learned_vs_global_slsqp.png").is_file()

    artifact_hashes = json.loads((output / "artifact_hashes.json").read_text())
    for name, expected in artifact_hashes["artifacts"].items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == expected
    source_hashes = json.loads((output / "source_hashes.json").read_text())
    for name, expected in source_hashes.items():
        assert hashlib.sha256(Path(name).read_bytes()).hexdigest() == expected


def test_heldout_panel_does_not_change_fitted_parameters(tmp_path):
    short = run(tmp_path / "short-heldout", train_count=4, heldout_count=2)
    long = run(tmp_path / "long-heldout", train_count=4, heldout_count=7)

    assert short["fits"]["local_slsqp"]["parameters"] == long["fits"]["local_slsqp"]["parameters"]
    assert short["fits"]["global_slsqp"]["control_points"] == long["fits"]["global_slsqp"]["control_points"]
    assert short["fits"]["local_slsqp"]["objective_calls"] == long["fits"]["local_slsqp"]["objective_calls"]
    assert short["fits"]["global_slsqp"]["objective_calls"] == long["fits"]["global_slsqp"]["objective_calls"]


def test_control_field_recipe_matches_operator_helper_on_same_links():
    from tasks.optimize_gaussian.local_learned_smear import local_control_fields
    from tasks.optimize_gaussian.local_learned_smear_training_diagnostic import (
        TEACHER,
        _make_links,
        _stable_controls,
    )

    links = _make_links(1234, 1)[0]
    from tasks.optimize_gaussian.features import plaquettes
    feature = np.mean(plaquettes(links), axis=-1)
    expected = local_control_fields(links, TEACHER)
    observed = _stable_controls(feature, TEACHER)
    np.testing.assert_allclose(observed, expected, rtol=0.0, atol=2e-15)


def test_analytic_local_gradient_matches_central_difference_on_fixed_toy():
    links = _make_links(3451, 3)
    center, scale = _feature_standardization(links)
    items = _prepare(
        links, teacher=TEACHER, feature_center=center, feature_scale=scale,
    )
    parameters = np.asarray([-0.2, 0.35, 0.1, -0.25, -0.4, 0.2, 0.3, -0.1])
    value, gradient = _local_objective_and_gradient(items, parameters)
    assert value == _local_objective(items, parameters)
    finite_difference = np.empty_like(gradient)
    step = 1e-6
    for index in range(len(parameters)):
        direction = np.zeros_like(parameters)
        direction[index] = step
        finite_difference[index] = (
            _local_objective(items, parameters + direction)
            - _local_objective(items, parameters - direction)
        ) / (2.0 * step)
    np.testing.assert_allclose(gradient, finite_difference, rtol=4e-4, atol=2e-8)


def test_isotonic_projection_enforces_the_global_control_polytope():
    projected = _project_monotone_controls(np.asarray([0.5, 0.2, 0.8, 1.4]))
    np.testing.assert_allclose(projected, [0.35, 0.35, 0.8, 1.0])
    assert np.all(np.diff(projected) >= 0.0)
    assert projected.min() >= 0.0 and projected.max() <= 1.0
