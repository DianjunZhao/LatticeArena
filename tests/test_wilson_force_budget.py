import hashlib
import json
import math
from pathlib import Path

import pytest

from tasks.wilson_loop.force_budget import (
    COMPONENT_FRACTIONS,
    ABSOLUTE_FORCE_CORNER_COUNT,
    FORCE_CORNER_COUNT,
    propagate_absolute_force_budget,
    propagate_absolute_force_budget_with_combined_hx,
    propagate_absolute_force_budget_with_joint_monotone_q_log,
    propagate_absolute_force_budget_with_monotone_q,
    propagate_force_budget,
    uniform_absolute_loop_cap,
    uniform_loop_cap,
)
from tasks.wilson_loop.force_budget_diagnostic import build as build_diagnostic
from tasks.wilson_loop.monotone_q_force_budget_diagnostic import (
    build as build_monotone_q_diagnostic,
)
from tasks.wilson_loop.joint_monotone_q_force_budget_diagnostic import (
    build as build_joint_monotone_q_diagnostic,
)


def _same_cap(q, h, x):
    return {"q": [[q] * 4] * 2, "h": [[h] * 4] * 2, "x": [[x] * 4] * 2}


def test_force_budget_report_binds_shared_numeric_conversion(tmp_path):
    output = tmp_path / "force-budget"
    result = build_diagnostic(output)
    protocol = json.loads((output / "protocol.json").read_text())
    assert result["physical_score"] is None
    assert protocol["schema"] == "wilson-absolute-force-budget-propagation-diagnostic-v2"
    assert protocol["inputs"]["primary_force_corner_count"] == 4
    assert protocol["inputs"]["identity_comparison_corner_count"] == 4
    assert protocol["identity_comparison_diagnostic_only"]["force_corner_count"] == 8
    assert protocol["formula"]["absolute_stout_force_bound"] == (
        "sum over 4 stout R/T corners of delta"
    )
    assert "core/numerics.py" in protocol["input_hashes"]
    helper_bytes = (output / "snapshot_core_numerics.py").read_bytes()
    helper_digest = hashlib.sha256(helper_bytes).hexdigest()
    assert protocol["input_hashes"]["core/numerics.py"] == helper_digest
    assert helper_digest == hashlib.sha256(
        (Path(__file__).resolve().parents[1] / "core/numerics.py").read_bytes()
    ).hexdigest()
    manifest = json.loads((output / "artifact_hashes.json").read_text())
    for name, expected in manifest.items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == expected


def test_uniform_loop_cap_exactly_closes_component_force_budget():
    reference = 0.73
    bounds = {
        name: uniform_loop_cap(COMPONENT_FRACTIONS[name], reference)
        for name in ("q", "h", "x")
    }
    result = propagate_force_budget(
        _same_cap(bounds["q"], bounds["h"], bounds["x"]), reference,
        model_truncation_bound=0.01 * reference,
        statistical_halfwidth=0.05 * reference,
    )
    for name, budget in COMPONENT_FRACTIONS.items():
        assert result["component_relative_bounds"][name] <= budget
        assert result["component_relative_bounds"][name] > budget - 2e-5
    assert result["assumption_only_numeric_gate_pass"]
    assert result["physical_score"] is None
    assert result["certification_status"].startswith("NOT_CERTIFIED")


def test_absolute_stout_budget_uses_only_four_primary_corners():
    reference = 0.73
    bounds = {
        name: uniform_absolute_loop_cap(fraction, reference)
        for name, fraction in COMPONENT_FRACTIONS.items()
    }
    result = propagate_absolute_force_budget(
        {name: [bounds[name]] * 4 for name in ("q", "h", "x")}, reference,
        model_truncation_bound=math.nextafter(0.01 * reference, 0.0),
        statistical_halfwidth=math.nextafter(0.05 * reference, 0.0),
    )
    assert result["force_estimand"] == "absolute_stout_ground_state_discrete_static_force"
    assert result["force_corner_count"] == ABSOLUTE_FORCE_CORNER_COUNT == 4
    for name, budget in COMPONENT_FRACTIONS.items():
        assert result["component_relative_bounds"][name] <= math.nextafter(budget, math.inf)
        assert result["component_relative_bounds"][name] > budget - 2e-5
    assert result["assumption_only_numeric_gate_pass"]
    assert result["physical_score"] is None


def test_joint_hx_force_budget_uses_direct_bound_and_marks_candidate_estimand():
    reference = 0.73
    q = uniform_absolute_loop_cap(0.015, reference)
    hx = uniform_absolute_loop_cap(COMPONENT_FRACTIONS["x"], reference)
    result = propagate_absolute_force_budget_with_combined_hx(
        [q] * 4, [hx] * 4, reference,
        model_truncation_bound=0.01 * reference,
        statistical_halfwidth=0.05 * reference,
    )
    assert result["force_estimand"] == "absolute_stout_ground_state_discrete_static_force"
    assert result["force_corner_count"] == ABSOLUTE_FORCE_CORNER_COUNT == 4
    assert result["component_relative_bounds"]["q"] <= 0.015
    assert result["component_relative_bounds"]["h"] <= 0.01
    assert result["component_relative_bounds"]["x"] <= 0.01
    assert result["combined_log_corner_bound"] <= result["factorized_q_hx_bound"]
    assert result["assumption_only_numeric_gate_pass"]
    assert result["budget_variant"] == (
        "joint_h_plus_x_bound_with_existing_separate_component_limits"
    )
    assert result["component_gate_scope"] == (
        "shared_hx_upper_bounds_each_original_h_and_x_gate"
    )
    assert result["physical_score"] is None
    assert result["certification_status"].startswith("NOT_CERTIFIED")


def test_joint_hx_force_budget_keeps_log_correction_finite_for_large_finite_bounds():
    result = propagate_absolute_force_budget_with_combined_hx(
        [1e308] * 4, [1e308] * 4, 1.0,
    )
    assert math.isfinite(result["combined_log_corner_bound"])
    assert result["combined_log_corner_bound"] == pytest.approx(
        4.0 * math.log(2.0e308) if math.isfinite(2.0e308)
        else 4.0 * (math.log(1e308) + math.log(2.0))
    )
    assert result["combined_log_corner_bound"] <= result["factorized_q_hx_bound"]
    assert result["physical_score"] is None


def test_monotone_q_route_uses_signed_force_interval_and_crossed_hx_endpoints():
    q = [0.10, 0.06, 0.04, 0.02]
    hx = [0.03, 0.02, 0.04, 0.05]
    result = propagate_absolute_force_budget_with_monotone_q(q, hx, 1.0)

    assert result["corner_order"] == ["R2_T5", "R2_T6", "R3_T5", "R3_T6"]
    assert result["q_force_bias_interval"] == pytest.approx(
        [-math.log1p(0.10), math.log1p(0.04)]
    )
    assert result["q_force_bound"] == pytest.approx(math.log1p(0.10))
    assert result["q_T6_bounds_used_for_audit_only"] == [0.06, 0.02]
    assert result["h_plus_x_force_bias_interval"] == pytest.approx([
        -(math.log1p(0.05) + math.log1p(0.03)),
        math.log1p(0.04) + math.log1p(0.02),
    ])
    assert result["joint_hx_force_bound"] == pytest.approx(
        math.log1p(0.05) + math.log1p(0.03)
    )
    assert result["component_force_bounds"]["h"] == result["component_force_bounds"]["x"]
    assert result["certification_status"].startswith("CONDITIONAL_NOT_CERTIFIED")
    assert result["physical_score"] is None


def test_joint_monotone_q_log_interval_removes_factorized_cross_term():
    q = [0.40, 0.28, 0.30, 0.21]
    hx = [0.50, 0.30, 0.45, 0.20]
    result = propagate_absolute_force_budget_with_joint_monotone_q_log(q, hx, 1.0)
    expected_r2 = [-math.log1p(0.30), math.log1p(0.40 + 0.50)]
    expected_r3 = [-math.log1p(0.20), math.log1p(0.30 + 0.45)]
    expected_force = [expected_r3[0] - expected_r2[1],
                      expected_r3[1] - expected_r2[0]]
    assert result["per_R_total_log_intervals"]["R2"] == pytest.approx(expected_r2)
    assert result["per_R_total_log_intervals"]["R3"] == pytest.approx(expected_r3)
    assert result["joint_force_bias_interval"] == pytest.approx(expected_force)
    assert result["joint_force_bound"] == pytest.approx(max(map(abs, expected_force)))
    assert result["joint_force_bound"] < (
        result["q_force_bound"] + result["joint_hx_force_bound"]
    )
    assert result["factorized_total_relative_bound"] > result["total_relative_bound"]
    assert result["physical_score"] is None
    assert result["certification_status"].startswith("CONDITIONAL_NOT_CERTIFIED")


def test_joint_monotone_q_log_diagnostic_has_positive_and_negative_controls(tmp_path):
    output = tmp_path / "joint-monotone-q"
    summary = build_joint_monotone_q_diagnostic(output, replicates=512)
    assert summary["physical_score"] is None
    assert summary["sampled_positive_spectrum_stress"]["all_force_biases_enclosed"]
    assert summary["sampled_positive_spectrum_stress"][
        "declared_q_caps_cover_sampled_values"
    ]
    assert summary["sampled_positive_spectrum_stress"]["valid"] == 512
    assert summary["nonmonotone_q_negative_control"]["precondition_violation_excluded"]
    assert summary["joint_log_bound"]["force_bound"] < summary["factorized_bound"]["total"]
    assert (output / "joint_log_bound.png").is_file()
    manifest = json.loads((output / "artifact_hashes.json").read_text())
    for name, expected in manifest.items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == expected
    root = Path(__file__).resolve().parents[1]
    for name, digest in summary["source_hashes"].items():
        assert hashlib.sha256((root / name).read_bytes()).hexdigest() == digest


def test_monotone_q_caps_follow_the_derived_force_level_budget():
    reference = 0.73
    q_cap = math.expm1(COMPONENT_FRACTIONS["q"] * reference)
    hx_cap = math.expm1(COMPONENT_FRACTIONS["x"] * reference / 2.0)
    result = propagate_absolute_force_budget_with_monotone_q(
        [q_cap] * 4, [hx_cap] * 4, reference,
        model_truncation_bound=0.01 * reference,
        statistical_halfwidth=0.05 * reference,
    )
    assert result["component_relative_bounds"]["q"] == pytest.approx(0.015)
    assert result["component_relative_bounds"]["h"] == pytest.approx(0.01)
    assert result["component_relative_bounds"]["x"] == pytest.approx(0.01)
    assert result["total_relative_bound"] == pytest.approx(0.085)
    assert result["assumption_only_numeric_gate_pass"] is True


@pytest.mark.parametrize(
    "q,hx",
    [
        ([0.0] * 3, [0.0] * 4),
        ([0.0] * 4, [0.0] * 3),
        ([True] * 4, [0.0] * 4),
        ([0.0] * 4, [-0.1] * 4),
        ([math.inf] * 4, [0.0] * 4),
    ],
)
def test_monotone_q_route_rejects_invalid_corner_inputs(q, hx):
    with pytest.raises(ValueError):
        propagate_absolute_force_budget_with_monotone_q(q, hx, 1.0)


def test_monotone_q_diagnostic_records_positive_spectrum_stress_and_negative_control(tmp_path):
    output = tmp_path / "monotone-q"
    summary = build_monotone_q_diagnostic(output)
    protocol = json.loads((output / "protocol.json").read_text())
    assert summary["physical_score"] is None
    assert protocol["scenario_denominator"] == {
        "planned": 3, "valid": 2, "failed": 0, "abstained": 1,
        "meaning": "two conditional exact-formula cases; signed/nonmonotone-q negative control is ineligible",
    }
    assert protocol["sampled_positive_spectrum_stress"]["valid"] == 4096
    control = protocol["precondition_negative_control"]
    assert control["q_T6"] > control["q_T5"]
    assert control["delta_q"] < control["required_monotone_interval_for_R2"][0]
    assert summary["monotone_q_plus_hx_bound"] < summary["conservative_factorized_bound"]
    assert (output / "monotone_q_force_envelope.png").is_file()
    artifacts = json.loads((output / "artifact_hashes.json").read_text())
    for name, expected in artifacts.items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == expected
    root = Path(__file__).resolve().parents[1]
    source_paths = {
        "force_budget.py": root / "tasks/wilson_loop/force_budget.py",
        "monotone_q_force_budget_diagnostic.py": (
            root / "tasks/wilson_loop/monotone_q_force_budget_diagnostic.py"
        ),
        "test_wilson_force_budget.py": root / "tests/test_wilson_force_budget.py",
        "lane_contract_v2.json": root / "tasks/wilson_loop/lane_contract_v2.json",
        "lane_contract.py": root / "tasks/wilson_loop/lane_contract.py",
    }
    for name, expected in protocol["input_hashes"].items():
        assert hashlib.sha256(source_paths[name].read_bytes()).hexdigest() == expected


@pytest.mark.parametrize(
    "q_values,hx_values",
    [
        ([0.0] * 3, [0.0] * 4),
        ([0.0] * 4, [0.0] * 5),
        ([True] * 4, [0.0] * 4),
        ([-0.1] * 4, [0.0] * 4),
        ([0.0] * 4, [math.inf] * 4),
        ([0.0] * 4, ["0.1"] * 4),
    ],
)
def test_joint_hx_force_budget_rejects_invalid_corner_bounds(q_values, hx_values):
    with pytest.raises(ValueError):
        propagate_absolute_force_budget_with_combined_hx(
            q_values, hx_values, 1.0,
        )


def test_joint_hx_force_budget_rejects_separate_or_unknown_component_keys():
    with pytest.raises(ValueError, match="exactly q, h, and x"):
        propagate_absolute_force_budget_with_combined_hx(
            [0.0] * 4, [0.0] * 4, 1.0,
            component_fractions={"q": 0.015, "hx_combined": 0.01},
        )


def test_absolute_force_budget_rejects_identity_row_or_wrong_corner_count():
    with pytest.raises(ValueError, match="exactly q, h, and x"):
        propagate_absolute_force_budget(
            {"q": [0.0] * 4, "h": [0.0] * 4, "x": [0.0] * 4,
             "identity": [0.0] * 4}, 1.0
        )
    with pytest.raises(ValueError, match="four stout loop corners"):
        propagate_absolute_force_budget(
            {"q": [0.0] * 8, "h": [0.0] * 4, "x": [0.0] * 4}, 1.0
        )


def test_exact_joint_log_bound_is_below_factorized_component_bound():
    bounds = {
        "q": [[0.01, 0.03, 0.02, 0.01], [0.02, 0.01, 0.04, 0.01]],
        "h": [[0.03, 0.02, 0.02, 0.01], [0.01, 0.02, 0.03, 0.02]],
        "x": [[0.005, 0.01, 0.02, 0.01], [0.01, 0.005, 0.01, 0.02]],
    }
    result = propagate_force_budget(bounds, 0.8)
    assert result["combined_log_corner_bound"] <= result["factorized_qhx_bound"]
    assert result["factorized_qhx_bound"] == pytest.approx(
        sum(result["component_force_bounds"].values())
    )
    assert result["force_corner_count"] == FORCE_CORNER_COUNT == 8


def test_raw_interpretation_of_current_percentages_exceeds_force_budgets():
    result = propagate_force_budget(_same_cap(0.015, 0.015, 0.01), 1.0)
    assert result["component_relative_bounds"]["q"] > 0.015
    assert result["component_relative_bounds"]["h"] > 0.015
    assert result["component_relative_bounds"]["x"] > 0.01
    assert result["assumption_only_numeric_gate_pass"] is False


@pytest.mark.parametrize("reference", [0, -1, math.inf, math.nan, True, "1.0", 2**53 + 1])
def test_reference_force_lower_bound_must_be_positive_finite(reference):
    with pytest.raises(ValueError, match="reference_force_lower"):
        propagate_force_budget(_same_cap(0, 0, 0), reference)


@pytest.mark.parametrize("bad", [-0.1, math.inf, math.nan])
def test_negative_or_nonfinite_loop_contamination_is_rejected(bad):
    with pytest.raises(ValueError):
        propagate_force_budget(_same_cap(bad, 0, 0), 1.0)


def test_corner_shape_and_component_names_are_fail_closed():
    with pytest.raises(ValueError, match="four loop corners"):
        propagate_force_budget({"q": [[0] * 3] * 2, "h": [[0] * 4] * 2,
                                "x": [[0] * 4] * 2}, 1.0)
    with pytest.raises(ValueError, match="exactly q, h, and x"):
        propagate_force_budget(_same_cap(0, 0, 0), 1.0,
                                component_fractions={"q": 0.01, "h": 0.01})


def test_qhx_bounds_reject_unregistered_components():
    bounds = _same_cap(0, 0, 0)
    bounds["unregistered_thermal_term"] = [[0.0] * 4] * 2

    with pytest.raises(ValueError, match="qhx_bounds must contain exactly q, h, and x"):
        propagate_force_budget(bounds, 1.0)
