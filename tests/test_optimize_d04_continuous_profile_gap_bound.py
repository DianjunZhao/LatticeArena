import hashlib
import json

import numpy as np
import pytest

from tasks.optimize_gaussian import d04_raw_reference as reader
from tasks.optimize_gaussian.d04_continuous_profile_gap_bound_diagnostic import build
from tasks.optimize_gaussian.d04_continuous_profile_taylor_diagnostic import (
    build as build_taylor_bnb,
)
from tasks.optimize_gaussian.d04_dual_witness_diagnostic import build as build_dual_witness
from tasks.optimize_gaussian.d04_divided_difference_diagnostic import (
    build as build_divided_difference,
)
from tasks.optimize_gaussian.d04_continuous_profile_interval import (
    _design_divided_difference_float,
    continuous_profile_box_lower_bound,
    synthetic_profile_region,
)


ROOT = __import__("pathlib").Path(__file__).resolve().parents[1]


def test_equal_rank_projector_gap_tightens_local_exclusion_without_changing_default():
    region, _ = synthetic_profile_region()
    box = (0.59925, 0.60075, 0.89925, 0.90075)
    legacy = continuous_profile_box_lower_bound(region, box, precision_dps=50)
    tight = continuous_profile_box_lower_bound(
        region, box, precision_dps=50, projector_gap_mode="equal_rank_wedin_1x",
    )
    assert legacy["projector_gap_mode"] == "legacy_symmetric_2x"
    assert legacy["status"] == "UNRESOLVED_BOX_NOT_EXCLUDED"
    assert tight["status"] == "BOX_CERTIFIED_OUTSIDE_STORED_HOTELLING_ELLIPSOID"
    assert tight["quadratic_lower"] > tight["cutoff_upper"]
    assert tight["projector_difference_upper"] < legacy["projector_difference_upper"]


def test_projector_gap_mode_rejects_unknown_route():
    region, _ = synthetic_profile_region()
    with pytest.raises(ValueError, match="unsupported projector_gap_mode"):
        continuous_profile_box_lower_bound(
            region, (0.5995, 0.6005, 0.8995, 0.9005), projector_gap_mode="guess",
        )
    with pytest.raises(ValueError, match="unsupported column_scale_mode"):
        continuous_profile_box_lower_bound(
            region, (0.5995, 0.6005, 0.8995, 0.9005),
            column_scale_mode="guess",
        )
    with pytest.raises(ValueError, match="unsupported dual_witness_mode"):
        continuous_profile_box_lower_bound(
            region, (0.5995, 0.6005, 0.8995, 0.9005),
            dual_witness_mode="guess",
        )
    with pytest.raises(ValueError, match="unsupported basis_mode"):
        continuous_profile_box_lower_bound(
            region, (0.5995, 0.6005, 0.8995, 0.9005), basis_mode="guess",
        )
    with pytest.raises(ValueError, match="unsupported sigma_bound_mode"):
        continuous_profile_box_lower_bound(
            region, (0.5995, 0.6005, 0.8995, 0.9005), sigma_bound_mode="guess",
        )
    with pytest.raises(ValueError, match="requires taylor_tangent_wedin_1x"):
        continuous_profile_box_lower_bound(
            region, (0.5995, 0.6005, 0.8995, 0.9005),
            dual_witness_mode="fixed_center_residual",
        )


def test_taylor_tangent_bound_excludes_box_left_unresolved_by_wedin_mode():
    region, _ = synthetic_profile_region()
    box = (0.4, 0.401, 1.7, 1.701)
    wedin = continuous_profile_box_lower_bound(
        region, box, precision_dps=50, projector_gap_mode="equal_rank_wedin_1x",
    )
    taylor = continuous_profile_box_lower_bound(
        region, box, precision_dps=50,
        projector_gap_mode="taylor_tangent_wedin_1x",
    )
    assert wedin["status"] == "UNRESOLVED_BOX_NOT_EXCLUDED"
    assert taylor["status"] == "BOX_CERTIFIED_OUTSIDE_STORED_HOTELLING_ELLIPSOID"
    assert taylor["quadratic_lower"] > taylor["cutoff_upper"]
    assert taylor["delta_design_taylor_frobenius_upper"] < (
        taylor["delta_design_interval_frobenius_upper"]
    )
    assert taylor["delta_projected_taylor_frobenius_upper"] < (
        taylor["delta_design_taylor_frobenius_upper"]
    )
    assert taylor["residual_lower_fixed_center_complement"] is not None
    assert taylor["residual_lower_combined"] >= taylor["residual_lower_projector_rotation"]
    assert taylor["residual_lower_combined"] >= taylor["residual_lower_fixed_center_complement"]
    if taylor["residual_lower_coefficient_stability"] is not None:
        assert taylor["residual_lower_combined"] >= (
            taylor["residual_lower_coefficient_stability"]
        )
    assert taylor["dual_witness_mode"] == "off"
    assert taylor["residual_lower_dual_witness"] is None
    dual = continuous_profile_box_lower_bound(
        region, box, precision_dps=50,
        projector_gap_mode="taylor_tangent_wedin_1x",
        column_scale_mode="center_unit_norm",
        dual_witness_mode="fixed_center_residual",
    )
    assert dual["dual_witness_used"]
    assert dual["residual_lower_dual_witness"] > 0.0
    assert dual["residual_lower_combined"] >= taylor["residual_lower_combined"]

    # Check the certified lower bound against independent direct profile values
    # at the center and all four corners of this synthetic box.
    lower = np.linalg.cholesky(region.feature_scatter)
    whitened_mean = np.linalg.solve(lower, region.mean)
    for m0 in (box[0], 0.4005, box[1]):
        for m1 in (box[2], 1.7005, box[3]):
            design, _ = reader._design(np.array([m0, m1]), 2, 2)
            whitened_design = np.linalg.solve(lower, design)
            amplitudes, *_ = np.linalg.lstsq(
                whitened_design, whitened_mean, rcond=None,
            )
            q_value = region.statistic(design @ amplitudes)
            assert dual["quadratic_lower"] <= q_value


def test_center_unit_column_scaling_tightens_local_certificate_without_changing_profile():
    region, _ = synthetic_profile_region()
    box = (0.4, 0.401, 1.7, 1.701)
    identity = continuous_profile_box_lower_bound(
        region, box, precision_dps=50,
        projector_gap_mode="taylor_tangent_wedin_1x",
    )
    scaled = continuous_profile_box_lower_bound(
        region, box, precision_dps=50,
        projector_gap_mode="taylor_tangent_wedin_1x",
        column_scale_mode="center_unit_norm",
    )
    assert scaled["status"] == "BOX_CERTIFIED_OUTSIDE_STORED_HOTELLING_ELLIPSOID"
    assert scaled["quadratic_lower"] > identity["quadratic_lower"]
    assert scaled["projector_difference_upper"] < identity["projector_difference_upper"]
    assert scaled["delta_design_frobenius_upper"] < identity["delta_design_frobenius_upper"]
    assert scaled["column_scale_mode"] == "center_unit_norm"
    assert all(value > 0.0 for value in scaled["column_scales"])

    # Right column scaling must leave the mathematical profile unchanged.
    lower = np.linalg.cholesky(region.feature_scatter)
    whitened_mean = np.linalg.solve(lower, region.mean)
    for m0 in (box[0], 0.4005, box[1]):
        for m1 in (box[2], 1.7005, box[3]):
            design, _ = reader._design(np.array([m0, m1]), 2, 2)
            whitened_design = np.linalg.solve(lower, design)
            amplitudes, *_ = np.linalg.lstsq(
                whitened_design, whitened_mean, rcond=None,
            )
            q_value = region.statistic(design @ amplitudes)
            assert scaled["quadratic_lower"] <= q_value


def test_divided_difference_basis_preserves_span_and_regularizes_small_mass_pair():
    for masses in ((0.001, 0.081), (0.30, 0.38), (0.40, 0.80)):
        original, original_labels = reader._design(np.asarray(masses), 2, 2)
        divided, divided_labels = _design_divided_difference_float(masses)
        assert divided_labels == original_labels
        rank = np.linalg.matrix_rank(original)
        q_original = np.linalg.qr(original)[0][:, :rank]
        q_divided = np.linalg.qr(divided)[0][:, :rank]
        assert np.linalg.norm(q_original @ q_original.T - q_divided @ q_divided.T, ord=2) < 1e-9
    original, _ = reader._design(np.array([0.001, 0.081]), 2, 2)
    divided, _ = _design_divided_difference_float((0.001, 0.081))
    assert np.linalg.cond(divided) < np.linalg.cond(original) / 10

    # At exactly m0=0 the original A4P ground column vanishes. The analytic
    # f(m0)/m0 limit adds a direction, while the old columns remain contained.
    original_zero, _ = reader._design(np.array([0.0, 0.08]), 2, 2)
    divided_zero, _ = _design_divided_difference_float((0.0, 0.08))
    q_zero = np.linalg.qr(divided_zero)[0][:, :np.linalg.matrix_rank(divided_zero)]
    missing = (np.eye(27) - q_zero @ q_zero.T) @ original_zero
    assert np.linalg.norm(missing, ord=2) < 1e-10


def test_inverse_induced_sigma_bound_and_divided_difference_box_contain_profile_values():
    region, _ = synthetic_profile_region()
    box = (0.30, 0.301, 0.38, 0.381)
    base = continuous_profile_box_lower_bound(
        region, box, precision_dps=45,
        projector_gap_mode="taylor_tangent_wedin_1x",
        column_scale_mode="center_unit_norm",
        basis_mode="state_divided_difference",
    )
    induced = continuous_profile_box_lower_bound(
        region, box, precision_dps=45,
        projector_gap_mode="taylor_tangent_wedin_1x",
        column_scale_mode="center_unit_norm",
        basis_mode="state_divided_difference",
        sigma_bound_mode="inverse_induced_norm",
    )
    assert induced["sigma_bound_mode"] == "inverse_induced_norm"
    assert induced["center_design_sigma_min_lower"] >= base["center_design_sigma_min_lower"]
    design, _ = _design_divided_difference_float(tuple(induced["center_masses"]))
    lower = np.linalg.cholesky(region.feature_scatter)
    center = np.linalg.solve(lower, design)
    center /= np.linalg.norm(center, axis=0)
    assert induced["center_design_sigma_min_lower"] <= np.linalg.svd(
        center, compute_uv=False,
    )[-1]

    # Compare the certified lower bound against direct original-basis fits.
    whitened_mean = np.linalg.solve(lower, region.mean)
    for m0 in (box[0], 0.5 * (box[0] + box[1]), box[1]):
        for m1 in (box[2], 0.5 * (box[2] + box[3]), box[3]):
            if m1 < m0 + 0.08:
                continue
            original, _ = reader._design(np.array([m0, m1]), 2, 2)
            whitened = np.linalg.solve(lower, original)
            amplitudes, *_ = np.linalg.lstsq(whitened, whitened_mean, rcond=None)
            assert induced["quadratic_lower"] <= region.statistic(original @ amplitudes)


def test_tighter_gap_report_hashes_and_retains_global_abstention(tmp_path):
    output = build(tmp_path / "d04-gap-report")
    source_hashes = json.loads((output / "source_hashes.json").read_text())
    for source in source_hashes.values():
        path = ROOT / source["path"]
        assert hashlib.sha256(path.read_bytes()).hexdigest() == source["sha256"]
    artifacts = json.loads((output / "artifact_hashes.json").read_text())
    for name, expected in artifacts.items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == expected
    summary = json.loads((output / "summary.json").read_text())
    assert summary["comparison"]["largest_newly_excluded_width"] == 0.0015
    assert summary["denominators"]["local_box_mode_evaluations"] == {
        "planned": 12, "valid": 12, "failed": 0, "abstained": 0,
    }
    assert summary["coarse_tail_grid"]["box_count"] == 49
    assert summary["coarse_tail_grid"]["excluded_count"] == 0
    assert summary["coarse_tail_grid"]["unresolved_count"] == 49
    assert summary["denominators"]["coarse_tail_box_disposition"] == {
        "planned": 49, "valid": 0, "failed": 0, "abstained": 49,
    }
    assert summary["denominators"]["global_mass_domain_coverage"]["abstained"] == 1
    assert (output / "projector_gap_comparison.png").is_file()
    assert (output / "coarse_tail_grid.png").is_file()
    assert len((output / "coarse_tail_boxes.csv").read_text().splitlines()) == 50
    assert "equal-rank subspace-gap bound" in (output / "README.md").read_text()


def test_taylor_branch_and_bound_preserves_full_domain_as_unresolved(tmp_path):
    output = build_taylor_bnb(
        tmp_path / "d04-taylor-bnb",
        node_budget=1,
        initial_m0_bins=1,
        initial_m1_bins=1,
        precision_dps=45,
    )
    summary = json.loads((output / "summary.json").read_text())
    assert summary["nodes"]["evaluated"] == 1
    assert summary["nodes"]["leaves"] == 1
    assert summary["feasible_area_disposition"]["partition_area_absolute_error"] < 1e-10
    assert summary["denominators"]["global_projection_certificate"] == {
        "planned": 1, "valid": 0, "failed": 0, "abstained": 1,
    }
    assert summary["global_profile_status"] == "CONTINUOUS_DOMAIN_COVERED_WITH_UNRESOLVED_BOXES"
    assert (output / "taylor_bnb_coverage.png").is_file()
    assert (output / "leaf_boxes.csv").is_file()
    source_hashes = json.loads((output / "source_hashes.json").read_text())
    for source in source_hashes.values():
        path = ROOT / source["path"]
        assert hashlib.sha256(path.read_bytes()).hexdigest() == source["sha256"]
    artifacts = json.loads((output / "artifact_hashes.json").read_text())
    for name, expected in artifacts.items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == expected


def test_dual_witness_screen_records_negative_result_and_full_denominators(tmp_path):
    output = tmp_path / "d04-dual-witness"
    summary = build_dual_witness(output)
    assert summary["status"] == "NO_GO_FOR_GLOBAL_BNB"
    assert summary["boxes"] == {
        "planned": 56,
        "dual_valid": 7,
        "dual_abstained_rank_or_evaluation": 49,
        "failed": 0,
        "newly_excluded": 0,
        "dual_bound_stronger_than_existing": 0,
    }
    assert summary["newly_excluded_area"] == 0.0
    assert summary["newly_excluded_domain_fraction"] == 0.0
    protocol = json.loads((output / "protocol.json").read_text())
    for source in protocol["source_hashes"].values():
        assert hashlib.sha256((ROOT / source["path"]).read_bytes()).hexdigest() == source["sha256"]
        assert hashlib.sha256((output / source["snapshot"]).read_bytes()).hexdigest() == source["sha256"]
    for source in protocol["input_hashes"].values():
        assert hashlib.sha256((ROOT / source["path"]).read_bytes()).hexdigest() == source["sha256"]
        assert hashlib.sha256((output / source["snapshot"]).read_bytes()).hexdigest() == source["sha256"]
    artifacts = json.loads((output / "artifact_hashes.json").read_text())
    for relative, expected in artifacts.items():
        assert hashlib.sha256((output / relative).read_bytes()).hexdigest() == expected
    assert (output / "dual_witness_unresolved_screen.png").is_file()
    assert len((output / "unresolved_leaf_comparison.csv").read_text().splitlines()) == 57


def test_divided_difference_screen_records_negative_result_and_hashes(tmp_path):
    output = tmp_path / "d04-divided-difference"
    summary = build_divided_difference(output)
    assert summary["schema"] == "optimize-d04-divided-difference-unresolved-screen-v2"
    assert summary["status"] == "NO_GO_FOR_GLOBAL_BNB"
    assert summary["boxes"] == {
        "planned": 56,
        "rank_certified": 1,
        "rank_abstained": 55,
        "failed": 0,
        "stronger_than_existing": 0,
        "newly_excluded": 0,
    }
    assert summary["newly_excluded_area"] == 0.0
    assert summary["newly_excluded_domain_fraction"] == 0.0
    assert summary["sigma_bound_mode"] == "inverse_induced_norm"
    protocol = json.loads((output / "protocol.json").read_text())
    assert protocol["schema"] == "optimize-d04-divided-difference-unresolved-protocol-v2"
    for group in ("source_hashes", "input_hashes"):
        for record in protocol[group].values():
            assert hashlib.sha256((ROOT / record["path"]).read_bytes()).hexdigest() == record["sha256"]
            assert hashlib.sha256((output / record["snapshot"]).read_bytes()).hexdigest() == record["sha256"]
    artifacts = json.loads((output / "artifact_hashes.json").read_text())
    for relative, expected in artifacts.items():
        assert hashlib.sha256((output / relative).read_bytes()).hexdigest() == expected
    assert (output / "divided_difference_unresolved_screen.png").is_file()
    assert len((output / "unresolved_leaf_comparison.csv").read_text().splitlines()) == 57
