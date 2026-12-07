"""CPU-only structural and numerical checks for Wilson lane adapters."""
from __future__ import annotations

import hashlib
import json
import math
from dataclasses import replace
from io import BytesIO
from pathlib import Path

import numpy as np
import pytest

from core.evidence import evidence_envelope
from core.receipts import denominator, run_receipt, scenario_spec
from core.source_integrity import capture_source_snapshot
from core.state import RunState
from tasks.wilson_loop.evidence_adapter import (
    CONTRACT_PATH,
    _F_UNITS,
    _F_ROUTES,
    apply_wilson_creutz_gate,
    apply_wilson_force_gate,
    creutz_map_sha256,
    force_map_sha256,
)
from tasks.wilson_loop.lane_contract import selected_protocol
from tasks.wilson_loop.force_summary_reader import (
    _FROZEN_PLAN_SCHEMA,
    _MATRIX_DATA_SCHEMA,
    _MATRIX_RECEIPT_SCHEMA,
    _combined_nt_alpha_by_cell,
    _parse_nt_spectral_coverage_receipt,
    _parse_frozen_configuration_plan,
    _spectral_claim_sha256,
    _parse_matched_matrix_receipt,
    _parse_raw_matrix_payload,
    _parse_summary_bytes,
    apply_wilson_force_snapshot_gate,
    read_force_summary_snapshots,
)
from tasks.wilson_loop.force_budget import REFERENCE_FORCE_STATISTICAL_ESTIMAND
from tasks.wilson_loop.spectral_q_bound_reader import (
    CONTAMINATION_TIMES,
    ENDPOINT_SLOTS_PER_Q_CELL,
    FORCE_Q_CORNER_LABELS,
    FORCE_Q_KERNEL_ORDER,
    FIT_WINDOW,
    KERNEL_TO_BASIS_OPERATOR,
    KERNELS,
    OVERLAP_DEFINITION_ID,
    R_VALUES,
    SCHEMA as Q_SUPPORT_SCHEMA,
    STATE_COUNTS,
    TMIN_VALUES,
    UNITS as Q_SUPPORT_UNITS,
)
from tasks.wilson_loop.c_lane_snapshot_reader import (
    CANONICAL_SUMMARY_SCHEMA as C_CANONICAL_SUMMARY_SCHEMA,
    MANIFEST_SCHEMA as C_MANIFEST_SCHEMA,
    MEASUREMENT_SCHEMA as C_MEASUREMENT_SCHEMA,
    SUMMARY_SCHEMA as C_SUMMARY_SCHEMA,
    apply_wilson_creutz_snapshot_gate,
)
from tasks.wilson_loop.c_lane_lineage import (
    LINEAGE_SCHEMA as C_LINEAGE_SCHEMA,
    calibration_source_root_sha256,
    canonical_json_bytes,
    selected_target_contract_sha256,
)
from tasks.wilson_loop.c_lane_finite_precision_support import (
    CORNER_LENGTHS,
    canonical_mean_enclosure,
    dyadic_mean_enclosures,
    rectangle_canonical_transfer_bound,
)
from tasks.wilson_loop.c_lane_open_development_diagnostic import (
    BLOCK_LENGTHS,
    N_DRAWS as C_N_DRAWS,
    analyze as analyze_creutz_values,
)


H = [f"{i:064x}" for i in range(1, 80)]
PAIRED_DRAWS = 30_000


@pytest.mark.parametrize("configuration_ids,accepted", [
    ([np.iinfo(np.int64).max, np.iinfo(np.int64).min], False),
    ([np.iinfo(np.int64).min, np.iinfo(np.int64).max], True),
    ([7, 7], False),
])
def test_raw_matrix_ids_use_overflow_safe_strict_order(configuration_ids, accepted):
    ids = np.asarray(configuration_ids, dtype="<i8")
    setup = {
        "spatial_geometry_id": "test-geometry",
        "gauge_action_id": "test-action",
        "boundary_condition_id": "test-boundary",
        "operator_basis_id": "test-basis",
        "source_sink_convention_id": "test-source-sink",
        "beta_exact": "6",
        "spatial_boundary": "periodic",
        "temporal_boundary": "periodic",
        "normalization_id": "test-correlator-normalization-v1",
    }
    buffer = BytesIO()
    np.savez(
        buffer,
        schema=np.asarray(_MATRIX_DATA_SCHEMA),
        temporal_extent=np.asarray(16, dtype="<i8"),
        ensemble_id=np.asarray("int64-order-test"),
        **{name: np.asarray(value) for name, value in setup.items()},
        spatial_extents=np.asarray([16, 16, 16], dtype="<i8"),
        configuration_ids=ids,
        R_values=np.asarray(R_VALUES, dtype="<i8"),
        time_slices=np.arange(1, 8, dtype="<i8"),
        operator_order=np.asarray(KERNELS),
        matrix_axes=np.asarray([
            "configuration", "R", "t", "sink_operator", "source_operator",
            "complex_component",
        ]),
        correlator_re_im=np.zeros(
            (ids.size, len(R_VALUES), 7, len(KERNELS), len(KERNELS), 2), dtype="<f8",
        ),
    )

    if accepted:
        parsed = _parse_raw_matrix_payload(
            buffer.getvalue(), label="Nt=16", expected_temporal_extent=16,
            expected_ensemble_id="int64-order-test", expected_setup=setup,
            expected_spatial_extents=(16, 16, 16),
        )
        assert parsed["configuration_count"] == 2
        with pytest.raises(ValueError, match="embedded temporal extent"):
            _parse_raw_matrix_payload(
                buffer.getvalue(), label="crosswired Nt=32",
                expected_temporal_extent=32, expected_ensemble_id="int64-order-test",
                expected_setup=setup, expected_spatial_extents=(16, 16, 16),
            )
    else:
        with pytest.raises(ValueError, match="unique increasing little-endian int64"):
            _parse_raw_matrix_payload(
                buffer.getvalue(), label="Nt=16", expected_temporal_extent=16,
                expected_ensemble_id="int64-order-test", expected_setup=setup,
            )


def _q_fit_support_payload(split_id="F-calibration-open", overlap_ratio=0.0001):
    cell_alpha = 0.0125 / 28
    variants = []
    for kernel in KERNELS:
        for radius in R_VALUES:
            for tmin in TMIN_VALUES:
                for n_states in STATE_COUNTS:
                    ratios = [overlap_ratio]
                    gaps = [0.2]
                    if n_states == 3:
                        ratios.append(overlap_ratio * 0.5)
                        gaps.append(0.1)
                    variants.append({
                        "variant_id": f"{kernel}-R{radius}-tmin{tmin}-n{n_states}",
                        "kernel_id": kernel,
                        "basis_operator_id": KERNEL_TO_BASIS_OPERATOR[kernel],
                        "R": radius,
                        "n_states": n_states,
                        "tmin": tmin,
                        "fit_window": [tmin, FIT_WINDOW[1]],
                        "overlap_ratio_upper": ratios,
                        "gap_lower": gaps,
                    })
    document = {
        "schema": Q_SUPPORT_SCHEMA,
        "classification": "fit_receipt_reducer_input_not_raw_measurement",
        "split_id": split_id,
        "units": Q_SUPPORT_UNITS,
        "overlap_definition_id": OVERLAP_DEFINITION_ID,
        "positive_forward_spectral_sum_assumption": True,
        "gevp": {
            "dimension": 3,
            "basis_kernel_ids": list(KERNELS),
            "basis_operator_ids": [KERNEL_TO_BASIS_OPERATOR[kernel] for kernel in KERNELS],
            "t0": 1,
            "td": 2,
            "R_values": list(R_VALUES),
            "state_counts": list(STATE_COUNTS),
            "fit_window": list(FIT_WINDOW),
            "tmin_checks": list(TMIN_VALUES),
            "contamination_times": list(CONTAMINATION_TIMES),
        },
        "confidence_allocation": {
            "method": "Bonferroni_one_sided_marginal_bounds_within_each_q_cell",
            "systematic_cell_alpha": cell_alpha,
            "endpoint_slots_per_q_cell": ENDPOINT_SLOTS_PER_Q_CELL,
            "endpoint_alpha": cell_alpha / ENDPOINT_SLOTS_PER_Q_CELL,
            "unused_endpoint_slots_reassigned": False,
        },
        "fit_variants": variants,
    }
    return (json.dumps(document, sort_keys=True, separators=(",", ":")) + "\n").encode()


def _review(digest):
    return {
        "status": "reviewed", "receipt_sha256": digest,
        "scope_sha256": H[40], "reviewer_role_claim": "independent",
        "independence_claim_sha256": H[41],
    }


def _receipt(name, denominators):
    return run_receipt(
        scenario_spec(name, "planned lane adapter unit", "synthetic contract fixture"),
        denominators,
        artifact_hashes={"fixture": H[42]},
        text_flow="lane inputs -> task envelope(s) -> exact denominator check -> draft or abstain",
    )


def _ready_state(*stages):
    state = RunState()
    for stage in stages:
        state.set(stage, "draft", evidence=f"fixture {stage}")
        state.set(stage, "validated", evidence_hash=H[43])
    return state


def _creutz_fixture(*, split="C-calibration-open", halfwidth=math.nextafter(0.01, math.inf)):
    hashes = {
        "manifest": H[0], "loop_map": creutz_map_sha256(),
        "loop_measurements": H[1], "dependence_receipt": H[2],
        "coverage_calibration_receipt": H[3], "coverage_proof": H[60],
        "interval_summary": H[4],
        "review_receipt": H[5], "authorization_receipt": H[6],
        "coverage_review_receipt": H[57],
        "confirmation_design": H[59],
    }
    envelope = evidence_envelope(
        "wilson_loop", "finite_t_creutz_interval",
        chain={
            "chain_id": "C-lane-calibration-chain", "split_id": split,
            "state_unit": "paired saved gauge configuration",
            "manifest_sha256": hashes["manifest"],
        },
        observable={
            "map_id": "wilson-finite-t-creutz-R2-T5-stout-v1",
            "map_sha256": hashes["loop_map"],
            "support": {
                "lower": -1.0, "upper": 1.0,
                "unit": "dimensionless finite-T Creutz observable",
            },
        },
        method={
            "name": "paired_circular_block_bootstrap_hull",
            "version": "selected-10000x3-v1",
            "assumptions": ["four loop means are paired within each saved configuration"],
        },
        dependence={
            "mode": "markov", "assumptions": ["production chain is homogeneous"],
            "gamma_ps_lower": 0.3, "tv_bound_after_burn_in": 0.001,
            "burn_in": {"unit": "saved gauge configuration", "count": 8},
        },
        confidence={
            "family_id": "wilson-two-lane-selected-v3", "alpha_total": 0.05,
            "alpha_allocated": 0.025, "family_size": 2,
        },
        source_hashes=hashes, review=_review(hashes["review_receipt"]),
    )
    receipt = _receipt(
        "wilson-finite-t-creutz-calibration",
        {
            "four_required_loop_means": denominator("required paired loop mean", planned=4, valid=4),
            "paired_bootstrap_draws": denominator("paired circular-block draw", planned=PAIRED_DRAWS, valid=PAIRED_DRAWS),
        },
    )
    summary = {
        "hull_lower": 0.09, "hull_upper": 0.11,
        "halfwidth": halfwidth, "invalid_draws": 0,
        "planned_draws": PAIRED_DRAWS,
        "units": "dimensionless",
        "summary_sha256": hashes["interval_summary"],
        "coverage_box_interval_dimensionless": {"lower": 0.095, "upper": 0.105},
        "coverage_mbb_containment": "PASS_STRUCTURAL_CLAIM",
        "coverage_receipt_sha256": hashes["coverage_calibration_receipt"],
        "coverage_proof_sha256": hashes["coverage_proof"],
        "coverage_review_binding": "CLAIM_HASH_MATCHED_REVIEW_RECEIPT_NOT_IDENTITY_AUTHENTICATED",
        "coverage_claim_sha256": H[56],
        "coverage_review_claim_sha256": H[56],
        "coverage_review_receipt_sha256": hashes["coverage_review_receipt"],
        "confirmation_design_sha256": hashes["confirmation_design"],
    }
    return envelope, receipt, summary, hashes


def _creutz_snapshot_fixture(tmp_path, *, split="C-calibration-open", summary_delta=0.0,
                            summary_seed_base=None, legacy_summary=False,
                            finite_precision_mutation=None, coverage_mean_box=None,
                            coverage_probability="39/40", coverage_review_failure=None,
                            loop_narrowing=False):
    envelope, receipt, _summary, _hashes = _creutz_fixture(split=split)
    protocol = selected_protocol()
    c_lane = protocol["finite_T_Creutz"]
    ids = list(range(12))
    kernel_ids = ["identity", "ape_alpha0.4_n5", c_lane["kernel_id"]]
    manifest = {
        "schema": C_MANIFEST_SCHEMA,
        "split_id": split,
        "config_ids": ids,
        "geometry": protocol["ensemble_design"]["geometry"],
        "action": "Wilson gauge action, beta=6",
        "boundary_conditions": protocol["ensemble_design"]["boundary_conditions"],
        "r_values": [1, 2, 3, 4],
        "t_values": [4, 5, 6, 7, 8],
        "kernel_ids": kernel_ids,
        "primary_kernel_id": c_lane["kernel_id"],
        "kernel_parameters": {c_lane["kernel_id"]: {
            "kind": "stout", "rho": 0.1, "steps": 5,
        }},
    }
    manifest_bytes = json.dumps(
        manifest, sort_keys=True, separators=(",", ":"), allow_nan=False
    ).encode()
    loops = np.full((len(ids), len(kernel_ids), 4, 5), 0.4, dtype=np.float64)
    measurement_loops = loops
    if loop_narrowing:
        measurement_loops = np.asarray(loops, dtype=np.int64)
        measurement_loops[0, 0, 0, 0] = 2**53 + 1
    stout = loops[:, kernel_ids.index(c_lane["kernel_id"])]
    stout[:, 2, 2] = 0.3  # W(3,6)
    stout[:, 1, 1] = 0.5  # W(2,5)
    stout[:, 2, 1] = 0.4  # W(3,5)
    stout[:, 1, 2] = 0.4  # W(2,6)
    npz_stream = BytesIO()
    np.savez_compressed(
        npz_stream,
        schema=np.asarray(C_MEASUREMENT_SCHEMA), split_id=np.asarray(split),
        config_ids=np.asarray(ids, dtype=np.int64), kernel_ids=np.asarray(kernel_ids),
        r_values=np.asarray([1, 2, 3, 4], dtype=np.int64),
        t_values=np.asarray([4, 5, 6, 7, 8], dtype=np.int64),
        manifest_sha256=np.asarray(hashlib.sha256(manifest_bytes).hexdigest()),
        loops=measurement_loops,
    )
    measurement_bytes = npz_stream.getvalue()
    seed_base = protocol["finite_T_Creutz"]["bootstrap_seed_base"]
    common_bytes = b"synthetic C review and authorization receipts"
    map_bytes = json.dumps({
        "protocol_id": protocol["protocol_id"],
        "finite_T_Creutz": c_lane,
        "lane_contract": json.loads(CONTRACT_PATH.read_text())["lanes"]["finite_T_Creutz"],
    }, sort_keys=True, separators=(",", ":")).encode()
    hashes = {
        "manifest": hashlib.sha256(manifest_bytes).hexdigest(),
        "loop_map": hashlib.sha256(map_bytes).hexdigest(),
        "loop_measurements": hashlib.sha256(measurement_bytes).hexdigest(),
        "review_receipt": hashlib.sha256(common_bytes).hexdigest(),
        "authorization_receipt": hashlib.sha256(common_bytes).hexdigest(),
    }
    target_hash = selected_target_contract_sha256(hashes["loop_map"])
    confirmation_source_root = hashlib.sha256(
        b"synthetic-predeclared-confirmation-source-root"
    ).hexdigest()
    confirmation_design = {
        "schema": "wilson-c-creutz-confirmation-design-v1",
        "design_id": "synthetic-independent-confirmation-design-v1",
        "target_contract_sha256": target_hash,
        "lineage_source_root_sha256": confirmation_source_root,
        "target_law": {
            "action": manifest["action"],
            "geometry": manifest["geometry"],
            "boundary_conditions": manifest["boundary_conditions"],
            "primary_kernel_id": manifest["primary_kernel_id"],
            "corner_order": ["W(3,6)", "W(2,5)", "W(3,5)", "W(2,6)"],
            "estimand_id": protocol["finite_T_Creutz"]["estimand"],
            "configuration_weighting": (
                "equal saved-configuration weights for the stationary target-law mean"
            ),
            "units": "dimensionless ReTr/3 loop means and Creutz ratio",
        },
        "independence_plan": {
            "predeclared": True,
            "calibration_data_used_for_fit_or_selection": False,
            "run_weighting_rule": (
                "one independently generated confirmation chain; equal weight per saved configuration; "
                "no random-length equal-run weighting"
            ),
            "shared_preprocessing_rule": (
                "fixed before both samples; any shared-data tuning is included in joint coverage"
            ),
        },
    }
    confirmation_design_bytes = canonical_json_bytes(confirmation_design)
    hashes["confirmation_design"] = hashlib.sha256(confirmation_design_bytes).hexdigest()
    coverage_proof_bytes = b"synthetic independent four-mean coverage proof"
    hashes["coverage_proof"] = hashlib.sha256(coverage_proof_bytes).hexdigest()
    coverage_document = {
        "schema": "wilson-c-creutz-positive-mean-box-coverage-v1",
        "target_contract_sha256": target_hash,
        "manifest_sha256": hashes["manifest"],
        "loop_measurements_sha256": hashes["loop_measurements"],
        "loop_map_sha256": hashes["loop_map"],
        "confirmation_design_sha256": hashes["confirmation_design"],
        "corner_order": ["W(3,6)", "W(2,5)", "W(3,5)", "W(2,6)"],
        "mean_box_exact": (coverage_mean_box or [
            ["3/10", "3/10"], ["1/2", "1/2"],
            ["2/5", "2/5"], ["2/5", "2/5"],
        ]),
        "coverage_probability_lower_bound_exact": coverage_probability,
        "coverage_method_id": "synthetic-known-constant-fixture",
        "coverage_proof_sha256": hashes["coverage_proof"],
        "planned_configuration_ids": ids,
        "valid_configuration_ids": ids,
        "failed_configuration_ids": [],
        "abstained_configuration_ids": [],
    }
    coverage_document["coverage_claim_sha256"] = hashlib.sha256(
        canonical_json_bytes(coverage_document)
    ).hexdigest()
    coverage_source_root = hashlib.sha256(canonical_json_bytes({
        "target_contract_sha256": target_hash,
        "manifest_sha256": hashes["manifest"],
        "loop_measurements_sha256": hashes["loop_measurements"],
        "loop_map_sha256": hashes["loop_map"],
        "confirmation_design_sha256": hashes["confirmation_design"],
        "coverage_claim_sha256": coverage_document["coverage_claim_sha256"],
        "coverage_proof_sha256": hashes["coverage_proof"],
    })).hexdigest()
    coverage_review = {
        "schema": "wilson-c-creutz-coverage-review-v1",
        "coverage_claim_sha256": coverage_document["coverage_claim_sha256"],
        "coverage_source_root_sha256": coverage_source_root,
        "target_contract_sha256": target_hash,
        "coverage_method_id": coverage_document["coverage_method_id"],
        "source_owner_id": "synthetic-coverage-owner",
        "reviewer_id": "synthetic-coverage-independent-reviewer",
        "review_status": "independently_reviewed",
        "independence_attested": True,
        "review_scope": (
            "target-alignment; coverage-method; simultaneous-four-mean-box; "
            "planned-failure-accounting"
        ),
        "decision": "accept",
    }
    if coverage_review_failure == "stale_claim":
        coverage_review["coverage_claim_sha256"] = H[58]
    elif coverage_review_failure == "stale_root":
        coverage_review["coverage_source_root_sha256"] = H[58]
    elif coverage_review_failure == "same_identity":
        coverage_review["reviewer_id"] = coverage_review["source_owner_id"]
    coverage_bytes = canonical_json_bytes(coverage_document)
    hashes["coverage_calibration_receipt"] = hashlib.sha256(coverage_bytes).hexdigest()
    coverage_review_bytes = canonical_json_bytes(coverage_review)
    hashes["coverage_review_receipt"] = hashlib.sha256(coverage_review_bytes).hexdigest()
    lineage = {
        "schema": C_LINEAGE_SCHEMA,
        "target_contract_sha256": target_hash,
        "manifest_sha256": hashes["manifest"],
        "loop_measurements_sha256": hashes["loop_measurements"],
        "loop_map_sha256": hashes["loop_map"],
        "calibration": {
            "source_root_sha256": calibration_source_root_sha256(hashes),
            "configuration_ids": ids,
            "run_ids": ["cal-run-1"], "state_ids": ["cal-state-1"],
            "ancestor_run_ids": ["cal-parent-1"], "rng_stream_ids": ["cal-rng-1"],
        },
        "comparison_sources": {},
        "review": {
            "status": "independently_reviewed", "owner_id": "synthetic-owner",
            "reviewer_id": "synthetic-independent-reviewer",
            "scope_sha256": H[50], "receipt_sha256": hashes["review_receipt"],
            "decision": "lineage_review_pass",
        },
    }
    for name, start in (("d0_99", 100), ("candidate_selection", 200),
                        ("confirmation_plan", 300)):
        lineage["comparison_sources"][name] = {
            "source_root_sha256": (confirmation_source_root if name == "confirmation_plan"
                                    else hashlib.sha256(name.encode()).hexdigest()),
            "configuration_ids": list(range(start, start + 4)),
            "run_ids": [f"{name}-run"], "state_ids": [f"{name}-state"],
            "ancestor_run_ids": [f"{name}-parent"],
            "rng_stream_ids": [f"{name}-rng"],
            "target_contract_sha256": target_hash,
        }
    dependence_bytes = canonical_json_bytes(lineage)
    hashes["dependence_receipt"] = hashlib.sha256(dependence_bytes).hexdigest()
    loop_arithmetic = {name: 1e-12 for name in CORNER_LENGTHS}
    finite_precision_receipt = {
        "schema": "wilson-c-canonical-factor-error-receipt-v2",
        "target_semantics": "canonical_spatial_stout",
        "manifest_sha256": hashes["manifest"],
        "loop_measurements_sha256": hashes["loop_measurements"],
        "loop_map_sha256": hashes["loop_map"],
        "kernel_id": c_lane["kernel_id"],
        "gram_defect_upper": 0.0,
        "determinant_phase_upper_radian": 0.0,
        "polar_to_canonical_factor_error_upper": 1e-10,
        "loop_arithmetic_error_upper_by_corner": loop_arithmetic,
        "analysis_arithmetic_error_upper": 1e-12,
        "reader_sha256": hashlib.sha256(
            Path("tasks/wilson_loop/c_lane_snapshot_reader.py").read_bytes()
        ).hexdigest(),
        "analyzer_sha256": hashlib.sha256(
            Path("tasks/wilson_loop/c_lane_open_development_diagnostic.py").read_bytes()
        ).hexdigest(),
        "review_receipt_sha256": hashes["review_receipt"],
        "review_status": "independently_reviewed",
        "mean_enclosure_schema": "c-lane-exact-dyadic-mean-enclosure-v1",
        "mean_sign_policy": "definite-valid-only; any ambiguous draw abstains",
        "quantile_policy": (
            "linear empirical quantile; invalid planned slots completed as "
            "minus-infinity for lower and plus-infinity for upper; exact-rational interpolation"
        ),
        "review_scope": (
            "uniform_over_every_factor_configuration_orientation_and_corner; "
            "includes_canonical_kernel_factor_error_loop_arithmetic_and_bootstrap_analysis_arithmetic; "
            "covers_exact_dyadic_mean_enclosure_and_mean_sign_classification; "
            "includes_planned_draw_worst_completion_and_linear_quantile_rule"
        ),
    }
    if finite_precision_mutation:
        finite_precision_receipt.update(finite_precision_mutation)
    pointwise_error = {
        name: rectangle_canonical_transfer_bound(
            gram_defect=finite_precision_receipt["gram_defect_upper"],
            determinant_phase=finite_precision_receipt["determinant_phase_upper_radian"],
            canonical_factor_error=finite_precision_receipt[
                "polar_to_canonical_factor_error_upper"
            ],
            factor_count=factor_count,
            loop_arithmetic_error=loop_arithmetic[name],
        )["total_error_upper"]
        for name, factor_count in CORNER_LENGTHS.items()
    }
    analyzed = analyze_creutz_values(
        stout, seed_base=seed_base,
        pointwise_error_by_corner=pointwise_error,
        analysis_arithmetic_error_upper=finite_precision_receipt[
            "analysis_arithmetic_error_upper"
        ],
    )
    _means, _point, _point_valid, rows, _draws, lower, upper, halfwidth, _passed = analyzed
    invalid = sum(row["invalid_draws"] for row in rows)
    definite_invalid = sum(row["definite_invalid_draws"] for row in rows)
    ambiguous = sum(row["ambiguous_draws"] for row in rows)
    computed_hull_lower = min(float(row["computed_lower"]) for row in rows)
    computed_hull_upper = max(float(row["computed_upper"]) for row in rows)
    corner_indices = ((2, 2), (1, 1), (2, 1), (1, 2))
    corner_names = ("W36", "W25", "W35", "W26")
    floors = []
    point_indices = np.arange(len(stout), dtype=np.int64)[None, :]
    for corner, name in zip(corner_indices, corner_names):
        mean_lower, mean_upper = dyadic_mean_enclosures(
            stout[:, corner[0], corner[1]], point_indices,
        )
        lower_mean, _ = canonical_mean_enclosure(
            mean_lower[0], mean_upper[0], pointwise_error[name],
        )
        floors.append(lower_mean)
    summary = {
        "schema": C_CANONICAL_SUMMARY_SCHEMA,
        "units": "dimensionless",
        "hull_lower": lower + summary_delta,
        "hull_upper": upper,
        "halfwidth": (upper - lower) / 2 + summary_delta / 2,
        "computed_hull_lower": computed_hull_lower,
        "computed_hull_upper": computed_hull_upper,
        "computed_halfwidth": (computed_hull_upper - computed_hull_lower) / 2,
        "max_pointwise_chi_shift_upper": max(
            float(row["max_pointwise_chi_shift_upper"]) for row in rows
        ),
        "minimum_canonical_mean_floor": min(floors),
        "definite_invalid_draws": definite_invalid,
        "ambiguous_draws": ambiguous,
        "finite_precision_receipt_sha256": hashlib.sha256(json.dumps(
            finite_precision_receipt, sort_keys=True, separators=(",", ":"),
            allow_nan=False,
        ).encode()).hexdigest(),
        "finite_precision_receipt": finite_precision_receipt,
        "invalid_draws": invalid,
        "planned_draws": len(rows) * C_N_DRAWS,
        "resampling_protocol": {
            "method": "paired circular moving-block bootstrap",
            "block_lengths": list(BLOCK_LENGTHS),
            "draws_per_length": C_N_DRAWS,
            "alpha_lane": protocol["familywise_inference"]["alpha_each_lane"],
            "invalid_fraction_max": protocol["familywise_inference"][
                "block_bootstrap_invalid_draw_fraction_max"
            ],
            "precision_halfwidth_target": c_lane["precision_halfwidth_target"],
            "seed_base": seed_base if summary_seed_base is None else summary_seed_base,
            "seed_rule": "seed = seed_base + block_length",
            "interval_level": 0.975,
            "mean_enclosure": "exact stored-dyadic mean with outward binary64 endpoints",
            "ambiguous_mean_policy": "fail closed",
            "quantile_completion": (
                "linear empirical quantile over all planned draws; invalid lower slots=-inf, "
                "invalid upper slots=+inf; exact-rational interpolation rounded outward"
            ),
        },
    }
    if legacy_summary:
        summary = {
            "schema": C_SUMMARY_SCHEMA,
            "units": "dimensionless",
            "hull_lower": lower,
            "hull_upper": upper,
            "halfwidth": (upper - lower) / 2,
            "invalid_draws": invalid,
            "planned_draws": len(rows) * C_N_DRAWS,
            "resampling_protocol": summary["resampling_protocol"],
        }
    summary_bytes = json.dumps(
        summary, sort_keys=True, separators=(",", ":"), allow_nan=False
    ).encode()
    (tmp_path / "manifest.json").write_bytes(manifest_bytes)
    (tmp_path / "loops.npz").write_bytes(measurement_bytes)
    (tmp_path / "interval-summary.json").write_bytes(summary_bytes)
    (tmp_path / "coverage.json").write_bytes(coverage_bytes)
    (tmp_path / "coverage-proof.bin").write_bytes(coverage_proof_bytes)
    (tmp_path / "coverage-review.json").write_bytes(coverage_review_bytes)
    (tmp_path / "confirmation-design.json").write_bytes(confirmation_design_bytes)
    (tmp_path / "common.bin").write_bytes(common_bytes)
    (tmp_path / "loop-map.json").write_bytes(map_bytes)
    (tmp_path / "lineage.json").write_bytes(dependence_bytes)
    hashes.update({
        "interval_summary": hashlib.sha256(summary_bytes).hexdigest(),
        "review_receipt": hashlib.sha256(common_bytes).hexdigest(),
        "authorization_receipt": hashlib.sha256(common_bytes).hexdigest(),
    })
    envelope["chain"]["manifest_sha256"] = hashes["manifest"]
    envelope["source_hashes"] = hashes
    envelope["review"]["receipt_sha256"] = hashes["review_receipt"]
    paths = {
        "manifest": "manifest.json", "loop_map": "loop-map.json",
        "loop_measurements": "loops.npz", "interval_summary": "interval-summary.json",
        "dependence_receipt": "lineage.json", "coverage_calibration_receipt": "coverage.json",
        "coverage_proof": "coverage-proof.bin",
        "coverage_review_receipt": "coverage-review.json",
        "confirmation_design": "confirmation-design.json",
        "review_receipt": "common.bin", "authorization_receipt": "common.bin",
    }
    snapshot = capture_source_snapshot(tmp_path, hashes, paths)
    return envelope, receipt, hashes, snapshot, measurement_bytes


def _sha256_json(value):
    return hashlib.sha256(
        json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
    ).hexdigest()


def _bind_estimator_bridge_sources(raw, *, gevp_hash, matrix_receipt_hash, review_hash):
    bridge = raw["estimator_bridge"]
    bridge["gevp_fit_support_sha256"] = gevp_hash
    bridge["matched_matrix_receipt_sha256"] = matrix_receipt_hash
    bridge["estimator_bridge_review_sha256"] = review_hash
    normalized = {
        kernel: [
            row for radius in R_VALUES
            for row in sorted(
                (item for item in bridge["branch_residuals_by_kernel"][kernel]
                 if item["R"] == radius),
                key=lambda item: item["branch_id"],
            )
        ]
        for kernel in FORCE_Q_KERNEL_ORDER
    }
    bridge["branch_set_sha256"] = _sha256_json(normalized)
    claim = {key: bridge[key] for key in (
        "schema", "gevp_fit_support_sha256", "matched_matrix_receipt_sha256",
        "branch_coverage_scope", "branch_set_sha256", "branch_residuals_by_kernel",
        "additional_model_remainder_receipt_sha256",
        "additional_model_remainder_proof_sha256",
        "additional_model_remainder_exact_by_kernel",
    )}
    claim["branch_residuals_by_kernel"] = normalized
    bridge["bridge_claim_sha256"] = _sha256_json(claim)
    return bridge["bridge_claim_sha256"]


def _force_summary_input_v8():
    """Synthetic source-bound bridge fixture; not production spectral evidence."""
    branches = {}
    for kernel in FORCE_Q_KERNEL_ORDER:
        branches[kernel] = [
            {
                "branch_id": f"{kernel}-R{radius}-tmin{tmin}-n{n_states}",
                "R": radius,
                "fit_minus_p_interval_exact": ["-1/250", "1/250"],
            }
            for radius in R_VALUES for tmin in TMIN_VALUES for n_states in STATE_COUNTS
        ]
    raw = {
        "schema": "wilson-f-force-summary-input-v8-nonoverlap-model-remainder",
        "units": "dimensionless lattice force a_s*a_t*F",
        "stout_force_estimate": 1.03,
        "stout_force_interval_lower": 0.99,
        "stout_force_interval_upper": 1.07,
        "positive_force_scale_statistical_lower": 0.95,
        "positive_force_scale_statistical_lower_by_block_length": {"2": 0.96, "5": 0.95, "10": 0.98},
        "positive_force_scale_estimand": REFERENCE_FORCE_STATISTICAL_ESTIMAND,
        "statistical_halfwidth": 0.04,
        "model_truncation_bound": math.nextafter(0.009, math.inf),
        "identity_model_truncation_bound": math.nextafter(0.009, math.inf),
        "invalid_force_interval_draws": 0,
        "invalid_force_scale_draws": 0,
        "invalid_force_interval_draws_by_block_length": {"2": 0, "5": 0, "10": 0},
        "invalid_force_scale_draws_by_block_length": {"2": 0, "5": 0, "10": 0},
        "force_kernel_order": list(FORCE_Q_KERNEL_ORDER),
        "force_corner_order": list(FORCE_Q_CORNER_LABELS),
        "qhx_corner_bounds": {
            "q": [[0.001] * 4 for _ in range(2)],
            "h": [[0.001] * 4 for _ in range(2)],
            "x": [[0.0005] * 4 for _ in range(2)],
        },
        "estimator_bridge": {
            "schema": "wilson-f-per-radius-fit-minus-proxy-bridge-v2-nonoverlap-remainder",
            "gevp_fit_support_sha256": H[10],
            "matched_matrix_receipt_sha256": H[24],
            "estimator_bridge_review_sha256": H[8],
            "additional_model_remainder_receipt_sha256": H[47],
            "additional_model_remainder_proof_sha256": H[48],
            "branch_coverage_scope": "simultaneous-six-fit-branches-per-kernel-and-radius",
            "branch_residuals_by_kernel": branches,
            "additional_model_remainder_exact_by_kernel": {
                FORCE_Q_KERNEL_ORDER[0]: "1/1000", "identity": "1/1000",
            },
            "branch_set_sha256": "0" * 64,
            "bridge_claim_sha256": "0" * 64,
        },
    }
    _bind_estimator_bridge_sources(
        raw, gevp_hash=H[10], matrix_receipt_hash=H[24], review_hash=H[8],
    )
    return raw


def _force_fixture():
    envelopes = {}
    routes = {}
    raw_summary = _force_summary_input_v8()
    summary_bytes = json.dumps(
        raw_summary, sort_keys=True, separators=(",", ":"), allow_nan=False
    ).encode()
    summary_hash = hashlib.sha256(summary_bytes).hexdigest()
    review_hash = H[8]
    authorization_hash = H[9]
    gevp_hash = H[10]
    for index, route in enumerate(_F_ROUTES):
        hashes = {
            "manifest": H[11] if route in ("force_interval", "positive_force_scale") else H[11 + index],
            "observable_map": force_map_sha256(route),
            "data_receipt": H[19 + index],
            "force_summary": summary_hash,
            "review_receipt": review_hash,
            "authorization_receipt": authorization_hash,
        }
        if route in ("force_interval", "positive_force_scale"):
            hashes.update({"dependence_receipt": H[27], "coverage_calibration_receipt": H[28]})
        else:
            hashes.update({
                "gevp_receipt": gevp_hash,
                "component_receipt": H[29 + index],
                "propagation_receipt": H[30 + index],
            })
            if route == "h_thermal_nt32":
                hashes["matched_nt32_receipt"] = H[36]
            if route == "spectral_model_truncation":
                hashes.update({
                    "frozen_plan": H[45],
                    "matched_matrix_receipt": H[37],
                    "nt16_matrix_data": H[38],
                    "nt32_matrix_data": H[39],
                    "nt16_spectral_coverage_receipt": H[41],
                    "nt32_spectral_coverage_receipt": H[42],
                    "nt16_coverage_proof": H[43],
                    "nt32_coverage_proof": H[44],
                    "non_qhx_model_remainder_receipt": H[47],
                    "non_qhx_model_remainder_proof": H[48],
                    "estimator_bridge_review_receipt": H[40],
                })
        routes[route] = hashes
        if route in ("force_interval", "positive_force_scale"):
            chain_id = "paired-F-calibration-chain"
            split_id = "F-calibration-open"
            state_unit = "paired saved gauge configuration"
            mode = "markov"
            confidence = {
                "family_id": "wilson-two-lane-selected-v3/F/statistical",
                "alpha_total": 0.0125,
                "alpha_allocated": 0.00625,
                "family_size": 2,
            }
        else:
            chain_id = f"{route}-spectral-chain"
            split_id = f"F-calibration-{route}"
            state_unit = "spectral fit cell"
            mode = "markov" if route == "h_thermal_nt32" else "spectral"
            cells = 4 if route == "spectral_model_truncation" else 8
            confidence = {
                "family_id": "wilson-two-lane-selected-v3/F/systematic",
                "alpha_total": 0.0125,
                "alpha_allocated": 0.0125 * cells / 28,
                "family_size": cells,
            }
        if route == "positive_force_scale":
            support = {"lower": 0.90, "upper": 1.1, "unit": "dimensionless lattice force a_s*a_t*F"}
        elif route == "force_interval":
            support = {"lower": 0.99, "upper": 1.07, "unit": "dimensionless lattice force a_s*a_t*F"}
        elif route in ("q_excited", "h_thermal_nt32", "x_mixed"):
            unit = {
                "q_excited": "dimensionless q bound",
                "h_thermal_nt32": "dimensionless h bound",
                "x_mixed": "dimensionless x bound",
            }[route]
            support = {"lower": 0.0, "upper": 1.0, "unit": unit}
        else:
            support = {"lower": 0.0, "upper": 1.0,
                       "unit": "dimensionless lattice force a_s*a_t*F"}
        dependence = {
            "mode": mode,
            "assumptions": ["source receipt covers the declared route and saved-state unit"],
        }
        if mode == "markov":
            dependence.update({
                "gamma_ps_lower": 0.3,
                "tv_bound_after_burn_in": 0.001,
                "burn_in": {"unit": state_unit, "count": 8},
            })
        envelopes[route] = evidence_envelope(
            "wilson_loop", {
                "force_interval": "ground_state_force_interval",
                "positive_force_scale": "positive_absolute_force_scale",
                "q_excited": "excited_state_q_envelope",
                "h_thermal_nt32": "matched_nt32_thermal_h_envelope",
                "x_mixed": "mixed_sector_x_envelope",
                "spectral_model_truncation": "spectral_model_truncation_envelope",
            }[route],
            chain={
                "chain_id": chain_id, "split_id": split_id,
                "state_unit": state_unit, "manifest_sha256": hashes["manifest"],
            },
            observable={
                "map_id": f"wilson-ground-state-force-R2.5-v2/{route}",
                "map_sha256": hashes["observable_map"], "support": support,
            },
            method={
                "name": "paired_circular_block_bootstrap_hull"
                if route in ("force_interval", "positive_force_scale")
                else "joint_3x3_finite_Nt_spectral_envelope",
                "version": "selected-F-v1",
                "assumptions": ["stout corners set the primary budget; identity/stout corners both enter the paired positive-reference bridge"],
            },
            dependence=dependence,
            confidence=confidence,
            source_hashes=hashes,
            review=_review(review_hash),
        )
    receipt = _receipt(
        "wilson-ground-state-force-calibration",
        {
            "force_interval_draws_L2": denominator("force interval draw L=2", planned=10_000, valid=10_000),
            "force_interval_draws_L5": denominator("force interval draw L=5", planned=10_000, valid=10_000),
            "force_interval_draws_L10": denominator("force interval draw L=10", planned=10_000, valid=10_000),
            "positive_force_scale_draws_L2": denominator("positive force reference draw L=2", planned=10_000, valid=10_000),
            "positive_force_scale_draws_L5": denominator("positive force reference draw L=5", planned=10_000, valid=10_000),
            "positive_force_scale_draws_L10": denominator("positive force reference draw L=10", planned=10_000, valid=10_000),
            "gevp_fit_variants": denominator("3x3 GEVP fit variant", planned=36, valid=36),
            "force_systematic_cells": denominator("simultaneous force systematic cell", planned=28, valid=28),
            "matched_nt32_thermal_receipts": denominator("matched Nt=32 thermal receipt", planned=1, valid=1),
        },
    )
    summary, _ = _parse_summary_bytes(summary_bytes, summary_hash)
    return envelopes, receipt, summary, routes


def _force_summary_snapshot_bundle(tmp_path, *, summary_override=None, overlap_ratio=0.0001):
    envelopes, receipt, _summary, routes = _force_fixture()
    protocol = selected_protocol()
    raw_summary = _force_summary_input_v8()
    if summary_override is not None:
        raw_summary = summary_override
    common_bytes = b"synthetic shared Wilson F evidence receipts"
    (tmp_path / "common.bin").write_bytes(common_bytes)
    q_support_bytes = _q_fit_support_payload(
        split_id=envelopes["q_excited"]["chain"]["split_id"],
        overlap_ratio=overlap_ratio,
    )
    (tmp_path / "q-fit-support.json").write_bytes(q_support_bytes)
    setup = {
        "spatial_geometry_id": "synthetic-spatial-geometry",
        "gauge_action_id": "synthetic-gauge-action",
        "boundary_condition_id": "synthetic-boundary-conditions",
        "operator_basis_id": "synthetic-identity-ape-stout-basis",
        "source_sink_convention_id": "synthetic-source-sink-convention",
        "beta_exact": "6",
        "spatial_boundary": "periodic",
        "temporal_boundary": "periodic",
        "normalization_id": "synthetic-correlator-normalization-v1",
    }

    def matrix_payload(configuration_ids, temporal_extent, ensemble_id):
        ids = np.asarray(configuration_ids, dtype="<i8")
        matrices = np.zeros(
            (ids.size, len(R_VALUES), 7, len(KERNELS), len(KERNELS), 2), dtype="<f8",
        )
        buffer = BytesIO()
        np.savez(
            buffer,
            schema=np.asarray(_MATRIX_DATA_SCHEMA),
            temporal_extent=np.asarray(temporal_extent, dtype="<i8"),
            ensemble_id=np.asarray(ensemble_id),
            **{name: np.asarray(value) for name, value in setup.items()},
            spatial_extents=np.asarray([16, 16, 16], dtype="<i8"),
            configuration_ids=ids,
            R_values=np.asarray(R_VALUES, dtype="<i8"),
            time_slices=np.arange(1, 8, dtype="<i8"),
            operator_order=np.asarray(KERNELS),
            matrix_axes=np.asarray([
                "configuration", "R", "t", "sink_operator", "source_operator", "complex_component",
            ]),
            correlator_re_im=matrices,
        )
        return buffer.getvalue(), hashlib.sha256(ids.tobytes()).hexdigest()

    nt16_ids, nt32_ids = list(range(8)), list(range(100, 108))
    nt16_planned_ids, nt32_planned_ids = list(nt16_ids), list(nt32_ids)
    nt16_bytes, nt16_ids_hash = matrix_payload(nt16_ids, 16, "synthetic-ensemble-nt16")
    nt32_bytes, nt32_ids_hash = matrix_payload(nt32_ids, 32, "synthetic-ensemble-nt32")
    (tmp_path / "nt16-matrices.npz").write_bytes(nt16_bytes)
    (tmp_path / "nt32-matrices.npz").write_bytes(nt32_bytes)
    common_hash = hashlib.sha256(common_bytes).hexdigest()
    q_support_hash = hashlib.sha256(q_support_bytes).hexdigest()
    nt16_hash = hashlib.sha256(nt16_bytes).hexdigest()
    nt32_hash = hashlib.sha256(nt32_bytes).hexdigest()
    frozen_plan_bytes = json.dumps({
        "schema": _FROZEN_PLAN_SCHEMA,
        "split_id": envelopes["q_excited"]["chain"]["split_id"],
        "freeze_status": "pinned_before_matrix_measurement",
        "plan_owner_id": "synthetic-precommit-owner",
        "nt16_ensemble_id": "synthetic-ensemble-nt16",
        "nt32_ensemble_id": "synthetic-ensemble-nt32",
        "nt16_planned_configuration_ids": nt16_planned_ids,
        "nt32_planned_configuration_ids": nt32_planned_ids,
    }, sort_keys=True, separators=(",", ":")).encode()
    frozen_plan_hash = hashlib.sha256(frozen_plan_bytes).hexdigest()
    (tmp_path / "frozen-plan.json").write_bytes(frozen_plan_bytes)
    matrix_receipt = {
        "schema": _MATRIX_RECEIPT_SCHEMA,
        "split_id": envelopes["q_excited"]["chain"]["split_id"],
        "manifest_sha256": common_hash,
        "gevp_fit_support_sha256": q_support_hash,
        "frozen_plan_sha256": frozen_plan_hash,
        "nt16_matrix_data_sha256": nt16_hash,
        "nt32_matrix_data_sha256": nt32_hash,
        "match_scope": "same-spatial-geometry-action-boundary-operator-source-sink",
        **setup,
        "operator_order": list(KERNELS),
        "R_values": list(R_VALUES),
        "time_slices": list(range(1, 8)),
        "matrix_axes": [
            "configuration", "R", "t", "sink_operator", "source_operator", "complex_component",
        ],
        "nt16_configuration_count": 8,
        "nt32_configuration_count": 8,
        "nt16_temporal_extent": 16,
        "nt32_temporal_extent": 32,
        "nt16_ensemble_id": "synthetic-ensemble-nt16",
        "nt32_ensemble_id": "synthetic-ensemble-nt32",
        "nt16_configuration_ids_sha256": nt16_ids_hash,
        "nt32_configuration_ids_sha256": nt32_ids_hash,
        "spatial_extents": [16, 16, 16],
    }
    matrix_receipt_bytes = json.dumps(
        matrix_receipt, sort_keys=True, separators=(",", ":"), allow_nan=False,
    ).encode()
    (tmp_path / "matched-matrix-receipt.json").write_bytes(matrix_receipt_bytes)
    matrix_receipt_hash = hashlib.sha256(matrix_receipt_bytes).hexdigest()
    bridge = raw_summary.get("estimator_bridge") if isinstance(raw_summary, dict) else None
    bridge_claim_hash = None
    if isinstance(bridge, dict) and {
        "schema", "branch_residuals_by_kernel", "branch_coverage_scope"
    }.issubset(bridge):
        remainder_proof_bytes = b"synthetic additional non-qhx remainder proof fixture"
        remainder_proof_hash = hashlib.sha256(remainder_proof_bytes).hexdigest()
        (tmp_path / "non-qhx-model-remainder-proof.bin").write_bytes(
            remainder_proof_bytes
        )
        remainder_receipt = {
            "schema": "wilson-f-non-qhx-model-remainder-v1",
            "split_id": envelopes["q_excited"]["chain"]["split_id"],
            "units": "dimensionless lattice force a_s*a_t*F",
            "gevp_fit_support_sha256": q_support_hash,
            "matched_matrix_receipt_sha256": matrix_receipt_hash,
            "remainder_scope": (
                "additional-non-qhx-model-remainder-excluding-fit-minus-proxy-and-q-h-x"
            ),
            "additional_model_remainder_exact_by_kernel": bridge[
                "additional_model_remainder_exact_by_kernel"
            ],
            "proof_sha256": remainder_proof_hash,
        }
        remainder_receipt_bytes = json.dumps(
            remainder_receipt, sort_keys=True, separators=(",", ":"), allow_nan=False,
        ).encode()
        (tmp_path / "non-qhx-model-remainder.json").write_bytes(
            remainder_receipt_bytes
        )
        bridge["additional_model_remainder_receipt_sha256"] = hashlib.sha256(
            remainder_receipt_bytes
        ).hexdigest()
        bridge["additional_model_remainder_proof_sha256"] = remainder_proof_hash
        bridge_claim_hash = _bind_estimator_bridge_sources(
            raw_summary, gevp_hash=q_support_hash,
            matrix_receipt_hash=matrix_receipt_hash, review_hash=H[8],
        )
        spectral_claim_hash = _spectral_claim_sha256(raw_summary)
    else:
        spectral_claim_hash = "0" * 64
    spectral_cells = [
        f"{component}:{kernel}:{corner}"
        for component in ("q", "h", "x")
        for kernel in FORCE_Q_KERNEL_ORDER
        for corner in FORCE_Q_CORNER_LABELS
    ] + [
        f"model:{kernel}:R{radius}"
        for kernel in FORCE_Q_KERNEL_ORDER for radius in R_VALUES
    ]
    coverage_proofs = {
        16: b"synthetic Nt16 coverage theorem fixture",
        32: b"synthetic Nt32 coverage theorem fixture",
    }
    coverage_receipts = {}
    for nt, ids, ensemble_id, matrix_hash in (
        (16, nt16_ids, "synthetic-ensemble-nt16", nt16_hash),
        (32, nt32_ids, "synthetic-ensemble-nt32", nt32_hash),
    ):
        prefix = f"nt{nt}"
        coverage_receipts[nt] = json.dumps({
            "schema": "wilson-f-per-nt-spectral-coverage-v2",
            "split_id": envelopes["q_excited"]["chain"]["split_id"],
            "nt": nt,
            "ensemble_id": ensemble_id,
            "matrix_receipt_sha256": matrix_receipt_hash,
            "frozen_plan_sha256": frozen_plan_hash,
            "matrix_data_sha256": matrix_hash,
            "fit_support_sha256": q_support_hash,
            "proof_sha256": hashlib.sha256(coverage_proofs[nt]).hexdigest(),
            "spectral_claim_sha256": spectral_claim_hash,
            "coverage_method": "separate-per-nt-simultaneous-sets-combined-by-product-and-union-bound",
            "event_scope": "all 24 q/h/x corner cells and 4 model cells for this Nt",
            "alpha_by_cell": {cell: "1/4480" for cell in spectral_cells},
            "planned_configuration_ids": nt16_planned_ids if nt == 16 else nt32_planned_ids,
            "valid_configuration_ids": ids,
            "failed_configuration_ids": [],
            "abstained_configuration_ids": [],
        }, sort_keys=True, separators=(",", ":")).encode()
        (tmp_path / f"{prefix}-coverage-proof.bin").write_bytes(coverage_proofs[nt])
        (tmp_path / f"{prefix}-spectral-coverage.json").write_bytes(coverage_receipts[nt])
    coverage_hashes = {
        nt: hashlib.sha256(coverage_receipts[nt]).hexdigest() for nt in (16, 32)
    }
    if isinstance(bridge, dict) and {
        "schema", "branch_residuals_by_kernel", "branch_coverage_scope"
    }.issubset(bridge) and bridge_claim_hash is not None:
        review_bytes = json.dumps({
            "schema": "wilson-f-per-radius-bridge-and-spectral-coverage-review-v4-nonoverlap-remainder",
            "bridge_claim_sha256": bridge_claim_hash,
            "gevp_fit_support_sha256": q_support_hash,
            "matched_matrix_receipt_sha256": matrix_receipt_hash,
            "frozen_plan_sha256": frozen_plan_hash,
            "non_qhx_model_remainder_receipt_sha256": bridge[
                "additional_model_remainder_receipt_sha256"
            ],
            "non_qhx_model_remainder_proof_sha256": bridge[
                "additional_model_remainder_proof_sha256"
            ],
            "nt16_spectral_coverage_receipt_sha256": coverage_hashes[16],
            "nt32_spectral_coverage_receipt_sha256": coverage_hashes[32],
            "nt16_coverage_proof_sha256": hashlib.sha256(coverage_proofs[16]).hexdigest(),
            "nt32_coverage_proof_sha256": hashlib.sha256(coverage_proofs[32]).hexdigest(),
            "source_owner_id": "synthetic-owner",
            "reviewer_id": "synthetic-reviewer",
            "independence_attested": True,
            "review_scope": (
                "precommitted-per-nt-denominator; all-selected-kernel-fit-branches-fit-minus-proxy-"
                "enclosures; non-qhx-model-remainder; and per-nt-spectral-coverage"
            ),
            "coverage_method": "simultaneous-over-6-branches-and-2-endpoints-per-kernel-radius-cell",
            "cell_alpha_exact": "1/2240",
            "spectral_coverage_method": "separate-per-nt-simultaneous-sets-combined-by-product-and-union-bound",
            "decision": "accept",
        }, sort_keys=True, separators=(",", ":")).encode()
        review_hash = hashlib.sha256(review_bytes).hexdigest()
        _bind_estimator_bridge_sources(
            raw_summary, gevp_hash=q_support_hash,
            matrix_receipt_hash=matrix_receipt_hash, review_hash=review_hash,
        )
    else:
        review_bytes = b"synthetic bridge review fixture"
        review_hash = hashlib.sha256(review_bytes).hexdigest()
    (tmp_path / "bridge-review.json").write_bytes(review_bytes)
    summary_bytes = json.dumps(
        raw_summary, sort_keys=True, separators=(",", ":"), allow_nan=False
    ).encode()
    (tmp_path / "force-summary.json").write_bytes(summary_bytes)
    summary_hash = hashlib.sha256(summary_bytes).hexdigest()
    source_paths = {}

    for route in _F_ROUTES:
        force = protocol["ground_state_discrete_static_force"]
        map_bytes = json.dumps({
            "protocol_id": protocol["protocol_id"],
            "estimand": force["estimand"],
            "formula": force["formula"],
            "reference_formula": force["reference_formula"],
            "reference_role": force["reference_role"],
            "units": force["units"],
            "error_propagation": force["error_propagation"],
            "spectral_evidence_plan": force["spectral_evidence_plan"],
            "lane_contract": json.loads(CONTRACT_PATH.read_text())[
                "lanes"]["ground_state_discrete_static_force"],
            "role": route,
            "support_unit": _F_UNITS[route],
        }, sort_keys=True, separators=(",", ":")).encode()
        assert hashlib.sha256(map_bytes).hexdigest() == force_map_sha256(route)
        map_name = f"{route}-map.json"
        (tmp_path / map_name).write_bytes(map_bytes)
        route_hashes = {
            name: (force_map_sha256(route) if name == "observable_map"
                   else summary_hash if name == "force_summary"
                   else q_support_hash if name == "gevp_receipt"
                   else frozen_plan_hash if name == "frozen_plan"
                   else matrix_receipt_hash if name == "matched_matrix_receipt"
                   else nt16_hash if name == "nt16_matrix_data"
                   else nt32_hash if name == "nt32_matrix_data"
                   else coverage_hashes[16] if name == "nt16_spectral_coverage_receipt"
                   else coverage_hashes[32] if name == "nt32_spectral_coverage_receipt"
                   else hashlib.sha256(coverage_proofs[16]).hexdigest() if name == "nt16_coverage_proof"
                   else hashlib.sha256(coverage_proofs[32]).hexdigest() if name == "nt32_coverage_proof"
                   else bridge["additional_model_remainder_receipt_sha256"] if name == "non_qhx_model_remainder_receipt"
                   else bridge["additional_model_remainder_proof_sha256"] if name == "non_qhx_model_remainder_proof"
                   else review_hash if name == "estimator_bridge_review_receipt"
                   else common_hash)
            for name in routes[route]
        }
        routes[route] = route_hashes
        envelopes[route]["chain"]["manifest_sha256"] = common_hash
        envelopes[route]["source_hashes"] = route_hashes
        envelopes[route]["review"]["receipt_sha256"] = common_hash
        source_paths[route] = {
            name: (map_name if name == "observable_map"
                   else "force-summary.json" if name == "force_summary"
                   else "q-fit-support.json" if name == "gevp_receipt"
                   else "frozen-plan.json" if name == "frozen_plan"
                   else "matched-matrix-receipt.json" if name == "matched_matrix_receipt"
                   else "nt16-matrices.npz" if name == "nt16_matrix_data"
                   else "nt32-matrices.npz" if name == "nt32_matrix_data"
                   else "nt16-spectral-coverage.json" if name == "nt16_spectral_coverage_receipt"
                   else "nt32-spectral-coverage.json" if name == "nt32_spectral_coverage_receipt"
                   else "nt16-coverage-proof.bin" if name == "nt16_coverage_proof"
                   else "nt32-coverage-proof.bin" if name == "nt32_coverage_proof"
                   else "non-qhx-model-remainder.json" if name == "non_qhx_model_remainder_receipt"
                   else "non-qhx-model-remainder-proof.bin" if name == "non_qhx_model_remainder_proof"
                   else "bridge-review.json" if name == "estimator_bridge_review_receipt"
                   else "common.bin")
            for name in route_hashes
        }

    snapshots = {
        route: capture_source_snapshot(tmp_path, routes[route], source_paths[route])
        for route in _F_ROUTES
    }
    return envelopes, receipt, routes, snapshots, summary_bytes


def test_creutz_lane_checks_frozen_point_precision_and_keeps_score_null():
    envelope, receipt, summary, hashes = _creutz_fixture()
    state = _ready_state("operator", "numerical")
    result = apply_wilson_creutz_gate(
        state, envelope, receipt, summary, required_source_hashes=hashes,
        require_source_bytes=False,
    )
    assert result["status"] == "DRAFT_PENDING_TASK_VALIDATION"
    assert state.status["statistical"] == "draft"
    assert result["physical_score"] is None
    assert result["certified"] is False


def test_creutz_lane_requires_explicit_source_bytes_by_default():
    envelope, receipt, summary, hashes = _creutz_fixture()
    state = _ready_state("operator", "numerical")
    result = apply_wilson_creutz_gate(
        state, envelope, receipt, summary, required_source_hashes=hashes,
    )
    assert result["status"] == "ABSTAIN_WILSON_C_LANE"
    assert state.status["statistical"] == "abstained"
    assert any("source-byte verification requires" in reason for reason in result["reasons"])
    assert result["source_verification"]["denominator"] == {
        "unit": "source_file", "planned": 11, "valid": 0,
        "failed": 0, "abstained": 11, "not_run": 0,
    }


def test_creutz_lane_verifies_explicit_source_bytes_before_draft(tmp_path):
    envelope, receipt, summary, hashes = _creutz_fixture()
    common_bytes = b"synthetic shared Wilson C receipt"
    (tmp_path / "common.bin").write_bytes(common_bytes)
    common_hash = hashlib.sha256(common_bytes).hexdigest()
    protocol = selected_protocol()
    map_bytes = json.dumps({
        "protocol_id": protocol["protocol_id"],
        "finite_T_Creutz": protocol["finite_T_Creutz"],
        "lane_contract": json.loads(CONTRACT_PATH.read_text())["lanes"]["finite_T_Creutz"],
    }, sort_keys=True, separators=(",", ":")).encode()
    assert hashlib.sha256(map_bytes).hexdigest() == creutz_map_sha256()
    (tmp_path / "creutz-map.json").write_bytes(map_bytes)

    hashes = {
        name: (creutz_map_sha256() if name == "loop_map" else common_hash)
        for name in hashes
    }
    envelope["chain"]["manifest_sha256"] = common_hash
    envelope["source_hashes"] = hashes
    envelope["review"]["receipt_sha256"] = common_hash
    summary["summary_sha256"] = common_hash
    summary["coverage_receipt_sha256"] = common_hash
    summary["coverage_proof_sha256"] = common_hash
    summary["coverage_review_receipt_sha256"] = common_hash
    summary["confirmation_design_sha256"] = common_hash
    source_paths = {
        name: ("creutz-map.json" if name == "loop_map" else "common.bin")
        for name in hashes
    }

    state = _ready_state("operator", "numerical")
    result = apply_wilson_creutz_gate(
        state, envelope, receipt, summary,
        required_source_hashes=hashes,
        source_root=tmp_path,
        source_paths=source_paths,
    )
    assert result["status"] == "DRAFT_PENDING_TASK_VALIDATION"
    assert result["source_byte_identity_verified"] is True
    assert result["source_verification"]["denominator"] == {
        "unit": "source_file", "planned": 11, "valid": 11,
        "failed": 0, "abstained": 0, "not_run": 0,
    }

    snapshot = capture_source_snapshot(tmp_path, hashes, source_paths)
    assert snapshot.read_bytes("loop_map") == map_bytes
    (tmp_path / "common.bin").write_bytes(b"changed after the lane reader consumed its snapshot")
    state = _ready_state("operator", "numerical")
    result = apply_wilson_creutz_gate(
        state, envelope, receipt, summary,
        required_source_hashes=hashes,
        source_snapshot=snapshot,
    )
    assert result["status"] == "DRAFT_PENDING_TASK_VALIDATION"
    assert result["source_verification"]["denominator"]["valid"] == 11

    (tmp_path / "common.bin").write_bytes(b"tampered Wilson C receipt")
    state = _ready_state("operator", "numerical")
    result = apply_wilson_creutz_gate(
        state, envelope, receipt, summary,
        required_source_hashes=hashes,
        source_root=tmp_path,
        source_paths=source_paths,
    )
    assert result["status"] == "ABSTAIN_SOURCE_BYTES"
    assert result["source_verification"]["denominator"] == {
        "unit": "source_file", "planned": 11, "valid": 1,
        "failed": 10, "abstained": 0, "not_run": 0,
    }


def test_creutz_snapshot_reader_recomputes_interval_from_same_loop_bytes(tmp_path):
    envelope, receipt, hashes, snapshot, measurement_bytes = _creutz_snapshot_fixture(tmp_path)
    (tmp_path / "loops.npz").write_bytes(b"changed after immutable capture")

    result = apply_wilson_creutz_snapshot_gate(
        _ready_state("operator", "numerical"), envelope, receipt,
        required_source_hashes=hashes, source_snapshot=snapshot,
    )

    assert result["status"] == "DRAFT_PENDING_TASK_VALIDATION"
    assert result["physical_score"] is None and result["certified"] is False
    reader = result["creutz_snapshot_reader"]
    assert reader["status"] == "ARRAY_REDUCED_NOT_CERTIFIED"
    assert reader["source_hashes"]["loop_measurements"] == hashlib.sha256(measurement_bytes).hexdigest()
    assert reader["summary_consistency"] == "MATCHED_TO_CAPTURED_LOOP_MATRIX"
    selected = selected_protocol()
    assert reader["resampling_protocol"]["seed_base"] == selected[
        "finite_T_Creutz"]["bootstrap_seed_base"]
    assert reader["resampling_protocol"]["seed_rule"] == "seed = seed_base + block_length"
    assert reader["resampling_protocol"]["block_lengths"] == [2, 5, 10]
    assert reader["source_denominator"] == {
        "unit": "C calibration input file", "planned": 10,
        "valid": 10, "failed": 0, "abstained": 0,
    }
    assert reader["confirmation_design_validation"]["target_law_matches_calibration"] is True
    assert reader["confirmation_design_validation"]["source_independence_authenticated"] is False
    assert reader["interval_summary"]["coverage_mbb_containment"] == "PASS_STRUCTURAL_CLAIM"
    assert reader["interval_summary"]["coverage_box_interval_dimensionless"]["lower"] <= \
        reader["interval_summary"]["coverage_box_interval_dimensionless"]["upper"]
    assert reader["configuration_denominator"] == {
        "unit": "paired saved gauge configuration", "planned": 12,
        "valid": 12, "failed": 0, "abstained": 0,
    }
    assert reader["draw_denominator"] == {
        "unit": "paired circular-bootstrap draw", "planned": 30_000,
        "valid": 30_000, "failed": 0, "abstained": 0,
    }
    assert reader["interval_summary"]["halfwidth"] > 0.0
    assert reader["interval_summary"]["hull_lower"] < reader["interval_summary"]["computed_hull_lower"]
    assert reader["interval_summary"]["hull_upper"] > reader["interval_summary"]["computed_hull_upper"]
    assert reader["canonical_point_interval_dimensionless"]["lower"] < reader[
        "canonical_point_interval_dimensionless"]["upper"]
    assert reader["interval_summary"]["finite_precision_receipt_sha256"]
    assert reader["lineage_validation"]["status"] == "LINEAGE_SCHEMA_COMPLETE_NOT_INDEPENDENCE_PROOF"
    assert reader["lineage_validation"]["independence_proven"] is False
    assert reader["interval_summary"]["coverage_review_binding"] == (
        "CLAIM_HASH_MATCHED_REVIEW_RECEIPT_NOT_IDENTITY_AUTHENTICATED"
    )
    assert reader["interval_summary"]["coverage_box_diagnostics"][
        "review_identity_authenticated"
    ] is False
    assert reader["interval_summary"]["coverage_box_diagnostics"][
        "coverage_proof_authenticated"
    ] is False
    assert reader["text_flow"]
    assert result["source_verification"]["denominator"] == {
        "unit": "source_file", "planned": 11, "valid": 11,
        "failed": 0, "abstained": 0, "not_run": 0,
    }


def test_production_creutz_snapshot_rejects_legacy_summary_without_precision_receipt(tmp_path):
    envelope, receipt, hashes, snapshot, _measurement_bytes = _creutz_snapshot_fixture(
        tmp_path, legacy_summary=True,
    )
    result = apply_wilson_creutz_snapshot_gate(
        _ready_state("operator", "numerical"), envelope, receipt,
        required_source_hashes=hashes, source_snapshot=snapshot,
    )
    assert result["status"] == "ABSTAIN_WILSON_C_LANE"
    assert result["creutz_snapshot_reader"]["status"] == "ABSTAIN_C_SUMMARY_SCHEMA"
    assert result["physical_score"] is None


def test_production_creutz_snapshot_rejects_overlapping_calibration_ids(tmp_path):
    envelope, receipt, hashes, snapshot, _measurement_bytes = _creutz_snapshot_fixture(tmp_path)
    lineage = json.loads((tmp_path / "lineage.json").read_bytes())
    lineage["comparison_sources"]["d0_99"]["configuration_ids"] = [0, 1, 2, 3]
    lineage_bytes = canonical_json_bytes(lineage)
    (tmp_path / "lineage.json").write_bytes(lineage_bytes)
    hashes["dependence_receipt"] = hashlib.sha256(lineage_bytes).hexdigest()
    envelope["source_hashes"] = hashes
    updated_snapshot = capture_source_snapshot(
        tmp_path, hashes, dict(snapshot.source_paths),
    )

    result = apply_wilson_creutz_snapshot_gate(
        _ready_state("operator", "numerical"), envelope, receipt,
        required_source_hashes=hashes, source_snapshot=updated_snapshot,
    )

    assert result["status"] == "ABSTAIN_WILSON_C_LANE"
    assert result["creutz_snapshot_reader"]["status"] == "ABSTAIN_C_LINEAGE"
    assert any(
        "share configuration IDs" in reason
        for reason in result["creutz_snapshot_reader"]["lineage_validation"]["reasons"]
    )
    assert result["physical_score"] is None

    lineage["comparison_sources"]["d0_99"]["configuration_ids"] = list(range(100, 104))
    lineage["comparison_sources"]["d0_99"]["rng_stream_ids"] = ["cal-rng-1 "]
    lineage_bytes = canonical_json_bytes(lineage)
    (tmp_path / "lineage.json").write_bytes(lineage_bytes)
    hashes["dependence_receipt"] = hashlib.sha256(lineage_bytes).hexdigest()
    envelope["source_hashes"] = hashes
    whitespace_snapshot = capture_source_snapshot(
        tmp_path, hashes, dict(snapshot.source_paths),
    )
    result = apply_wilson_creutz_snapshot_gate(
        _ready_state("operator", "numerical"), envelope, receipt,
        required_source_hashes=hashes, source_snapshot=whitespace_snapshot,
    )
    assert result["creutz_snapshot_reader"]["status"] == "ABSTAIN_C_LINEAGE"
    assert any(
        "leading or trailing whitespace" in reason
        for reason in result["creutz_snapshot_reader"]["lineage_validation"]["reasons"]
    )

    lineage["comparison_sources"]["d0_99"]["rng_stream_ids"] = ["d0_99-rng"]
    for owner_id, reviewer_id in (
        (None, "synthetic-independent-reviewer"),
        (17, "synthetic-independent-reviewer"),
        (["synthetic-owner"], "synthetic-independent-reviewer"),
        ("synthetic-owner", " synthetic-independent-reviewer"),
    ):
        lineage["review"]["owner_id"] = owner_id
        lineage["review"]["reviewer_id"] = reviewer_id
        lineage_bytes = canonical_json_bytes(lineage)
        (tmp_path / "lineage.json").write_bytes(lineage_bytes)
        hashes["dependence_receipt"] = hashlib.sha256(lineage_bytes).hexdigest()
        envelope["source_hashes"] = hashes
        malformed_review_snapshot = capture_source_snapshot(
            tmp_path, hashes, dict(snapshot.source_paths),
        )
        result = apply_wilson_creutz_snapshot_gate(
            _ready_state("operator", "numerical"), envelope, receipt,
            required_source_hashes=hashes, source_snapshot=malformed_review_snapshot,
        )
        assert result["creutz_snapshot_reader"]["status"] == "ABSTAIN_C_LINEAGE"
        assert any(
            "owner_id" in reason or "reviewer_id" in reason
            for reason in result["creutz_snapshot_reader"]["lineage_validation"]["reasons"]
        )
        assert result["physical_score"] is None


def test_production_creutz_snapshot_rejects_unreviewed_uniform_factor_bound(tmp_path):
    envelope, receipt, hashes, snapshot, _measurement_bytes = _creutz_snapshot_fixture(
        tmp_path, finite_precision_mutation={"review_status": "self_attested"},
    )
    result = apply_wilson_creutz_snapshot_gate(
        _ready_state("operator", "numerical"), envelope, receipt,
        required_source_hashes=hashes, source_snapshot=snapshot,
    )
    assert result["status"] == "ABSTAIN_WILSON_C_LANE"
    assert result["creutz_snapshot_reader"]["status"] == "ABSTAIN_C_FINITE_PRECISION_RECEIPT"
    assert result["physical_score"] is None


def test_creutz_snapshot_reader_rejects_inexact_integer_to_float64_loops(tmp_path):
    envelope, receipt, hashes, snapshot, _measurement_bytes = _creutz_snapshot_fixture(
        tmp_path, loop_narrowing=True,
    )
    result = apply_wilson_creutz_snapshot_gate(
        _ready_state("operator", "numerical"), envelope, receipt,
        required_source_hashes=hashes, source_snapshot=snapshot,
    )
    assert result["status"] == "ABSTAIN_WILSON_C_LANE"
    assert result["creutz_snapshot_reader"]["status"] == "ABSTAIN_C_LOOP_NUMERIC_CONVERSION"
    assert result["physical_score"] is None


def test_creutz_snapshot_reader_rejects_stale_summary_and_closed_split(tmp_path):
    envelope, receipt, hashes, snapshot, _measurement_bytes = _creutz_snapshot_fixture(
        tmp_path, summary_delta=0.01,
    )
    result = apply_wilson_creutz_snapshot_gate(
        _ready_state("operator", "numerical"), envelope, receipt,
        required_source_hashes=hashes, source_snapshot=snapshot,
    )
    assert result["status"] == "ABSTAIN_WILSON_C_LANE"
    assert result["creutz_snapshot_reader"]["status"] == "ABSTAIN_C_SUMMARY_MISMATCH"
    assert result["physical_score"] is None


def test_creutz_snapshot_reader_rejects_unmatched_bootstrap_seed(tmp_path):
    selected_seed = selected_protocol()["finite_T_Creutz"]["bootstrap_seed_base"]
    envelope, receipt, hashes, snapshot, _measurement_bytes = _creutz_snapshot_fixture(
        tmp_path, summary_seed_base=selected_seed + 1,
    )

    result = apply_wilson_creutz_snapshot_gate(
        _ready_state("operator", "numerical"), envelope, receipt,
        required_source_hashes=hashes, source_snapshot=snapshot,
    )

    assert result["status"] == "ABSTAIN_WILSON_C_LANE"
    assert result["creutz_snapshot_reader"]["status"] == "ABSTAIN_C_SUMMARY_RESAMPLING"
    assert result["physical_score"] is None


def test_creutz_snapshot_reader_rejects_coverage_image_outside_mbb_hull(tmp_path):
    envelope, receipt, hashes, snapshot, _measurement_bytes = _creutz_snapshot_fixture(
        tmp_path,
        coverage_mean_box=[["1/4", "1/4"], ["1/2", "1/2"],
                           ["1/2", "1/2"], ["2/5", "2/5"]],
    )

    result = apply_wilson_creutz_snapshot_gate(
        _ready_state("operator", "numerical"), envelope, receipt,
        required_source_hashes=hashes, source_snapshot=snapshot,
    )

    assert result["status"] == "ABSTAIN_WILSON_C_LANE"
    assert result["creutz_snapshot_reader"]["status"] == "ABSTAIN_C_COVERAGE_NOT_CONTAINED"
    assert result["physical_score"] is None

    probability_root = tmp_path / "probability-above-one"
    probability_root.mkdir()
    envelope, receipt, hashes, snapshot, _measurement_bytes = _creutz_snapshot_fixture(
        probability_root, coverage_probability="41/40",
    )
    result = apply_wilson_creutz_snapshot_gate(
        _ready_state("operator", "numerical"), envelope, receipt,
        required_source_hashes=hashes, source_snapshot=snapshot,
    )
    assert result["status"] == "ABSTAIN_WILSON_C_LANE"
    assert result["creutz_snapshot_reader"]["status"] == "ABSTAIN_C_COVERAGE_RECEIPT"
    assert result["physical_score"] is None

    closed_root = tmp_path / "closed"
    closed_root.mkdir()
    envelope, receipt, hashes, snapshot, _measurement_bytes = _creutz_snapshot_fixture(
        closed_root, split="C-calibration-validation-sealed",
    )
    state = _ready_state("operator", "numerical")
    result = apply_wilson_creutz_snapshot_gate(
        state, envelope, receipt,
        required_source_hashes=hashes, source_snapshot=snapshot,
    )
    assert result["status"] == "ABSTAIN_WILSON_C_LANE"
    assert state.status["statistical"] == "abstained"
    assert result["creutz_snapshot_reader"]["status"] == "ABSTAIN_C_CLOSED_SPLIT"
    assert result["physical_score"] is None


@pytest.mark.parametrize("failure", ["stale_claim", "stale_root", "same_identity"])
def test_creutz_snapshot_reader_rejects_unbound_coverage_review(tmp_path, failure):
    envelope, receipt, hashes, snapshot, _measurement_bytes = _creutz_snapshot_fixture(
        tmp_path, coverage_review_failure=failure,
    )

    result = apply_wilson_creutz_snapshot_gate(
        _ready_state("operator", "numerical"), envelope, receipt,
        required_source_hashes=hashes, source_snapshot=snapshot,
    )

    assert result["status"] == "ABSTAIN_WILSON_C_LANE"
    assert result["creutz_snapshot_reader"]["status"] == "ABSTAIN_C_COVERAGE_RECEIPT"
    assert result["physical_score"] is None


def test_creutz_lane_abstains_on_bad_precision_or_closed_split():
    envelope, receipt, summary, hashes = _creutz_fixture(halfwidth=0.021)
    state = _ready_state("operator", "numerical")
    result = apply_wilson_creutz_gate(
        state, envelope, receipt, summary, required_source_hashes=hashes,
        require_source_bytes=False,
    )
    assert result["status"] == "ABSTAIN_WILSON_C_LANE"
    assert state.status["statistical"] == "abstained"
    assert any("halfwidth" in reason for reason in result["reasons"])

    envelope, receipt, summary, hashes = _creutz_fixture()
    summary.update({"hull_lower": 0.09, "hull_upper": 0.1300000001, "halfwidth": 0.02})
    state = _ready_state("operator", "numerical")
    result = apply_wilson_creutz_gate(
        state, envelope, receipt, summary, required_source_hashes=hashes,
        require_source_bytes=False,
    )
    assert result["status"] == "ABSTAIN_WILSON_C_LANE"
    assert any("endpoint-derived" in reason or "0.02" in reason for reason in result["reasons"])

    envelope, receipt, summary, hashes = _creutz_fixture()
    summary["coverage_box_interval_dimensionless"] = {"lower": 0.5, "upper": -0.5}
    result = apply_wilson_creutz_gate(
        _ready_state("operator", "numerical"), envelope, receipt, summary,
        required_source_hashes=hashes, require_source_bytes=False,
    )
    assert result["status"] == "ABSTAIN_WILSON_C_LANE"
    assert any("J has reversed endpoints" in reason for reason in result["reasons"])

    envelope, receipt, summary, hashes = _creutz_fixture(split="C-sealed-confirmation")
    state = _ready_state("operator", "numerical")
    result = apply_wilson_creutz_gate(
        state, envelope, receipt, summary, required_source_hashes=hashes,
        require_source_bytes=False,
    )
    assert result["status"] == "ABSTAIN_WILSON_C_LANE"
    assert any("closed" in reason for reason in result["reasons"])


def test_force_lane_checks_28_systematic_cells_and_force_unit_budget():
    envelopes, receipt, summary, routes = _force_fixture()
    state = _ready_state("operator", "reference", "numerical")
    result = apply_wilson_force_gate(
        state, envelopes, receipt, summary,
        required_source_hashes_by_envelope=routes,
        require_source_bytes=False,
    )
    assert result["status"] == "DRAFT_PENDING_TASK_VALIDATION"
    assert state.status["statistical"] == "draft"
    assert len(result["envelope_results"]) == 6
    assert result["physical_score"] is None


def test_force_lane_requires_explicit_source_bytes_by_default():
    envelopes, receipt, summary, routes = _force_fixture()
    state = _ready_state("operator", "reference", "numerical")
    result = apply_wilson_force_gate(
        state, envelopes, receipt, summary,
        required_source_hashes_by_envelope=routes,
    )
    assert result["status"] == "ABSTAIN_WILSON_F_LANE"
    assert state.status["statistical"] == "abstained"
    assert any("source-byte verification requires" in reason for reason in result["reasons"])
    assert result["source_verification"]["denominator"]["planned"] == sum(
        len(route_hashes) for route_hashes in routes.values()
    )
    assert result["source_verification"]["denominator"]["abstained"] == sum(
        len(route_hashes) for route_hashes in routes.values()
    )


def test_force_lane_verifies_all_route_source_bytes_atomically(tmp_path):
    envelopes, receipt, routes, snapshots, _summary_bytes = _force_summary_snapshot_bundle(tmp_path)
    source_paths = {
        route: dict(snapshot.source_paths)
        for route, snapshot in snapshots.items()
    }
    read = read_force_summary_snapshots(snapshots, routes)
    assert read["status"] == "F_SUMMARY_READ_NOT_CERTIFIED"
    summary = read["summary"]
    state = _ready_state("operator", "reference", "numerical")
    result = apply_wilson_force_gate(
        state, envelopes, receipt, summary,
        required_source_hashes_by_envelope=routes,
        source_root=tmp_path,
        source_paths_by_envelope=source_paths,
    )
    assert result["status"] == "DRAFT_PENDING_TASK_VALIDATION"
    assert result["source_byte_identity_verified"] is True
    planned_sources = sum(len(route_hashes) for route_hashes in routes.values())
    assert result["source_verification"]["denominator"] == {
        "unit": "source_file", "planned": planned_sources, "valid": planned_sources,
        "failed": 0, "abstained": 0, "not_run": 0,
    }

    forged_summary = dict(summary)
    forged_summary["positive_force_scale_lower"] *= 0.5
    result = apply_wilson_force_gate(
        _ready_state("operator", "reference", "numerical"),
        envelopes, receipt, forged_summary,
        required_source_hashes_by_envelope=routes,
        source_snapshots_by_envelope=snapshots,
    )
    assert result["status"] == "ABSTAIN_WILSON_F_LANE"
    assert any("caller summary differs from the strict replay" in reason
               for reason in result["reasons"])

    assert json.loads(
        snapshots["force_interval"].read_bytes("observable_map")
    )["role"] == "force_interval"
    (tmp_path / "common.bin").write_bytes(b"changed after the force reader consumed its snapshots")
    result = apply_wilson_force_gate(
        _ready_state("operator", "reference", "numerical"),
        envelopes, receipt, summary,
        required_source_hashes_by_envelope=routes,
        source_snapshots_by_envelope=snapshots,
    )
    assert result["status"] == "DRAFT_PENDING_TASK_VALIDATION"
    assert result["source_verification"]["denominator"]["valid"] == planned_sources

    (tmp_path / "common.bin").write_bytes(b"tampered Wilson F receipt")
    state = _ready_state("operator", "reference", "numerical")
    result = apply_wilson_force_gate(
        state, envelopes, receipt, summary,
        required_source_hashes_by_envelope=routes,
        source_root=tmp_path,
        source_paths_by_envelope=source_paths,
    )
    assert result["status"] == "ABSTAIN_WILSON_F_LANE"
    assert any("estimator bridge source check failed" in reason
               for reason in result["reasons"])


def test_force_snapshot_reader_recomputes_qhx_and_rechecks_matrix_counts(tmp_path):
    raw_summary = _force_summary_input_v8()
    raw_summary["positive_force_scale_statistical_lower"] = 1.01
    raw_summary["positive_force_scale_statistical_lower_by_block_length"] = {"2": 1.02, "5": 1.03, "10": 1.01}
    envelopes, receipt, routes, snapshots, summary_bytes = _force_summary_snapshot_bundle(
        tmp_path, summary_override=raw_summary,
    )
    (tmp_path / "force-summary.json").write_bytes(b"changed after immutable capture")

    result = apply_wilson_force_snapshot_gate(
        _ready_state("operator", "reference", "numerical"),
        envelopes, receipt,
        required_source_hashes_by_envelope=routes,
        source_snapshots_by_envelope=snapshots,
    )

    assert result["status"] == "DRAFT_PENDING_TASK_VALIDATION"
    assert result["physical_score"] is None and result["certified"] is False
    reader = result["force_summary_reader"]
    assert reader["status"] == "F_SUMMARY_READ_NOT_CERTIFIED"
    assert reader["denominator"] == {
        "unit": "F force-summary route", "planned": 6,
        "valid": 6, "failed": 0, "abstained": 0,
    }
    assert reader["diagnostic"]["source_sha256"] == hashlib.sha256(summary_bytes).hexdigest()
    assert reader["diagnostic"]["analysis_source_sha256"]["core/numerics.py"] == hashlib.sha256(
        (Path(__file__).resolve().parents[1] / "core/numerics.py").read_bytes()
    ).hexdigest()
    assert reader["diagnostic"]["source_read_mode"] == "immutable_snapshot"
    assert reader["diagnostic"]["force_kernel_order"] == list(FORCE_Q_KERNEL_ORDER)
    assert reader["diagnostic"]["force_corner_order"] == list(FORCE_Q_CORNER_LABELS)
    parsed_summary = read_force_summary_snapshots(snapshots, routes)["summary"]
    bridge = reader["diagnostic"]["reference_force_bridge"]
    assert bridge["method"] == "paired_lcb_of_min_identity_stout_finite_T_force_minus_signed_bias_envelopes-v1"
    assert bridge["status"] == "COMPUTED_FROM_DECLARED_BOUNDS_NOT_COVERAGE_CERTIFIED"
    assert bridge["ground_force_lower_by_kernel"] == {
        "identity": bridge["positive_force_scale_lower"],
        "stout": bridge["positive_force_scale_lower"],
    }
    assert bridge["positive_force_scale_lower"] > parsed_summary["stout_force_interval_lower"]
    assert bridge["systematic_bias_interval_by_kernel"]["identity"][0] < 0
    assert bridge["systematic_bias_interval_by_kernel"]["identity"][1] > 0
    assert bridge["positive_force_scale_lower"] < bridge["statistical_min_lower"]
    estimator_bridge = parsed_summary["estimator_bridge"]
    assert estimator_bridge["status"] == "SOURCE_BOUND_BRANCH_ARITHMETIC_REPLAYED_NOT_COVERAGE_CERTIFIED"
    for kernel in FORCE_Q_KERNEL_ORDER:
        assert estimator_bridge["derived_radius_model_bounds_by_kernel"][kernel] == {
            "2": pytest.approx(0.004), "3": pytest.approx(0.004),
        }
        assert estimator_bridge["derived_force_difference_intervals_by_kernel"][kernel] == [
            "-1/125", "1/125",
        ]
        assert estimator_bridge["derived_model_bounds_by_kernel"][kernel] == pytest.approx(0.008)
        assert estimator_bridge["additional_model_remainder_bounds_by_kernel"][kernel] == pytest.approx(
            0.001
        )
        assert estimator_bridge["derived_total_non_qhx_model_bounds_by_kernel"][kernel] <= (
            math.nextafter(0.009, math.inf)
        )
        assert estimator_bridge["declared_model_bounds_by_kernel"][kernel] >= estimator_bridge[
            "derived_total_non_qhx_model_bounds_by_kernel"
        ][kernel]
    bridge_source = reader["diagnostic"]["estimator_bridge_reader"]
    assert bridge_source["status"] == "SOURCE_BOUND_REPLAYED_REVIEW_CLAIM_NOT_AUTHENTICATED"
    assert bridge_source["denominator"] == {
        "unit": "estimator-bridge source file", "planned": 13,
        "valid": 13, "failed": 0, "abstained": 0,
    }
    assert bridge_source["non_qhx_model_remainder"][
        "additional_model_remainder_exact_by_kernel"
    ] == {
        FORCE_Q_KERNEL_ORDER[0]: "1/1000",
        "identity": "1/1000",
    }
    assert bridge_source["matched_matrix_contract"]["operator_order"] == list(KERNELS)
    assert bridge_source["matched_matrix_contract"]["beta_exact"] == "6"
    assert bridge_source["matched_matrix_contract"]["spatial_extents"] == [16, 16, 16]
    assert bridge_source["matched_matrix_contract"]["observed_nt16"]["configuration_count"] == 8
    assert bridge_source["matched_matrix_contract"]["observed_nt32"]["configuration_count"] == 8
    assert bridge_source["matched_matrix_contract"]["observed_nt16"]["correlator_shape"] == [8, 2, 7, 3, 3, 2]
    coverage = bridge_source["per_nt_spectral_coverage"]
    assert coverage["nt16"]["denominator"] == {
        "unit": "planned configuration ID", "planned": 8,
        "valid": 8, "failed": 0, "abstained": 0,
    }
    assert coverage["nt32"]["denominator"] == {
        "unit": "planned configuration ID", "planned": 8,
        "valid": 8, "failed": 0, "abstained": 0,
    }
    assert set(coverage["alpha_sum_by_cell"].values()) == {"1/2240"}
    assert coverage["spectral_claim_sha256"] == _spectral_claim_sha256(parsed_summary)
    assert coverage["joint_coverage_certified"] is False
    over_budget = dict(coverage["nt16"])
    over_budget["alpha_by_cell"] = dict(over_budget["alpha_by_cell"])
    over_budget["alpha_by_cell"][next(iter(over_budget["alpha_by_cell"]))] = "1/1000"
    with pytest.raises(ValueError, match="exceed 1/2240"):
        _combined_nt_alpha_by_cell(over_budget, coverage["nt32"])
    assert bridge_source["certified"] is False
    matrix_snapshot = snapshots["spectral_model_truncation"]
    matrix_receipt = json.loads(matrix_snapshot.read_bytes("matched_matrix_receipt"))
    frozen_plan = _parse_frozen_configuration_plan(
        matrix_snapshot.read_bytes("frozen_plan"),
        expected_split_id=envelopes["q_excited"]["chain"]["split_id"],
    )
    _, matrix_observed = _parse_matched_matrix_receipt(
        matrix_snapshot.read_bytes("matched_matrix_receipt"),
        routes["spectral_model_truncation"],
        expected_split_id=envelopes["q_excited"]["chain"]["split_id"],
        nt16_matrix_payload=matrix_snapshot.read_bytes("nt16_matrix_data"),
        nt32_matrix_payload=matrix_snapshot.read_bytes("nt32_matrix_data"),
    )
    with pytest.raises(ValueError, match="not bound to its captured matrix/support"):
        _parse_nt_spectral_coverage_receipt(
            matrix_snapshot.read_bytes("nt16_spectral_coverage_receipt"), nt=16,
            receipt_sha256=routes["spectral_model_truncation"]["matched_matrix_receipt"],
            matrix_receipt=matrix_receipt, matrix_observed=matrix_observed["nt16"],
            matrix_data_sha256=routes["spectral_model_truncation"]["nt16_matrix_data"],
            fit_support_sha256=routes["spectral_model_truncation"]["gevp_receipt"],
            proof_sha256=routes["spectral_model_truncation"]["nt16_coverage_proof"],
            spectral_claim_sha256="0" * 64,
            frozen_plan=frozen_plan,
        )
    nt16_coverage = json.loads(matrix_snapshot.read_bytes("nt16_spectral_coverage_receipt"))
    nt16_coverage["planned_configuration_ids"] = (
        nt16_coverage["valid_configuration_ids"][:-1]
    )
    nt16_coverage["failed_configuration_ids"] = []
    with pytest.raises(ValueError, match="planned IDs differ from the independently pinned frozen plan"):
        _parse_nt_spectral_coverage_receipt(
            json.dumps(nt16_coverage).encode(), nt=16,
            receipt_sha256=routes["spectral_model_truncation"]["matched_matrix_receipt"],
            matrix_receipt=matrix_receipt, matrix_observed=matrix_observed["nt16"],
            matrix_data_sha256=routes["spectral_model_truncation"]["nt16_matrix_data"],
            fit_support_sha256=routes["spectral_model_truncation"]["gevp_receipt"],
            proof_sha256=routes["spectral_model_truncation"]["nt16_coverage_proof"],
            spectral_claim_sha256=coverage["spectral_claim_sha256"],
            frozen_plan=frozen_plan,
        )
    nt16_coverage = json.loads(matrix_snapshot.read_bytes("nt16_spectral_coverage_receipt"))
    missing_id = max(nt16_coverage["valid_configuration_ids"]) + 1
    nt16_coverage["planned_configuration_ids"] = (
        nt16_coverage["valid_configuration_ids"] + [missing_id]
    )
    nt16_coverage["failed_configuration_ids"] = [missing_id]
    missing_plan = dict(frozen_plan)
    missing_plan["nt16"] = dict(frozen_plan["nt16"])
    missing_plan["nt16"]["planned_configuration_ids"] = list(
        nt16_coverage["planned_configuration_ids"]
    )
    with pytest.raises(ValueError, match="missingness completion-support proof"):
        _parse_nt_spectral_coverage_receipt(
            json.dumps(nt16_coverage).encode(), nt=16,
            receipt_sha256=routes["spectral_model_truncation"]["matched_matrix_receipt"],
            matrix_receipt=matrix_receipt, matrix_observed=matrix_observed["nt16"],
            matrix_data_sha256=routes["spectral_model_truncation"]["nt16_matrix_data"],
            fit_support_sha256=routes["spectral_model_truncation"]["gevp_receipt"],
            proof_sha256=routes["spectral_model_truncation"]["nt16_coverage_proof"],
            spectral_claim_sha256=coverage["spectral_claim_sha256"],
            frozen_plan=missing_plan,
        )
    matrix_receipt["nt16_configuration_count"] += 1
    with pytest.raises(ValueError, match="count or ordered configuration-ID hash"):
        _parse_matched_matrix_receipt(
            json.dumps(matrix_receipt).encode(), routes["spectral_model_truncation"],
            expected_split_id=envelopes["q_excited"]["chain"]["split_id"],
            nt16_matrix_payload=matrix_snapshot.read_bytes("nt16_matrix_data"),
            nt32_matrix_payload=matrix_snapshot.read_bytes("nt32_matrix_data"),
        )
    matrix_receipt_bytes = matrix_snapshot.read_bytes("matched_matrix_receipt")
    hashes = routes["spectral_model_truncation"]
    split_id = envelopes["q_excited"]["chain"]["split_id"]

    def replace_npz_member(payload, member, value):
        with np.load(BytesIO(payload), allow_pickle=False) as archive:
            arrays = {name: np.asarray(archive[name]) for name in archive.files}
        arrays[member] = np.asarray(value)
        buffer = BytesIO()
        np.savez(buffer, **arrays)
        return buffer.getvalue()

    nt16_payload = matrix_snapshot.read_bytes("nt16_matrix_data")
    for member, value, reason in (
        ("beta_exact", "5", "embedded beta_exact"),
        ("spatial_extents", [16, 16, 32], "embedded spatial_extents"),
        ("spatial_boundary", "open", "embedded spatial_boundary"),
        ("temporal_boundary", "open", "embedded temporal_boundary"),
        ("normalization_id", "other-normalization", "embedded normalization_id"),
    ):
        with pytest.raises(ValueError, match=reason):
            _parse_matched_matrix_receipt(
                matrix_receipt_bytes, hashes, expected_split_id=split_id,
                nt16_matrix_payload=replace_npz_member(nt16_payload, member, value),
                nt32_matrix_payload=matrix_snapshot.read_bytes("nt32_matrix_data"),
            )
    bad_contract = json.loads(matrix_receipt_bytes)
    bad_contract["beta_exact"] = "5"
    with pytest.raises(ValueError, match="beta_exact must be canonical"):
        _parse_matched_matrix_receipt(
            json.dumps(bad_contract).encode(), hashes, expected_split_id=split_id,
            nt16_matrix_payload=nt16_payload,
            nt32_matrix_payload=matrix_snapshot.read_bytes("nt32_matrix_data"),
        )
    components = reader["diagnostic"]["q_h_x_force_unit_bounds"]
    assert components["excited_state_force"] == 0.004
    assert components["finite_T_thermal"] == 0.004
    assert components["mixed"] == 0.002
    assert reader["diagnostic"]["comparison_diagnostic"]["force_corner_count"] == 8
    assert reader["diagnostic"]["primary_force_kernel"] == "spatial_stout_rho0.10_n5"
    assert reader["diagnostic"]["force_budget_recalculation"] == {
        "component_gates_pass": True, "model_gate_pass": True,
        "statistical_gate_pass": True, "total_gate_pass": True,
    }
    assert reader["diagnostic"]["text_flow"]
    q_reader = result["spectral_q_reader"]
    assert q_reader["status"] == "Q_BOUND_DERIVED_NOT_CERTIFIED"
    assert q_reader["fit_variant_denominator"] == {
        "unit": "prespecified_GEVP_fit_variant", "planned": 36,
        "valid": 36, "failed": 0, "abstained": 0,
    }
    assert q_reader["selected_q_cell_denominator"]["valid"] == 8
    assert q_reader["force_qhx_corner_order"] == list(FORCE_Q_KERNEL_ORDER)
    assert q_reader["force_qhx_corner_labels"] == list(FORCE_Q_CORNER_LABELS)
    assert result["spectral_q_reconciliation"] == {
        "status": "Q_FORCE_CORNERS_RECONCILED",
        "kernel_order": list(FORCE_Q_KERNEL_ORDER),
        "corner_denominator": {
            "unit": "selected_spectral_q_force_corner", "planned": 8,
            "valid": 8, "failed": 0, "abstained": 0,
        },
        "reasons": [], "certified": False, "physical_score": None,
    }
    assert result["source_verification"]["denominator"] == {
        "unit": "source_file", "planned": sum(len(route_hashes) for route_hashes in routes.values()),
        "valid": sum(len(route_hashes) for route_hashes in routes.values()),
        "failed": 0, "abstained": 0, "not_run": 0,
    }


def test_force_snapshot_gate_rejects_route_snapshots_from_different_roots(tmp_path):
    envelopes, receipt, routes, snapshots, _summary_bytes = _force_summary_snapshot_bundle(tmp_path)
    snapshots["q_excited"] = replace(
        snapshots["q_excited"], root=str(tmp_path / "second-package-root"),
    )

    result = apply_wilson_force_snapshot_gate(
        _ready_state("operator", "reference", "numerical"),
        envelopes, receipt,
        required_source_hashes_by_envelope=routes,
        source_snapshots_by_envelope=snapshots,
    )

    assert result["status"] == "ABSTAIN_WILSON_F_SOURCE_ROOT"
    assert result["source_verification"]["root_binding"] == {
        "status": "different_roots", "root_count": 2, "roots_disclosed": False,
    }
    assert result["source_verification"]["denominator"] == {
        "unit": "package_root", "planned": 1, "valid": 0,
        "failed": 1, "abstained": 0, "not_run": 0,
    }
    assert result["physical_score"] is None


def test_force_snapshot_gate_rejects_q_corners_below_same_snapshot_spectral_bound(tmp_path):
    summary = _force_summary_input_v8()
    summary["qhx_corner_bounds"]["q"] = [[0.0] * 4 for _ in range(2)]
    envelopes, receipt, routes, snapshots, _summary_bytes = _force_summary_snapshot_bundle(
        tmp_path, summary_override=summary, overlap_ratio=1e-18,
    )
    state = _ready_state("operator", "reference", "numerical")
    result = apply_wilson_force_snapshot_gate(
        state, envelopes, receipt,
        required_source_hashes_by_envelope=routes,
        source_snapshots_by_envelope=snapshots,
    )

    assert result["status"] == "ABSTAIN_WILSON_F_LANE"
    assert state.status["statistical"] == "abstained"
    assert result["spectral_q_reader"]["status"] == "Q_BOUND_DERIVED_NOT_CERTIFIED"
    reconciliation = result["spectral_q_reconciliation"]
    assert reconciliation["status"] == "ABSTAIN_Q_BELOW_SPECTRAL_BOUND"
    assert reconciliation["corner_denominator"] == {
        "unit": "selected_spectral_q_force_corner", "planned": 8,
        "valid": 0, "failed": 8, "abstained": 0,
    }
    assert any("below the captured spectral q upper bound" in reason
               for reason in reconciliation["reasons"])


def test_force_snapshot_gate_rejects_fit_branch_radius_mismatch(tmp_path):
    summary = _force_summary_input_v8()
    rows = summary["estimator_bridge"]["branch_residuals_by_kernel"][FORCE_Q_KERNEL_ORDER[0]]
    radius2 = next(row for row in rows if row["R"] == 2)
    radius3 = next(row for row in rows if row["R"] == 3)
    radius2["R"], radius3["R"] = radius3["R"], radius2["R"]
    envelopes, receipt, routes, snapshots, _ = _force_summary_snapshot_bundle(
        tmp_path, summary_override=summary,
    )
    result = apply_wilson_force_snapshot_gate(
        _ready_state("operator", "reference", "numerical"), envelopes, receipt,
        required_source_hashes_by_envelope=routes,
        source_snapshots_by_envelope=snapshots,
    )

    assert result["status"] == "ABSTAIN_WILSON_F_LANE"
    bridge = result["force_summary_reader"]["estimator_bridge_reader"]
    assert bridge["status"] == "ABSTAIN_F_ESTIMATOR_BRIDGE_BRANCHES"
    assert "R labels do not match" in bridge["reason"]
    assert result["physical_score"] is None
    assert result["physical_score"] is None and result["certified"] is False


def test_force_snapshot_reader_rejects_reversed_kernel_or_corner_order(tmp_path):
    base_summary = _force_summary_input_v8()
    base_summary["qhx_corner_bounds"]["q"] = [
        [0.001, 0.002, 0.003, 0.004] for _ in range(2)
    ]
    for index, field in enumerate(("force_kernel_order", "force_corner_order")):
        case_dir = tmp_path / str(index)
        case_dir.mkdir()
        summary = dict(base_summary)
        summary[field] = list(reversed(base_summary[field]))
        envelopes, receipt, routes, snapshots, _ = _force_summary_snapshot_bundle(
            case_dir, summary_override=summary,
        )
        state = _ready_state("operator", "reference", "numerical")
        result = apply_wilson_force_snapshot_gate(
            state, envelopes, receipt,
            required_source_hashes_by_envelope=routes,
            source_snapshots_by_envelope=snapshots,
        )

        assert result["force_summary_reader"]["status"] == "ABSTAIN_F_SUMMARY_CONTENT"
        assert field in result["force_summary_reader"]["reason"]
        assert result["force_summary_reader"]["denominator"] == {
            "unit": "F force-summary route", "planned": 6,
            "valid": 6, "failed": 0, "abstained": 0,
        }
        assert result["force_summary_reader"]["bundle_denominator"] == {
            "unit": "shared force-summary bundle", "planned": 1,
            "valid": 0, "failed": 1, "abstained": 0,
        }
        assert result["spectral_q_reconciliation"]["corner_denominator"] == {
            "unit": "selected_spectral_q_force_corner", "planned": 8,
            "valid": 0, "failed": 0, "abstained": 8,
        }
        assert state.status["statistical"] == "abstained"


@pytest.mark.parametrize(
    ("field", "value", "reason_fragment"),
    [
        ("stout_force_interval_lower", 0.0, "stout_force_interval_lower"),
        ("positive_force_scale_statistical_lower", 0.96, "minimum endpoint"),
        ("positive_force_scale_statistical_lower_by_block_length", {"2": 0.95, "10": 0.96}, "L=2,5,10"),
        ("positive_force_scale_statistical_lower", 0.0,
         "positive_force_scale_statistical_lower"),
        ("statistical_halfwidth", 0.0, "maximum endpoint deviation"),
        ("model_truncation_bound", 0.008, "understates the total non-q/h/x remainder"),
        ("identity_model_truncation_bound", 0.008, "understates the total non-q/h/x remainder"),
    ],
)
def test_force_summary_v8_rejects_nonpositive_or_inconsistent_stout_interval(
    tmp_path, field, value, reason_fragment,
):
    base = _force_summary_input_v8()
    if field == "statistical_halfwidth":
        # The absolute 1e-10 tolerance used to accept zero against a true
        # 1e-13 halfwidth here, despite that interval exceeding the 5% gate.
        base.update({
            "stout_force_estimate": 1e-12,
            "stout_force_interval_lower": 0.9e-12,
            "stout_force_interval_upper": 1.1e-12,
            "positive_force_scale_statistical_lower": 0.8e-12,
            "positive_force_scale_statistical_lower_by_block_length": dict.fromkeys(("2", "5", "10"), 0.8e-12),
            "model_truncation_bound": 0.0,
            "identity_model_truncation_bound": 0.0,
            "qhx_corner_bounds": {
                "q": [[0.0] * 4 for _ in range(2)],
                "h": [[0.0] * 4 for _ in range(2)],
                "x": [[0.0] * 4 for _ in range(2)],
            },
        })
    base[field] = value
    case_dir = tmp_path / field
    case_dir.mkdir()
    envelopes, receipt, routes, snapshots, _ = _force_summary_snapshot_bundle(
        case_dir, summary_override=base,
    )
    state = _ready_state("operator", "reference", "numerical")
    result = apply_wilson_force_snapshot_gate(
        state, envelopes, receipt,
        required_source_hashes_by_envelope=routes,
        source_snapshots_by_envelope=snapshots,
    )
    reader = result["force_summary_reader"]
    assert reader["status"] == "ABSTAIN_F_SUMMARY_CONTENT"
    assert reason_fragment in reader["reason"]
    assert state.status["statistical"] == "abstained"
    assert result["physical_score"] is None and result["certified"] is False


def test_force_summary_reader_rejects_v7_without_source_bound_additional_remainder():
    legacy = _force_summary_input_v8()
    legacy["schema"] = "wilson-f-force-summary-input-v7-source-bound-estimator-bridge"
    payload = json.dumps(legacy, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
    with pytest.raises(
        ValueError,
        match="v7 force summary has no source-bound additional non-q/h/x remainder",
    ):
        _parse_summary_bytes(payload, hashlib.sha256(payload).hexdigest())


def test_force_snapshot_reader_rejects_mismatched_summary_routes_and_bad_qhx(tmp_path):
    envelopes, receipt, routes, snapshots, _summary_bytes = _force_summary_snapshot_bundle(tmp_path)
    routes["q_excited"]["force_summary"] = H[50]
    state = _ready_state("operator", "reference", "numerical")
    result = apply_wilson_force_snapshot_gate(
        state, envelopes, receipt,
        required_source_hashes_by_envelope=routes,
        source_snapshots_by_envelope=snapshots,
    )
    assert result["status"] == "ABSTAIN_WILSON_F_LANE"
    assert state.status["statistical"] == "abstained"
    assert result["force_summary_reader"]["status"] == "ABSTAIN_F_SUMMARY_SOURCE"
    assert result["physical_score"] is None

    bad_root = tmp_path / "bad"
    bad_root.mkdir()
    bad_summary = _force_summary_input_v8()
    bad_summary["qhx_corner_bounds"]["q"] = None
    envelopes, receipt, routes, snapshots, _summary_bytes = _force_summary_snapshot_bundle(
        bad_root, summary_override=bad_summary,
    )
    state = _ready_state("operator", "reference", "numerical")
    result = apply_wilson_force_snapshot_gate(
        state, envelopes, receipt,
        required_source_hashes_by_envelope=routes,
        source_snapshots_by_envelope=snapshots,
    )
    assert result["status"] == "ABSTAIN_WILSON_F_LANE"
    assert state.status["statistical"] == "abstained"
    assert result["force_summary_reader"]["status"] == "ABSTAIN_F_SUMMARY_CONTENT"
    assert "q/h/x/reference bridge inputs are invalid" in result["force_summary_reader"]["reason"]
    assert result["physical_score"] is None


def test_force_lane_abstains_without_positive_force_scale_or_with_overbudget_bounds():
    envelopes, receipt, summary, routes = _force_fixture()
    summary["positive_force_scale_lower"] = 0.0
    state = _ready_state("operator", "reference", "numerical")
    result = apply_wilson_force_gate(
        state, envelopes, receipt, summary,
        required_source_hashes_by_envelope=routes,
        require_source_bytes=False,
    )
    assert result["status"] == "ABSTAIN_WILSON_F_LANE"
    assert any("does not equal the replayed bridge" in reason for reason in result["reasons"])

    envelopes, receipt, summary, routes = _force_fixture()
    summary["invalid_force_scale_draws"] = 101
    summary["invalid_force_scale_draws_by_block_length"]["2"] = 101
    result = apply_wilson_force_gate(
        _ready_state("operator", "reference", "numerical"),
        envelopes, receipt, summary,
        required_source_hashes_by_envelope=routes,
        require_source_bytes=False,
    )
    assert result["status"] == "ABSTAIN_WILSON_F_LANE"
    assert any("L=2 disagree with its receipt denominator" in reason
               for reason in result["reasons"])

    envelopes, receipt, summary, routes = _force_fixture()
    summary["invalid_force_interval_draws"] = 101
    summary["invalid_force_interval_draws_by_block_length"]["2"] = 101
    result = apply_wilson_force_gate(
        _ready_state("operator", "reference", "numerical"),
        envelopes, receipt, summary,
        required_source_hashes_by_envelope=routes,
        require_source_bytes=False,
    )
    assert result["status"] == "ABSTAIN_WILSON_F_LANE"
    assert any("force interval invalid draws for L=2 disagree" in reason
               for reason in result["reasons"])

    envelopes, receipt, summary, routes = _force_fixture()
    summary["force_component_bounds"]["finite_T_thermal"] = 0.02
    summary["systematic_total_bound"] = 0.04
    summary["total_linear_bound"] = 0.07
    state = _ready_state("operator", "reference", "numerical")
    result = apply_wilson_force_gate(
        state, envelopes, receipt, summary,
        required_source_hashes_by_envelope=routes,
        require_source_bytes=False,
    )
    assert result["status"] == "ABSTAIN_WILSON_F_LANE"
    assert any("finite_T_thermal" in reason for reason in result["reasons"])

def test_force_lane_requires_complete_GEVP_thermal_denominators_and_separate_runstate():
    envelopes, receipt, summary, routes = _force_fixture()
    bad = run_receipt(
        receipt["scenario"],
        {
            **receipt["denominators"],
            "gevp_fit_variants": denominator("3x3 GEVP fit variant", planned=36, valid=35, failed=0, abstained=0),
        },
        artifact_hashes=receipt["artifact_hashes"], text_flow=receipt["text_flow"],
        reason_rows=[{
            "unit": "gevp_fit_variants", "state": "not_run", "count": 1,
            "reason": "one planned GEVP variant is missing",
        }],
    )
    state = _ready_state("operator", "reference", "numerical")
    result = apply_wilson_force_gate(
        state, envelopes, bad, summary,
        required_source_hashes_by_envelope=routes,
        require_source_bytes=False,
    )
    assert result["status"] == "ABSTAIN_WILSON_F_LANE"
    assert any("gevp_fit_variants" in reason for reason in result["reasons"])

    envelopes, receipt, summary, routes = _force_fixture()
    state = _ready_state("operator", "reference", "numerical")
    result = apply_wilson_force_gate(
        state, envelopes, receipt, summary,
        required_source_hashes_by_envelope=routes,
        require_source_bytes=False,
    )
    assert result["status"] == "DRAFT_PENDING_TASK_VALIDATION"
