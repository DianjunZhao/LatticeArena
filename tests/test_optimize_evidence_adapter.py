"""CPU-only contracts for Optimize task evidence adapters."""
from __future__ import annotations

import base64
import hashlib
from io import BytesIO
import json
from pathlib import Path

import numpy as np

from core.evidence import evidence_envelope
from core.receipts import denominator, run_receipt, scenario_spec
from core.source_integrity import capture_source_snapshot
from core.state import RunState
from tasks.optimize_gaussian.bounded_block_risk import ARMS, TIMES
from tasks.optimize_gaussian.evidence_adapter import (
    _D06_ROUTES,
    _read_d04_gof_calibration_receipt,
    apply_optimize_bounded_block_risk_gate,
    apply_optimize_d04_reference_gate,
    apply_optimize_d11_operator_gate,
    bounded_risk_map_sha256,
    d04_reference_map_sha256,
    d11_operator_map_sha256,
    summary_content_sha256,
)
from tasks.optimize_gaussian.d11_runtime_arithmetic_contract import (
    FULL_RANGE_SCOPE,
    RHS_LAYOUT_SCHEMA,
    SCALED_OUTPUT_REPRESENTATION,
    SCALED_RANGE_SCHEMA,
    SCALED_RHS_POLICY,
    d11_runtime_dag_sha256,
    d11_runtime_claim_sha256,
    PROOF_SCHEMA as D11_PROOF_SCHEMA,
    REVIEW_SCHEMA as D11_REVIEW_SCHEMA,
    REVIEW_SCOPE as D11_REVIEW_SCOPE,
)
from tasks.optimize_gaussian.source_reader import (
    SCHEMA as D06_SCORE_SCHEMA,
    apply_bounded_block_risk_snapshot_gate as _raw_apply_d06_snapshot_gate,
)


H = [f"{i:064x}" for i in range(1, 40)]
D06_SEED_PLAN_SHA256 = H[29]
D06_RUN_SPEC_BYTES = json.dumps({
    "schema": "optimize-d06-run-spec-v1",
    "split_id": "D06-calibration-open",
    "planned_block_ids": list(range(200, 2200)),
    "arm_order": list(ARMS),
    "times": list(TIMES),
    "block_length_configurations": 5,
    "comparison_family": [
        "trainable_W_vs_same_budget_SLSQP",
        "trainable_W_vs_fixed_degree4_Chebyshev",
    ],
    "seed_plan_sha256": D06_SEED_PLAN_SHA256,
}, sort_keys=True, separators=(",", ":")).encode()
D06_RUN_SPEC_SHA256 = hashlib.sha256(D06_RUN_SPEC_BYTES).hexdigest()


def _apply_d06_snapshot_gate(*args, expected_run_spec_sha256=D06_RUN_SPEC_SHA256, **kwargs):
    return _raw_apply_d06_snapshot_gate(
        *args, expected_run_spec_sha256=expected_run_spec_sha256, **kwargs,
    )


def _review(receipt):
    return {
        "status": "reviewed", "receipt_sha256": receipt,
        "scope_sha256": H[20], "reviewer_role_claim": "independent",
        "independence_claim_sha256": H[21],
    }


def _receipt(name, denominators):
    return run_receipt(
        scenario_spec(name, "planned CPU adapter contract unit", "synthetic schema fixture"),
        denominators,
        artifact_hashes={"fixture": H[22]},
        text_flow="frozen source/map -> task adapter -> shared metadata gate -> draft or abstain",
    )


def _d04_fixture(*, p_value=0.02):
    hashes = {
        "manifest": H[0],
        "correlator_receipt": H[1],
        "fit_map": d04_reference_map_sha256(),
        "fit_diagnostics": H[2],
        "reference_summary": H[3],
        "dependence_receipt": H[4],
        "gof_calibration_receipt": H[13],
        "gof_calibration_sample": H[14],
        "gof_coverage_receipt": H[15],
        "gof_independence_receipt": H[16],
        "review_receipt": H[5],
        "authorization_receipt": H[6],
    }
    envelope = evidence_envelope(
        "optimize_gaussian", "d04_e_chain_reference",
        chain={
            "chain_id": "independent-E-reference-chain",
            "split_id": "E-reference",
            "state_unit": "saved gauge configuration",
            "manifest_sha256": hashes["manifest"],
        },
        observable={
            "map_id": "optimize-d04-joint-reference-v1",
            "map_sha256": hashes["fit_map"],
            "support": {"lower": 0.0, "upper": 0.8, "unit": "a_t m_pi"},
        },
        method={
            "name": "candidate_blind_joint_PP_A4P_two_state_fit",
            "version": "selected-d04-v1",
            "assumptions": ["shared PP/A4P states and frozen fit windows"],
        },
        dependence={
            "mode": "markov", "assumptions": ["exact saved E-chain is homogeneous"],
            "gamma_ps_lower": 0.2, "tv_bound_after_burn_in": 0.001,
            "burn_in": {"unit": "saved gauge configuration", "count": 8},
        },
        confidence={
            "family_id": "optimize-gaussian/D04-reference-fit",
            "alpha_total": 0.05, "alpha_allocated": 0.05, "family_size": 1,
        },
        source_hashes=hashes, review=_review(hashes["review_receipt"]),
    )
    receipt = _receipt(
        "optimize-d04-reference",
        {"reference_fit_variants": denominator(
            "joint PP/A4P fit variant", planned=6, valid=6,
        )},
    )
    summary = {
        "reference_mass": 0.31,
        "reference_mass_error": 0.001,
        "relative_mass_error_max": 0.01,
        "gof_calibration_id": "synthetic-d04-gof-calibration-fixture-v1",
        "gof_calibration_receipt_sha256": hashes["gof_calibration_receipt"],
        "gof_p_intervals": [
            {
                "fit_id": f"tmin{tmin}_nstates{nstates}",
                "p_lower": p_value,
                "p_upper": min(1.0, p_value + 0.01),
            }
            for tmin in (2, 3, 4) for nstates in (2, 3)
        ],
        "max_channel_or_window_shift_paired_se": 1.5,
        "fit_variants": 6,
        "boundary_hit_count": 0,
    }
    summary["summary_content_sha256"] = summary_content_sha256(summary)
    return envelope, receipt, summary, hashes


D11_RHS_SHAPE = [4, 4, 4, 3, 1]
D11_RHS_AXES = ["z", "y", "x", "color", "rhs"]


def _d11_runtime_documents(source_root_hashes=None, *, rhs_layout_sha256=None):
    source_root_hashes = source_root_hashes or {
        "link_manifest": H[7], "operator_map": d11_operator_map_sha256(),
        "kernel_source": H[9], "su3_receipt": H[10], "rhs_layout": H[13],
    }
    proof_hash = lambda value: hashlib.sha256(value).hexdigest()
    proof_payloads = {
        "coverage": b"synthetic all-finite-RHS coverage proof",
        "dag": b"synthetic ordered DAG proof",
        "operator_relation": b"synthetic canonical-to-executed operator relation proof",
        "local": {"apply": b"synthetic apply local roundoff proof"},
        "range": {"apply": b"synthetic apply range proof"},
        "reviewed": b"synthetic reviewed total-bound proof",
        "dispatch_binary": b"synthetic binary proof bytes",
        "dispatch_kernel": b"synthetic kernel proof bytes",
        "runtime_config": b"synthetic runtime config proof bytes",
        "compiler_flags": b"synthetic compiler flags proof bytes",
    }
    proof_bundle = {
        "schema": D11_PROOF_SCHEMA,
        "coverage_proof_b64": base64.b64encode(proof_payloads["coverage"]).decode(),
        "dag_proof_b64": base64.b64encode(proof_payloads["dag"]).decode(),
        "node_local_bounds_b64": {
            name: base64.b64encode(value).decode()
            for name, value in proof_payloads["local"].items()
        },
        "node_ranges_b64": {
            name: base64.b64encode(value).decode()
            for name, value in proof_payloads["range"].items()
        },
        "operator_relation_b64": base64.b64encode(
            proof_payloads["operator_relation"]
        ).decode(),
        "reviewed_bound_b64": base64.b64encode(proof_payloads["reviewed"]).decode(),
        "dispatch_binary_b64": base64.b64encode(proof_payloads["dispatch_binary"]).decode(),
        "dispatch_kernel_b64": base64.b64encode(proof_payloads["dispatch_kernel"]).decode(),
        "runtime_config_b64": base64.b64encode(proof_payloads["runtime_config"]).decode(),
        "compiler_flags_b64": base64.b64encode(proof_payloads["compiler_flags"]).decode(),
    }
    proof_bundle_bytes = _canonical_json_bytes(proof_bundle)
    proof_bundle_hash = proof_hash(proof_bundle_bytes)
    dispatch = {
        "id": "synthetic-cpu-reference-v1",
        "binary_sha256": proof_hash(proof_payloads["dispatch_binary"]),
        "kernel_sha256": proof_hash(proof_payloads["dispatch_kernel"]),
        "runtime_config_sha256": proof_hash(proof_payloads["runtime_config"]),
        "compiler": "reference", "compiler_version": "1",
        "compiler_flags_sha256": proof_hash(proof_payloads["compiler_flags"]),
        "architecture": "cpu",
    }
    dispatch_hash = hashlib.sha256(json.dumps(
        dispatch, sort_keys=True, separators=(",", ":"), ensure_ascii=False,
    ).encode()).hexdigest()
    dag = {
        "sha256": "0" * 64,
        "output_node": "apply",
        "proof_receipt_sha256": proof_hash(proof_payloads["dag"]),
        "nodes": [{
            "name": "apply", "parents": ["rhs"],
            "edge_operator_norms": {"rhs": "1"},
            "local_roundoff_bound_exact": "1/100",
            "local_bound_receipt_sha256": proof_hash(proof_payloads["local"]["apply"]),
            "component_abs_upper_bound_exact": "4",
            "range_receipt_sha256": proof_hash(proof_payloads["range"]["apply"]),
        }],
    }
    dag["sha256"] = d11_runtime_dag_sha256(dag)
    runtime_receipt = {
        "schema": SCALED_RANGE_SCHEMA,
        "implementation": "degree4_chebyshev",
        "input_domain": {
            "scope": FULL_RANGE_SCOPE, "dtype": "complex128",
            "shape": D11_RHS_SHAPE, "zero_components_allowed": True,
            "rhs_layout_sha256": rhs_layout_sha256 or source_root_hashes["rhs_layout"],
            "subnormal_components_allowed": True,
            "norm_definition": (
                "all finite binary64 real components, including zeros and subnormals; "
                "exact encoded RHS is the target input"
            ),
            "coverage_proof_sha256": proof_hash(proof_payloads["coverage"]),
        },
        "output_representation": SCALED_OUTPUT_REPRESENTATION,
        "dispatch": dispatch,
        "arithmetic": {
            "rounding_mode": "roundTiesToEven", "fma_policy": "disabled",
            "reduction_order": "fixed left-to-right", "division_path": "binary64 divide",
            "ftz": False, "daz": False, "underflow_bound_included": True,
            "scaling_policy": SCALED_RHS_POLICY,
            "reassociation_policy": "fixed instruction order",
        },
        "dag": dag,
        "error_claim": {
            "reported_total_error_bound_exact": "1",
            "executed_exact_operator_sha256": dag["sha256"],
            "canonical_target_operator_sha256": source_root_hashes["operator_map"],
            "operator_difference_bound_exact": "1/100",
            "canonical_operator_output_norm_upper_exact": "1",
            "operator_relation_receipt_sha256": proof_hash(proof_payloads["operator_relation"]),
            "reviewed_bound_receipt_sha256": proof_hash(proof_payloads["reviewed"]),
        },
        "proof_bundle_sha256": proof_bundle_hash,
        "review_receipt_sha256": "0" * 64,
    }
    claim_hash = d11_runtime_claim_sha256(runtime_receipt)
    source_root_hash = hashlib.sha256(_canonical_json_bytes({
        **source_root_hashes,
        "runtime_claim_sha256": claim_hash,
        "runtime_proofs_sha256": proof_bundle_hash,
    })).hexdigest()
    runtime_review = _canonical_json_bytes({
        "schema": D11_REVIEW_SCHEMA,
        "runtime_claim_sha256": claim_hash,
        "runtime_proofs_sha256": proof_bundle_hash,
        "source_root_sha256": source_root_hash,
        "source_owner_id": "synthetic-runtime-owner",
        "reviewer_id": "synthetic-runtime-reviewer",
        "review_status": "independently_reviewed",
        "independence_attested": True,
        "review_scope": D11_REVIEW_SCOPE,
        "decision": "accept",
    })
    runtime_receipt["review_receipt_sha256"] = proof_hash(runtime_review)
    runtime_bytes = _canonical_json_bytes(runtime_receipt)
    return runtime_bytes, runtime_review, proof_bundle_bytes, dispatch_hash, dag["sha256"]


def _d11_fixture(*, split="production-links-calibration", su3=True):
    base_hashes = {
        "link_manifest": H[7],
        "operator_map": d11_operator_map_sha256(),
        "kernel_source": H[9],
        "su3_receipt": H[10],
        "rhs_layout": H[13],
        "review_receipt": H[11],
        "authorization_receipt": H[12],
    }
    runtime_bytes, runtime_review, proof_bundle_bytes, dispatch_hash, dag_hash = (
        _d11_runtime_documents({key: base_hashes[key] for key in (
            "link_manifest", "operator_map", "kernel_source", "su3_receipt", "rhs_layout",
        )})
    )
    hashes = {
        **base_hashes,
        "operator_summary": H[8],
        "runtime_arithmetic_receipt": hashlib.sha256(runtime_bytes).hexdigest(),
        "runtime_arithmetic_review": hashlib.sha256(runtime_review).hexdigest(),
        "runtime_arithmetic_proofs": hashlib.sha256(proof_bundle_bytes).hexdigest(),
    }
    envelope = evidence_envelope(
        "optimize_gaussian", "d11_production_operator",
        chain={
            "chain_id": "link-set-calibration-01", "split_id": split,
            "state_unit": "production gauge-link field",
            "manifest_sha256": hashes["link_manifest"],
        },
        observable={
            "map_id": "optimize-d11-degree4-operator-v1",
            "map_sha256": hashes["operator_map"],
            "support": {
                "lower": -12.0, "upper": 0.0,
                "unit": "dimensionless operator spectrum",
            },
        },
        method={
            "name": "degree4_bernstein_chebyshev_clenshaw",
            "version": "selected-d11-v1",
            "assumptions": ["three periodic spatial directions and unitary links"],
        },
        dependence={"mode": "deterministic", "assumptions": ["fixed links and operator map"]},
        confidence={
            "family_id": "optimize-gaussian/D11-operator-contract",
            "alpha_total": 0.05, "alpha_allocated": 0.05, "family_size": 1,
        },
        source_hashes=hashes, review=_review(hashes["review_receipt"]),
    )
    receipt = _receipt(
        "optimize-d11-production-operator",
        {"operator_cases": denominator("production link/operator case", planned=2, valid=2)},
    )
    summary = {
        "production_links": True,
        "su3_provenance_valid": su3,
        "shape_and_periodic_boundary_valid": True,
        "unitarity_valid": True,
        "finite_values_valid": True,
        "bernstein_constraints_valid": True,
        "spectral_interval_valid": True,
        "clenshaw_reference_agrees": True,
        "runtime_arithmetic_receipt_sha256": hashes["runtime_arithmetic_receipt"],
        "runtime_arithmetic_review_sha256": hashes["runtime_arithmetic_review"],
        "runtime_arithmetic_proofs_sha256": hashes["runtime_arithmetic_proofs"],
        "runtime_dispatch_sha256": dispatch_hash,
        "runtime_dag_sha256": dag_hash,
        "runtime_rhs_layout_sha256": base_hashes["rhs_layout"],
    }
    summary["summary_content_sha256"] = summary_content_sha256(summary)
    return envelope, receipt, summary, hashes


def _canonical_json_bytes(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()


def _capture_task_summary(
    tmp_path, envelope, hashes, summary, *, task, layout_axes=None,
    layout_byte_strides=None, runtime_layout_sha256=None,
):
    contract_path = Path(__file__).resolve().parents[1] / "tasks" / "optimize_gaussian" / "research_contract_v1.json"
    contract = json.loads(contract_path.read_text())
    if task == "d04":
        summary_role = "reference_summary"
        map_role = "fit_map"
        map_section = contract["D04_reference"]
        map_values = {key: map_section[key] for key in ("observable", "units", "reference_method", "fit_protocol")}
        manifest_role = "manifest"
    elif task == "d11":
        summary_role = "operator_summary"
        map_role = "operator_map"
        map_section = contract["D11_strong_spectral_operator"]
        map_values = {key: value for key, value in map_section.items() if key != "independent_review_receipt"}
        manifest_role = "link_manifest"
    else:
        raise ValueError(task)

    payloads = {
        role: f"synthetic {task} source bytes for {role}".encode()
        for role in hashes
    }
    payloads[map_role] = _canonical_json_bytes(map_values)
    if task == "d11":
        axes = layout_axes or D11_RHS_AXES
        payloads["rhs_layout"] = _canonical_json_bytes({
            "schema": RHS_LAYOUT_SCHEMA,
            "link_manifest_sha256": hashlib.sha256(payloads["link_manifest"]).hexdigest(),
            "shape": D11_RHS_SHAPE,
            "axes": axes,
            "byte_strides": layout_byte_strides or [768, 192, 48, 16, 16],
            "dtype": "complex128",
            "endianness": "little",
            "complex_packing": "interleaved_real_imag",
            "scope": FULL_RANGE_SCOPE,
        })
        root_hashes = {
            role: hashlib.sha256(payloads[role]).hexdigest()
            for role in ("link_manifest", "operator_map", "kernel_source", "su3_receipt", "rhs_layout")
        }
        runtime_bytes, runtime_review, proof_bundle_bytes, dispatch_hash, dag_hash = (
            _d11_runtime_documents(
                root_hashes,
                rhs_layout_sha256=runtime_layout_sha256 or root_hashes["rhs_layout"],
            )
        )
        payloads["runtime_arithmetic_receipt"] = runtime_bytes
        payloads["runtime_arithmetic_review"] = runtime_review
        payloads["runtime_arithmetic_proofs"] = proof_bundle_bytes
        summary["runtime_arithmetic_receipt_sha256"] = hashlib.sha256(runtime_bytes).hexdigest()
        summary["runtime_arithmetic_review_sha256"] = hashlib.sha256(runtime_review).hexdigest()
        summary["runtime_arithmetic_proofs_sha256"] = hashlib.sha256(proof_bundle_bytes).hexdigest()
        summary["runtime_dispatch_sha256"] = dispatch_hash
        summary["runtime_dag_sha256"] = dag_hash
        summary["runtime_rhs_layout_sha256"] = hashlib.sha256(payloads["rhs_layout"]).hexdigest()
        summary["summary_content_sha256"] = summary_content_sha256(summary)
    if task == "d04":
        calibration_payload = {
            "schema": "optimize-d04-gof-calibration-receipt-v1",
            "calibration_id": summary["gof_calibration_id"],
            "method_id": "synthetic-unreviewed-gof-calibration-fixture",
            "fit_intervals": summary["gof_p_intervals"],
            "source_hashes": {
                "fit_diagnostics": hashlib.sha256(payloads["fit_diagnostics"]).hexdigest(),
                "fit_map": hashlib.sha256(payloads["fit_map"]).hexdigest(),
                "calibration_sample": hashlib.sha256(payloads["gof_calibration_sample"]).hexdigest(),
                "coverage_receipt": hashlib.sha256(payloads["gof_coverage_receipt"]).hexdigest(),
                "independence_receipt": hashlib.sha256(payloads["gof_independence_receipt"]).hexdigest(),
            },
        }
        calibration_payload["receipt_content_sha256"] = hashlib.sha256(
            _canonical_json_bytes(calibration_payload)
        ).hexdigest()
        payloads["gof_calibration_receipt"] = _canonical_json_bytes(calibration_payload)
        summary["gof_calibration_receipt_sha256"] = hashlib.sha256(
            payloads["gof_calibration_receipt"]
        ).hexdigest()
        summary["summary_content_sha256"] = summary_content_sha256(summary)
    summary_payload = json.dumps(summary, sort_keys=True, indent=2, allow_nan=False).encode() + b"\n"
    payloads[summary_role] = summary_payload
    snapshot_hashes = {
        role: hashlib.sha256(payload).hexdigest()
        for role, payload in payloads.items()
    }
    assert snapshot_hashes[map_role] == hashes[map_role]

    envelope["source_hashes"] = dict(snapshot_hashes)
    envelope["chain"]["manifest_sha256"] = snapshot_hashes[manifest_role]
    envelope["observable"]["map_sha256"] = snapshot_hashes[map_role]
    envelope["review"]["receipt_sha256"] = snapshot_hashes["review_receipt"]
    paths = {}
    for role, payload in payloads.items():
        filename = f"{task}_{role}.bin"
        (tmp_path / filename).write_bytes(payload)
        paths[role] = filename
    snapshot = capture_source_snapshot(tmp_path, snapshot_hashes, paths)
    return snapshot, snapshot_hashes


def _d06_fixtures(*, split="D06-calibration-open", gamma=0.2, tv=0.001,
                  decision_mode="simultaneous"):
    envelopes = {}
    routes = {}
    is_iut = decision_mode == "iut"
    is_f0_box_iut = decision_mode == "f0_box_iut"
    is_decision_only = is_iut or is_f0_box_iut
    alpha_reference = 0.01 if is_f0_box_iut else 0.0
    alpha = (0.05 - tv - alpha_reference) / (1 if is_decision_only else 3)
    method_name = (
        "bounded_block_risk_reference_box_iut_decision_only" if is_f0_box_iut
        else "bounded_block_risk_intersection_union_decision_only" if is_iut
        else "corrected_markov_pseudo_gap_bernstein_support_only"
    )
    family_id = (
        "optimize-bounded-block-risk-v1/F0-BOX-IUT" if is_f0_box_iut
        else "optimize-bounded-block-risk-v1/IUT" if is_iut
        else "optimize-bounded-block-risk-v1/F3"
    )
    family_size = 1 if is_decision_only else 3
    common = {
        "manifest": H[13], "score_matrix": H[14],
        "block_chain_receipt": H[15], "gamma_ps_receipt": H[16],
        "initial_law_tv_receipt": H[17], "budget_receipt": H[24],
    }
    for i, route in enumerate(_D06_ROUTES):
        map_hash = bounded_risk_map_sha256(route)
        source_hashes = {
            **common, "score_map": map_hash,
            "cost_ledger": H[25 + i],
            "review_receipt": H[18], "authorization_receipt": H[19],
        }
        routes[route] = source_hashes
        role = "trainable_w_mean" if route == "trainable_w" else f"contrast:{route}"
        lower, upper = ((0.0, 1.0) if route == "trainable_w" else (-10.0 / 9.0, 1.0))
        envelopes[route] = evidence_envelope(
            "optimize_gaussian", "bounded_block_risk",
            chain={
                "chain_id": "paired-D06-calibration-chain",
                "split_id": split,
                "state_unit": "paired length-5 saved-configuration macroblock",
                "manifest_sha256": common["manifest"],
            },
            observable={
                "map_id": f"optimize-bounded-block-risk-v1/{role}",
                "map_sha256": map_hash,
                "support": {"lower": lower, "upper": upper,
                            "unit": "bounded block-risk summand"},
            },
            method={
                "name": method_name,
                "version": "decision-only-f0-box-iut-v1" if is_f0_box_iut
                else "decision-only-iut-v1" if is_iut else "paulin-corrected-v5",
                "assumptions": ([
                    "fixed paired score maps, reference set, and full-path TV event",
                    "one-sided test for each fixed contrast; no risk interval",
                ] if is_decision_only else ["fixed score map on the paired block-state chain"]),
            },
            dependence={
                "mode": "markov", "assumptions": ["homogeneous stationary paired block chain"],
                "gamma_ps_lower": gamma,
                "tv_bound_after_burn_in": tv,
                "burn_in": {"unit": "paired macroblock", "count": 8},
            },
            confidence={
                "family_id": family_id,
                "alpha_total": 0.05, "alpha_allocated": alpha,
                "family_size": family_size,
            },
            source_hashes=source_hashes,
            review=_review(source_hashes["review_receipt"]),
        )
    receipt = _receipt(
        "optimize-d06-bounded-block-risk",
        {
            "paired_macroblocks": denominator("paired macroblock", planned=4, valid=4),
            "assigned_arm_runs": denominator("assigned optimizer arm run", planned=12, valid=12),
        },
    )
    return envelopes, receipt, routes


def _d06_score_matrix_payload(split_id="D06-calibration-open", n_blocks=2000,
                              release_signal=True, drop_block_id=None,
                              unauthenticated_failure_block_id=None,
                              q_inexact_integer=False):
    from tasks.optimize_gaussian.bounded_block_risk import ARMS, TIMES

    q = np.full((n_blocks, len(ARMS), len(TIMES)), 0.8, dtype=np.float64)
    if release_signal:
        q[:, 0, :] = 1.0 - np.sqrt(0.60)
        q[:, 1, :] = 1.0 - np.sqrt(0.90)
        q[:, 2, :] = 1.0 - np.sqrt(0.95)
    else:
        q[:, :, :] = 1.0 - np.sqrt(0.60)
    if q_inexact_integer:
        q = np.asarray(q, dtype=np.int64)
        q[0, 0, 0] = 2**53 + 1
    failures = np.zeros((n_blocks, len(ARMS)), dtype=bool)
    block_ids = np.arange(200, 200 + n_blocks, dtype=np.int64)
    if unauthenticated_failure_block_id is not None:
        matches = np.flatnonzero(block_ids == unauthenticated_failure_block_id)
        if matches.size != 1:
            raise ValueError("fixture failure block ID must be in the planned block range")
        failures[matches[0], 1] = True
        q[matches[0], 1, :] = np.nan
    if drop_block_id is not None:
        keep = block_ids != drop_block_id
        q = q[keep]
        failures = failures[keep]
        block_ids = block_ids[keep]
    stream = BytesIO()
    np.savez_compressed(
        stream,
        schema=np.asarray(D06_SCORE_SCHEMA),
        split_id=np.asarray(split_id),
        block_ids=block_ids,
        arm_order=np.asarray(ARMS),
        times=np.asarray(TIMES, dtype=np.int64),
        q_by_block_arm_time=q,
        arm_failure_mask=failures,
    )
    return stream.getvalue()


def _d06_score_map_bytes(route):
    role = "trainable_w_mean" if route == "trainable_w" else f"contrast:{route}"
    support = [0.0, 1.0] if route == "trainable_w" else [-10.0 / 9.0, 1.0]
    payload = {
        "schema": "optimize-bounded-block-risk-markov-v1",
        "role": role,
        "times": [2, 3, 4, 5],
        "score": "mean_t min((q-1)^2,1); assigned-arm solver failure scores 1",
        "contrast": None if route == "trainable_w" else "X_comparator - (10/9)*X_trainable_w",
        "r_star": 10.0 / 9.0,
        "support": support,
    }
    return json.dumps(payload, sort_keys=True, separators=(",", ":")).encode()


def _d06_terminal_ledger_bytes(*, unauthenticated_failure_block_id=None):
    phases = {
        "setup": 0.0, "training": 0.0, "solve": 0.0,
        "inference": 0.0, "io": 0.0, "failure_recovery": 0.0,
    }
    block_ids = [str(value) for value in range(200, 2200)]
    cost_arm_names = (
        "trainable_W", "same_budget_SLSQP", "fixed_degree4_Chebyshev",
    )
    arms = {}
    for arm_index, arm in enumerate(cost_arm_names):
        arms[arm] = {
            "arm_protocol_sha256": H[30 + arm_index],
            "environment": {
                "device": "CPU", "precision": "float64", "thread_count": 1,
                "software_versions": "synthetic-schema-fixture", "clock_policy": "fixed",
            },
            "shared_phase_seconds": {**phases, "setup": 1.0},
            "shared_calls": {"objective": 0, "gradient": 0},
            "blocks": [
                {
                    "block_id": block_id,
                    "status": (
                        "failed"
                        if arm == "same_budget_SLSQP"
                        and block_id == str(unauthenticated_failure_block_id)
                        else "valid"
                    ),
                    "phase_seconds": phases,
                    "calls": {"objective": 0, "gradient": 0},
                }
                for block_id in block_ids
            ],
        }
    ledger = {
        "schema": "optimize-paired-cost-ledger-v1",
        "planned_block_ids": block_ids,
        "input_manifest_sha256": D06_RUN_SPEC_SHA256,
        "seed_plan_sha256": D06_SEED_PLAN_SHA256,
        "arms": arms,
    }
    return json.dumps(ledger, sort_keys=True, separators=(",", ":")).encode()


def _d06_snapshot_bundle(tmp_path, *, release_signal=True, receipt_gamma=1.0,
                         decision_mode="simultaneous", epsilon_num=1e-12,
                         matrix_hash_override=None, f0_half_width=0.01,
                         f0_alpha_miss=0.009, independent_reference=True,
                         f0_union=False, f0_union_box_count=2,
                         f0_union_duplicate_ids=False,
                         uniform_error_scope=None, drop_score_block_id=None,
                         unauthenticated_failure_block_id=None,
                         q_inexact_integer=False):
    envelopes, _, _ = _d06_fixtures(
        gamma=1.0, tv=0.001, decision_mode=decision_mode,
    )
    n_blocks = 2000
    score_matrix_bytes = _d06_score_matrix_payload(n_blocks=n_blocks,
                                                    release_signal=release_signal,
                                                    drop_block_id=drop_score_block_id,
                                                    unauthenticated_failure_block_id=(
                                                        unauthenticated_failure_block_id
                                                    ),
                                                    q_inexact_integer=q_inexact_integer)
    routes = {}
    snapshots = {}
    first = envelopes[_D06_ROUTES[0]]
    review_sha256 = hashlib.sha256(b"synthetic independent-review declaration").hexdigest()
    block_chain_receipt = {
        "schema": "optimize-paired-macroblock-chain-receipt-v1",
        "chain_id": first["chain"]["chain_id"],
        "split_id": first["chain"]["split_id"],
        "state_unit": first["chain"]["state_unit"],
        "block_length_configurations": 5,
        "block_ids": [
            value for value in range(200, 200 + n_blocks)
            if value != drop_score_block_id
        ],
        "arm_order": list(ARMS), "times": list(TIMES),
        "review_receipt_sha256": review_sha256,
    }
    gamma_receipt = {
        "schema": "optimize-markov-gap-receipt-v1",
        "chain_id": first["chain"]["chain_id"],
        "split_id": first["chain"]["split_id"],
        "gamma_ps_lower": receipt_gamma,
        "review_receipt_sha256": review_sha256,
    }
    tv_receipt = {
        "schema": "optimize-initial-law-tv-receipt-v1",
        "chain_id": first["chain"]["chain_id"],
        "split_id": first["chain"]["split_id"],
        "tv_bound_after_burn_in": 0.001,
        "burn_in_unit": "paired macroblock", "burn_in_blocks": 8,
        "review_receipt_sha256": review_sha256,
    }
    shared_payloads = {
        "manifest": D06_RUN_SPEC_BYTES,
        "score_matrix": score_matrix_bytes,
        "block_chain_receipt": json.dumps(block_chain_receipt, sort_keys=True).encode(),
        "gamma_ps_receipt": json.dumps(gamma_receipt, sort_keys=True).encode(),
        "initial_law_tv_receipt": json.dumps(tv_receipt, sort_keys=True).encode(),
        "review_receipt": b"synthetic independent-review declaration",
        "authorization_receipt": b"synthetic authorization declaration",
    }

    def budget_arm(route, *, objective_calls, gradient_calls, finite_difference=0,
                   run_status="success"):
        start_id = f"{route}-start-0"
        run_id = f"{route}-run-0"
        events = []
        for index in range(objective_calls + gradient_calls):
            is_objective = index < objective_calls
            origin = (
                "finite_difference_probe"
                if is_objective and index < finite_difference
                else "solver_callback" if is_objective
                else "analytic_gradient"
            )
            phase = (
                "training" if index < 8 else
                "solve" if index < objective_calls + gradient_calls - 2 else
                "failure_recovery" if run_status == "failed" and index >= objective_calls + gradient_calls - 2 else
                "selection"
            )
            events.append({
                "sequence": index,
                "event_id": f"{run_id}-call-{index:03d}",
                "run_id": run_id,
                "start_id": start_id,
                "phase": phase,
                "call_kind": "objective" if is_objective else "gradient",
                "origin": origin,
            })
        return {
            "run_id": run_id,
            "start_ids": [start_id],
            "run_status": run_status,
            "events": events,
            "native_counts": {
                "objective": objective_calls,
                "gradient": gradient_calls,
            },
        }

    budget_receipt = {
        "schema": "optimize-d06-call-budget-receipt-v1",
        "scope": "one_paired_D06_RunSpec_per_arm",
        "run_spec_sha256": D06_RUN_SPEC_SHA256,
        "review_receipt_sha256": hashlib.sha256(shared_payloads["review_receipt"]).hexdigest(),
        "call_cap_per_arm": 160,
        "arms": {
            "same_budget_slsqp": budget_arm(
                "same_budget_slsqp", objective_calls=100, gradient_calls=60,
                finite_difference=4,
            ),
            "degree4_chebyshev": budget_arm(
                "degree4_chebyshev", objective_calls=0, gradient_calls=0,
            ),
            "trainable_w": budget_arm(
                "trainable_w", objective_calls=130, gradient_calls=30,
                finite_difference=5,
            ),
        },
    }
    shared_payloads["budget_receipt"] = json.dumps(
        budget_receipt, sort_keys=True, separators=(",", ":"), allow_nan=False,
    ).encode()
    score_maps = {route: _d06_score_map_bytes(route) for route in _D06_ROUTES}
    numerical_error_payload = None
    if decision_mode == "iut":
        from tasks.optimize_gaussian import bounded_block_risk, bounded_block_risk_iut, source_reader

        receipt = {
            "schema": "optimize-bounded-risk-numerical-error-receipt-v1",
            "score_matrix_sha256": (
                hashlib.sha256(score_matrix_bytes).hexdigest()
                if matrix_hash_override is None else matrix_hash_override
            ),
            "score_map_sha256_by_route": {
                route: hashlib.sha256(score_maps[route]).hexdigest()
                for route in _D06_ROUTES
            },
            "absolute_error_scope": "each_arm_each_paired_macroblock_score",
            "epsilon_num": epsilon_num,
            "score_reader_sha256": hashlib.sha256(
                Path(source_reader.__file__).read_bytes()
            ).hexdigest(),
            "score_function_sha256": hashlib.sha256(
                Path(bounded_block_risk.__file__).read_bytes()
            ).hexdigest(),
            "iut_reducer_sha256": hashlib.sha256(
                Path(bounded_block_risk_iut.__file__).read_bytes()
            ).hexdigest(),
            "review_receipt_sha256": hashlib.sha256(
                shared_payloads["review_receipt"]
            ).hexdigest(),
        }
        numerical_error_payload = json.dumps(
            receipt, sort_keys=True, separators=(",", ":"), allow_nan=False,
        ).encode()
    elif decision_mode == "f0_box_iut":
        from tasks.optimize_gaussian import bounded_block_risk, d06_reference_f0_robust, source_reader

        reference_bytes = b"synthetic independent candidate-blind f0 reference snapshot"
        reference_sha = hashlib.sha256(reference_bytes).hexdigest()
        review_receipt_sha = hashlib.sha256(shared_payloads["review_receipt"]).hexdigest()
        if f0_union:
            low, high = 1.0 - f0_half_width, 1.0 + f0_half_width
            statistical_boxes = [
                {"box_id": "mass-left-half", "statistical_scale_bounds_by_time": [
                    [low, 1.0], *([[low, high]] * (len(TIMES) - 1)),
                ]},
                {"box_id": "mass-left-half" if f0_union_duplicate_ids else "mass-right-half",
                 "statistical_scale_bounds_by_time": [
                    [1.0, high], *([[low, high]] * (len(TIMES) - 1)),
                ]},
            ][:f0_union_box_count]
            confidence_set = {
                "schema": "optimize-d06-joint-f0-union-confidence-set-v1",
                "reference_id": "synthetic-independent-f0-reference",
                "reference_chain_id": (
                    "synthetic-independent-E-chain" if independent_reference
                    else first["chain"]["chain_id"]
                ),
                "reference_snapshot_sha256": reference_sha,
                "d04_reference_validation_sha256": H[30],
                "time_order": list(TIMES),
                "statistical_scale_boxes_by_id": statistical_boxes,
                "joint_coverage_scope": (
                    "simultaneous_joint_coverage_all_selected_times_by_union_of_outer_product_boxes"
                ),
                "alpha_miss_upper_bound": f0_alpha_miss,
                "candidate_blind": True,
                "review_receipt_sha256": review_receipt_sha,
            }
        else:
            confidence_set = {
                "schema": "optimize-d06-joint-f0-confidence-set-v1",
                "reference_id": "synthetic-independent-f0-reference",
                "reference_chain_id": (
                    "synthetic-independent-E-chain" if independent_reference
                    else first["chain"]["chain_id"]
                ),
                "reference_snapshot_sha256": reference_sha,
                "d04_reference_validation_sha256": H[30],
                "time_order": list(TIMES),
                "statistical_scale_bounds_by_time": [
                    [1.0 - f0_half_width, 1.0 + f0_half_width]
                ] * len(TIMES),
                "joint_coverage_scope": "simultaneous_joint_coverage_all_selected_times",
                "alpha_miss_upper_bound": f0_alpha_miss,
                "candidate_blind": True,
                "review_receipt_sha256": review_receipt_sha,
            }
        model_discrepancy = {
            "schema": "optimize-d06-f0-model-discrepancy-envelope-v1",
            "reference_id": confidence_set["reference_id"],
            "reference_snapshot_sha256": reference_sha,
            "time_order": list(TIMES),
            "multiplicative_scale_bounds_by_time": [[0.999, 1.001]] * len(TIMES),
            "interpretation": "deterministic_multiplicative_outward_envelope",
            "review_receipt_sha256": review_receipt_sha,
        }
        independence_receipt = {
            "schema": "optimize-d06-reference-score-independence-review-v1",
            "reference_id": confidence_set["reference_id"],
            "reference_chain_id": confidence_set["reference_chain_id"],
            "score_chain_id": first["chain"]["chain_id"],
            "distinct_chain_ids_confirmed": bool(independent_reference),
            "configuration_overlap_count": 0,
            "independence_basis": "separate_streams_and_markov_chains_with_disjoint_configuration_lineage_reviewed",
            "review_status": "independently_reviewed",
            "review_receipt_sha256": review_receipt_sha,
        }
        shared_payloads.update({
            "f0_reference": reference_bytes,
            "f0_confidence_set": json.dumps(
                confidence_set, sort_keys=True, separators=(",", ":"), allow_nan=False,
            ).encode(),
            "model_discrepancy_receipt": json.dumps(
                model_discrepancy, sort_keys=True, separators=(",", ":"), allow_nan=False,
            ).encode(),
            "reference_score_independence_receipt": json.dumps(
                independence_receipt, sort_keys=True, separators=(",", ":"), allow_nan=False,
            ).encode(),
        })
        confidence_sha = hashlib.sha256(shared_payloads["f0_confidence_set"]).hexdigest()
        discrepancy_sha = hashlib.sha256(shared_payloads["model_discrepancy_receipt"]).hexdigest()
        independence_sha = hashlib.sha256(
            shared_payloads["reference_score_independence_receipt"]
        ).hexdigest()
        for envelope in envelopes.values():
            envelope["reference"] = {
                "reference_id": confidence_set["reference_id"],
                "chain_id": confidence_set["reference_chain_id"],
                "snapshot_sha256": reference_sha,
                "d04_reference_validation_sha256": H[30],
                "confidence_set_sha256": confidence_sha,
                "model_discrepancy_receipt_sha256": discrepancy_sha,
                "independence_receipt_sha256": independence_sha,
            }
        receipt_record = {
            "schema": "optimize-bounded-risk-f0-box-uniform-numerical-error-receipt-v1",
            "score_matrix_sha256": hashlib.sha256(score_matrix_bytes).hexdigest(),
            "score_map_sha256_by_route": {
                route: hashlib.sha256(score_maps[route]).hexdigest()
                for route in _D06_ROUTES
            },
            "f0_confidence_set_sha256": confidence_sha,
            "model_discrepancy_receipt_sha256": discrepancy_sha,
            "reference_score_independence_receipt_sha256": independence_sha,
            "absolute_error_scope": uniform_error_scope or (
                "each_arm_each_paired_macroblock_score_uniform_over_combined_f0_union"
                if f0_union else
                "each_arm_each_paired_macroblock_score_uniform_over_combined_f0_box"
            ),
            "epsilon_num": epsilon_num,
            "score_reader_sha256": hashlib.sha256(
                Path(source_reader.__file__).read_bytes()
            ).hexdigest(),
            "score_function_sha256": hashlib.sha256(
                Path(bounded_block_risk.__file__).read_bytes()
            ).hexdigest(),
            "robust_reducer_sha256": hashlib.sha256(
                Path(d06_reference_f0_robust.__file__).read_bytes()
            ).hexdigest(),
            "review_receipt_sha256": review_receipt_sha,
        }
        numerical_error_payload = json.dumps(
            receipt_record, sort_keys=True, separators=(",", ":"), allow_nan=False,
        ).encode()
    for route in _D06_ROUTES:
        route_payloads = {
            **shared_payloads,
            "score_map": score_maps[route],
            "cost_ledger": _d06_terminal_ledger_bytes(
                unauthenticated_failure_block_id=unauthenticated_failure_block_id,
            ),
        }
        if numerical_error_payload is not None:
            route_payloads["numerical_error_receipt"] = numerical_error_payload
        hashes = {name: hashlib.sha256(payload).hexdigest()
                  for name, payload in route_payloads.items()}
        assert hashes["score_map"] == bounded_risk_map_sha256(route)
        routes[route] = hashes
        envelope = envelopes[route]
        envelope["chain"]["manifest_sha256"] = hashes["manifest"]
        envelope["source_hashes"] = hashes
        envelope["review"]["receipt_sha256"] = hashes["review_receipt"]

        route_root = tmp_path / route
        route_root.mkdir()
        paths = {}
        for name, payload in route_payloads.items():
            suffix = ".npz" if name == "score_matrix" else ".json" if name == "score_map" else ".bin"
            filename = f"{name}{suffix}"
            (route_root / filename).write_bytes(payload)
            paths[name] = filename
        snapshots[route] = capture_source_snapshot(
            tmp_path, hashes,
            {name: f"{route}/{path}" for name, path in paths.items()},
        )

    receipt = run_receipt(
        scenario_spec(
            "optimize-d06-bounded-block-risk",
            "planned CPU adapter contract unit",
            "synthetic q-matrix snapshot-reader integration fixture",
        ),
        {
            "paired_macroblocks": denominator("paired macroblock", planned=n_blocks,
                                                valid=n_blocks),
            "assigned_arm_runs": denominator(
                "assigned optimizer arm run", planned=n_blocks * 3,
                valid=n_blocks * 3,
            ),
        },
        artifact_hashes={"fixture": H[22]},
        text_flow="captured q matrix -> paired score reader -> D06 source-byte gate -> draft or abstain",
        reason_rows=[],
    )
    return envelopes, receipt, routes, snapshots


def _upstream_ready():
    state = RunState()
    for stage in ("operator", "reference", "numerical"):
        state.set(stage, "draft", evidence=f"fixture {stage}")
        state.set(stage, "validated", evidence_hash=H[30])
    return state


def test_d04_reference_gate_binds_six_joint_fits_and_stops_at_draft():
    envelope, receipt, summary, hashes = _d04_fixture()
    state = RunState()
    result = apply_optimize_d04_reference_gate(
        state, envelope, receipt, summary, required_source_hashes=hashes,
        require_source_bytes=False,
    )
    assert result["status"] == "DRAFT_PENDING_TASK_VALIDATION"
    assert state.status["reference"] == "draft"
    assert result["physical_score"] is None
    assert result["certified"] is False


def test_d04_reference_gate_requires_explicit_source_bytes_by_default():
    envelope, receipt, summary, hashes = _d04_fixture()
    state = RunState()
    result = apply_optimize_d04_reference_gate(
        state, envelope, receipt, summary, required_source_hashes=hashes,
    )
    assert result["status"] == "ABSTAIN_OPTIMIZE_D04_REFERENCE"
    assert state.status["reference"] == "abstained"
    assert any("source-byte verification requires" in reason for reason in result["reasons"])
    assert result["source_verification"]["denominator"] == {
        "unit": "source_file", "planned": 12, "valid": 0,
        "failed": 0, "abstained": 12, "not_run": 0,
    }


def test_d04_reference_gate_accepts_an_incomplete_read_snapshot_and_abstains(tmp_path):
    envelope, receipt, summary, hashes = _d04_fixture()
    snapshot = capture_source_snapshot(tmp_path, hashes, {})
    state = RunState()
    result = apply_optimize_d04_reference_gate(
        state, envelope, receipt, summary,
        required_source_hashes=hashes, source_snapshot=snapshot,
    )
    assert result["status"] == "ABSTAIN_SOURCE_BYTES"
    assert result["source_verification"]["denominator"] == {
        "unit": "source_file", "planned": 12, "valid": 0,
        "failed": 0, "abstained": 12, "not_run": 0,
    }


def test_d04_reference_gate_reads_summary_from_the_same_captured_snapshot(tmp_path):
    envelope, receipt, summary, fixture_hashes = _d04_fixture()
    snapshot, hashes = _capture_task_summary(tmp_path, envelope, fixture_hashes, summary, task="d04")
    result = apply_optimize_d04_reference_gate(
        RunState(), envelope, receipt, None,
        required_source_hashes=hashes, source_snapshot=snapshot,
    )
    assert result["status"] == "DRAFT_PENDING_TASK_VALIDATION"
    assert result["source_verification"]["denominator"] == {
        "unit": "source_file", "planned": 12, "valid": 12,
        "failed": 0, "abstained": 0, "not_run": 0,
    }


def test_d04_calibration_receipt_rejects_overflowing_json_float(tmp_path):
    payload = b'{"schema":"optimize-d04-gof-calibration-receipt-v1","value":1e999}'
    (tmp_path / "receipt.json").write_bytes(payload)
    hashes = {"gof_calibration_receipt": hashlib.sha256(payload).hexdigest()}
    paths = {"gof_calibration_receipt": "receipt.json"}
    snapshot = capture_source_snapshot(tmp_path, hashes, paths)
    for kwargs in (
        {"source_snapshot": snapshot, "source_root": None, "source_paths": None},
        {"source_snapshot": None, "source_root": tmp_path, "source_paths": paths},
    ):
        receipt, error = _read_d04_gof_calibration_receipt(
            **kwargs, expected_hashes=hashes,
        )
        assert receipt is None
        assert error is not None and "strict JSON" in error


def test_d04_reference_gate_rejects_a_caller_summary_that_differs_from_snapshot(tmp_path):
    envelope, receipt, summary, fixture_hashes = _d04_fixture()
    snapshot, hashes = _capture_task_summary(tmp_path, envelope, fixture_hashes, summary, task="d04")
    stale_summary = dict(summary, reference_mass=0.32)
    result = apply_optimize_d04_reference_gate(
        RunState(), envelope, receipt, stale_summary,
        required_source_hashes=hashes, source_snapshot=snapshot,
    )
    assert result["status"] == "ABSTAIN_OPTIMIZE_D04_REFERENCE"
    assert any("differs from captured summary bytes" in reason for reason in result["reasons"])


def test_d04_reference_gate_abstains_on_failed_fit_criterion_or_stale_summary():
    envelope, receipt, summary, hashes = _d04_fixture(p_value=0.009)
    state = RunState()
    result = apply_optimize_d04_reference_gate(
        state, envelope, receipt, summary, required_source_hashes=hashes,
        require_source_bytes=False,
    )
    assert result["status"] == "ABSTAIN_OPTIMIZE_D04_REFERENCE"
    assert state.status["reference"] == "abstained"

    envelope, receipt, summary, hashes = _d04_fixture()
    summary["summary_content_sha256"] = H[31]
    state = RunState()
    result = apply_optimize_d04_reference_gate(
        state, envelope, receipt, summary, required_source_hashes=hashes,
        require_source_bytes=False,
    )
    assert result["status"] == "ABSTAIN_OPTIMIZE_D04_REFERENCE"
    assert any("content hash" in reason for reason in result["reasons"])


def test_d04_reference_gate_requires_six_bound_gof_intervals_not_scalar_p_value():
    envelope, receipt, summary, hashes = _d04_fixture()
    summary["gof_p_min"] = 0.99
    summary["summary_content_sha256"] = summary_content_sha256(summary)
    result = apply_optimize_d04_reference_gate(
        RunState(), envelope, receipt, summary, required_source_hashes=hashes,
        require_source_bytes=False,
    )
    assert result["status"] == "ABSTAIN_OPTIMIZE_D04_REFERENCE"
    assert any("summary keys" in reason for reason in result["reasons"])

    envelope, receipt, summary, hashes = _d04_fixture()
    summary["gof_p_intervals"][4]["fit_id"] = "tmin3_nstates3"
    summary["summary_content_sha256"] = summary_content_sha256(summary)
    result = apply_optimize_d04_reference_gate(
        RunState(), envelope, receipt, summary, required_source_hashes=hashes,
        require_source_bytes=False,
    )
    assert result["status"] == "ABSTAIN_OPTIMIZE_D04_REFERENCE"
    assert any("six frozen fit IDs" in reason for reason in result["reasons"])

    envelope, receipt, summary, hashes = _d04_fixture()
    summary["gof_calibration_receipt_sha256"] = H[14]
    summary["summary_content_sha256"] = summary_content_sha256(summary)
    result = apply_optimize_d04_reference_gate(
        RunState(), envelope, receipt, summary, required_source_hashes=hashes,
        require_source_bytes=False,
    )
    assert result["status"] == "ABSTAIN_OPTIMIZE_D04_REFERENCE"
    assert any("differs from the source map" in reason for reason in result["reasons"])


def test_d11_operator_gate_requires_real_su3_scope_and_stops_at_draft():
    envelope, receipt, summary, hashes = _d11_fixture()
    state = RunState()
    result = apply_optimize_d11_operator_gate(
        state, envelope, receipt, summary, required_source_hashes=hashes,
        require_source_bytes=False,
    )
    assert result["status"] == "ABSTAIN_OPTIMIZE_D11_OPERATOR"
    assert any("captured all-input runtime arithmetic receipt" in reason
               for reason in result["reasons"])
    assert state.status["operator"] == "abstained"
    assert result["physical_score"] is None

    envelope, receipt, summary, hashes = _d11_fixture()
    summary["runtime_dispatch_sha256"] = None
    summary["summary_content_sha256"] = summary_content_sha256(summary)
    result = apply_optimize_d11_operator_gate(
        RunState(), envelope, receipt, summary, required_source_hashes=hashes,
        require_source_bytes=False,
    )
    assert result["status"] == "ABSTAIN_OPTIMIZE_D11_OPERATOR"
    assert any("runtime_dispatch_sha256 must be a non-placeholder SHA-256" in reason
               for reason in result["reasons"])

    envelope, receipt, summary, hashes = _d11_fixture(su3=False)
    state = RunState()
    result = apply_optimize_d11_operator_gate(
        state, envelope, receipt, summary, required_source_hashes=hashes,
        require_source_bytes=False,
    )
    assert result["status"] == "ABSTAIN_OPTIMIZE_D11_OPERATOR"
    assert state.status["operator"] == "abstained"


def test_d11_operator_gate_requires_explicit_source_bytes_by_default():
    envelope, receipt, summary, hashes = _d11_fixture()
    state = RunState()
    result = apply_optimize_d11_operator_gate(
        state, envelope, receipt, summary, required_source_hashes=hashes,
    )
    assert result["status"] == "ABSTAIN_OPTIMIZE_D11_OPERATOR"
    assert state.status["operator"] == "abstained"
    assert any("captured all-input runtime arithmetic receipt" in reason
               for reason in result["reasons"])
    assert result["source_verification"]["denominator"] == {
        "unit": "source_file", "planned": 11, "valid": 0,
        "failed": 0, "abstained": 11, "not_run": 0,
    }


def test_d11_operator_gate_accepts_snapshot_input_and_keeps_missing_files_abstained(tmp_path):
    envelope, receipt, summary, hashes = _d11_fixture()
    snapshot = capture_source_snapshot(tmp_path, hashes, {})
    result = apply_optimize_d11_operator_gate(
        RunState(), envelope, receipt, summary,
        required_source_hashes=hashes, source_snapshot=snapshot,
    )
    assert result["status"] == "ABSTAIN_SOURCE_BYTES"
    assert result["source_verification"]["denominator"] == {
        "unit": "source_file", "planned": 11, "valid": 0,
        "failed": 0, "abstained": 11, "not_run": 0,
    }


def test_d11_operator_gate_reads_summary_from_the_same_captured_snapshot(tmp_path):
    envelope, receipt, summary, fixture_hashes = _d11_fixture()
    snapshot, hashes = _capture_task_summary(tmp_path, envelope, fixture_hashes, summary, task="d11")
    result = apply_optimize_d11_operator_gate(
        RunState(), envelope, receipt, None,
        required_source_hashes=hashes, source_snapshot=snapshot,
    )
    assert result["status"] == "DRAFT_PENDING_TASK_VALIDATION"
    assert result["source_verification"]["denominator"] == {
        "unit": "source_file", "planned": 11, "valid": 11,
        "failed": 0, "abstained": 0, "not_run": 0,
    }
    runtime = result["runtime_arithmetic_verification"]
    assert runtime["input_domain_scope"] == "all_finite_encoded_rhs"
    assert runtime["rhs_layout_verification"]["status"] == "SOURCE_BOUND_LAYOUT_MATCH_NOT_AUTHENTICATED"

    bad_envelope, _, bad_summary, fixture_hashes = _d11_fixture()
    axis_swap_dir = tmp_path / "axis-swap"
    axis_swap_dir.mkdir()
    bad_snapshot, bad_hashes = _capture_task_summary(
        axis_swap_dir, bad_envelope, fixture_hashes, bad_summary, task="d11",
        layout_axes=["x", "y", "z", "color", "rhs"],
        layout_byte_strides=[48, 192, 768, 16, 16],
        runtime_layout_sha256=hashes["rhs_layout"],
    )
    bad_result = apply_optimize_d11_operator_gate(
        RunState(), bad_envelope, None, None,
        required_source_hashes=bad_hashes, source_snapshot=bad_snapshot,
    )
    assert bad_result["runtime_arithmetic_verification"]["status"] == (
        "ABSTAIN_RUNTIME_CONTRACT"
    )
    assert any("layout digest differs" in reason for reason in
               bad_result["runtime_arithmetic_verification"]["reasons"])

    proof_name = "runtime_arithmetic_proofs"
    proof_path = tmp_path / snapshot.source_paths[proof_name]
    proof_path.write_bytes(snapshot.read_bytes(proof_name) + b" ")
    tampered_snapshot = capture_source_snapshot(
        tmp_path, hashes, dict(snapshot.source_paths),
    )
    result = apply_optimize_d11_operator_gate(
        RunState(), envelope, receipt, None,
        required_source_hashes=hashes, source_snapshot=tampered_snapshot,
    )
    assert result["status"] == "ABSTAIN_SOURCE_BYTES"


def test_bounded_d06_bundle_gates_both_contrasts_and_shared_denominator():
    envelopes, receipt, routes = _d06_fixtures()
    state = _upstream_ready()
    result = apply_optimize_bounded_block_risk_gate(
        state, envelopes, receipt,
        required_source_hashes_by_envelope=routes,
        require_source_bytes=False,
    )
    assert result["status"] == "DRAFT_PENDING_TASK_VALIDATION"
    assert state.status["statistical"] == "draft"
    assert len(result["envelope_results"]) == 3
    assert result["physical_score"] is None
    assert all(not check["independence_proven"]
               for check in result["chain_identity_checks"])


def test_bounded_d06_iut_adapter_does_not_bypass_snapshot_reader():
    envelopes, receipt, routes = _d06_fixtures(decision_mode="iut")
    state = _upstream_ready()
    result = apply_optimize_bounded_block_risk_gate(
        state, envelopes, receipt,
        required_source_hashes_by_envelope=routes,
        require_source_bytes=False,
        decision_mode="iut",
    )
    assert result["status"] == "ABSTAIN_OPTIMIZE_D06_BOUNDED_RISK"
    assert state.status["statistical"] == "abstained"
    assert any("immutable-snapshot reader" in reason for reason in result["reasons"])


def test_bounded_d06_f0_box_adapter_does_not_bypass_snapshot_reader():
    envelopes, receipt, routes = _d06_fixtures(decision_mode="f0_box_iut")
    state = _upstream_ready()
    result = apply_optimize_bounded_block_risk_gate(
        state, envelopes, receipt,
        required_source_hashes_by_envelope=routes,
        require_source_bytes=False,
        decision_mode="f0_box_iut",
    )
    assert result["status"] == "ABSTAIN_OPTIMIZE_D06_BOUNDED_RISK"
    assert state.status["statistical"] == "abstained"
    assert any(
        "immutable-snapshot" in reason or "source hashes" in reason
        for reason in result["reasons"]
    )


def test_bounded_d06_bundle_requires_explicit_source_bytes_by_default():
    envelopes, receipt, routes = _d06_fixtures()
    state = _upstream_ready()
    result = apply_optimize_bounded_block_risk_gate(
        state, envelopes, receipt,
        required_source_hashes_by_envelope=routes,
    )
    assert result["status"] == "ABSTAIN_OPTIMIZE_D06_BOUNDED_RISK"
    assert state.status["statistical"] == "abstained"
    assert any("source-byte verification requires" in reason for reason in result["reasons"])
    assert result["source_verification"]["denominator"] == {
        "unit": "source_file", "planned": 30, "valid": 0,
        "failed": 0, "abstained": 30, "not_run": 0,
    }


def test_bounded_d06_bundle_verifies_all_mapped_source_bytes(tmp_path):
    envelopes, receipt, routes = _d06_fixtures()
    common_bytes = b"synthetic shared D06 source receipt"
    (tmp_path / "common.bin").write_bytes(common_bytes)
    common_hash = hashlib.sha256(common_bytes).hexdigest()
    source_paths = {}

    for route, envelope in envelopes.items():
        role = "trainable_w_mean" if route == "trainable_w" else f"contrast:{route}"
        support = [0.0, 1.0] if route == "trainable_w" else [-10.0 / 9.0, 1.0]
        map_bytes = json.dumps({
            "schema": "optimize-bounded-block-risk-markov-v1",
            "role": role,
            "times": [2, 3, 4, 5],
            "score": "mean_t min((q-1)^2,1); assigned-arm solver failure scores 1",
            "contrast": None if route == "trainable_w" else "X_comparator - (10/9)*X_trainable_w",
            "r_star": 10.0 / 9.0,
            "support": support,
        }, sort_keys=True, separators=(",", ":")).encode()
        assert hashlib.sha256(map_bytes).hexdigest() == bounded_risk_map_sha256(route)
        map_name = f"{route}-score-map.json"
        (tmp_path / map_name).write_bytes(map_bytes)

        route_hashes = {
            name: (bounded_risk_map_sha256(route) if name == "score_map" else common_hash)
            for name in routes[route]
        }
        routes[route] = route_hashes
        envelope["chain"]["manifest_sha256"] = common_hash
        envelope["source_hashes"] = route_hashes
        envelope["review"]["receipt_sha256"] = common_hash
        source_paths[route] = {
            name: (map_name if name == "score_map" else "common.bin")
            for name in route_hashes
        }

    state = _upstream_ready()
    result = apply_optimize_bounded_block_risk_gate(
        state, envelopes, receipt,
        required_source_hashes_by_envelope=routes,
        source_root=tmp_path,
        source_paths_by_envelope=source_paths,
    )
    assert result["status"] == "DRAFT_PENDING_TASK_VALIDATION"
    assert result["source_byte_identity_verified"] is True
    assert result["source_verification"]["denominator"] == {
        "unit": "source_file", "planned": 30, "valid": 30,
        "failed": 0, "abstained": 0, "not_run": 0,
    }
    assert result["source_verification"]["root_binding"] == {
        "status": "same_root", "route_count": 3, "distinct_root_count": 1,
    }
    (tmp_path / "common.bin").write_bytes(b"tampered D06 source receipt")
    state = _upstream_ready()
    result = apply_optimize_bounded_block_risk_gate(
        state, envelopes, receipt,
        required_source_hashes_by_envelope=routes,
        source_root=tmp_path,
        source_paths_by_envelope=source_paths,
    )
    assert result["status"] == "ABSTAIN_SOURCE_BYTES"
    assert result["source_verification"]["denominator"] == {
        "unit": "source_file", "planned": 30, "valid": 3,
        "failed": 27, "abstained": 0, "not_run": 0,
    }


def test_bounded_d06_bundle_rejects_unapproved_split_bad_gap_and_missing_arm():
    envelopes, receipt, routes = _d06_fixtures(split="sealed-confirmation")
    state = _upstream_ready()
    result = apply_optimize_bounded_block_risk_gate(
        state, envelopes, receipt,
        required_source_hashes_by_envelope=routes,
        require_source_bytes=False,
    )
    assert result["status"] == "ABSTAIN_OPTIMIZE_D06_BOUNDED_RISK"
    assert state.status["statistical"] == "abstained"
    assert any("closed" in reason for reason in result["reasons"])

    envelopes, receipt, routes = _d06_fixtures()
    for envelope in envelopes.values():
        envelope["dependence"]["tv_bound_after_burn_in"] = 0.06
    state = _upstream_ready()
    result = apply_optimize_bounded_block_risk_gate(
        state, envelopes, receipt,
        required_source_hashes_by_envelope=routes,
        require_source_bytes=False,
    )
    assert result["status"] == "ABSTAIN_OPTIMIZE_D06_BOUNDED_RISK"
    assert any("TV" in reason for reason in result["reasons"])

    envelopes, receipt, routes = _d06_fixtures()
    del envelopes["degree4_chebyshev"]
    state = _upstream_ready()
    result = apply_optimize_bounded_block_risk_gate(
        state, envelopes, receipt,
        required_source_hashes_by_envelope=routes,
        require_source_bytes=False,
    )
    assert result["status"] == "ABSTAIN_OPTIMIZE_D06_BOUNDED_RISK"
    assert any("bundle must contain" in reason for reason in result["reasons"])


def test_bounded_d06_extreme_integer_gap_receipt_abstains_without_raising():
    envelopes, receipt, routes = _d06_fixtures()
    for envelope in envelopes.values():
        envelope["dependence"]["gamma_ps_lower"] = 10**400
    state = _upstream_ready()

    result = apply_optimize_bounded_block_risk_gate(
        state, envelopes, receipt,
        required_source_hashes_by_envelope=routes,
        require_source_bytes=False,
    )

    assert result["status"] == "ABSTAIN_OPTIMIZE_D06_BOUNDED_RISK"
    assert state.status["statistical"] == "abstained"
    assert any("positive gamma_ps" in reason for reason in result["reasons"])


def test_bounded_d06_bundle_uses_the_captured_source_snapshots_atomically(tmp_path):
    envelopes, receipt, routes = _d06_fixtures()
    common_bytes = b"synthetic shared D06 source receipt"
    (tmp_path / "common.bin").write_bytes(common_bytes)
    common_hash = hashlib.sha256(common_bytes).hexdigest()
    source_paths = {}

    for route in envelopes:
        role = "trainable_w_mean" if route == "trainable_w" else f"contrast:{route}"
        support = [0.0, 1.0] if route == "trainable_w" else [-10.0 / 9.0, 1.0]
        map_bytes = json.dumps({
            "schema": "optimize-bounded-block-risk-markov-v1",
            "role": role,
            "times": [2, 3, 4, 5],
            "score": "mean_t min((q-1)^2,1); assigned-arm solver failure scores 1",
            "contrast": None if route == "trainable_w" else "X_comparator - (10/9)*X_trainable_w",
            "r_star": 10.0 / 9.0,
            "support": support,
        }, sort_keys=True, separators=(",", ":")).encode()
        map_name = f"{route}-score-map.json"
        (tmp_path / map_name).write_bytes(map_bytes)
        route_hashes = {
            name: (bounded_risk_map_sha256(route) if name == "score_map" else common_hash)
            for name in routes[route]
        }
        routes[route] = route_hashes
        envelopes[route]["chain"]["manifest_sha256"] = common_hash
        envelopes[route]["source_hashes"] = route_hashes
        envelopes[route]["review"]["receipt_sha256"] = common_hash
        source_paths[route] = {
            name: (map_name if name == "score_map" else "common.bin")
            for name in route_hashes
        }

    snapshots = {
        route: capture_source_snapshot(tmp_path, routes[route], source_paths[route])
        for route in envelopes
    }
    assert json.loads(snapshots["trainable_w"].read_bytes("score_map"))["role"] == "trainable_w_mean"
    (tmp_path / "common.bin").write_bytes(b"changed after task reader captured bytes")
    result = apply_optimize_bounded_block_risk_gate(
        _upstream_ready(), envelopes, receipt,
        required_source_hashes_by_envelope=routes,
        source_snapshots_by_envelope=snapshots,
    )

    assert result["status"] == "DRAFT_PENDING_TASK_VALIDATION"
    assert result["source_verification"]["denominator"] == {
        "unit": "source_file", "planned": 30, "valid": 30,
        "failed": 0, "abstained": 0, "not_run": 0,
    }


def test_d06_snapshot_reader_reconciles_arrays_receipt_and_atomic_byte_gate(tmp_path):
    envelopes, receipt, routes, snapshots = _d06_snapshot_bundle(tmp_path)
    state = _upstream_ready()
    result = _apply_d06_snapshot_gate(
        state, envelopes, receipt,
        required_source_hashes_by_envelope=routes,
        source_snapshots_by_envelope=snapshots,
    )

    assert result["status"] == "DRAFT_PENDING_TASK_VALIDATION"
    assert state.status["statistical"] == "draft"
    assert result["source_verification"]["denominator"] == {
        "unit": "source_file", "planned": 30, "valid": 30,
        "failed": 0, "abstained": 0, "not_run": 0,
    }
    assert result["source_verification"]["root_binding"] == {
        "status": "same_root", "route_count": 3, "distinct_root_count": 1,
    }
    split_route = _D06_ROUTES[0]
    split_root = tmp_path / "separate-package-root"
    split_root.mkdir()
    split_paths = {}
    for name, relative in snapshots[split_route].source_paths.items():
        filename = Path(relative).name
        (split_root / filename).write_bytes(
            (Path(snapshots[split_route].root) / relative).read_bytes(),
        )
        split_paths[name] = filename
    split_snapshots = dict(snapshots)
    split_snapshots[split_route] = capture_source_snapshot(
        split_root, routes[split_route], split_paths,
    )
    mismatch = apply_optimize_bounded_block_risk_gate(
        _upstream_ready(), envelopes, receipt,
        required_source_hashes_by_envelope=routes,
        source_snapshots_by_envelope=split_snapshots,
    )
    assert mismatch["status"] == "ABSTAIN_OPTIMIZE_D06_BOUNDED_RISK"
    assert any("one immutable source root" in reason for reason in mismatch["reasons"])
    assert mismatch["source_verification"]["root_binding"]["distinct_root_count"] == 2
    assert set(result["reader_summary"]) == set(_D06_ROUTES)
    assert all(row["source_read_mode"] == "immutable_snapshot"
               for row in result["reader_summary"].values())
    assert all(row["block_denominator"]["planned"] == 2000
               for row in result["reader_summary"].values())
    assert all(row["assigned_arm_run_denominator"]["failed"] == 0
               for row in result["reader_summary"].values())
    assert result["reader_decision"]["dependence_method"] == "corrected_markov_pseudo_gap_bernstein_support_only"
    assert result["reader_decision"]["status"] == "CONDITIONAL_MARKOV_PASS_BOTH_COMPARISONS"
    assert result["planned_block_join"]["status"] == "STRUCTURALLY_JOINED_NOT_AUTHENTICATED"
    assert result["planned_block_join"]["denominator"] == {
        "unit": "planned_block_by_arm", "planned": 6000,
        "valid": 6000, "failed": 0,
        "cost_ledger_failed_claims": 0, "unresolved": 0,
    }
    assert result["planned_block_join"]["failure_authority_authenticated"] is False
    assert result["markov_receipt_denominator"] == {
        "unit": "D06_markov_receipt", "planned": 3, "valid": 3,
        "failed": 0, "abstained": 0,
    }
    assert result["budget_receipt_summary"]["status"] == "CALL_BUDGET_PASS"
    assert result["budget_receipt_summary"]["denominators"] == {
        "unit": "D06_optimizer_arm_run", "planned": 3,
        "valid": 3, "failed": 0, "abstained": 0,
    }
    assert result["budget_receipt_summary"]["arms"]["same_budget_slsqp"]["run_status"] == "success"
    assert result["reader_summary"]["trainable_w"]["gamma_ps_lower_assumed"] == 1.0
    assert result["reader_summary"]["trainable_w"]["trainable_w_lower_bound"] > 0.0
    assert all(value > 0.0 for value in result["reader_summary"]["trainable_w"]["comparison_lower_bounds"].values())
    assert result["physical_score"] is None and result["certified"] is False


def test_d06_snapshot_reader_rejects_common_omission_from_plan_and_chain(tmp_path):
    envelopes, receipt, routes, snapshots = _d06_snapshot_bundle(
        tmp_path, drop_score_block_id=200,
    )
    result = _apply_d06_snapshot_gate(
        _upstream_ready(), envelopes, receipt,
        required_source_hashes_by_envelope=routes,
        source_snapshots_by_envelope=snapshots,
    )

    assert result["status"] == "ABSTAIN_OPTIMIZE_D06_SNAPSHOT_READER"
    assert any("RunSpec plan" in reason for reason in result["reasons"])
    assert result["planned_block_join"]["status"] == "ABSTAIN_Q_MATRIX_PLAN_MISMATCH"
    assert result["planned_block_join"]["q_matrix"]["missing_count"] == 1
    assert result["planned_block_join"]["denominator"]["unresolved"] == 6000
    assert result["physical_score"] is None


def test_d06_snapshot_reader_rejects_unsigned_failure_ledger_label(tmp_path):
    envelopes, receipt, routes, snapshots = _d06_snapshot_bundle(
        tmp_path, unauthenticated_failure_block_id=200,
    )
    result = _apply_d06_snapshot_gate(
        _upstream_ready(), envelopes, receipt,
        required_source_hashes_by_envelope=routes,
        source_snapshots_by_envelope=snapshots,
    )

    assert result["status"] == "ABSTAIN_OPTIMIZE_D06_SNAPSHOT_READER"
    assert any("without independent event authority" in reason for reason in result["reasons"])
    assert result["planned_block_join"]["status"] == "ABSTAIN_TERMINAL_LEDGER_UNRESOLVED"
    assert result["planned_block_join"]["denominator"] == {
        "unit": "planned_block_by_arm", "planned": 6000,
        "valid": 5999, "failed": 0,
        "cost_ledger_failed_claims": 1, "unresolved": 1,
    }
    assert result["planned_block_join"]["by_arm"]["same_budget_slsqp"] == {
        "planned": 2000, "valid": 1999, "failed": 0,
        "cost_ledger_failed_claims": 1, "unresolved": 1,
    }
    assert result["physical_score"] is None


def _rewrite_d06_budget_receipt(tmp_path, envelopes, routes, snapshots, payload):
    digest = hashlib.sha256(payload).hexdigest()
    for route in _D06_ROUTES:
        root = tmp_path / route
        (root / "budget_receipt.bin").write_bytes(payload)
        routes[route]["budget_receipt"] = digest
        envelopes[route]["source_hashes"] = routes[route]
        paths = {
            name: f"{route}/{name}.npz" if name == "score_matrix"
            else f"{route}/{name}.json" if name == "score_map"
            else f"{route}/{name}.bin"
            for name in routes[route]
        }
        snapshots[route] = capture_source_snapshot(tmp_path, routes[route], paths)


def test_d06_snapshot_gate_abstains_when_one_arm_exceeds_call_cap(tmp_path):
    envelopes, receipt, routes, snapshots = _d06_snapshot_bundle(tmp_path)
    source = tmp_path / _D06_ROUTES[0] / "budget_receipt.bin"
    budget = json.loads(source.read_bytes())
    arm = budget["arms"]["trainable_w"]
    event = dict(arm["events"][-1])
    event.update({
        "sequence": len(arm["events"]),
        "event_id": f"{arm['run_id']}-over-cap",
        "call_kind": "objective",
        "origin": "finite_difference_probe",
    })
    arm["events"].append(event)
    arm["native_counts"]["objective"] += 1
    payload = json.dumps(budget, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
    _rewrite_d06_budget_receipt(tmp_path, envelopes, routes, snapshots, payload)

    state = _upstream_ready()
    result = _apply_d06_snapshot_gate(
        state, envelopes, receipt,
        required_source_hashes_by_envelope=routes,
        source_snapshots_by_envelope=snapshots,
    )

    assert result["status"] == "ABSTAIN_OPTIMIZE_D06_SNAPSHOT_READER"
    assert state.status["statistical"] == "abstained"
    assert result["budget_receipt_summary"]["status"] == "ABSTAIN_CALL_BUDGET_EXCEEDED"
    assert result["budget_receipt_summary"]["arms"]["trainable_w"]["total_calls"] == 161
    assert result["budget_receipt_summary"]["denominators"]["failed"] == 1
    assert result["physical_score"] is None


def test_d06_snapshot_gate_requires_external_expected_runspec_hash(tmp_path):
    envelopes, receipt, routes, snapshots = _d06_snapshot_bundle(tmp_path)
    state = _upstream_ready()

    result = _raw_apply_d06_snapshot_gate(
        state, envelopes, receipt,
        required_source_hashes_by_envelope=routes,
        source_snapshots_by_envelope=snapshots,
    )

    assert result["status"] == "ABSTAIN_OPTIMIZE_D06_SNAPSHOT_READER"
    assert state.status["statistical"] == "abstained"
    assert any("expected frozen RunSpec SHA-256" in reason for reason in result["reasons"])


def test_d06_iut_snapshot_gate_is_separate_and_binds_numerical_error_receipt(tmp_path):
    envelopes, receipt, routes, snapshots = _d06_snapshot_bundle(
        tmp_path, decision_mode="iut",
    )
    result = _apply_d06_snapshot_gate(
        _upstream_ready(), envelopes, receipt,
        required_source_hashes_by_envelope=routes,
        source_snapshots_by_envelope=snapshots,
        decision_mode="iut",
    )
    assert result["status"] == "DRAFT_PENDING_TASK_VALIDATION"
    assert result["reader_decision"]["status"] == "CONDITIONAL_IUT_JOINT_PASS"
    assert result["reader_decision"]["ratio_interval"] is None
    assert result["reader_simultaneous_decision"]["dependence_method"] == (
        "corrected_markov_pseudo_gap_bernstein_support_only"
    )
    assert result["numerical_error_receipt_denominator"] == {
        "planned": 1, "valid": 1, "failed": 0, "abstained": 0,
    }
    assert result["source_verification"]["denominator"] == {
        "unit": "source_file", "planned": 33, "valid": 33,
        "failed": 0, "abstained": 0, "not_run": 0,
    }
    assert result["physical_score"] is None and result["certified"] is False

    high_root = tmp_path / "high-error"
    high_root.mkdir()
    high_envelopes, high_receipt, high_routes, high_snapshots = _d06_snapshot_bundle(
        high_root, decision_mode="iut", epsilon_num=0.2,
    )
    high_error = _apply_d06_snapshot_gate(
        _upstream_ready(), high_envelopes, high_receipt,
        required_source_hashes_by_envelope=high_routes,
        source_snapshots_by_envelope=high_snapshots,
        decision_mode="iut",
    )
    assert high_error["status"] == "ABSTAIN_OPTIMIZE_D06_SNAPSHOT_READER"
    assert high_error["reader_decision"]["status"] == "CONDITIONAL_IUT_JOINT_ABSTAIN"
    assert high_error["numerical_error_receipt"]["epsilon_num"] == 0.2

    bad_root = tmp_path / "bad-binding"
    bad_root.mkdir()
    bad_envelopes, bad_receipt, bad_routes, bad_snapshots = _d06_snapshot_bundle(
        bad_root, decision_mode="iut", matrix_hash_override="f" * 64,
    )
    failed_state = _upstream_ready()
    rejected = _apply_d06_snapshot_gate(
        failed_state, bad_envelopes, bad_receipt,
        required_source_hashes_by_envelope=bad_routes,
        source_snapshots_by_envelope=bad_snapshots,
        decision_mode="iut",
    )
    assert rejected["status"] == "ABSTAIN_OPTIMIZE_D06_SNAPSHOT_READER"
    assert failed_state.status["statistical"] == "abstained"
    assert "not bound to the captured score matrix" in rejected["reasons"][0]


def test_d06_iut_snapshot_gate_abstains_when_numerical_receipt_is_missing(tmp_path):
    envelopes, receipt, routes, snapshots = _d06_snapshot_bundle(
        tmp_path, decision_mode="iut",
    )
    route = _D06_ROUTES[0]
    paths = {
        name: f"{name}.npz" if name == "score_matrix"
        else f"{name}.json" if name == "score_map"
        else f"{name}.bin"
        for name in routes[route] if name != "numerical_error_receipt"
    }
    snapshots[route] = capture_source_snapshot(
        tmp_path, routes[route], {
            name: f"{route}/{path}" for name, path in paths.items()
        },
    )
    state = _upstream_ready()
    result = _apply_d06_snapshot_gate(
        state, envelopes, receipt,
        required_source_hashes_by_envelope=routes,
        source_snapshots_by_envelope=snapshots,
        decision_mode="iut",
    )
    assert result["status"] == "ABSTAIN_OPTIMIZE_D06_SNAPSHOT_READER"
    assert result["numerical_error_receipt_denominator"] == {
        "planned": 1, "valid": 0, "failed": 1, "abstained": 0,
    }
    assert state.status["statistical"] == "abstained"


def test_d06_snapshot_reader_abstains_when_receipt_denominator_disagrees(tmp_path):
    envelopes, receipt, routes, snapshots = _d06_snapshot_bundle(tmp_path)
    receipt["denominators"]["paired_macroblocks"]["planned"] = 11
    receipt["denominators"]["paired_macroblocks"]["valid"] = 11
    state = _upstream_ready()
    result = _apply_d06_snapshot_gate(
        state, envelopes, receipt,
        required_source_hashes_by_envelope=routes,
        source_snapshots_by_envelope=snapshots,
    )
    assert result["status"] == "ABSTAIN_OPTIMIZE_D06_SNAPSHOT_READER"
    assert state.status["statistical"] == "abstained"
    assert any("receipt denominators" in reason for reason in result["reasons"])
    assert result["physical_score"] is None


def test_d06_snapshot_reader_abstains_when_observed_effect_thresholds_fail(tmp_path):
    envelopes, receipt, routes, snapshots = _d06_snapshot_bundle(
        tmp_path, release_signal=False,
    )
    state = _upstream_ready()
    result = _apply_d06_snapshot_gate(
        state, envelopes, receipt,
        required_source_hashes_by_envelope=routes,
        source_snapshots_by_envelope=snapshots,
    )
    assert result["status"] == "ABSTAIN_OPTIMIZE_D06_SNAPSHOT_READER"
    assert state.status["statistical"] == "abstained"
    assert result["reader_decision"]["status"] == "CONDITIONAL_NO_FAMILYWISE_RELEASE"
    assert result["physical_score"] is None and result["certified"] is False


def test_d06_f0_box_iut_snapshot_gate_binds_reference_model_and_uniform_error(tmp_path):
    envelopes, receipt, routes, snapshots = _d06_snapshot_bundle(
        tmp_path, decision_mode="f0_box_iut",
    )
    state = _upstream_ready()
    result = _apply_d06_snapshot_gate(
        state, envelopes, receipt,
        required_source_hashes_by_envelope=routes,
        source_snapshots_by_envelope=snapshots,
        decision_mode="f0_box_iut",
    )

    assert result["status"] == "DRAFT_PENDING_TASK_VALIDATION"
    assert result["decision_mode"] == "f0_box_iut"
    assert result["reader_decision"]["status"] == "CONDITIONAL_F0_ROBUST_IUT_PASS"
    assert result["reader_decision"]["alpha_ledger"] == {
        "reference_set_miss": 0.01,
        "stationary_markov_iut": 0.039,
        "path_tv_once": 0.001,
        "total": 0.05,
        "IUT_comparator_multiplicity_division": 1,
    }
    assert result["reader_decision"]["positive_denominator_witness"][
        "observed_for_every_reference_in_box"
    ] is True
    assert set(result["reader_decision"]["contrast_tests"]) == {
        "same_budget_slsqp", "degree4_chebyshev",
    }
    assert result["f0_reference_summary"]["reference_id"] == "synthetic-independent-f0-reference"
    assert result["f0_reference_source_denominator"] == {
        "planned": 4, "valid": 4, "failed": 0, "abstained": 0,
    }
    assert result["numerical_error_receipt"]["scientific_validity"].startswith(
        "requires independent review"
    )
    assert result["source_verification"]["denominator"] == {
        "unit": "source_file", "planned": 45, "valid": 45,
        "failed": 0, "abstained": 0, "not_run": 0,
    }
    assert result["physical_score"] is None and result["certified"] is False


def test_d06_f0_union_iut_uses_one_markov_budget_and_common_denominator_witness(tmp_path):
    envelopes, receipt, routes, snapshots = _d06_snapshot_bundle(
        tmp_path, decision_mode="f0_box_iut", f0_union=True,
    )
    result = _apply_d06_snapshot_gate(
        _upstream_ready(), envelopes, receipt,
        required_source_hashes_by_envelope=routes,
        source_snapshots_by_envelope=snapshots,
        decision_mode="f0_box_iut",
    )

    assert result["status"] == "DRAFT_PENDING_TASK_VALIDATION"
    decision = result["reader_decision"]
    assert decision["status"] == "CONDITIONAL_F0_ROBUST_IUT_PASS"
    assert decision["reference_union_box_ids"] == ["mass-left-half", "mass-right-half"]
    assert decision["reference_union_box_count"] == 2
    assert decision["positive_denominator_witness"][
        "observed_for_every_reference_in_union"
    ] is True
    assert "then apply one fixed-null Markov radius" in decision["union_inference_rule"]
    assert decision["alpha_ledger"]["total"] == 0.05
    assert decision["alpha_ledger"]["IUT_comparator_multiplicity_division"] == 1
    assert result["f0_reference_summary"]["geometry"] == "finite_union_of_product_boxes"
    assert len(result["f0_reference_summary"]["f0_scale_boxes_by_id"]) == 2
    assert result["physical_score"] is None and result["certified"] is False


def test_d06_single_box_union_keeps_union_scope_and_serializes(tmp_path):
    envelopes, receipt, routes, snapshots = _d06_snapshot_bundle(
        tmp_path, decision_mode="f0_box_iut", f0_union=True, f0_union_box_count=1,
    )
    result = _apply_d06_snapshot_gate(
        _upstream_ready(), envelopes, receipt,
        required_source_hashes_by_envelope=routes,
        source_snapshots_by_envelope=snapshots,
        decision_mode="f0_box_iut",
    )

    decision = result["reader_decision"]
    assert decision["reference_union_box_ids"] == ["mass-left-half"]
    assert decision["reference_union_box_count"] == 1
    assert decision["decision_envelope_scope"] == (
        "minimum over a finite union of positive outer product boxes"
    )
    assert decision["positive_denominator_witness"][
        "observed_for_every_reference_in_union"
    ] is True
    assert len(decision["boxwise_decisions"]) == 1
    assert "then apply one fixed-null Markov radius" in decision["union_inference_rule"]
    json.dumps(decision, sort_keys=True, allow_nan=False)


def test_d06_f0_union_reader_rejects_duplicate_box_ids(tmp_path):
    envelopes, receipt, routes, snapshots = _d06_snapshot_bundle(
        tmp_path, decision_mode="f0_box_iut", f0_union=True,
        f0_union_duplicate_ids=True,
    )
    result = _apply_d06_snapshot_gate(
        _upstream_ready(), envelopes, receipt,
        required_source_hashes_by_envelope=routes,
        source_snapshots_by_envelope=snapshots,
        decision_mode="f0_box_iut",
    )

    assert result["status"] == "ABSTAIN_OPTIMIZE_D06_SNAPSHOT_READER"
    assert "box IDs must be unique" in result["reasons"][0]
    assert result["physical_score"] is None


def test_d06_f0_box_iut_abstains_on_unfunded_coverage_or_shared_chain_claim(tmp_path):
    bad_coverage_root = tmp_path / "bad-coverage"
    bad_coverage_root.mkdir()
    envelopes, receipt, routes, snapshots = _d06_snapshot_bundle(
        bad_coverage_root, decision_mode="f0_box_iut", f0_alpha_miss=0.02,
    )
    bad_coverage = _apply_d06_snapshot_gate(
        _upstream_ready(), envelopes, receipt,
        required_source_hashes_by_envelope=routes,
        source_snapshots_by_envelope=snapshots,
        decision_mode="f0_box_iut",
    )
    assert bad_coverage["status"] == "ABSTAIN_OPTIMIZE_D06_SNAPSHOT_READER"
    assert "miss-probability" in bad_coverage["reasons"][0]

    same_chain_root = tmp_path / "same-chain"
    same_chain_root.mkdir()
    envelopes, receipt, routes, snapshots = _d06_snapshot_bundle(
        same_chain_root, decision_mode="f0_box_iut", independent_reference=False,
    )
    same_chain = _apply_d06_snapshot_gate(
        _upstream_ready(), envelopes, receipt,
        required_source_hashes_by_envelope=routes,
        source_snapshots_by_envelope=snapshots,
        decision_mode="f0_box_iut",
    )
    assert same_chain["status"] == "ABSTAIN_OPTIMIZE_D06_SNAPSHOT_READER"
    assert "independence declaration" in same_chain["reasons"][0]


def test_d06_f0_box_iut_abstains_if_uniform_error_or_effect_gate_fails(tmp_path):
    wrong_scope_root = tmp_path / "wrong-scope"
    wrong_scope_root.mkdir()
    envelopes, receipt, routes, snapshots = _d06_snapshot_bundle(
        wrong_scope_root, decision_mode="f0_box_iut",
        uniform_error_scope="each_arm_each_paired_macroblock_score_at_f0_hat_only",
    )
    wrong_scope = _apply_d06_snapshot_gate(
        _upstream_ready(), envelopes, receipt,
        required_source_hashes_by_envelope=routes,
        source_snapshots_by_envelope=snapshots,
        decision_mode="f0_box_iut",
    )
    assert wrong_scope["status"] == "ABSTAIN_OPTIMIZE_D06_SNAPSHOT_READER"
    assert "uniformly over the complete F0 set" in wrong_scope["reasons"][0]

    no_effect_root = tmp_path / "no-effect"
    no_effect_root.mkdir()
    envelopes, receipt, routes, snapshots = _d06_snapshot_bundle(
        no_effect_root, decision_mode="f0_box_iut", release_signal=False,
    )
    no_effect = _apply_d06_snapshot_gate(
        _upstream_ready(), envelopes, receipt,
        required_source_hashes_by_envelope=routes,
        source_snapshots_by_envelope=snapshots,
        decision_mode="f0_box_iut",
    )
    assert no_effect["status"] == "ABSTAIN_OPTIMIZE_D06_SNAPSHOT_READER"
    assert no_effect["reader_decision"]["status"] == "CONDITIONAL_F0_ROBUST_IUT_ABSTAIN"

    high_error_root = tmp_path / "high-uniform-error"
    high_error_root.mkdir()
    envelopes, receipt, routes, snapshots = _d06_snapshot_bundle(
        high_error_root, decision_mode="f0_box_iut", epsilon_num=0.2,
    )
    high_error = _apply_d06_snapshot_gate(
        _upstream_ready(), envelopes, receipt,
        required_source_hashes_by_envelope=routes,
        source_snapshots_by_envelope=snapshots,
        decision_mode="f0_box_iut",
    )
    assert high_error["status"] == "ABSTAIN_OPTIMIZE_D06_SNAPSHOT_READER"
    assert high_error["reader_decision"]["status"] == "CONDITIONAL_F0_ROBUST_IUT_ABSTAIN"
    assert high_error["reader_decision"]["epsilon_num"] == 0.2


def test_d06_f0_box_iut_binds_upstream_d04_validation_hash(tmp_path):
    envelopes, receipt, routes, snapshots = _d06_snapshot_bundle(
        tmp_path, decision_mode="f0_box_iut",
    )
    state = _upstream_ready()
    state.evidence_hash["reference"] = "f" * 64
    result = _apply_d06_snapshot_gate(
        state, envelopes, receipt,
        required_source_hashes_by_envelope=routes,
        source_snapshots_by_envelope=snapshots,
        decision_mode="f0_box_iut",
    )
    assert result["status"] == "ABSTAIN_OPTIMIZE_D06_SNAPSHOT_READER"
    assert "validated D04 reference stage" in result["reasons"][0]


def test_d06_snapshot_reader_rejects_route_specific_markov_inputs(tmp_path):
    envelopes, receipt, routes, snapshots = _d06_snapshot_bundle(tmp_path)
    envelopes["degree4_chebyshev"]["dependence"]["gamma_ps_lower"] = 0.5
    state = _upstream_ready()
    result = _apply_d06_snapshot_gate(
        state, envelopes, receipt,
        required_source_hashes_by_envelope=routes,
        source_snapshots_by_envelope=snapshots,
    )
    assert result["status"] == "ABSTAIN_OPTIMIZE_D06_SNAPSHOT_READER"
    assert state.status["statistical"] == "abstained"
    assert any("shared Markov gap" in reason for reason in result["reasons"])


def test_d06_snapshot_reader_rejects_inexact_integer_to_float64_q_values(tmp_path):
    envelopes, receipt, routes, snapshots = _d06_snapshot_bundle(
        tmp_path, q_inexact_integer=True,
    )
    result = _apply_d06_snapshot_gate(
        _upstream_ready(), envelopes, receipt,
        required_source_hashes_by_envelope=routes,
        source_snapshots_by_envelope=snapshots,
    )
    assert result["status"] == "ABSTAIN_OPTIMIZE_D06_SNAPSHOT_READER"
    assert any("not exactly representable as float64" in reason
               for reason in result["reasons"])
    assert result["physical_score"] is None


def test_d06_snapshot_reader_reconciles_gamma_receipt_bytes_with_envelope(tmp_path):
    envelopes, receipt, routes, snapshots = _d06_snapshot_bundle(
        tmp_path, receipt_gamma=0.5,
    )
    state = _upstream_ready()
    result = _apply_d06_snapshot_gate(
        state, envelopes, receipt,
        required_source_hashes_by_envelope=routes,
        source_snapshots_by_envelope=snapshots,
    )
    assert result["status"] == "ABSTAIN_OPTIMIZE_D06_SNAPSHOT_READER"
    assert state.status["statistical"] == "abstained"
    assert result["markov_receipt_denominator"] == {
        "unit": "D06_markov_receipt", "planned": 3, "valid": 2,
        "failed": 1, "abstained": 0,
    }
    assert any("differs from the envelope" in reason for reason in result["reasons"])
