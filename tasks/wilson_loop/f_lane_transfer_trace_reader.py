"""Snapshot-only q/h/x reconstruction from a proposed two-sector fit summary.

This is a diagnostic consumer for fitted energies and transition overlaps. It
does not read raw Wilson correlators, produce their fit, estimate uncertainty,
or certify the proposed finite-Nt interpretation.
"""
from __future__ import annotations

from hashlib import sha256
from io import BytesIO
import json
import math
from pathlib import Path
from typing import Any

import numpy as np

from core.source_integrity import SourceByteSnapshot


MANIFEST_SCHEMA = "wilson-f-transfer-fit-manifest-v1"
FIT_SCHEMA = "wilson-f-two-sector-spectrum-fit-v1"
RESULT_SCHEMA = "wilson-f-transfer-trace-reconstruction-v2"
CHART_LOG_AMPLITUDE_BOUNDS = (-12.0, 4.0)
CHART_RECTANGULAR_BOUNDS = (-5.0, 5.0)
RADIUS_ORDER = (2, 3)
KERNEL_ORDER = ("identity", "APE", "stout")
TIME_EXTENTS = (5, 6)
TEMPORAL_EXTENTS = (16, 32)
CONTRACT_PATH = Path(__file__).with_name("lane_contract_v2.json")
_MANIFEST_KEYS = {
    "schema", "split_id", "chain_id", "geometry", "action", "radius_order",
    "kernel_order", "time_extents", "temporal_extents", "fit_summary_sha256",
    "source_protocol_sha256",
}
_FIT_KEYS = {
    "schema", "radius_order", "kernel_order", "vacuum_energies",
    "static_energies_by_R", "transition_overlaps_by_R",
}


def _reject_duplicate_keys(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON key: {key}")
        result[key] = value
    return result


def _strict_json(snapshot: SourceByteSnapshot, name: str) -> tuple[dict[str, Any], bytes]:
    payload = snapshot.read_bytes(name)
    if sha256(payload).hexdigest() != snapshot.expected_hashes.get(name):
        raise ValueError(f"{name}: captured bytes do not match expected hash")
    try:
        value = json.loads(
            payload.decode("utf-8"), object_pairs_hook=_reject_duplicate_keys,
            parse_constant=lambda token: (_ for _ in ()).throw(
                ValueError(f"non-finite JSON value {token}")),
        )
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise ValueError(f"{name}: invalid strict JSON") from exc
    if not isinstance(value, dict):
        raise ValueError(f"{name}: JSON root must be an object")
    return value, payload


def _validate_contract(document: dict[str, Any]) -> None:
    if document.get("schema") != "wilson-two-lane-contract-v2":
        raise ValueError("captured lane contract schema mismatch")
    selected = document.get("selected_protocol")
    if not isinstance(selected, dict):
        raise ValueError("captured lane contract lacks selected_protocol object")
    try:
        force = selected["ground_state_discrete_static_force"]
        spectral = force["spectral_evidence_plan"]
        q_contract = spectral["q_overlap_contract"]
        trace = q_contract["finite_Nt_trace_decomposition"]
    except (KeyError, TypeError) as exc:
        raise ValueError("captured lane contract lacks the selected F-lane trace definition") from exc
    if not all(isinstance(value, dict) for value in (force, spectral, q_contract, trace)):
        raise ValueError("captured lane contract trace sections must be objects")
    if (trace.get("definition_id") != "two_sector_transfer_trace_qhx_v1"
            or q_contract.get("definition_id") != "bare_basis_squared_overlap_ratio_v1"
            or q_contract.get("kernel_to_basis_operator") != {
                "identity": "identity", "ape_alpha0.4_n5": "APE",
                "spatial_stout_rho0.10_n5": "stout",
            }
            or spectral.get("matched_thermal_Nt") != 32):
        raise ValueError("captured lane contract does not match q/h/x reader semantics")


def _complex_overlap_array(value: object, shape: tuple[int, ...], label: str) -> np.ndarray:
    raw = np.asarray(value, dtype=np.float64)
    if raw.shape != (*shape, 2):
        raise ValueError(f"{label} must contain complex pairs with shape {shape + (2,)}")
    result = raw[..., 0] + 1j * raw[..., 1]
    return result


def _chart_coordinates(vector: np.ndarray, pivot_operator: int) -> tuple[float, ...] | None:
    """Return one chart's real coordinates, or None if the transition is unusable."""
    if vector.shape != (len(KERNEL_ORDER),) or not np.isfinite(vector).all():
        return None
    pivot_abs = float(abs(vector[pivot_operator]))
    if not math.isfinite(pivot_abs) or pivot_abs <= 0.0:
        return None
    rotated = vector * np.exp(-1j * np.angle(vector[pivot_operator]))
    coordinates = [math.log(pivot_abs)]
    coordinates.extend(
        component
        for operator, value in enumerate(rotated)
        if operator != pivot_operator
        for component in (float(value.real), float(value.imag))
    )
    if not all(math.isfinite(value) for value in coordinates):
        return None
    return tuple(coordinates)


def _coordinates_in_bounds(coordinates: tuple[float, ...] | None) -> bool:
    if coordinates is None:
        return False
    log_lower, log_upper = CHART_LOG_AMPLITUDE_BOUNDS
    cart_lower, cart_upper = CHART_RECTANGULAR_BOUNDS
    return (log_lower <= coordinates[0] <= log_upper
            and all(cart_lower <= value <= cart_upper for value in coordinates[1:]))


def _transition_chart_status(vector: object) -> dict[str, Any]:
    """Classify fixed, global-pivot and hybrid encodings for one fitted vector.

    Bounds match the paired CPU chart comparison's amplitude coordinates. They
    are optimizer-coordinate limits, not physical overlap bounds.
    """
    values = np.asarray(vector, dtype=np.complex128)
    magnitudes = np.abs(values) if values.shape == (len(KERNEL_ORDER),) else np.array([])
    if (values.shape != (len(KERNEL_ORDER),) or not np.isfinite(values).all()
            or not np.isfinite(magnitudes).all()):
        return {
            "operator_abs": [None] * len(KERNEL_ORDER),
            "fixed_chart_status": "NOT_EVALUABLE",
            "pivot_chart_status": "NOT_EVALUABLE",
            "hybrid_chart_status": "NOT_EVALUABLE",
            "hybrid_selected_pivot_operator": None,
            "hybrid_selection_reason": "transition_vector_nonfinite_or_malformed",
        }

    operator_abs = [float(abs(value)) for value in values]
    fixed_coordinates = _chart_coordinates(values, 0)
    largest_pivot = int(np.argmax(np.abs(values)))
    pivot_coordinates = _chart_coordinates(values, largest_pivot)
    fixed_status = (
        "IN_BOUNDS" if _coordinates_in_bounds(fixed_coordinates)
        else "OUT_OF_BOUNDS"
    )
    pivot_status = (
        "IN_BOUNDS" if _coordinates_in_bounds(pivot_coordinates)
        else "OUT_OF_BOUNDS"
    )

    op0_abs = operator_abs[0]
    op0_log = math.log(op0_abs) if op0_abs > 0.0 else None
    if op0_log is not None and op0_log >= CHART_LOG_AMPLITUDE_BOUNDS[0]:
        hybrid_pivot = 0
        hybrid_reason = "operator0_meets_log_amplitude_lower_bound"
    else:
        hybrid_pivot = largest_pivot if operator_abs[largest_pivot] > 0.0 else None
        hybrid_reason = ("largest_component_fallback" if hybrid_pivot is not None
                         else "all_zero_transition_no_phase_anchor")
    hybrid_coordinates = (
        _chart_coordinates(values, hybrid_pivot) if hybrid_pivot is not None else None
    )
    if not _coordinates_in_bounds(hybrid_coordinates):
        hybrid_status = "OUT_OF_BOUNDS"
    elif hybrid_pivot == 0:
        hybrid_status = "OP0_IN_BOUNDS"
    else:
        hybrid_status = "ALTERNATE_PIVOT_IN_BOUNDS"

    return {
        "operator_abs": operator_abs,
        "fixed_chart_status": fixed_status,
        "pivot_chart_status": pivot_status,
        "hybrid_chart_status": hybrid_status,
        "hybrid_selected_pivot_operator": hybrid_pivot,
        "hybrid_selection_reason": hybrid_reason,
    }


def _chart_status_counts(rows: list[dict[str, Any]], field: str,
                         categories: tuple[str, ...]) -> dict[str, int]:
    counts = {category: 0 for category in categories}
    for row in rows:
        status = row[field]
        if status not in counts:
            raise ValueError(f"unexpected {field} value: {status!r}")
        counts[status] += 1
    return counts


def _component_values(
    vacuum_energies: np.ndarray,
    static_energies: np.ndarray,
    amplitudes: np.ndarray,
    operator_index: int,
    time_extent: int,
    temporal_extent: int,
) -> dict[str, float]:
    ground_overlap = float(abs(amplitudes[0, 0, operator_index]) ** 2)
    if not math.isfinite(ground_overlap) or ground_overlap <= np.finfo(float).tiny:
        raise ValueError("bare operator has zero or non-finite ground-sector overlap")
    e0 = float(static_energies[0])
    q = sum(
        float(abs(amplitudes[0, n, operator_index]) ** 2) / ground_overlap
        * math.exp(-(float(static_energies[n]) - e0) * time_extent)
        for n in range(1, static_energies.size)
    )
    h = sum(
        float(abs(amplitudes[m, 0, operator_index]) ** 2) / ground_overlap
        * math.exp(-float(vacuum_energies[m]) * (temporal_extent - time_extent))
        for m in range(1, vacuum_energies.size)
    )
    x = sum(
        float(abs(amplitudes[m, n, operator_index]) ** 2) / ground_overlap
        * math.exp(-float(vacuum_energies[m]) * (temporal_extent - time_extent)
                   -(float(static_energies[n]) - e0) * time_extent)
        for m in range(1, vacuum_energies.size)
        for n in range(1, static_energies.size)
    )

    partition = float(np.sum(np.exp(-vacuum_energies * temporal_extent)))
    weights = np.exp(
        -vacuum_energies[:, None] * (temporal_extent - time_extent)
        -static_energies[None, :] * time_extent
    )
    full_diagonal = float(np.sum(weights * np.abs(amplitudes[:, :, operator_index]) ** 2)
                          / partition)
    ground = (ground_overlap * math.exp(-float(vacuum_energies[0])
                                        * (temporal_extent - time_extent)
                                        - e0 * time_extent) / partition)
    ratio = full_diagonal / ground
    reconstructed = 1.0 + q + h + x
    if not all(math.isfinite(value) and value >= 0 for value in (q, h, x, ratio)):
        raise ValueError("q/h/x reconstruction produced a negative or non-finite component")
    return {
        "q": float(q), "h": float(h), "x": float(x),
        "delta_log": float(math.log1p(q + h + x)),
        "full_to_ground_ratio": float(ratio),
        "reconstructed_ratio": float(reconstructed),
        "decomposition_abs_error": float(abs(ratio - reconstructed)),
    }


def read_transfer_trace_snapshot(
    snapshot: SourceByteSnapshot,
    *, manifest_name: str = "transfer_manifest",
    fit_name: str = "transfer_fit",
    protocol_name: str = "lane_contract",
) -> dict[str, Any]:
    """Read a captured two-sector fit summary and reconstruct the 24 q/h/x cells."""
    if not isinstance(snapshot, SourceByteSnapshot):
        raise ValueError("snapshot must be a SourceByteSnapshot")
    manifest, _ = _strict_json(snapshot, manifest_name)
    if set(manifest) != _MANIFEST_KEYS or manifest.get("schema") != MANIFEST_SCHEMA:
        raise ValueError("Wilson transfer manifest keys or schema mismatch")
    split_id = manifest.get("split_id")
    if (not isinstance(split_id, str) or not split_id.upper().startswith("F")
            or any(marker in split_id.lower()
                   for marker in ("gap", "validation", "holdout", "sealed", "confirmation"))):
        raise ValueError("Wilson transfer reader accepts only an open F calibration/development split")
    if (not isinstance(manifest.get("chain_id"), str) or not manifest["chain_id"].strip()
            or manifest.get("geometry") != "S16T16"
            or manifest.get("action") != "wilson_gauge_beta6"
            or manifest.get("radius_order") != list(RADIUS_ORDER)
            or manifest.get("kernel_order") != list(KERNEL_ORDER)
            or manifest.get("time_extents") != list(TIME_EXTENTS)
            or manifest.get("temporal_extents") != list(TEMPORAL_EXTENTS)):
        raise ValueError("Wilson transfer manifest identity, geometry, action or axis order mismatch")

    protocol, protocol_bytes = _strict_json(snapshot, protocol_name)
    protocol_hash = sha256(protocol_bytes).hexdigest()
    if protocol_hash != manifest.get("source_protocol_sha256"):
        raise ValueError("Wilson transfer protocol bytes do not match the manifest hash")
    _validate_contract(protocol)

    fit, fit_bytes = _strict_json(snapshot, fit_name)
    fit_hash = sha256(fit_bytes).hexdigest()
    if fit_hash != manifest.get("fit_summary_sha256"):
        raise ValueError("Wilson transfer fit bytes do not match the manifest hash")
    if set(fit) != _FIT_KEYS or fit.get("schema") != FIT_SCHEMA:
        raise ValueError("Wilson transfer fit keys or schema mismatch")
    if fit.get("radius_order") != list(RADIUS_ORDER) or fit.get("kernel_order") != list(KERNEL_ORDER):
        raise ValueError("Wilson transfer fit semantic axis order mismatch")
    static_by_radius = fit.get("static_energies_by_R")
    overlaps_by_radius = fit.get("transition_overlaps_by_R")
    if (not isinstance(static_by_radius, dict)
            or set(static_by_radius) != {str(radius) for radius in RADIUS_ORDER}
            or not isinstance(overlaps_by_radius, dict)
            or set(overlaps_by_radius) != {str(radius) for radius in RADIUS_ORDER}):
        raise ValueError("Wilson transfer fit must contain exactly the selected R=2,3 rows")
    eps = np.asarray(fit.get("vacuum_energies"), dtype=np.float64)
    if (eps.ndim != 1 or eps.size < 2 or not np.all(np.isfinite(eps))
            or eps[0] != 0.0 or np.any(np.diff(eps) <= 0)):
        raise ValueError("vacuum energies must be finite, ordered and normalized to eps_0=0")

    rows = []
    failed = []
    transition_rows = []
    for radius in RADIUS_ORDER:
        static = np.asarray(static_by_radius[str(radius)], dtype=np.float64)
        if (static.ndim != 1 or static.size < 2 or not np.all(np.isfinite(static))
                or static[0] <= 0 or np.any(np.diff(static) <= 0)):
            raise ValueError(f"R={radius}: static energies must be positive and strictly ordered")
        amplitudes = _complex_overlap_array(
            overlaps_by_radius[str(radius)],
            (eps.size, static.size, len(KERNEL_ORDER)), f"R={radius} transition overlaps",
        )
        for vacuum_state in range(eps.size):
            for static_state in range(static.size):
                chart_status = _transition_chart_status(
                    amplitudes[vacuum_state, static_state]
                )
                transition_rows.append({
                    "R": radius,
                    "vacuum_state": vacuum_state,
                    "static_state": static_state,
                    **chart_status,
                })
        for kernel_index, kernel in enumerate(KERNEL_ORDER):
            for time_extent in TIME_EXTENTS:
                for temporal_extent in TEMPORAL_EXTENTS:
                    planned_key = {"R": radius, "kernel_id": kernel,
                                   "T": time_extent, "N_t": temporal_extent}
                    try:
                        components = _component_values(
                            eps, static, amplitudes, kernel_index,
                            time_extent, temporal_extent,
                        )
                    except (ValueError, OverflowError, FloatingPointError) as exc:
                        failed.append({**planned_key, "reason": str(exc)})
                    else:
                        rows.append({**planned_key, **components})
    planned = len(RADIUS_ORDER) * len(KERNEL_ORDER) * len(TIME_EXTENTS) * len(TEMPORAL_EXTENTS)
    valid = len(rows)
    planned_transitions = sum(
        eps.size * np.asarray(static_by_radius[str(radius)]).size
        for radius in RADIUS_ORDER
    )
    if len(transition_rows) != planned_transitions:
        raise ValueError("transition chart denominator is inconsistent with spectrum axes")
    return {
        "schema": RESULT_SCHEMA,
        "status": "diagnostic_only" if valid == planned else "ABSTAIN_INVALID_TRANSFER_CELLS",
        "certified": False, "physical_score": None,
        "split_id": split_id, "chain_id": manifest["chain_id"],
        "source_file_denominator": {
            "unit": "captured_source_file", "planned": 3, "valid": 3,
            "failed": 0, "abstained": 0,
        },
        "source_hashes": {
            manifest_name: snapshot.expected_hashes[manifest_name],
            fit_name: fit_hash, protocol_name: protocol_hash,
        },
        "component_definition": {
            "q": "m=0,n>0; excited static-source states with vacuum ground",
            "h": "m>0,n=0; excited vacuum states with static-source ground",
            "x": "m>0,n>0; both transfer sectors excited",
            "normalization": "C_kk/C_kk^(0,0)=1+q+h+x; delta_log=log1p(q+h+x)",
            "fit_input": "caller-supplied fitted energies and transition overlaps; raw fits are not performed here",
        },
        "transition_chart_contract": {
            "unit": "R_vacuum_state_static_state_transition_vector",
            "planned": planned_transitions,
            "bounds": {
                "log_pivot_amplitude": list(CHART_LOG_AMPLITUDE_BOUNDS),
                "nonpivot_real_imag": list(CHART_RECTANGULAR_BOUNDS),
            },
            "scope": (
                "fitted-point coordinate feasibility under the existing paired CPU chart bounds; "
                "not a physical overlap floor, uncertainty bound, or contamination receipt"
            ),
            "fixed_status_counts": _chart_status_counts(
                transition_rows, "fixed_chart_status",
                ("IN_BOUNDS", "OUT_OF_BOUNDS", "NOT_EVALUABLE"),
            ),
            "pivot_status_counts": _chart_status_counts(
                transition_rows, "pivot_chart_status",
                ("IN_BOUNDS", "OUT_OF_BOUNDS", "NOT_EVALUABLE"),
            ),
            "hybrid_status_counts": _chart_status_counts(
                transition_rows, "hybrid_chart_status",
                ("OP0_IN_BOUNDS", "ALTERNATE_PIVOT_IN_BOUNDS",
                 "OUT_OF_BOUNDS", "NOT_EVALUABLE"),
            ),
        },
        "cell_denominator": {"unit": "R_kernel_T_Nt_cell", "planned": planned,
                             "valid": valid, "failed": len(failed), "abstained": 0},
        "physical_measurement_denominator": {
            "unit": "authorized_production_measurement", "planned": 0,
            "valid": 0, "failed": 0, "abstained": 0,
        },
        "certification_gate_denominator": {
            "unit": "F_lane_certification_gate", "planned": 1,
            "valid": 0, "failed": 0, "abstained": 1,
        },
        "transition_chart_status": transition_rows,
        "cells": rows, "failure_reasons": failed,
        "open_gates": [
            "proposed endpoint factorization and source/sink timing still require independent review",
            "input is a fit summary; this reader does not parse or fit raw C_ij(R,t) correlators",
            "no covariance, simultaneous confidence interval, coverage, or q/h/x upper bound is computed",
            "no matched-Nt thermal receipt, force propagation, reviewer identity, or authorization is established",
        ],
    }
