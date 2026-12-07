"""Derive the Wilson F force summary from one immutable source snapshot.

This reader derives the positive reference-force lower bound from a paired
identity/stout statistical lower bound and same-snapshot q/h/x/model envelopes.
It does not fit the force interval or establish GEVP/thermal coverage. Per-Nt
planned IDs are checked against separately captured frozen-plan bytes, but the
plan's precommit timing, referenced proofs, reviewer identity, and physical
bounds are not authenticated here.
"""
from __future__ import annotations

import hashlib
import json
import math
from collections.abc import Mapping
from fractions import Fraction
from io import BytesIO
from pathlib import Path
from typing import Any
from zipfile import BadZipFile

import numpy as np

from core.npz_safety import validate_npz_payload
from core.source_integrity import SourceByteSnapshot

from .evidence_adapter import _F_ROUTES, apply_wilson_force_gate
from .force_budget import (
    REFERENCE_FORCE_STATISTICAL_ESTIMAND,
    derive_positive_force_reference_bridge,
    propagate_absolute_force_budget,
    propagate_force_budget,
)
from .lane_contract import LATTICE_FORCE_UNITS
from .spectral_q_bound_reader import (
    FORCE_Q_CORNER_LABELS,
    FORCE_Q_KERNEL_ORDER,
    KERNELS,
    R_VALUES,
    read_spectral_q_bounds,
)


SCHEMA = "wilson-f-force-summary-input-v8-nonoverlap-model-remainder"
V7_SCHEMA = "wilson-f-force-summary-input-v7-source-bound-estimator-bridge"
V6_SCHEMA = "wilson-f-force-summary-input-v6-block-length-reference-bridge"
LEGACY_SCHEMA = "wilson-f-force-summary-input-v3"
JOINT_HX_SCHEMA = "wilson-f-force-summary-input-v4-joint-hx"
_COMMON_REQUIRED = frozenset({
    "schema", "units", "stout_force_estimate", "stout_force_interval_lower",
    "stout_force_interval_upper", "positive_force_scale_statistical_lower",
    "positive_force_scale_statistical_lower_by_block_length",
    "positive_force_scale_estimand", "identity_model_truncation_bound",
    "statistical_halfwidth", "model_truncation_bound",
    "invalid_force_interval_draws", "invalid_force_scale_draws",
    "invalid_force_interval_draws_by_block_length",
    "invalid_force_scale_draws_by_block_length",
    "force_kernel_order", "force_corner_order",
})
_REQUIRED_V8 = _COMMON_REQUIRED | {"qhx_corner_bounds", "estimator_bridge"}

_BRIDGE_SCHEMA = "wilson-f-per-radius-fit-minus-proxy-bridge-v2-nonoverlap-remainder"
_MODEL_REMAINDER_SCHEMA = "wilson-f-non-qhx-model-remainder-v1"
_MODEL_REMAINDER_SCOPE = (
    "additional-non-qhx-model-remainder-excluding-fit-minus-proxy-and-q-h-x"
)
_MATRIX_RECEIPT_SCHEMA = "wilson-f-matched-nt16-32-matrix-source-v5"
_FROZEN_PLAN_SCHEMA = "wilson-f-precommitted-configuration-plan-v1"
_SPECTRAL_COVERAGE_SCHEMA = "wilson-f-per-nt-spectral-coverage-v2"
_BRIDGE_REVIEW_SCHEMA = "wilson-f-per-radius-bridge-and-spectral-coverage-review-v4-nonoverlap-remainder"
_BRIDGE_REVIEW_SCOPE = (
    "precommitted-per-nt-denominator; all-selected-kernel-fit-branches-fit-minus-proxy-"
    "enclosures; non-qhx-model-remainder; and per-nt-spectral-coverage"
)
_BRIDGE_COVERAGE_SCOPE = "simultaneous-six-fit-branches-per-kernel-and-radius"
_BRIDGE_COVERAGE_METHOD = "simultaneous-over-6-branches-and-2-endpoints-per-kernel-radius-cell"
_NT_COVERAGE_METHOD = "separate-per-nt-simultaneous-sets-combined-by-product-and-union-bound"
_NT_COVERAGE_EVENT_SCOPE = "all 24 q/h/x corner cells and 4 model cells for this Nt"
_SPECTRAL_COVERAGE_CELLS = tuple(
    f"{component}:{kernel}:{corner}"
    for component in ("q", "h", "x")
    for kernel in FORCE_Q_KERNEL_ORDER
    for corner in FORCE_Q_CORNER_LABELS
) + tuple(
    f"model:{kernel}:R{radius}"
    for kernel in FORCE_Q_KERNEL_ORDER
    for radius in R_VALUES
)
_SPECTRAL_CELL_ALPHA_LIMIT = Fraction(1, 2240)
_MATRIX_DATA_SCHEMA = "wilson-f-matched-nt16-32-raw-matrices-v3"


def _canonical_sha256(value: object) -> str:
    payload = json.dumps(value, sort_keys=True, separators=(",", ":"),
                         ensure_ascii=False, allow_nan=False).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()


def _digest(value: object, name: str) -> str:
    if (not isinstance(value, str) or len(value) != 64
            or any(character not in "0123456789abcdef" for character in value)):
        raise ValueError(f"{name} must be a lowercase SHA-256 digest")
    return value


def _exact_fraction(value: object, name: str) -> Fraction:
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{name} must be a nonempty exact fraction string")
    try:
        return Fraction(value)
    except (ValueError, ZeroDivisionError) as exc:
        raise ValueError(f"{name} must be a finite exact fraction") from exc


def _fraction_upper_binary64(value: Fraction) -> float:
    try:
        result = float(value)
    except OverflowError as exc:
        raise ValueError("estimator bridge bound exceeds finite binary64 range") from exc
    if not math.isfinite(result):
        raise ValueError("estimator bridge bound exceeds finite binary64 range")
    if Fraction.from_float(result) < value:
        result = math.nextafter(result, math.inf)
    if not math.isfinite(result):
        raise ValueError("estimator bridge outward bound exceeds finite binary64 range")
    return result


def _parse_estimator_bridge(value: object, model_by_kernel: Mapping[str, float]) -> dict[str, Any]:
    fields = {
        "schema", "gevp_fit_support_sha256", "matched_matrix_receipt_sha256",
        "estimator_bridge_review_sha256", "additional_model_remainder_receipt_sha256",
        "additional_model_remainder_proof_sha256",
        "branch_coverage_scope",
        "branch_residuals_by_kernel", "additional_model_remainder_exact_by_kernel",
        "branch_set_sha256", "bridge_claim_sha256",
    }
    if not isinstance(value, dict) or set(value) != fields:
        raise ValueError("estimator_bridge fields do not match the frozen v8 contract")
    if value.get("schema") != _BRIDGE_SCHEMA:
        raise ValueError(f"estimator_bridge schema must be {_BRIDGE_SCHEMA!r}")
    if value.get("branch_coverage_scope") != _BRIDGE_COVERAGE_SCOPE:
        raise ValueError("estimator_bridge must cover six fit branches per kernel and radius simultaneously")
    for key in ("gevp_fit_support_sha256", "matched_matrix_receipt_sha256",
                "estimator_bridge_review_sha256", "additional_model_remainder_receipt_sha256",
                "additional_model_remainder_proof_sha256",
                "branch_set_sha256", "bridge_claim_sha256"):
        _digest(value.get(key), f"estimator_bridge.{key}")

    remainder_values = value.get("additional_model_remainder_exact_by_kernel")
    kernels = set(FORCE_Q_KERNEL_ORDER)
    if not isinstance(remainder_values, dict) or set(remainder_values) != kernels:
        raise ValueError(
            "estimator_bridge.additional_model_remainder_exact_by_kernel must cover stout and identity"
        )
    additional_remainders = {
        kernel: _exact_fraction(
            remainder_values[kernel],
            f"estimator_bridge.additional_model_remainder_exact_by_kernel.{kernel}",
        )
        for kernel in FORCE_Q_KERNEL_ORDER
    }
    if any(value < 0 for value in additional_remainders.values()):
        raise ValueError("additional non-q/h/x model remainders must be nonnegative")

    residuals = value.get("branch_residuals_by_kernel")
    if not isinstance(residuals, dict) or set(residuals) != kernels:
        raise ValueError("estimator_bridge must provide stout and identity fit residuals")
    normalized: dict[str, list[dict[str, Any]]] = {}
    radius_intervals: dict[str, dict[str, list[str]]] = {}
    derived_radius_bounds: dict[str, dict[str, float]] = {}
    force_difference_intervals: dict[str, list[str]] = {}
    derived_bounds: dict[str, float] = {}
    total_non_qhx_bounds: dict[str, float] = {}
    for kernel in FORCE_Q_KERNEL_ORDER:
        rows = residuals[kernel]
        if (not isinstance(rows, list) or len(rows) != 12
                or any(not isinstance(row, dict)
                       or set(row) != {"branch_id", "R", "fit_minus_p_interval_exact"}
                       for row in rows)):
            raise ValueError(f"{kernel} estimator bridge must list 12 radius-indexed fit residuals")
        by_id: dict[str, dict[str, Any]] = {}
        endpoints_by_radius: dict[int, list[tuple[Fraction, Fraction]]] = {
            radius: [] for radius in R_VALUES
        }
        for row in rows:
            branch_id = row["branch_id"]
            radius = row["R"]
            endpoints = row["fit_minus_p_interval_exact"]
            if (not isinstance(branch_id, str) or not branch_id.strip()
                    or branch_id in by_id or type(radius) is not int or radius not in R_VALUES
                    or not isinstance(endpoints, list) or len(endpoints) != 2):
                raise ValueError(f"{kernel} estimator bridge contains a malformed or duplicate branch")
            lower = _exact_fraction(endpoints[0], f"{kernel}.{branch_id}.lower")
            upper = _exact_fraction(endpoints[1], f"{kernel}.{branch_id}.upper")
            if lower > upper:
                raise ValueError(f"{kernel}.{branch_id} fit-minus-proxy interval is reversed")
            by_id[branch_id] = {
                "branch_id": branch_id,
                "R": radius,
                "fit_minus_p_interval_exact": [str(lower), str(upper)],
            }
            endpoints_by_radius[radius].append((lower, upper))
        if len(by_id) != 12 or any(len(endpoints_by_radius[r]) != 6 for r in R_VALUES):
            raise ValueError(f"{kernel} estimator bridge must identify six fit variants at each of R=2,3")
        normalized[kernel] = [
            by_id[row["branch_id"]]
            for radius in R_VALUES
            for row in sorted(
                (entry for entry in rows if entry["R"] == radius),
                key=lambda entry: entry["branch_id"],
            )
        ]
        hull_by_radius = {
            radius: (
                min(lower for lower, _ in endpoints_by_radius[radius]),
                max(upper for _, upper in endpoints_by_radius[radius]),
            )
            for radius in R_VALUES
        }
        radius_intervals[kernel] = {
            str(radius): [str(hull_by_radius[radius][0]), str(hull_by_radius[radius][1])]
            for radius in R_VALUES
        }
        derived_radius_bounds[kernel] = {
            str(radius): _fraction_upper_binary64(max(
                abs(hull_by_radius[radius][0]), abs(hull_by_radius[radius][1])
            ))
            for radius in R_VALUES
        }
        lower_force = hull_by_radius[3][0] - hull_by_radius[2][1]
        upper_force = hull_by_radius[3][1] - hull_by_radius[2][0]
        force_difference_intervals[kernel] = [str(lower_force), str(upper_force)]
        maximum_force = max(abs(lower_force), abs(upper_force))
        derived_bounds[kernel] = _fraction_upper_binary64(maximum_force)

    if _canonical_sha256(normalized) != value["branch_set_sha256"]:
        raise ValueError("estimator_bridge branch_set_sha256 does not match the normalized intervals")
    claim = {
        key: value[key] for key in (
            "schema", "gevp_fit_support_sha256", "matched_matrix_receipt_sha256",
            "branch_coverage_scope", "branch_set_sha256", "branch_residuals_by_kernel",
            "additional_model_remainder_receipt_sha256",
            "additional_model_remainder_proof_sha256",
            "additional_model_remainder_exact_by_kernel",
        )
    }
    # Canonical exact fractions keep the review binding independent of spelling.
    claim["branch_residuals_by_kernel"] = normalized
    if _canonical_sha256(claim) != value["bridge_claim_sha256"]:
        raise ValueError("estimator_bridge bridge_claim_sha256 does not match its source and intervals")
    for kernel, derived in derived_bounds.items():
        combined = _fraction_upper_binary64(
            Fraction.from_float(derived) + additional_remainders[kernel]
        )
        total_non_qhx_bounds[kernel] = combined
        declared = model_by_kernel[kernel]
        if declared < combined:
            raise ValueError(
                f"{kernel} model truncation bound understates the total non-q/h/x remainder "
                "(fit bridge plus additional model remainder)"
            )
    return {
        "schema": _BRIDGE_SCHEMA,
        "gevp_fit_support_sha256": value["gevp_fit_support_sha256"],
        "matched_matrix_receipt_sha256": value["matched_matrix_receipt_sha256"],
        "estimator_bridge_review_sha256": value["estimator_bridge_review_sha256"],
        "additional_model_remainder_receipt_sha256": value["additional_model_remainder_receipt_sha256"],
        "additional_model_remainder_proof_sha256": value["additional_model_remainder_proof_sha256"],
        "additional_model_remainder_exact_by_kernel": {
            kernel: str(additional_remainders[kernel])
            for kernel in FORCE_Q_KERNEL_ORDER
        },
        "branch_coverage_scope": value["branch_coverage_scope"],
        "branch_set_sha256": value["branch_set_sha256"],
        "bridge_claim_sha256": value["bridge_claim_sha256"],
        "branch_residuals_by_kernel": normalized,
        "fit_residual_hulls_by_kernel_radius": radius_intervals,
        "derived_radius_model_bounds_by_kernel": derived_radius_bounds,
        "derived_force_difference_intervals_by_kernel": force_difference_intervals,
        "derived_model_bounds_by_kernel": derived_bounds,
        "additional_model_remainder_bounds_by_kernel": {
            kernel: _fraction_upper_binary64(additional_remainders[kernel])
            for kernel in FORCE_Q_KERNEL_ORDER
        },
        "derived_total_non_qhx_model_bounds_by_kernel": total_non_qhx_bounds,
        "declared_model_bounds_by_kernel": dict(model_by_kernel),
        "status": "SOURCE_BOUND_BRANCH_ARITHMETIC_REPLAYED_NOT_COVERAGE_CERTIFIED",
        "certified": False,
        "physical_score": None,
    }


def _spectral_claim_sha256(summary: Mapping[str, Any]) -> str:
    bridge = summary.get("estimator_bridge")
    required = {
        "force_kernel_order", "force_corner_order", "qhx_corner_bounds",
        "model_truncation_bound", "identity_model_truncation_bound",
    }
    if not required.issubset(summary) or not isinstance(bridge, Mapping):
        raise ValueError("spectral summary is missing the bound cells or estimator bridge")
    bridge_claim_sha256 = _digest(
        bridge.get("bridge_claim_sha256"), "estimator_bridge.bridge_claim_sha256",
    )
    return _canonical_sha256({
        "force_kernel_order": summary["force_kernel_order"],
        "force_corner_order": summary["force_corner_order"],
        "qhx_corner_bounds": summary["qhx_corner_bounds"],
        "model_truncation_bound": summary["model_truncation_bound"],
        "identity_model_truncation_bound": summary["identity_model_truncation_bound"],
        "bridge_claim_sha256": bridge_claim_sha256,
    })


def _parse_matched_matrix_receipt(
    payload: bytes,
    hashes: Mapping[str, str],
    *,
    expected_split_id: str,
    nt16_matrix_payload: bytes,
    nt32_matrix_payload: bytes,
) -> tuple[dict[str, Any], dict[str, dict[str, Any]]]:
    try:
        receipt = json.loads(
            payload.decode("utf-8"),
            object_pairs_hook=_reject_duplicate_keys,
            parse_constant=_reject_constant,
        )
    except (UnicodeDecodeError, json.JSONDecodeError, ValueError) as exc:
        raise ValueError(f"matched 3x3 matrix receipt is not strict JSON: {type(exc).__name__}") from exc
    fields = {
        "schema", "split_id", "manifest_sha256", "gevp_fit_support_sha256",
        "frozen_plan_sha256",
        "nt16_matrix_data_sha256", "nt32_matrix_data_sha256", "match_scope",
        "spatial_geometry_id", "gauge_action_id", "boundary_condition_id",
        "operator_basis_id", "source_sink_convention_id", "operator_order",
        "R_values", "time_slices", "matrix_axes", "nt16_configuration_count",
        "nt32_configuration_count", "nt16_temporal_extent", "nt32_temporal_extent",
        "nt16_ensemble_id", "nt32_ensemble_id",
        "nt16_configuration_ids_sha256",
        "nt32_configuration_ids_sha256",
        "beta_exact", "spatial_extents", "spatial_boundary", "temporal_boundary",
        "normalization_id",
    }
    if not isinstance(receipt, dict) or set(receipt) != fields:
        raise ValueError("matched 3x3 matrix receipt fields differ from the selected source contract")
    if (receipt["schema"] != _MATRIX_RECEIPT_SCHEMA
            or receipt["split_id"] != expected_split_id
            or receipt["manifest_sha256"] != hashes.get("manifest")
            or receipt["gevp_fit_support_sha256"] != hashes.get("gevp_receipt")
            or receipt["frozen_plan_sha256"] != hashes.get("frozen_plan")
            or receipt["nt16_matrix_data_sha256"] != hashes.get("nt16_matrix_data")
            or receipt["nt32_matrix_data_sha256"] != hashes.get("nt32_matrix_data")
            or receipt["match_scope"] != "same-spatial-geometry-action-boundary-operator-source-sink"):
        raise ValueError("matched 3x3 receipt does not bind the captured split, raw matrices, and fit support")
    for name in ("spatial_geometry_id", "gauge_action_id", "boundary_condition_id",
                 "operator_basis_id", "source_sink_convention_id", "beta_exact",
                 "spatial_boundary", "temporal_boundary", "normalization_id"):
        if not isinstance(receipt[name], str) or not receipt[name].strip():
            raise ValueError(f"matched 3x3 receipt {name} must be explicit")
    if receipt["beta_exact"] != "6":
        raise ValueError("matched 3x3 receipt beta_exact must be canonical '6'")
    spatial_extents = receipt["spatial_extents"]
    if (not isinstance(spatial_extents, list) or len(spatial_extents) != 3
            or any(type(extent) is not int for extent in spatial_extents)
            or spatial_extents != [16, 16, 16]):
        raise ValueError("matched 3x3 receipt spatial_extents must be [16,16,16]")
    if (receipt["spatial_boundary"] != "periodic"
            or receipt["temporal_boundary"] != "periodic"):
        raise ValueError("matched 3x3 receipt must declare periodic spatial and temporal boundaries")
    if (receipt["operator_order"] != list(KERNELS)
            or receipt["R_values"] != list(R_VALUES)
            or receipt["time_slices"] != list(range(1, 8))
            or receipt["matrix_axes"] != [
                "configuration", "R", "t", "sink_operator", "source_operator", "complex_component",
            ]):
        raise ValueError("matched 3x3 receipt operator, radius, time, or matrix-axis convention differs")
    for name in ("nt16_configuration_count", "nt32_configuration_count"):
        if type(receipt[name]) is not int or receipt[name] <= 0:
            raise ValueError(f"matched 3x3 receipt {name} must be a positive integer")
    if (receipt["nt16_temporal_extent"] != 16
            or receipt["nt32_temporal_extent"] != 32):
        raise ValueError("matched matrix receipt must label the Nt=16 and Nt=32 source extents")
    for name in ("nt16_ensemble_id", "nt32_ensemble_id"):
        if not isinstance(receipt[name], str) or not receipt[name].strip():
            raise ValueError(f"matched matrix receipt {name} must be explicit")
    for name in ("nt16_configuration_ids_sha256", "nt32_configuration_ids_sha256",
                 "manifest_sha256", "gevp_fit_support_sha256", "nt16_matrix_data_sha256",
                 "nt32_matrix_data_sha256"):
        _digest(receipt[name], f"matched_matrix_receipt.{name}")
    setup = {name: receipt[name] for name in (
        "spatial_geometry_id", "gauge_action_id", "boundary_condition_id",
        "operator_basis_id", "source_sink_convention_id", "beta_exact",
        "spatial_boundary", "temporal_boundary", "normalization_id",
    )}
    observed = {
        "nt16": _parse_raw_matrix_payload(
            nt16_matrix_payload, label="Nt=16", expected_temporal_extent=16,
            expected_ensemble_id=receipt["nt16_ensemble_id"], expected_setup=setup,
            expected_spatial_extents=(16, 16, 16),
        ),
        "nt32": _parse_raw_matrix_payload(
            nt32_matrix_payload, label="Nt=32", expected_temporal_extent=32,
            expected_ensemble_id=receipt["nt32_ensemble_id"], expected_setup=setup,
            expected_spatial_extents=(16, 16, 16),
        ),
    }
    for extent, prefix in (("nt16", "nt16"), ("nt32", "nt32")):
        actual = observed[extent]
        if (receipt[f"{prefix}_configuration_count"] != actual["configuration_count"]
                or receipt[f"{prefix}_configuration_ids_sha256"]
                != actual["configuration_ids_sha256"]):
            raise ValueError(
                f"matched {extent} count or ordered configuration-ID hash differs from raw matrix bytes"
            )
    return receipt, observed


def _parse_raw_matrix_payload(
    payload: bytes,
    *,
    label: str,
    expected_temporal_extent: int,
    expected_ensemble_id: str,
    expected_setup: Mapping[str, str],
    expected_spatial_extents: tuple[int, int, int] = (16, 16, 16),
) -> dict[str, Any]:
    """Decode raw matrices and bind their embedded run/setup identity to the receipt."""
    validate_npz_payload(payload, max_uncompressed_bytes=512 * 1024 * 1024)
    try:
        with np.load(BytesIO(payload), allow_pickle=False) as archive:
            if set(archive.files) != {
                "schema", "temporal_extent", "ensemble_id", "spatial_geometry_id",
                "gauge_action_id", "boundary_condition_id", "operator_basis_id",
                "source_sink_convention_id", "beta_exact", "spatial_extents",
                "spatial_boundary", "temporal_boundary", "normalization_id",
                "configuration_ids", "R_values",
                "time_slices", "operator_order", "matrix_axes", "correlator_re_im",
            }:
                raise ValueError(f"{label} matrix NPZ fields differ from the raw source contract")
            schema = np.asarray(archive["schema"])
            temporal_extent = np.asarray(archive["temporal_extent"])
            ensemble_id = np.asarray(archive["ensemble_id"])
            setup = {
                name: np.asarray(archive[name]) for name in (
                    "spatial_geometry_id", "gauge_action_id", "boundary_condition_id",
                    "operator_basis_id", "source_sink_convention_id", "beta_exact",
                    "spatial_boundary", "temporal_boundary", "normalization_id",
                )
            }
            spatial_extents = np.asarray(archive["spatial_extents"])
            ids = np.asarray(archive["configuration_ids"])
            radii = np.asarray(archive["R_values"])
            times = np.asarray(archive["time_slices"])
            operators = np.asarray(archive["operator_order"])
            axes = np.asarray(archive["matrix_axes"])
            matrices = np.asarray(archive["correlator_re_im"])
    except (BadZipFile, EOFError, OSError, TypeError, ValueError, KeyError) as exc:
        raise ValueError(f"{label} raw matrix NPZ cannot be decoded") from exc

    if (schema.ndim != 0 or schema.dtype.kind != "U"
            or schema.item() != _MATRIX_DATA_SCHEMA):
        raise ValueError(f"{label} raw matrix schema is not {_MATRIX_DATA_SCHEMA!r}")
    if (temporal_extent.ndim != 0 or temporal_extent.dtype.str != "<i8"
            or int(temporal_extent) != expected_temporal_extent):
        raise ValueError(f"{label} embedded temporal extent differs from the matched receipt")
    if (ensemble_id.ndim != 0 or ensemble_id.dtype.kind != "U"
            or ensemble_id.item() != expected_ensemble_id or not expected_ensemble_id.strip()):
        raise ValueError(f"{label} embedded ensemble ID differs from the matched receipt")
    for name, expected in expected_setup.items():
        actual = setup[name]
        if (actual.ndim != 0 or actual.dtype.kind != "U"
                or not actual.item().strip() or actual.item() != expected):
            raise ValueError(f"{label} embedded {name} differs from the matched receipt")
    if (spatial_extents.dtype.str != "<i8" or spatial_extents.shape != (3,)
            or spatial_extents.tolist() != list(expected_spatial_extents)):
        raise ValueError(f"{label} embedded spatial_extents differ from the matched receipt")
    if (setup["beta_exact"].ndim != 0 or setup["beta_exact"].dtype.kind != "U"
            or setup["beta_exact"].item() != "6"):
        raise ValueError(f"{label} embedded beta_exact must be canonical '6'")
    if (setup["spatial_boundary"].item() != "periodic"
            or setup["temporal_boundary"].item() != "periodic"):
        raise ValueError(f"{label} embedded boundary conditions must both be periodic")
    if (ids.ndim != 1 or ids.dtype.str != "<i8" or ids.size == 0
            or np.any(ids[1:] <= ids[:-1])):
        raise ValueError(f"{label} configuration IDs must be unique increasing little-endian int64")
    if (radii.dtype.str != "<i8" or radii.shape != (len(R_VALUES),)
            or radii.tolist() != list(R_VALUES)):
        raise ValueError(f"{label} raw matrix R axis differs from the ordered contract")
    if (times.dtype.str != "<i8" or times.shape != (7,)
            or times.tolist() != list(range(1, 8))):
        raise ValueError(f"{label} raw matrix time axis must be the ordered t=1..7 window")
    if (operators.ndim != 1 or operators.dtype.kind != "U"
            or operators.tolist() != list(KERNELS)):
        raise ValueError(f"{label} raw matrix operator order differs from the selected 3x3 basis")
    expected_axes = [
        "configuration", "R", "t", "sink_operator", "source_operator", "complex_component",
    ]
    if axes.ndim != 1 or axes.dtype.kind != "U" or axes.tolist() != expected_axes:
        raise ValueError(f"{label} raw matrix axes differ from the ordered source contract")
    expected_shape = (ids.size, len(R_VALUES), 7, len(KERNELS), len(KERNELS), 2)
    if (matrices.dtype.str != "<f8" or matrices.shape != expected_shape
            or not np.isfinite(matrices).all()):
        raise ValueError(
            f"{label} raw matrices must be finite float64 re/im values with shape {expected_shape}"
        )
    return {
        "schema": _MATRIX_DATA_SCHEMA,
        "temporal_extent": int(temporal_extent),
        "ensemble_id": str(ensemble_id.item()),
        **{name: str(value.item()) for name, value in setup.items()},
        "spatial_extents": spatial_extents.tolist(),
        "configuration_count": int(ids.size),
        "configuration_ids_sha256": hashlib.sha256(ids.tobytes()).hexdigest(),
        "correlator_shape": list(matrices.shape),
        "dtype": matrices.dtype.str,
    }


def _ordered_configuration_ids(value: object, name: str) -> list[int]:
    if (not isinstance(value, list) or not value
            or any(type(item) is not int or not -(2**63) <= item < 2**63 for item in value)
            or any(right <= left for left, right in zip(value, value[1:]))):
        raise ValueError(f"{name} must be a nonempty ordered int64 list")
    return value


def _parse_frozen_configuration_plan(
    payload: bytes, *, expected_split_id: str,
) -> dict[str, Any]:
    """Read the independently pinned pre-outcome planned-ID denominator."""
    try:
        value = json.loads(
            payload.decode("utf-8"), object_pairs_hook=_reject_duplicate_keys,
            parse_constant=_reject_constant,
        )
    except (UnicodeDecodeError, json.JSONDecodeError, ValueError) as exc:
        raise ValueError("frozen configuration plan is not strict JSON") from exc
    fields = {
        "schema", "split_id", "freeze_status", "plan_owner_id",
        "nt16_ensemble_id", "nt32_ensemble_id",
        "nt16_planned_configuration_ids", "nt32_planned_configuration_ids",
    }
    if not isinstance(value, dict) or set(value) != fields:
        raise ValueError("frozen configuration plan fields differ from the selected contract")
    if (value["schema"] != _FROZEN_PLAN_SCHEMA
            or value["split_id"] != expected_split_id
            or value["freeze_status"] != "pinned_before_matrix_measurement"):
        raise ValueError("configuration plan is not the precommitted plan for this split")
    if not isinstance(value["plan_owner_id"], str) or not value["plan_owner_id"].strip():
        raise ValueError("configuration plan owner must be explicit")
    for nt in (16, 32):
        if not isinstance(value[f"nt{nt}_ensemble_id"], str) or not value[f"nt{nt}_ensemble_id"].strip():
            raise ValueError(f"Nt={nt} configuration plan ensemble ID must be explicit")
    planned = {
        nt: _ordered_configuration_ids(
            value[f"nt{nt}_planned_configuration_ids"], f"nt{nt}.frozen_planned_configuration_ids",
        )
        for nt in (16, 32)
    }
    return {
        "sha256": hashlib.sha256(payload).hexdigest(),
        "split_id": value["split_id"],
        "plan_owner_id": value["plan_owner_id"],
        **{
            f"nt{nt}": {
                "ensemble_id": value[f"nt{nt}_ensemble_id"],
                "planned_configuration_ids": planned[nt],
            }
            for nt in (16, 32)
        },
        "precommit_timing_authenticated": False,
    }


def _parse_nt_spectral_coverage_receipt(
    payload: bytes,
    *,
    nt: int,
    receipt_sha256: str,
    matrix_receipt: Mapping[str, Any],
    matrix_observed: Mapping[str, Any],
    matrix_data_sha256: str,
    fit_support_sha256: str,
    proof_sha256: str,
    spectral_claim_sha256: str,
    frozen_plan: Mapping[str, Any],
) -> dict[str, Any]:
    """Replay the per-Nt coverage ledger; this binds claims but proves no coverage theorem."""
    try:
        value = json.loads(
            payload.decode("utf-8"), object_pairs_hook=_reject_duplicate_keys,
            parse_constant=_reject_constant,
        )
    except (UnicodeDecodeError, json.JSONDecodeError, ValueError) as exc:
        raise ValueError(f"Nt={nt} spectral coverage receipt is not strict JSON") from exc
    fields = {
        "schema", "split_id", "nt", "ensemble_id", "matrix_receipt_sha256",
        "frozen_plan_sha256",
        "matrix_data_sha256", "fit_support_sha256", "proof_sha256",
        "spectral_claim_sha256", "coverage_method", "event_scope", "alpha_by_cell",
        "planned_configuration_ids", "valid_configuration_ids",
        "failed_configuration_ids", "abstained_configuration_ids",
    }
    if not isinstance(value, dict) or set(value) != fields:
        raise ValueError(f"Nt={nt} spectral coverage receipt fields differ from the selected contract")
    prefix = f"nt{nt}"
    if (value["schema"] != _SPECTRAL_COVERAGE_SCHEMA
            or value["split_id"] != matrix_receipt["split_id"]
            or type(value["nt"]) is not int or value["nt"] != nt
            or value["ensemble_id"] != matrix_receipt[f"{prefix}_ensemble_id"]
            or value["matrix_receipt_sha256"] != receipt_sha256
            or value["frozen_plan_sha256"] != frozen_plan.get("sha256")
            or value["matrix_data_sha256"] != matrix_data_sha256
            or value["fit_support_sha256"] != fit_support_sha256
            or value["spectral_claim_sha256"] != spectral_claim_sha256
            or value["coverage_method"] != _NT_COVERAGE_METHOD
            or value["event_scope"] != _NT_COVERAGE_EVENT_SCOPE):
        raise ValueError(f"Nt={nt} spectral coverage receipt is not bound to its captured matrix/support")
    _digest(value["proof_sha256"], f"nt{nt}_spectral_coverage.proof_sha256")
    if value["proof_sha256"] != proof_sha256:
        raise ValueError(f"Nt={nt} spectral coverage proof digest differs from captured proof bytes")

    planned = _ordered_configuration_ids(
        value["planned_configuration_ids"], f"nt{nt}.planned_configuration_ids",
    )
    frozen_planned = frozen_plan.get(f"nt{nt}", {}).get("planned_configuration_ids")
    if planned != frozen_planned:
        raise ValueError(f"Nt={nt} planned IDs differ from the independently pinned frozen plan")
    valid = _ordered_configuration_ids(
        value["valid_configuration_ids"], f"nt{nt}.valid_configuration_ids",
    )
    failed = value["failed_configuration_ids"]
    abstained = value["abstained_configuration_ids"]
    if any(not isinstance(rows, list) for rows in (failed, abstained)):
        raise ValueError(f"Nt={nt} failed/abstained configuration IDs must be lists")
    if failed:
        failed = _ordered_configuration_ids(failed, f"nt{nt}.failed_configuration_ids")
    if abstained:
        abstained = _ordered_configuration_ids(abstained, f"nt{nt}.abstained_configuration_ids")
    if (set(valid) & set(failed) or set(valid) & set(abstained)
            or set(failed) & set(abstained)
            or set(planned) != set(valid) | set(failed) | set(abstained)):
        raise ValueError(f"Nt={nt} configuration IDs do not partition the full planned denominator")
    if failed or abstained:
        raise ValueError(
            f"Nt={nt} coverage-v2 requires matrices for every planned configuration; "
            "a missingness completion-support proof is not part of this schema"
        )
    if (len(valid) != matrix_observed["configuration_count"]
            or hashlib.sha256(np.asarray(valid, dtype="<i8").tobytes()).hexdigest()
            != matrix_observed["configuration_ids_sha256"]):
        raise ValueError(f"Nt={nt} valid coverage IDs differ from the captured matrix IDs")

    alpha_by_cell = value["alpha_by_cell"]
    if not isinstance(alpha_by_cell, dict) or set(alpha_by_cell) != set(_SPECTRAL_COVERAGE_CELLS):
        raise ValueError(f"Nt={nt} alpha ledger must name all 28 q/h/x and model cells")
    parsed_alpha = {}
    for cell in _SPECTRAL_COVERAGE_CELLS:
        raw = alpha_by_cell[cell]
        alpha = _exact_fraction(raw, f"nt{nt}.alpha_by_cell.{cell}")
        if alpha <= 0 or str(alpha) != raw:
            raise ValueError(f"Nt={nt} alpha for {cell} must be a positive canonical rational")
        parsed_alpha[cell] = alpha
    return {
        "nt": nt,
        "coverage_method": _NT_COVERAGE_METHOD,
        "spectral_claim_sha256": spectral_claim_sha256,
        "frozen_plan_sha256": frozen_plan["sha256"],
        "alpha_by_cell": {cell: str(alpha) for cell, alpha in parsed_alpha.items()},
        "denominator": {
            "unit": "planned configuration ID",
            "planned": len(frozen_planned), "valid": len(valid),
            "failed": len(failed), "abstained": len(abstained),
        },
        "planned_configuration_ids_sha256": hashlib.sha256(
            np.asarray(planned, dtype="<i8").tobytes()
        ).hexdigest(),
        "valid_configuration_ids_sha256": matrix_observed["configuration_ids_sha256"],
        "failed_configuration_ids": failed,
        "abstained_configuration_ids": abstained,
        "coverage_receipt_sha256": hashlib.sha256(payload).hexdigest(),
        "coverage_proof_sha256": proof_sha256,
        "coverage_claim_replayed": False,
    }


def _combined_nt_alpha_by_cell(nt16: Mapping[str, Any], nt32: Mapping[str, Any]) -> dict[str, str]:
    totals = {
        cell: str(Fraction(nt16["alpha_by_cell"][cell]) + Fraction(nt32["alpha_by_cell"][cell]))
        for cell in _SPECTRAL_COVERAGE_CELLS
    }
    if any(Fraction(alpha) > _SPECTRAL_CELL_ALPHA_LIMIT for alpha in totals.values()):
        raise ValueError("per-Nt alpha allocations exceed 1/2240 for a spectral cell")
    return totals


def _two_kernel_corner_bounds(values: object, name: str) -> list[list[float]]:
    if not isinstance(values, list) or len(values) != 2:
        raise ValueError(f"{name} must contain two kernels")
    rows: list[list[float]] = []
    for kernel_index, row in enumerate(values):
        if not isinstance(row, list) or len(row) != 4:
            raise ValueError(f"{name}[{kernel_index}] must contain four loop corners")
        rows.append([
            _finite_number(
                value, f"{name}[{kernel_index}][{corner_index}]", allow_zero=True,
            )
            for corner_index, value in enumerate(row)
        ])
    return rows


def _reject_duplicate_keys(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON key: {key}")
        result[key] = value
    return result


def _reject_constant(value):
    raise ValueError(f"non-finite JSON constant: {value}")


def _finite_number(value: object, name: str, *, allow_zero: bool = False) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{name} must be a finite number")
    try:
        result = float(value)
    except (OverflowError, ValueError) as exc:
        raise ValueError(f"{name} must be a finite number") from exc
    if not math.isfinite(result) or (result < 0 if allow_zero else result <= 0):
        qualifier = "nonnegative" if allow_zero else "positive"
        raise ValueError(f"{name} must be finite and {qualifier}")
    return result


def paired_lower_by_length(summary: Mapping[str, Any]) -> dict[str, float]:
    """Validate the three producer-reported binary64 endpoints and their minimum."""
    field = "positive_force_scale_statistical_lower_by_block_length"
    rows = summary.get(field)
    if not isinstance(rows, dict) or set(rows) != {"2", "5", "10"}:
        raise ValueError(f"{field} must contain exactly L=2,5,10")
    endpoints = {
        length: _finite_number(value, f"{field}[{length}]")
        for length, value in rows.items()
    }
    declared = _finite_number(
        summary.get("positive_force_scale_statistical_lower"),
        "positive_force_scale_statistical_lower",
    )
    if declared != min(endpoints.values()):
        raise ValueError("positive_force_scale_statistical_lower must equal the minimum endpoint across block lengths")
    return endpoints


def _parse_summary_bytes(payload: bytes, source_sha256: str) -> tuple[dict[str, Any], dict[str, Any]]:
    try:
        raw = json.loads(
            payload.decode("utf-8"),
            object_pairs_hook=_reject_duplicate_keys,
            parse_constant=_reject_constant,
        )
    except (UnicodeDecodeError, json.JSONDecodeError, ValueError) as exc:
        raise ValueError(f"force summary is not strict UTF-8 JSON: {type(exc).__name__}") from exc
    if not isinstance(raw, dict):
        raise ValueError("force summary schema keys differ: non-object root")
    schema = raw.get("schema")
    if schema == V7_SCHEMA:
        raise ValueError(
            "v7 force summary has no source-bound additional non-q/h/x remainder; use v8"
        )
    if schema in (LEGACY_SCHEMA, JOINT_HX_SCHEMA, V6_SCHEMA):
        raise ValueError(
            "unbridged force-summary schema lacks branch-replayed g-p model bounds; "
            "use the v8 non-overlap model-remainder schema"
        )
    if schema != SCHEMA:
        raise ValueError(
            f"force summary schema must be {SCHEMA!r}"
        )
    required = _REQUIRED_V8
    if set(raw) != required:
        actual = sorted(raw) if isinstance(raw, dict) else "non-object root"
        raise ValueError(f"force summary schema keys differ: {actual}")
    if raw.get("units") != LATTICE_FORCE_UNITS:
        raise ValueError(f"force summary units must be {LATTICE_FORCE_UNITS!r}")
    expected_kernel_order = list(FORCE_Q_KERNEL_ORDER)
    if raw.get("force_kernel_order") != expected_kernel_order:
        raise ValueError(
            f"force_kernel_order must be exactly {expected_kernel_order!r}"
        )
    expected_corner_order = list(FORCE_Q_CORNER_LABELS)
    if raw.get("force_corner_order") != expected_corner_order:
        raise ValueError(
            f"force_corner_order must be exactly {expected_corner_order!r}"
        )

    estimate_raw = raw["stout_force_estimate"]
    if isinstance(estimate_raw, bool) or not isinstance(estimate_raw, (int, float)):
        raise ValueError("stout_force_estimate must be a finite number")
    try:
        estimate = float(estimate_raw)
    except (OverflowError, ValueError) as exc:
        raise ValueError("stout_force_estimate must be a finite number") from exc
    if not math.isfinite(estimate):
        raise ValueError("stout_force_estimate must be a finite number")
    interval_lower = _finite_number(
        raw["stout_force_interval_lower"], "stout_force_interval_lower"
    )
    interval_upper = _finite_number(
        raw["stout_force_interval_upper"], "stout_force_interval_upper"
    )
    paired_lowers = paired_lower_by_length(raw)
    reference_statistical_lower = min(paired_lowers.values())
    if raw.get("positive_force_scale_estimand") != REFERENCE_FORCE_STATISTICAL_ESTIMAND:
        raise ValueError(
            "positive_force_scale_estimand must be the paired identity/stout minimum estimator"
        )
    if not interval_lower <= estimate <= interval_upper:
        raise ValueError("stout force interval must contain its point estimate")
    reported_statistical = _finite_number(
        raw["statistical_halfwidth"], "statistical_halfwidth", allow_zero=True
    )
    endpoint_deviations = (
        estimate - interval_lower, interval_upper - estimate,
    )
    interval_halfwidth = max(
        math.nextafter(value, math.inf) if value > 0.0 else 0.0
        for value in endpoint_deviations
    )
    if not math.isclose(
        reported_statistical, interval_halfwidth, rel_tol=1e-10, abs_tol=0.0,
    ):
        raise ValueError(
            "statistical_halfwidth must equal the stout interval's maximum endpoint deviation"
        )
    # Keep the endpoint-derived value in every budget. Even within the
    # metadata-consistency tolerance, a rounded-down caller scalar must not
    # make the statistical gate smaller than its source interval.
    statistical = max(reported_statistical, interval_halfwidth)
    model = _finite_number(
        raw["model_truncation_bound"], "model_truncation_bound", allow_zero=True
    )
    identity_model = _finite_number(
        raw["identity_model_truncation_bound"],
        "identity_model_truncation_bound", allow_zero=True,
    )
    estimator_bridge = _parse_estimator_bridge(
        raw["estimator_bridge"],
        {
            FORCE_Q_KERNEL_ORDER[0]: model,
            FORCE_Q_KERNEL_ORDER[1]: identity_model,
        },
    )
    invalid_counts = {}
    for name in ("invalid_force_interval_draws", "invalid_force_scale_draws"):
        value = raw[name]
        if type(value) is not int or value < 0:
            raise ValueError(f"{name} must be a nonnegative integer")
        invalid_counts[name] = value
    invalid_by_length = {}
    for label in ("force_interval", "force_scale"):
        field = f"invalid_{label}_draws_by_block_length"
        per_length = raw[field]
        total_field = f"invalid_{label}_draws"
        if (not isinstance(per_length, dict)
                or set(per_length) != {"2", "5", "10"}
                or any(type(value) is not int or value < 0
                       for value in per_length.values())):
            raise ValueError(
                f"{field} must give nonnegative integer counts for L=2,5,10"
            )
        if sum(per_length.values()) != invalid_counts[total_field]:
            raise ValueError(f"{total_field} must equal the sum of per-length invalid counts")
        if any(per_length.values()):
            raise ValueError(
                f"{field} must be zero because this schema has no worst-completion quantile proof"
            )
        invalid_by_length[field] = dict(per_length)

    qhx = raw["qhx_corner_bounds"]
    if not isinstance(qhx, dict) or set(qhx) != {"q", "h", "x"}:
        raise ValueError("qhx_corner_bounds must contain exactly q, h, and x")
    try:
        qhx_corners = {
            name: _two_kernel_corner_bounds(qhx[name], f"qhx_corner_bounds.{name}")
            for name in ("q", "h", "x")
        }
        qhx_by_kernel = {
            kernel: {name: qhx_corners[name][index]
                     for name in ("q", "h", "x")}
            for index, kernel in enumerate(("stout", "identity"))
        }
        reference_bridge = derive_positive_force_reference_bridge(
            reference_statistical_lower,
            qhx_by_kernel,
            {"stout": model, "identity": identity_model},
        )
        force_scale_lower = reference_bridge["positive_force_scale_lower"]
        if force_scale_lower <= 0:
            raise ValueError("derived identity/stout ground-force lower bound is not positive")
        primary_qhx = {name: qhx_corners[name][0] for name in ("q", "h", "x")}
        propagated = propagate_absolute_force_budget(
            primary_qhx, force_scale_lower,
            model_truncation_bound=model,
            statistical_halfwidth=statistical,
        )
        comparison = propagate_force_budget(qhx_corners, force_scale_lower)
    except (IndexError, TypeError, ValueError, OverflowError, FloatingPointError) as exc:
        raise ValueError(f"q/h/x/reference bridge inputs are invalid: {exc}") from exc
    q_corners = qhx_corners["q"]
    components = {
        "excited_state_force": propagated["component_force_bounds"]["q"],
        "finite_T_thermal": propagated["component_force_bounds"]["h"],
        "mixed": propagated["component_force_bounds"]["x"],
        "spectral_model_truncation": model,
    }
    systematic = propagated["systematic_force_bound"]
    total_linear = propagated["total_force_bound"]
    contamination_route = "separate_q_h_x_upper"
    comparison_diagnostic = {
        "estimand": "stout_minus_identity_finite_time_contamination_envelope_only",
        "force_corner_count": comparison["force_corner_count"],
        "component_force_bounds": comparison["component_force_bounds"],
        "interpretation": (
            "identity corners feed the separate positive-reference bridge; "
            "only stout corners enter the absolute primary force budget"
        ),
    }
    qhx_output = {
        name: [list(row) for row in qhx_corners[name]]
        for name in ("q", "h", "x")
    }
    derived = {
        "summary_input_schema": schema,
        "units": LATTICE_FORCE_UNITS,
        "stout_force_estimate": estimate,
        "stout_force_interval_lower": interval_lower,
        "stout_force_interval_upper": interval_upper,
        "positive_force_scale_statistical_lower_by_block_length": paired_lowers,
        "positive_force_scale_statistical_lower": reference_statistical_lower,
        "positive_force_scale_estimand": REFERENCE_FORCE_STATISTICAL_ESTIMAND,
        "identity_model_truncation_bound": identity_model,
        "estimator_bridge": estimator_bridge,
        "reference_force_bridge": reference_bridge,
        "positive_force_scale_lower": force_scale_lower,
        "statistical_halfwidth": statistical,
        "reported_statistical_halfwidth": reported_statistical,
        "interval_derived_statistical_halfwidth": interval_halfwidth,
        "model_truncation_bound": model,
        "force_kernel_order": expected_kernel_order,
        "force_corner_order": expected_corner_order,
        "q_corner_bounds": [list(row) for row in q_corners],
        "contamination_route": contamination_route,
        "force_component_bounds": components,
        "comparison_diagnostic": comparison_diagnostic,
        "systematic_total_bound": systematic,
        "total_linear_bound": total_linear,
        **invalid_counts,
        **invalid_by_length,
        "qhx_corner_bounds": qhx_output,
        # This is the digest of the exact captured input bytes. The evidence gate
        # separately checks that every route points to the same digest.
        "summary_sha256": source_sha256,
    }
    diagnostic = {
        "schema": "wilson-f-force-summary-read-v1",
        "status": "DERIVED_FROM_IMMUTABLE_SNAPSHOT",
        "summary_input_schema": schema,
        "source_read_mode": "immutable_snapshot",
        "source_sha256": source_sha256,
        "analysis_source_sha256": {
            "force_summary_reader.py": hashlib.sha256(
                Path(__file__).read_bytes()
            ).hexdigest(),
            "evidence_adapter.py": hashlib.sha256(
                Path(__file__).with_name("evidence_adapter.py").read_bytes()
            ).hexdigest(),
            "force_budget.py": hashlib.sha256(
                Path(__file__).with_name("force_budget.py").read_bytes()
            ).hexdigest(),
            "core/numerics.py": hashlib.sha256(
                Path(__file__).resolve().parents[2].joinpath("core/numerics.py").read_bytes()
            ).hexdigest(),
        },
        "stout_force_estimate": estimate,
        "stout_force_interval": [interval_lower, interval_upper],
        "positive_force_scale_statistical_lower_by_block_length": paired_lowers,
        "positive_force_scale_statistical_lower": reference_statistical_lower,
        "reference_force_bridge": reference_bridge,
        "positive_force_scale_lower": force_scale_lower,
        "statistical_halfwidth": statistical,
        "reported_statistical_halfwidth": reported_statistical,
        "interval_derived_statistical_halfwidth": interval_halfwidth,
        "force_kernel_order": expected_kernel_order,
        "force_corner_order": expected_corner_order,
        "primary_force_kernel": expected_kernel_order[0],
        "primary_force_corner_count": 4,
        "q_h_x_force_unit_bounds": components,
        "contamination_route": contamination_route,
        "comparison_diagnostic": derived["comparison_diagnostic"],
        "model_truncation_bound": model,
        **invalid_by_length,
        "systematic_total_bound": systematic,
        "total_linear_bound": total_linear,
        "force_budget_recalculation": {
            "component_gates_pass": propagated["component_gates_pass"],
            "model_gate_pass": propagated["model_gate_pass"],
            "statistical_gate_pass": propagated["statistical_gate_pass"],
            "total_gate_pass": propagated["total_gate_pass"],
        },
        "text_flow": [
            "six route snapshots -> parse identical v8 force-summary bytes, R-indexed fit-minus-proxy bridge G, and source-bound additional remainder D",
            "recompute outward M >= G + D by kernel; take the minimum supplied paired lower endpoint across L=2,5,10 and check both kernels' q/h/x corners",
            "bind force-interval and positive-scale invalid counts separately to 10,000 planned draws at L=2,5,10",
            "derive symmetric signed contamination intervals with exact dyadic sums using log1p(x) <= x",
            "subtract each bias upper endpoint outward and take the smaller identity/stout ground-force lower bound",
            "use the derived positive scale in the stout component/systematic budget",
            "pass the derived summary and the same snapshots to the F evidence gate",
            "complete metadata and bytes can reach draft only; physical score remains null",
        ],
        "limitations": [
            "does not derive force intervals or positive force-scale bounds from raw loops",
            "does not validate GEVP, matched-Nt32 thermal, mixed-sector, or the mathematical proof/coverage for D",
            "raw Nt=16/32 matrix bytes are decoded and checked for schema, ordered axes, IDs, finite values, and 3x3 shape, but are not fitted or physically validated",
            "replays branch hull and R=3 minus R=2 arithmetic only; the reviewer must reconstruct every fit residual from matched raw matrices",
            "v8 requires q/h/x rows in stout-then-identity order and columns R2_T5, R2_T6, R3_T5, R3_T6; its source receipt binds D but does not prove the bound",
            "does not establish joint-bootstrap coverage of the identity/stout minimum or validate the positive-spectrum premises",
            "does not authenticate input authority, reviewer identity, or independence",
            "does not certify the ground-state force or set a physical score",
        ],
    }
    return derived, diagnostic


def _parse_non_qhx_model_remainder_receipt(
    payload: bytes,
    *,
    proof_payload: bytes,
    proof_sha256: str,
    gevp_sha256: str,
    matrix_receipt_sha256: str,
    split_id: str,
    bridge: Mapping[str, Any],
) -> dict[str, Any]:
    try:
        receipt = json.loads(
            payload.decode("utf-8"),
            object_pairs_hook=_reject_duplicate_keys,
            parse_constant=_reject_constant,
        )
    except (UnicodeDecodeError, json.JSONDecodeError, ValueError) as exc:
        raise ValueError("non-q/h/x model-remainder receipt is not strict JSON") from exc
    fields = {
        "schema", "split_id", "units", "gevp_fit_support_sha256",
        "matched_matrix_receipt_sha256", "remainder_scope",
        "additional_model_remainder_exact_by_kernel", "proof_sha256",
    }
    if not isinstance(receipt, dict) or set(receipt) != fields:
        raise ValueError("non-q/h/x model-remainder receipt fields differ from v1")
    if (receipt["schema"] != _MODEL_REMAINDER_SCHEMA
            or receipt["split_id"] != split_id
            or receipt["units"] != LATTICE_FORCE_UNITS
            or receipt["remainder_scope"] != _MODEL_REMAINDER_SCOPE):
        raise ValueError("non-q/h/x model-remainder receipt scope or source split is incompatible")
    if (receipt["gevp_fit_support_sha256"] != gevp_sha256
            or receipt["matched_matrix_receipt_sha256"] != matrix_receipt_sha256
            or receipt["proof_sha256"] != proof_sha256
            or hashlib.sha256(proof_payload).hexdigest() != proof_sha256):
        raise ValueError("non-q/h/x remainder receipt is not bound to the captured fit, matrices, and proof bytes")
    raw_bounds = receipt["additional_model_remainder_exact_by_kernel"]
    bridge_bounds = bridge.get("additional_model_remainder_exact_by_kernel")
    if (not isinstance(raw_bounds, dict)
            or set(raw_bounds) != set(FORCE_Q_KERNEL_ORDER)
            or not isinstance(bridge_bounds, Mapping)
            or set(bridge_bounds) != set(FORCE_Q_KERNEL_ORDER)):
        raise ValueError("non-q/h/x model remainder must provide both kernel bounds")
    exact_bounds = {}
    for kernel in FORCE_Q_KERNEL_ORDER:
        bound = _exact_fraction(raw_bounds[kernel], f"model_remainder.{kernel}")
        bridge_bound = _exact_fraction(bridge_bounds[kernel], f"estimator_bridge.model_remainder.{kernel}")
        if bound < 0 or bound != bridge_bound:
            raise ValueError("model-remainder source bytes differ from the bound included in the bridge claim")
        exact_bounds[kernel] = str(bound)
    if (bridge.get("additional_model_remainder_receipt_sha256")
            != hashlib.sha256(payload).hexdigest()
            or bridge.get("additional_model_remainder_proof_sha256") != proof_sha256):
        raise ValueError("estimator bridge does not bind the captured model-remainder receipt and proof")
    return {
        "schema": receipt["schema"],
        "split_id": split_id,
        "units": LATTICE_FORCE_UNITS,
        "remainder_scope": _MODEL_REMAINDER_SCOPE,
        "additional_model_remainder_exact_by_kernel": exact_bounds,
        "receipt_sha256": hashlib.sha256(payload).hexdigest(),
        "proof_sha256": proof_sha256,
        "proof_bytes_sha256_replayed": True,
        "certified": False,
        "physical_score": None,
    }


def read_estimator_bridge_source_snapshot(
    snapshot: SourceByteSnapshot,
    required_source_hashes: Mapping[str, Any],
    summary: Mapping[str, Any],
    *,
    spectral_q_reader: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    """Bind bridge and per-Nt coverage ledgers to captured matrices and review bytes."""
    roles = (
        "manifest", "gevp_receipt", "frozen_plan", "matched_matrix_receipt", "nt16_matrix_data",
        "nt32_matrix_data", "nt16_spectral_coverage_receipt",
        "nt32_spectral_coverage_receipt", "nt16_coverage_proof", "nt32_coverage_proof",
        "non_qhx_model_remainder_receipt", "non_qhx_model_remainder_proof",
        "estimator_bridge_review_receipt",
    )
    denominator = {"unit": "estimator-bridge source file", "planned": len(roles),
                   "valid": 0, "failed": 0, "abstained": 0}
    if not isinstance(snapshot, SourceByteSnapshot) or not isinstance(required_source_hashes, Mapping):
        denominator["abstained"] = len(roles)
        return {
            "status": "ABSTAIN_F_ESTIMATOR_BRIDGE_SOURCE_MAP",
            "reason": "spectral-model route snapshot and matched-matrix source hashes are required",
            "denominator": denominator, "certified": False, "physical_score": None,
        }

    payloads: dict[str, bytes] = {}
    hashes: dict[str, str] = {}
    for role in roles:
        expected = required_source_hashes.get(role)
        if (not isinstance(expected, str)
                or snapshot.expected_hashes.get(role) != expected):
            denominator["failed"] += 1
            continue
        try:
            payload = snapshot.read_bytes(role)
        except (TypeError, ValueError):
            entry = snapshot.capture_entries.get(role, {})
            if entry.get("status") == "failed":
                denominator["failed"] += 1
            else:
                denominator["abstained"] += 1
            continue
        digest = hashlib.sha256(payload).hexdigest()
        if digest != expected:
            denominator["failed"] += 1
            continue
        payloads[role] = payload
        hashes[role] = digest
        denominator["valid"] += 1

    bridge = summary.get("estimator_bridge")
    if denominator["valid"] != len(roles) or not isinstance(bridge, Mapping):
        return {
            "status": "ABSTAIN_F_ESTIMATOR_BRIDGE_SOURCE",
            "reason": "one or more matched-matrix bridge source roles are unavailable",
            "denominator": denominator, "certified": False, "physical_score": None,
        }
    if (bridge.get("gevp_fit_support_sha256") != hashes["gevp_receipt"]
            or bridge.get("matched_matrix_receipt_sha256") != hashes["matched_matrix_receipt"]
            or bridge.get("estimator_bridge_review_sha256")
            != hashes["estimator_bridge_review_receipt"]):
        return {
            "status": "ABSTAIN_F_ESTIMATOR_BRIDGE_SOURCE_BINDING",
            "reason": "bridge does not bind the captured GEVP, matched-matrix receipt, and scoped review bytes",
            "denominator": denominator, "certified": False, "physical_score": None,
        }

    try:
        gevp_document = json.loads(
            payloads["gevp_receipt"].decode("utf-8"),
            object_pairs_hook=_reject_duplicate_keys,
            parse_constant=_reject_constant,
        )
        split_id = gevp_document.get("split_id") if isinstance(gevp_document, dict) else None
        if not isinstance(split_id, str) or not split_id:
            raise ValueError("GEVP fit-support receipt has no split_id")
        frozen_plan = _parse_frozen_configuration_plan(
            payloads["frozen_plan"], expected_split_id=split_id,
        )
        matrix_receipt, observed_matrices = _parse_matched_matrix_receipt(
            payloads["matched_matrix_receipt"], hashes, expected_split_id=split_id,
            nt16_matrix_payload=payloads["nt16_matrix_data"],
            nt32_matrix_payload=payloads["nt32_matrix_data"],
        )
        for nt in (16, 32):
            prefix = f"nt{nt}"
            if matrix_receipt[f"{prefix}_ensemble_id"] != frozen_plan[prefix]["ensemble_id"]:
                raise ValueError(f"Nt={nt} matrix ensemble differs from the precommitted configuration plan")
        remainder_source = _parse_non_qhx_model_remainder_receipt(
            payloads["non_qhx_model_remainder_receipt"],
            proof_payload=payloads["non_qhx_model_remainder_proof"],
            proof_sha256=hashes["non_qhx_model_remainder_proof"],
            gevp_sha256=hashes["gevp_receipt"],
            matrix_receipt_sha256=hashes["matched_matrix_receipt"],
            split_id=split_id,
            bridge=bridge,
        )
    except (UnicodeDecodeError, json.JSONDecodeError, ValueError) as exc:
        return {
            "status": "ABSTAIN_F_ESTIMATOR_BRIDGE_MATRIX_RECEIPT",
            "reason": f"matched matrix or additional model-remainder receipt is invalid: {exc}",
            "denominator": denominator, "certified": False, "physical_score": None,
        }

    try:
        spectral_claim_sha256 = _spectral_claim_sha256(summary)
        nt16_coverage = _parse_nt_spectral_coverage_receipt(
            payloads["nt16_spectral_coverage_receipt"], nt=16,
            receipt_sha256=hashes["matched_matrix_receipt"],
            matrix_receipt=matrix_receipt, matrix_observed=observed_matrices["nt16"],
            matrix_data_sha256=hashes["nt16_matrix_data"],
            fit_support_sha256=hashes["gevp_receipt"],
            proof_sha256=hashes["nt16_coverage_proof"],
            spectral_claim_sha256=spectral_claim_sha256,
            frozen_plan=frozen_plan,
        )
        nt32_coverage = _parse_nt_spectral_coverage_receipt(
            payloads["nt32_spectral_coverage_receipt"], nt=32,
            receipt_sha256=hashes["matched_matrix_receipt"],
            matrix_receipt=matrix_receipt, matrix_observed=observed_matrices["nt32"],
            matrix_data_sha256=hashes["nt32_matrix_data"],
            fit_support_sha256=hashes["gevp_receipt"],
            proof_sha256=hashes["nt32_coverage_proof"],
            spectral_claim_sha256=spectral_claim_sha256,
            frozen_plan=frozen_plan,
        )
        alpha_sum_by_cell = _combined_nt_alpha_by_cell(nt16_coverage, nt32_coverage)
    except (ValueError, TypeError, OverflowError) as exc:
        return {
            "status": "ABSTAIN_F_ESTIMATOR_BRIDGE_COVERAGE",
            "reason": f"per-Nt spectral coverage receipts are invalid: {type(exc).__name__}",
            "denominator": denominator, "certified": False, "physical_score": None,
        }

    q_result = spectral_q_reader
    if q_result is None:
        try:
            q_result = read_spectral_q_bounds(
                snapshot, source_name="gevp_receipt", split_id=split_id,
                expected_source_sha256=hashes["gevp_receipt"],
            )
        except (UnicodeDecodeError, json.JSONDecodeError, ValueError) as exc:
            return {
                "status": "ABSTAIN_F_ESTIMATOR_BRIDGE_SPECTRUM",
                "reason": f"captured GEVP source is not readable: {type(exc).__name__}",
                "denominator": denominator, "certified": False, "physical_score": None,
            }
    if (not isinstance(q_result, Mapping)
            or q_result.get("status") != "Q_BOUND_DERIVED_NOT_CERTIFIED"
            or q_result.get("source_sha256") != hashes["gevp_receipt"]):
        return {
            "status": "ABSTAIN_F_ESTIMATOR_BRIDGE_SPECTRUM",
            "reason": "the bound receipt is not tied to a valid complete selected GEVP fit support",
            "denominator": denominator, "certified": False, "physical_score": None,
        }

    expected_radii = q_result.get("fit_variant_radius_by_kernel")
    residuals = bridge.get("branch_residuals_by_kernel")
    if not isinstance(expected_radii, Mapping) or not isinstance(residuals, Mapping):
        return {
            "status": "ABSTAIN_F_ESTIMATOR_BRIDGE_BRANCHES",
            "reason": "bridge or fit-support branch radius map is missing",
            "denominator": denominator, "certified": False, "physical_score": None,
        }
    for kernel in FORCE_Q_KERNEL_ORDER:
        rows = residuals.get(kernel)
        observed = ({row.get("branch_id"): row.get("R") for row in rows}
               if isinstance(rows, list) and all(isinstance(row, Mapping) for row in rows)
               else {})
        expected = expected_radii.get(kernel)
        if not isinstance(expected, Mapping) or observed != dict(expected):
            return {
                "status": "ABSTAIN_F_ESTIMATOR_BRIDGE_BRANCHES",
                "reason": f"{kernel} branch IDs or R labels do not match captured GEVP fit variants",
                "denominator": denominator, "certified": False, "physical_score": None,
            }

    try:
        review = json.loads(
            payloads["estimator_bridge_review_receipt"].decode("utf-8"),
            object_pairs_hook=_reject_duplicate_keys,
            parse_constant=_reject_constant,
        )
    except (UnicodeDecodeError, json.JSONDecodeError, ValueError) as exc:
        return {
            "status": "ABSTAIN_F_ESTIMATOR_BRIDGE_REVIEW",
            "reason": f"captured independent-review receipt is not strict JSON: {type(exc).__name__}",
            "denominator": denominator, "certified": False, "physical_score": None,
        }
    review_fields = {
        "schema", "bridge_claim_sha256", "gevp_fit_support_sha256",
        "matched_matrix_receipt_sha256", "frozen_plan_sha256", "source_owner_id", "reviewer_id",
        "non_qhx_model_remainder_receipt_sha256", "non_qhx_model_remainder_proof_sha256",
        "independence_attested", "review_scope", "coverage_method",
        "cell_alpha_exact", "nt16_spectral_coverage_receipt_sha256",
        "nt32_spectral_coverage_receipt_sha256", "nt16_coverage_proof_sha256",
        "nt32_coverage_proof_sha256", "spectral_coverage_method", "decision",
    }
    if not isinstance(review, dict) or set(review) != review_fields:
        return {
            "status": "ABSTAIN_F_ESTIMATOR_BRIDGE_REVIEW",
            "reason": "independent-review receipt fields differ from the bridge review contract",
            "denominator": denominator, "certified": False, "physical_score": None,
        }
    owner = review.get("source_owner_id")
    reviewer = review.get("reviewer_id")
    if (review.get("schema") != _BRIDGE_REVIEW_SCHEMA
            or review.get("bridge_claim_sha256") != bridge.get("bridge_claim_sha256")
            or review.get("gevp_fit_support_sha256") != hashes["gevp_receipt"]
            or review.get("matched_matrix_receipt_sha256") != hashes["matched_matrix_receipt"]
            or review.get("frozen_plan_sha256") != hashes["frozen_plan"]
            or review.get("non_qhx_model_remainder_receipt_sha256")
            != hashes["non_qhx_model_remainder_receipt"]
            or review.get("non_qhx_model_remainder_proof_sha256")
            != hashes["non_qhx_model_remainder_proof"]
            or review.get("nt16_spectral_coverage_receipt_sha256")
            != nt16_coverage["coverage_receipt_sha256"]
            or review.get("nt32_spectral_coverage_receipt_sha256")
            != nt32_coverage["coverage_receipt_sha256"]
            or review.get("nt16_coverage_proof_sha256") != hashes["nt16_coverage_proof"]
            or review.get("nt32_coverage_proof_sha256") != hashes["nt32_coverage_proof"]
            or not isinstance(owner, str) or not owner.strip()
            or not isinstance(reviewer, str) or not reviewer.strip()
            or owner.strip() == reviewer.strip()
            or review.get("independence_attested") is not True
            or review.get("review_scope") != _BRIDGE_REVIEW_SCOPE
            or review.get("coverage_method") != _BRIDGE_COVERAGE_METHOD
            or review.get("cell_alpha_exact") != "1/2240"
            or review.get("spectral_coverage_method") != _NT_COVERAGE_METHOD
            or review.get("decision") != "accept"):
        return {
            "status": "ABSTAIN_F_ESTIMATOR_BRIDGE_REVIEW",
            "reason": "review receipt does not accept this bridge scope from a distinct declared reviewer",
            "denominator": denominator, "certified": False, "physical_score": None,
        }
    return {
        "schema": "wilson-f-estimator-bridge-source-read-v1",
        "status": "SOURCE_BOUND_REPLAYED_REVIEW_CLAIM_NOT_AUTHENTICATED",
        "source_sha256": hashes,
        "matched_matrix_contract": {
            "schema": matrix_receipt["schema"],
            "frozen_plan_sha256": frozen_plan["sha256"],
            "frozen_plan_owner_id_claim": frozen_plan["plan_owner_id"],
            "precommit_timing_authenticated": False,
            "beta_exact": matrix_receipt["beta_exact"],
            "spatial_extents": matrix_receipt["spatial_extents"],
            "spatial_boundary": matrix_receipt["spatial_boundary"],
            "temporal_boundary": matrix_receipt["temporal_boundary"],
            "normalization_id": matrix_receipt["normalization_id"],
            "operator_order": matrix_receipt["operator_order"],
            "R_values": matrix_receipt["R_values"],
            "time_slices": matrix_receipt["time_slices"],
            "observed_nt16": observed_matrices["nt16"],
            "observed_nt32": observed_matrices["nt32"],
        },
        "per_nt_spectral_coverage": {
            "nt16": nt16_coverage, "nt32": nt32_coverage,
            "alpha_sum_by_cell": alpha_sum_by_cell,
            "cell_alpha_limit": str(_SPECTRAL_CELL_ALPHA_LIMIT),
            "spectral_claim_sha256": spectral_claim_sha256,
            "joint_coverage_certified": False,
        },
        "non_qhx_model_remainder": remainder_source,
        "branch_set_sha256": bridge["branch_set_sha256"],
        "bridge_claim_sha256": bridge["bridge_claim_sha256"],
        "reviewer_id_claim": reviewer,
        "source_owner_id_claim": owner,
        "fit_variant_denominator": q_result.get("fit_variant_denominator"),
        "denominator": denominator,
        "certified": False,
        "physical_score": None,
        "limitations": [
            "source binding and distinct reviewer IDs are structural claims; identities are not authenticated",
            "raw matrix bytes are hash-bound and structurally decoded but not spectrally fitted by this reader",
            "per-Nt planned-ID partitions are matched to the separately pinned plan bytes, but precommit timing/authority and referenced coverage proofs are not authenticated here",
            "coverage, spectral positivity, and fit-to-proxy endpoints remain reviewer claims pending independent raw-matrix reconstruction",
            "the g-p force bridge combines the R=3 and R=2 fit-minus-proxy hulls; q/h/x must bound p-F0 on the same covered domain",
        ],
    }


def read_force_summary_snapshots(
    snapshots_by_envelope: object,
    required_source_hashes_by_envelope: object,
    *,
    spectral_q_reader: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    """Read and reconcile the same strict force-summary JSON from all six routes."""
    planned = len(_F_ROUTES)
    if (not isinstance(snapshots_by_envelope, Mapping)
            or set(snapshots_by_envelope) != set(_F_ROUTES)
            or not isinstance(required_source_hashes_by_envelope, Mapping)
            or set(required_source_hashes_by_envelope) != set(_F_ROUTES)):
        return {
            "status": "ABSTAIN_F_SUMMARY_ROUTE_MAP",
            "reason": "F summary reader requires exactly the six selected route snapshots and hash maps",
            "denominator": {"unit": "F force-summary route", "planned": planned,
                            "valid": 0, "failed": 0, "abstained": planned},
            "certified": False, "physical_score": None,
        }

    parsed = []
    valid = failed = abstained = 0
    for route in _F_ROUTES:
        snapshot = snapshots_by_envelope[route]
        route_hashes = required_source_hashes_by_envelope[route]
        if not isinstance(snapshot, SourceByteSnapshot) or not isinstance(route_hashes, Mapping):
            abstained += 1
            continue
        expected = route_hashes.get("force_summary")
        if not isinstance(expected, str) or snapshot.expected_hashes.get("force_summary") != expected:
            failed += 1
            continue
        try:
            payload = snapshot.read_bytes("force_summary")
        except (TypeError, ValueError):
            entry = snapshot.capture_entries.get("force_summary", {})
            if entry.get("status") == "failed":
                failed += 1
            else:
                abstained += 1
            continue
        observed = hashlib.sha256(payload).hexdigest()
        if observed != expected:
            failed += 1
            continue
        valid += 1
        parsed.append((payload, observed))

    denominator = {"unit": "F force-summary route", "planned": planned,
                   "valid": valid, "failed": failed, "abstained": abstained}
    if valid != planned or failed or abstained:
        return {
            "status": "ABSTAIN_F_SUMMARY_SOURCE",
            "reason": "one or more route snapshots did not provide the hash-matched summary bytes",
            "denominator": denominator,
            "certified": False, "physical_score": None,
        }
    payloads = {payload for payload, _ in parsed}
    hashes = {digest for _, digest in parsed}
    if len(payloads) != 1 or len(hashes) != 1:
        return {
            "status": "ABSTAIN_F_SUMMARY_ROUTE_MISMATCH",
            "reason": "the six F routes do not capture one identical force-summary byte sequence",
            "denominator": denominator,
            "bundle_denominator": {"unit": "shared force-summary bundle", "planned": 1,
                                   "valid": 0, "failed": 1, "abstained": 0},
            "certified": False, "physical_score": None,
        }
    digest = parsed[0][1]
    try:
        summary, diagnostic = _parse_summary_bytes(parsed[0][0], digest)
    except ValueError as exc:
        return {
            "status": "ABSTAIN_F_SUMMARY_CONTENT",
            "reason": str(exc), "denominator": denominator,
            "bundle_denominator": {"unit": "shared force-summary bundle", "planned": 1,
                                   "valid": 0, "failed": 1, "abstained": 0},
            "certified": False, "physical_score": None,
        }
    bridge_snapshot = snapshots_by_envelope.get("spectral_model_truncation")
    bridge_hashes = required_source_hashes_by_envelope.get("spectral_model_truncation")
    bridge_source = read_estimator_bridge_source_snapshot(
        bridge_snapshot, bridge_hashes, summary,
        spectral_q_reader=spectral_q_reader,
    )
    if bridge_source.get("status") != "SOURCE_BOUND_REPLAYED_REVIEW_CLAIM_NOT_AUTHENTICATED":
        return {
            "status": "ABSTAIN_F_SUMMARY_ESTIMATOR_BRIDGE",
            "reason": bridge_source.get("reason", bridge_source.get("status")),
            "diagnostic": diagnostic,
            "estimator_bridge_reader": bridge_source,
            "denominator": denominator,
            "bundle_denominator": {"unit": "shared force-summary bundle", "planned": 1,
                                   "valid": 0, "failed": 1, "abstained": 0},
            "certified": False, "physical_score": None,
        }
    diagnostic["estimator_bridge_reader"] = bridge_source
    return {
        "status": "F_SUMMARY_READ_NOT_CERTIFIED",
        "summary": summary,
        "diagnostic": diagnostic,
        "denominator": denominator,
        "bundle_denominator": {"unit": "shared force-summary bundle", "planned": 1,
                               "valid": 1, "failed": 0, "abstained": 0},
        "certified": False, "physical_score": None,
    }


def apply_wilson_force_snapshot_gate(
    run_state: object,
    envelopes: object,
    receipt: object,
    *,
    required_source_hashes_by_envelope: object,
    source_snapshots_by_envelope: object,
) -> dict[str, Any]:
    """Bind spectral q(T) and force-summary bounds to one F snapshot bundle."""
    routes = required_source_hashes_by_envelope
    snapshots = source_snapshots_by_envelope
    q_envelope = envelopes.get("q_excited") if isinstance(envelopes, Mapping) else None
    q_hashes = routes.get("q_excited") if isinstance(routes, Mapping) else None
    q_snapshot = snapshots.get("q_excited") if isinstance(snapshots, Mapping) else None
    q_chain = q_envelope.get("chain") if isinstance(q_envelope, Mapping) else None
    q_split = q_chain.get("split_id") if isinstance(q_chain, Mapping) else None
    q_receipt_hash = q_hashes.get("gevp_receipt") if isinstance(q_hashes, Mapping) else None
    if isinstance(q_snapshot, SourceByteSnapshot) and isinstance(q_receipt_hash, str):
        q_reader = read_spectral_q_bounds(
            q_snapshot,
            source_name="gevp_receipt",
            split_id=q_split,
            expected_source_sha256=q_receipt_hash,
        )
    else:
        q_reader = {
            "status": "ABSTAIN_F_SPECTRUM_ROUTE_MAP",
            "reason": "q_excited must bind a captured GEVP fit-support receipt",
            "source_denominator": {
                "unit": "immutable_snapshot_source_file", "planned": 1,
                "valid": 0, "failed": 0, "abstained": 1,
            },
            "selected_q_cell_denominator": {
                "unit": "selected_kernel_R_time_q_cell", "planned": 8,
                "valid": 0, "failed": 0, "abstained": 8,
            },
            "certified": False, "physical_score": None,
        }
    read = read_force_summary_snapshots(
        snapshots, routes, spectral_q_reader=q_reader,
    )
    q_reconciliation = None
    if (q_reader.get("status") == "Q_BOUND_DERIVED_NOT_CERTIFIED"
            and read.get("status") == "F_SUMMARY_READ_NOT_CERTIFIED"):
        supplied = read["summary"].get("q_corner_bounds")
        order = q_reader.get("force_qhx_corner_order")
        bounds = q_reader.get("force_q_corner_bounds")
        reasons = []
        valid_corners = 0
        failed_corners = 0
        abstained_corners = 0
        if (not isinstance(supplied, list) or len(supplied) != 2
                or not isinstance(order, list) or len(order) != 2
                or not isinstance(bounds, Mapping)):
            reasons.append("force q corners or spectral q corner map is malformed")
            abstained_corners = 8
        else:
            for kernel_index, kernel in enumerate(order):
                row = supplied[kernel_index]
                lower = bounds.get(kernel)
                if (not isinstance(row, list) or len(row) != 4
                        or not isinstance(lower, list) or len(lower) != 4):
                    reasons.append(f"{kernel}: expected four q corners in the selected force order")
                    abstained_corners += 4
                    continue
                for corner_index, (value, floor) in enumerate(zip(row, lower)):
                    if (isinstance(value, bool) or not isinstance(value, (int, float))
                            or not math.isfinite(float(value))
                            or isinstance(floor, bool) or not isinstance(floor, (int, float))
                            or not math.isfinite(float(floor))):
                        reasons.append(f"{kernel} q corner {corner_index} is not finite numeric input")
                        failed_corners += 1
                        continue
                    if float(value) < float(floor):
                        reasons.append(
                            f"{kernel} q corner {corner_index} is below the captured spectral q upper bound"
                        )
                        failed_corners += 1
                    else:
                        valid_corners += 1
        q_reconciliation = {
            "status": "Q_FORCE_CORNERS_RECONCILED" if not reasons else "ABSTAIN_Q_BELOW_SPECTRAL_BOUND",
            "kernel_order": order,
            "corner_denominator": {
                "unit": "selected_spectral_q_force_corner", "planned": 8,
                "valid": valid_corners, "failed": failed_corners,
                "abstained": abstained_corners,
            },
            "reasons": reasons,
            "certified": False,
            "physical_score": None,
        }
    else:
        q_reconciliation = {
            "status": "ABSTAIN_SPECTRAL_Q_READER",
            "kernel_order": None,
            "corner_denominator": {
                "unit": "selected_spectral_q_force_corner", "planned": 8,
                "valid": 0, "failed": 0, "abstained": 8,
            },
            "reasons": ["spectral q reader and force summary must both pass before F gating"],
            "certified": False,
            "physical_score": None,
        }

    if (read.get("status") != "F_SUMMARY_READ_NOT_CERTIFIED"
            or q_reader.get("status") != "Q_BOUND_DERIVED_NOT_CERTIFIED"
            or q_reconciliation.get("status") != "Q_FORCE_CORNERS_RECONCILED"):
        result = apply_wilson_force_gate(
            run_state, envelopes, receipt, None,
            required_source_hashes_by_envelope=routes,
            source_snapshots_by_envelope=snapshots,
        )
        result["force_summary_reader"] = read
        result["spectral_q_reader"] = q_reader
        result["spectral_q_reconciliation"] = q_reconciliation
        return result
    result = apply_wilson_force_gate(
        run_state, envelopes, receipt, read["summary"],
        required_source_hashes_by_envelope=routes,
        source_snapshots_by_envelope=snapshots,
    )
    result["force_summary_reader"] = {
        "status": read["status"],
        "diagnostic": read["diagnostic"],
        "denominator": read["denominator"],
        "bundle_denominator": read["bundle_denominator"],
        "certified": False,
        "physical_score": None,
    }
    result["spectral_q_reader"] = {
        "status": q_reader["status"],
        "source_sha256": q_reader.get("source_sha256"),
        "fit_variant_denominator": q_reader.get("fit_variant_denominator"),
        "selected_q_cell_denominator": q_reader.get("selected_q_cell_denominator"),
        "force_qhx_corner_order": q_reader.get("force_qhx_corner_order"),
        "force_qhx_corner_labels": q_reader.get("force_qhx_corner_labels"),
        "force_q_corner_bounds": q_reader.get("force_q_corner_bounds"),
        "text_flow": q_reader.get("text_flow"),
        "limitations": q_reader.get("limitations"),
        "certified": False,
        "physical_score": None,
    }
    result["spectral_q_reconciliation"] = q_reconciliation
    return result
