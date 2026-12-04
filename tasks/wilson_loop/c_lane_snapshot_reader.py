"""Same-byte calibration reader for the selected finite-T Creutz C lane.

The reader accepts a caller-captured calibration transaction, recomputes the
fixed R=2,T=5 stout interval hull from its loop matrix, and compares the result
with the colocated summary bytes before passing the same snapshot to the lane
gate. It does not read gauge files or establish interval coverage.
"""
from __future__ import annotations

import hashlib
import json
import math
from collections.abc import Mapping
from io import BytesIO
from pathlib import Path
from typing import Any

import numpy as np

from core.source_integrity import SourceByteSnapshot
from core.npz_safety import validate_npz_payload

from .c_lane_open_development_diagnostic import (
    ALPHA_LANE,
    BLOCK_LENGTHS,
    HALFWIDTH_TARGET,
    INVALID_LIMIT,
    N_DRAWS,
    R_VALUES,
    T_VALUES,
    analyze as analyze_creutz_values,
)
from .evidence_adapter import (
    _C_SOURCE_KEYS,
    creutz_map_sha256,
    apply_wilson_creutz_gate,
)
from .c_lane_finite_precision_support import (
    CORNER_LENGTHS, canonical_mean_enclosure, dyadic_mean_enclosures,
    rectangle_canonical_transfer_bound,
)
from .lane_contract import selected_protocol
from .c_lane_lineage import (
    selected_target_contract_sha256,
    target_contract_sha256,
    validate_lineage_document,
)


MEASUREMENT_SCHEMA = "wilson-c-calibration-loop-matrix-v1"
MANIFEST_SCHEMA = "wilson-c-calibration-manifest-v1"
SUMMARY_SCHEMA = "wilson-c-creutz-interval-summary-v2"
CANONICAL_SUMMARY_SCHEMA = "wilson-c-creutz-canonical-interval-summary-v4"
_MEASUREMENT_KEYS = frozenset({
    "schema", "split_id", "config_ids", "kernel_ids", "r_values", "t_values",
    "manifest_sha256", "loops",
})
_MANIFEST_KEYS = frozenset({
    "schema", "split_id", "config_ids", "geometry", "action",
    "boundary_conditions", "r_values", "t_values", "kernel_ids",
    "primary_kernel_id", "kernel_parameters",
})
_SUMMARY_KEYS = frozenset({
    "schema", "units", "hull_lower", "hull_upper", "halfwidth",
    "invalid_draws", "planned_draws", "resampling_protocol",
})
_CANONICAL_SUMMARY_KEYS = frozenset({
    "schema", "units", "hull_lower", "hull_upper", "halfwidth",
    "computed_hull_lower", "computed_hull_upper", "computed_halfwidth",
    "max_pointwise_chi_shift_upper", "minimum_canonical_mean_floor",
    "definite_invalid_draws", "ambiguous_draws",
    "finite_precision_receipt_sha256", "finite_precision_receipt",
    "invalid_draws", "planned_draws", "resampling_protocol",
})
_FINITE_PRECISION_RECEIPT_SCHEMA = "wilson-c-canonical-factor-error-receipt-v2"
_FINITE_PRECISION_RECEIPT_KEYS = frozenset({
    "schema", "target_semantics", "manifest_sha256",
    "loop_measurements_sha256", "loop_map_sha256", "kernel_id",
    "gram_defect_upper", "determinant_phase_upper_radian",
    "polar_to_canonical_factor_error_upper",
    "loop_arithmetic_error_upper_by_corner", "analysis_arithmetic_error_upper",
    "reader_sha256", "analyzer_sha256", "review_receipt_sha256",
    "review_status", "review_scope",
    "mean_enclosure_schema", "mean_sign_policy", "quantile_policy",
})
_NAMES = ("manifest", "loop_measurements", "interval_summary")
_READER_SOURCE_KEYS = frozenset(_NAMES)
_CLOSED_SPLIT_MARKERS = ("gap", "validation", "holdout", "sealed", "confirmation")


def _strict_json(payload: bytes, label: str) -> dict[str, Any]:
    def reject_duplicate_keys(pairs):
        result = {}
        for key, value in pairs:
            if key in result:
                raise ValueError(f"duplicate JSON key: {key}")
            result[key] = value
        return result

    def reject_constant(value):
        raise ValueError(f"non-finite JSON constant: {value}")

    try:
        value = json.loads(
            payload.decode("utf-8"), object_pairs_hook=reject_duplicate_keys,
            parse_constant=reject_constant,
        )
    except (UnicodeDecodeError, json.JSONDecodeError, ValueError) as exc:
        raise ValueError(f"{label} is not strict UTF-8 JSON: {type(exc).__name__}") from exc
    if not isinstance(value, dict):
        raise ValueError(f"{label} must have a JSON object root")
    return value


def _finite(value: object) -> bool:
    return (isinstance(value, (int, float)) and not isinstance(value, bool)
            and np.isfinite(value))


def _canonical_json_sha256(value: object) -> str:
    return hashlib.sha256(json.dumps(
        value, sort_keys=True, separators=(",", ":"), allow_nan=False,
    ).encode("utf-8")).hexdigest()


def _read_bytes(
    snapshot: SourceByteSnapshot,
    required_hashes: Mapping[str, str],
    name: str,
) -> bytes:
    expected = required_hashes.get(name)
    if not isinstance(expected, str) or snapshot.expected_hashes.get(name) != expected:
        raise ValueError(f"{name}: expected source hash differs from the captured snapshot")
    payload = snapshot.read_bytes(name)
    if hashlib.sha256(payload).hexdigest() != expected:
        raise ValueError(f"{name}: captured bytes do not match the required SHA-256")
    return payload


def _validate_finite_precision_receipt(
    receipt: object,
    *,
    source_hashes: Mapping[str, str],
    manifest_bytes: bytes,
    measurement_bytes: bytes,
    loop_map_bytes: bytes,
    review_receipt_bytes: bytes,
    kernel_id: str,
) -> tuple[dict[str, float], float, str]:
    if (not isinstance(receipt, dict)
            or set(receipt) != _FINITE_PRECISION_RECEIPT_KEYS
            or receipt.get("schema") != _FINITE_PRECISION_RECEIPT_SCHEMA):
        raise ValueError("finite-precision receipt keys/schema differ from the frozen canonical-transfer contract")
    if receipt.get("target_semantics") != "canonical_spatial_stout":
        raise ValueError("C production reader requires canonical spatial-stout target semantics")
    expected_links = {
        "manifest_sha256": hashlib.sha256(manifest_bytes).hexdigest(),
        "loop_measurements_sha256": hashlib.sha256(measurement_bytes).hexdigest(),
        "loop_map_sha256": hashlib.sha256(loop_map_bytes).hexdigest(),
        "review_receipt_sha256": hashlib.sha256(review_receipt_bytes).hexdigest(),
    }
    for field, digest in expected_links.items():
        if receipt.get(field) != digest or source_hashes.get(field.replace("_sha256", "")) != digest:
            raise ValueError(f"finite-precision receipt {field} does not bind the captured C source")
    if (receipt.get("kernel_id") != kernel_id
            or receipt.get("review_status") != "independently_reviewed"
            or receipt.get("mean_enclosure_schema") != "c-lane-exact-dyadic-mean-enclosure-v1"
            or receipt.get("mean_sign_policy") != "definite-valid-only; any ambiguous draw abstains"
            or receipt.get("quantile_policy") != (
                "linear empirical quantile; invalid planned slots completed as "
                "minus-infinity for lower and plus-infinity for upper; exact-rational interpolation"
            )
            or receipt.get("review_scope") != (
                "uniform_over_every_factor_configuration_orientation_and_corner; "
                "includes_canonical_kernel_factor_error_loop_arithmetic_and_bootstrap_analysis_arithmetic; "
                "covers_exact_dyadic_mean_enclosure_and_mean_sign_classification; "
                "includes_planned_draw_worst_completion_and_linear_quantile_rule"
            )):
        raise ValueError("finite-precision receipt kernel or review scope is not accepted")
    current_reader_sha = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    analyzer_path = Path(__file__).with_name("c_lane_open_development_diagnostic.py")
    current_analyzer_sha = hashlib.sha256(analyzer_path.read_bytes()).hexdigest()
    if (receipt.get("reader_sha256") != current_reader_sha
            or receipt.get("analyzer_sha256") != current_analyzer_sha):
        raise ValueError("finite-precision receipt names different C reader/analyzer source bytes")
    if source_hashes.get("loop_map") != expected_links["loop_map_sha256"]:
        raise ValueError("finite-precision receipt loop map differs from the source hash map")

    gram = receipt.get("gram_defect_upper")
    phase = receipt.get("determinant_phase_upper_radian")
    canonical_factor = receipt.get("polar_to_canonical_factor_error_upper")
    analysis_error = receipt.get("analysis_arithmetic_error_upper")
    if (not _finite(gram) or not 0.0 <= float(gram) < 1.0
            or not _finite(phase) or not 0.0 <= float(phase) <= math.pi
            or not _finite(canonical_factor) or float(canonical_factor) < 0.0
            or not _finite(analysis_error) or float(analysis_error) < 0.0):
        raise ValueError("finite-precision receipt contains an invalid Gram/phase/kernel/arithmetic bound")
    arithmetic = receipt.get("loop_arithmetic_error_upper_by_corner")
    if (not isinstance(arithmetic, dict)
            or set(arithmetic) != set(CORNER_LENGTHS)
            or any(not _finite(value) or float(value) < 0.0 for value in arithmetic.values())):
        raise ValueError("loop arithmetic bounds must provide nonnegative finite values for all four corners")
    errors: dict[str, float] = {}
    for corner, factor_count in CORNER_LENGTHS.items():
        propagated = rectangle_canonical_transfer_bound(
            gram_defect=float(gram),
            determinant_phase=float(phase),
            canonical_factor_error=float(canonical_factor),
            factor_count=factor_count,
            loop_arithmetic_error=float(arithmetic[corner]),
        )
        errors[corner] = float(propagated["total_error_upper"])
    receipt_sha256 = _canonical_json_sha256(receipt)
    return errors, float(analysis_error), receipt_sha256


def read_creutz_calibration_snapshot(
    snapshot: SourceByteSnapshot,
    *,
    split_id: str,
    required_source_hashes: object,
    require_canonical_transfer: bool = False,
) -> dict[str, Any]:
    """Recompute C-lane bootstrap summary from one explicit calibration snapshot.

    ``require_canonical_transfer`` is reserved for the production snapshot
    wrapper. The default keeps the archive bridge's v2 summary as a diagnostic
    route; it cannot be used by that production wrapper.
    """
    canonical_mode = require_canonical_transfer is True
    reader_names = (*_NAMES, "loop_map", "review_receipt", "dependence_receipt") if canonical_mode else _NAMES
    denominator = {"unit": "C calibration input file", "planned": len(reader_names),
                   "valid": 0, "failed": 0, "abstained": 0}

    def abstain(status: str, reason: str, *, config_count: int | None = None,
                draw_denominator: dict[str, int] | None = None) -> dict[str, Any]:
        result = {
            "schema": "wilson-c-calibration-snapshot-read-v1",
            "status": status, "reason": reason,
            "source_denominator": denominator.copy(),
            "certified": False, "physical_score": None,
        }
        if config_count is not None:
            result["configuration_denominator"] = {
                "unit": "paired saved gauge configuration", "planned": config_count,
                "valid": 0, "failed": 0, "abstained": config_count,
            }
        if draw_denominator is not None:
            result["draw_denominator"] = draw_denominator
        return result

    if not isinstance(snapshot, SourceByteSnapshot):
        denominator["abstained"] = denominator["planned"]
        return abstain("ABSTAIN_C_INVALID_SNAPSHOT", "snapshot has the wrong type")
    accepted_maps = (_C_SOURCE_KEYS,) if canonical_mode else (_C_SOURCE_KEYS, _READER_SOURCE_KEYS)
    if (not isinstance(required_source_hashes, Mapping)
            or set(required_source_hashes) not in accepted_maps):
        denominator["abstained"] = denominator["planned"]
        message = ("canonical production reader requires the complete C source map"
                   if canonical_mode else
                   "C reader requires its three data hashes; the evidence gate requires the full C source map")
        return abstain("ABSTAIN_C_SOURCE_MAP", message)
    if not isinstance(split_id, str) or "calibration" not in split_id.lower():
        denominator["abstained"] = denominator["planned"]
        return abstain("ABSTAIN_C_NOT_CALIBRATION", "C reader requires an explicitly named calibration split")
    if any(marker in split_id.lower() for marker in _CLOSED_SPLIT_MARKERS):
        denominator["abstained"] = denominator["planned"]
        return abstain("ABSTAIN_C_CLOSED_SPLIT", "C reader refuses gap, validation, holdout, sealed, and confirmation")

    payloads = {}
    for name in reader_names:
        try:
            payloads[name] = _read_bytes(snapshot, required_source_hashes, name)
            denominator["valid"] += 1
        except (KeyError, TypeError, ValueError) as exc:
            entry = snapshot.capture_entries.get(name, {})
            if entry.get("status") == "failed" or "hash" in str(exc):
                denominator["failed"] += 1
            else:
                denominator["abstained"] += 1
            return abstain("ABSTAIN_C_SOURCE_BYTES", str(exc))

    try:
        manifest = _strict_json(payloads["manifest"], "C calibration manifest")
        saved_summary = _strict_json(payloads["interval_summary"], "C interval summary")
    except ValueError as exc:
        return abstain("ABSTAIN_C_METADATA_PARSE", str(exc))
    if set(manifest) != _MANIFEST_KEYS or manifest.get("schema") != MANIFEST_SCHEMA:
        return abstain("ABSTAIN_C_MANIFEST_SCHEMA", "C manifest keys/schema differ from the frozen reader")
    expected_summary_keys = _CANONICAL_SUMMARY_KEYS if canonical_mode else _SUMMARY_KEYS
    expected_summary_schema = CANONICAL_SUMMARY_SCHEMA if canonical_mode else SUMMARY_SCHEMA
    if (set(saved_summary) != expected_summary_keys
            or saved_summary.get("schema") != expected_summary_schema):
        return abstain("ABSTAIN_C_SUMMARY_SCHEMA", "C summary keys/schema differ from the frozen reader")
    if manifest.get("split_id") != split_id:
        return abstain("ABSTAIN_C_SPLIT_MISMATCH", "manifest split_id differs from the selected calibration split")

    lineage_validation = None
    if canonical_mode:
        try:
            lineage_document = _strict_json(
                payloads["dependence_receipt"], "C calibration lineage receipt",
            )
            actual_target = target_contract_sha256(
                manifest, required_source_hashes["loop_map"],
            )
            expected_target = selected_target_contract_sha256(
                required_source_hashes["loop_map"],
            )
        except (KeyError, TypeError, ValueError) as exc:
            return abstain("ABSTAIN_C_LINEAGE_PARSE", str(exc))
        if actual_target != expected_target:
            return abstain(
                "ABSTAIN_C_TARGET_CONTRACT",
                "captured C manifest does not match the frozen geometry/kernel/Creutz target",
            )
        lineage_validation = validate_lineage_document(
            lineage_document,
            required_source_hashes=required_source_hashes,
            expected_target_contract_sha256=expected_target,
            manifest_config_ids=manifest.get("config_ids"),
        )
        if lineage_validation["status"] != "LINEAGE_SCHEMA_COMPLETE_NOT_INDEPENDENCE_PROOF":
            result = abstain(
                "ABSTAIN_C_LINEAGE",
                "; ".join(lineage_validation["reasons"]),
            )
            result["lineage_validation"] = lineage_validation
            return result

    selected = selected_protocol()
    common = selected["ensemble_design"]
    c_lane = selected["finite_T_Creutz"]
    inference = selected["familywise_inference"]
    seed_base = c_lane["bootstrap_seed_base"]
    contract_lengths = (inference.get("primary_circular_block_length"),
                        *inference.get("sensitivity_block_lengths", []))
    if (inference.get("block_bootstrap_draws") != N_DRAWS
            or tuple(sorted(contract_lengths)) != tuple(sorted(BLOCK_LENGTHS))
            or inference.get("alpha_each_lane") != ALPHA_LANE
            or inference.get("block_bootstrap_invalid_draw_fraction_max") != INVALID_LIMIT
            or c_lane.get("bootstrap_invalid_draw_fraction_max") != INVALID_LIMIT
            or c_lane.get("precision_halfwidth_target") != HALFWIDTH_TARGET):
        return abstain("ABSTAIN_C_RESAMPLING_CONTRACT", "selected C draws/block lengths/alpha/precision differ from the implemented interval procedure")
    if (isinstance(seed_base, bool) or not isinstance(seed_base, int)
            or seed_base < 0):
        return abstain("ABSTAIN_C_RESAMPLING_CONTRACT", "selected C bootstrap seed base must be a nonnegative integer")
    resampling_protocol = {
        "method": "paired circular moving-block bootstrap",
        "block_lengths": list(BLOCK_LENGTHS),
        "draws_per_length": N_DRAWS,
        "alpha_lane": ALPHA_LANE,
        "invalid_fraction_max": INVALID_LIMIT,
        "precision_halfwidth_target": HALFWIDTH_TARGET,
        "seed_base": seed_base,
        "seed_rule": "seed = seed_base + block_length",
        "interval_level": 0.975,
        "mean_enclosure": "exact stored-dyadic mean with outward binary64 endpoints",
        "ambiguous_mean_policy": "fail closed",
        "quantile_completion": (
            "linear empirical quantile over all planned draws; invalid lower slots=-inf, "
            "invalid upper slots=+inf; exact-rational interpolation rounded outward"
        ),
    }
    if (seed_base != inference.get("block_bootstrap_seed_base")
            or c_lane.get("bootstrap_seed_rule") != inference.get("block_bootstrap_seed_rule")
            or c_lane.get("bootstrap_seed_rule") != resampling_protocol["seed_rule"]):
        return abstain("ABSTAIN_C_RESAMPLING_CONTRACT", "selected C seed rule differs from the family inference contract")
    if (manifest.get("geometry") != common["geometry"]
            or manifest.get("action") != "Wilson gauge action, beta=6"
            or manifest.get("boundary_conditions") != common["boundary_conditions"]
            or manifest.get("r_values") != list(R_VALUES)
            or manifest.get("t_values") != list(T_VALUES)
            or manifest.get("primary_kernel_id") != c_lane["kernel_id"]):
        return abstain("ABSTAIN_C_PROTOCOL_MISMATCH", "manifest geometry/action/boundary/axis/kernel differs from the selected C contract")
    kernel_parameters = manifest.get("kernel_parameters")
    if (not isinstance(kernel_parameters, dict)
            or kernel_parameters.get(c_lane["kernel_id"]) != {
                "kind": "stout", "rho": 0.1, "steps": 5,
            }):
        return abstain("ABSTAIN_C_KERNEL_MISMATCH", "selected stout kernel parameters differ from rho=0.1, n=5")

    pointwise_error_by_corner: dict[str, float] | None = None
    analysis_arithmetic_error_upper = 0.0
    finite_precision_receipt_sha256 = None
    finite_precision_receipt = None
    if canonical_mode:
        try:
            loop_map = _strict_json(payloads["loop_map"], "C loop map")
        except ValueError as exc:
            return abstain("ABSTAIN_C_LOOP_MAP_PARSE", str(exc))
        if _canonical_json_sha256(loop_map) != creutz_map_sha256():
            return abstain("ABSTAIN_C_LOOP_MAP_MISMATCH", "captured C loop map differs from the selected Creutz observable and sign convention")
        try:
            (pointwise_error_by_corner, analysis_arithmetic_error_upper,
             finite_precision_receipt_sha256) = _validate_finite_precision_receipt(
                saved_summary["finite_precision_receipt"],
                source_hashes=required_source_hashes,
                manifest_bytes=payloads["manifest"],
                measurement_bytes=payloads["loop_measurements"],
                loop_map_bytes=payloads["loop_map"],
                review_receipt_bytes=payloads["review_receipt"],
                kernel_id=c_lane["kernel_id"],
            )
        except (TypeError, ValueError, OverflowError) as exc:
            return abstain("ABSTAIN_C_FINITE_PRECISION_RECEIPT", str(exc))
        finite_precision_receipt = saved_summary["finite_precision_receipt"]
        if saved_summary.get("finite_precision_receipt_sha256") != finite_precision_receipt_sha256:
            return abstain("ABSTAIN_C_FINITE_PRECISION_RECEIPT_HASH", "canonical summary receipt digest differs from its nested receipt")

    try:
        validate_npz_payload(payloads["loop_measurements"])
        with np.load(BytesIO(payloads["loop_measurements"]), allow_pickle=False) as archive:
            if set(archive.files) != _MEASUREMENT_KEYS:
                return abstain("ABSTAIN_C_MEASUREMENT_SCHEMA", "measurement NPZ keys differ from the frozen reader")
            measurement_schema = str(archive["schema"].item())
            measurement_split = str(archive["split_id"].item())
            config_ids = np.array(archive["config_ids"], copy=True)
            kernel_ids = np.array(archive["kernel_ids"], copy=True)
            r_values = np.array(archive["r_values"], copy=True)
            t_values = np.array(archive["t_values"], copy=True)
            manifest_sha256 = str(archive["manifest_sha256"].item())
            loops = np.array(archive["loops"], copy=True)
    except (OSError, ValueError, KeyError, EOFError) as exc:
        return abstain("ABSTAIN_C_MEASUREMENT_PARSE", f"measurement NPZ parse failed: {type(exc).__name__}")

    if measurement_schema != MEASUREMENT_SCHEMA or measurement_split != split_id:
        return abstain("ABSTAIN_C_MEASUREMENT_IDENTITY", "measurement schema/split differs from the selected calibration")
    manifest_digest = hashlib.sha256(payloads["manifest"]).hexdigest()
    if manifest_sha256 != manifest_digest:
        return abstain("ABSTAIN_C_MANIFEST_HASH", "measurement NPZ does not bind the captured manifest bytes")
    expected_ids = manifest.get("config_ids")
    if (not isinstance(expected_ids, list) or len(expected_ids) < 2
            or any(type(value) is not int for value in expected_ids)
            or any(right <= left for left, right in zip(expected_ids, expected_ids[1:]))
            or config_ids.ndim != 1 or config_ids.dtype.kind not in "iu"
            or config_ids.tolist() != expected_ids):
        return abstain("ABSTAIN_C_CONFIGURATION_IDS", "configuration IDs must match the increasing manifest list",
                       config_count=len(expected_ids) if isinstance(expected_ids, list) else None)
    n_config = int(config_ids.size)
    if (kernel_ids.ndim != 1 or kernel_ids.dtype.kind not in "US"
            or kernel_ids.tolist() != manifest.get("kernel_ids")
            or r_values.ndim != 1 or r_values.dtype.kind not in "iu"
            or r_values.tolist() != list(R_VALUES)
            or t_values.ndim != 1 or t_values.dtype.kind not in "iu"
            or t_values.tolist() != list(T_VALUES)):
        return abstain("ABSTAIN_C_AXIS_MISMATCH", "kernel/R/T arrays differ from the captured manifest or selected contract",
                       config_count=n_config)
    if (loops.ndim != 4 or loops.shape != (n_config, len(kernel_ids), len(R_VALUES), len(T_VALUES))
            or loops.dtype.kind not in "iuf" or not np.isfinite(loops).all()):
        return abstain("ABSTAIN_C_LOOP_SHAPE_OR_FINITE", "loop array has the wrong shape/type or nonfinite entries",
                       config_count=n_config)
    if manifest.get("kernel_ids") != kernel_ids.tolist():
        return abstain("ABSTAIN_C_KERNEL_ORDER", "measurement kernel order differs from manifest",
                       config_count=n_config)
    kernel_matches = np.flatnonzero(kernel_ids == c_lane["kernel_id"])
    if kernel_matches.size != 1:
        return abstain("ABSTAIN_C_KERNEL_MISSING", "selected stout C kernel must appear exactly once",
                       config_count=n_config)

    if canonical_mode:
        corner_indices = {
            "W25": (R_VALUES.index(2), T_VALUES.index(5)),
            "W26": (R_VALUES.index(2), T_VALUES.index(6)),
            "W35": (R_VALUES.index(3), T_VALUES.index(5)),
            "W36": (R_VALUES.index(3), T_VALUES.index(6)),
        }
        selected_loops = np.asarray(loops[:, int(kernel_matches[0]), :, :], dtype=np.float64)
        for corner, (r_index, t_index) in corner_indices.items():
            eta = pointwise_error_by_corner[corner]
            corner_values = selected_loops[:, r_index, t_index]
            if np.any(corner_values < -0.5 - eta) or np.any(corner_values > 1.0 + eta):
                return abstain(
                    "ABSTAIN_C_FINITE_PRECISION_SUPPORT",
                    f"captured {corner} values exceed the canonical SU(3) support enlarged by its receipt bound",
                    config_count=n_config,
                )

    try:
        analyzed = analyze_creutz_values(
            np.asarray(loops[:, int(kernel_matches[0]), :, :], dtype=np.float64),
            seed_base=seed_base,
            pointwise_error_by_corner=pointwise_error_by_corner,
            analysis_arithmetic_error_upper=analysis_arithmetic_error_upper,
        )
    except (TypeError, ValueError, OverflowError, FloatingPointError) as exc:
        return abstain("ABSTAIN_C_ANALYSIS_FAILED", f"selected Creutz analysis failed: {type(exc).__name__}",
                       config_count=n_config)
    means, point, point_valid, rows, _draws, hull_low, hull_high, hull_halfwidth, empirical_pass = analyzed
    planned_draws = len(rows) * N_DRAWS
    invalid_draws = sum(row["invalid_draws"] for row in rows)
    valid_draws = planned_draws - invalid_draws
    definite_invalid_draws = sum(row["definite_invalid_draws"] for row in rows)
    ambiguous_draws = sum(row["ambiguous_draws"] for row in rows)
    draw_denominator = {
        "unit": "paired circular-bootstrap draw",
        "planned": planned_draws, "valid": valid_draws,
        "failed": definite_invalid_draws, "abstained": ambiguous_draws,
    }
    if not point_valid or hull_low is None or hull_high is None or hull_halfwidth is None:
        return abstain("ABSTAIN_C_NO_VALID_INTERVAL", "one or more required means or all interval endpoints are invalid",
                       config_count=n_config, draw_denominator=draw_denominator)
    derived = {
        "units": "dimensionless",
        "hull_lower": hull_low,
        "hull_upper": hull_high,
        "halfwidth": hull_halfwidth,
        "invalid_draws": invalid_draws,
        "planned_draws": planned_draws,
        "resampling_protocol": resampling_protocol,
        "summary_sha256": hashlib.sha256(payloads["interval_summary"]).hexdigest(),
    }
    canonical_point_interval = None
    minimum_canonical_mean_floor = None
    if canonical_mode:
        corner_names = ("W36", "W25", "W35", "W26")
        eta = np.asarray([pointwise_error_by_corner[name] for name in corner_names])
        corner_indices = (
            (R_VALUES.index(3), T_VALUES.index(6)),
            (R_VALUES.index(2), T_VALUES.index(5)),
            (R_VALUES.index(3), T_VALUES.index(5)),
            (R_VALUES.index(2), T_VALUES.index(6)),
        )
        point_indices = np.arange(n_config, dtype=np.int64)[None, :]
        lower_mean = np.empty(4, dtype=np.float64)
        upper_mean = np.empty(4, dtype=np.float64)
        for index, (r_index, t_index) in enumerate(corner_indices):
            mean_lower, mean_upper = dyadic_mean_enclosures(
                selected_loops[:, r_index, t_index], point_indices,
            )
            lower_mean[index], upper_mean[index] = canonical_mean_enclosure(
                mean_lower[0], mean_upper[0], eta[index],
            )
        minimum_canonical_mean_floor = float(np.min(lower_mean))
        canonical_point_lower = (
            -np.log(upper_mean[0]) - np.log(upper_mean[1])
            + np.log(lower_mean[2]) + np.log(lower_mean[3])
            - analysis_arithmetic_error_upper
        )
        canonical_point_upper = (
            -np.log(lower_mean[0]) - np.log(lower_mean[1])
            + np.log(upper_mean[2]) + np.log(upper_mean[3])
            + analysis_arithmetic_error_upper
        )
        canonical_point_interval = {
            "lower": float(np.nextafter(canonical_point_lower, -np.inf)),
            "upper": float(np.nextafter(canonical_point_upper, np.inf)),
        }
        if rows and "computed_lower" in rows[0]:
            computed_hull_lower = min(float(row["computed_lower"]) for row in rows)
            computed_hull_upper = max(float(row["computed_upper"]) for row in rows)
            computed_halfwidth = (computed_hull_upper - computed_hull_lower) / 2
            max_pointwise_chi_shift_upper = max(
                float(row["max_pointwise_chi_shift_upper"]) for row in rows
            )
        else:
            computed_hull_lower, computed_hull_upper = hull_low, hull_high
            computed_halfwidth = hull_halfwidth
            max_pointwise_chi_shift_upper = 0.0
        derived.update({
            "computed_hull_lower": computed_hull_lower,
            "computed_hull_upper": computed_hull_upper,
            "computed_halfwidth": computed_halfwidth,
            "max_pointwise_chi_shift_upper": max_pointwise_chi_shift_upper,
            "minimum_canonical_mean_floor": minimum_canonical_mean_floor,
            "definite_invalid_draws": definite_invalid_draws,
            "ambiguous_draws": ambiguous_draws,
            "finite_precision_receipt_sha256": finite_precision_receipt_sha256,
            "finite_precision_receipt": finite_precision_receipt,
        })
    for name in ("hull_lower", "hull_upper", "halfwidth"):
        if not _finite(saved_summary.get(name)) or abs(float(saved_summary[name]) - float(derived[name])) > 1e-12:
            return abstain("ABSTAIN_C_SUMMARY_MISMATCH", f"saved interval summary {name} differs from the captured loop analysis",
                           config_count=n_config, draw_denominator=draw_denominator)
    if canonical_mode:
        for name in (
            "computed_hull_lower", "computed_hull_upper", "computed_halfwidth",
            "max_pointwise_chi_shift_upper", "minimum_canonical_mean_floor",
            "definite_invalid_draws", "ambiguous_draws",
        ):
            if (type(saved_summary.get(name)) not in (int, float)
                    or type(saved_summary.get(name)) is bool
                    or not _finite(saved_summary.get(name))
                    or abs(float(saved_summary[name]) - float(derived[name])) > 1e-12):
                return abstain(
                    "ABSTAIN_C_SUMMARY_MISMATCH",
                    f"saved canonical interval summary {name} differs from captured-loop recomputation",
                    config_count=n_config, draw_denominator=draw_denominator,
                )
        if (saved_summary.get("finite_precision_receipt_sha256") != finite_precision_receipt_sha256
                or saved_summary.get("finite_precision_receipt") != finite_precision_receipt):
            return abstain("ABSTAIN_C_FINITE_PRECISION_RECEIPT_HASH", "saved canonical summary does not preserve the captured finite-precision receipt")
    if saved_summary.get("resampling_protocol") != resampling_protocol:
        return abstain("ABSTAIN_C_SUMMARY_RESAMPLING", "saved interval summary does not declare the selected block lengths, draws, seed rule, and level",
                       config_count=n_config, draw_denominator=draw_denominator)
    if (saved_summary.get("units") != "dimensionless"
            or type(saved_summary.get("invalid_draws")) is not int
            or type(saved_summary.get("planned_draws")) is not int
            or saved_summary["invalid_draws"] != invalid_draws
            or saved_summary["planned_draws"] != planned_draws):
        return abstain("ABSTAIN_C_SUMMARY_DENOMINATOR", "saved interval summary units or draw denominator differs from recomputation",
                       config_count=n_config, draw_denominator=draw_denominator)
    if not empirical_pass:
        # Preserve calculated diagnostics while preventing an invalid block-length
        # interval from being promoted by the aggregate C gate's denominator.
        return abstain("ABSTAIN_C_NUMERIC_GATE", "point, mean-sign classification, per-length invalid-draw, or interval-width gate did not pass",
                       config_count=n_config, draw_denominator=draw_denominator)

    return {
        "schema": "wilson-c-calibration-snapshot-read-v1",
        "status": "ARRAY_REDUCED_NOT_CERTIFIED",
        "split_id": split_id,
        "source_read_mode": "immutable_snapshot",
        "source_hashes": {
            name: hashlib.sha256(payloads[name]).hexdigest() for name in reader_names
        },
        "lineage_validation": lineage_validation,
        "point_estimate_dimensionless": point,
        "four_required_loop_means": {
            "W(3,6)": float(means[2, 2]),
            "W(2,5)": float(means[1, 1]),
            "W(3,5)": float(means[2, 1]),
            "W(2,6)": float(means[1, 2]),
        },
        "block_intervals": rows,
        "interval_summary": derived,
        "canonical_point_interval_dimensionless": canonical_point_interval,
        "summary_consistency": "MATCHED_TO_CAPTURED_LOOP_MATRIX",
        "resampling_protocol": {
            "method": "paired circular moving-block bootstrap",
            "same_indices_for_all_four_loop_means": True,
            "block_lengths": list(BLOCK_LENGTHS),
            "draws_per_length": N_DRAWS,
            "seed_base": seed_base,
            "seed_rule": resampling_protocol["seed_rule"],
            "interval_level": 0.975,
        "invalid_fraction_max": INVALID_LIMIT,
        "precision_halfwidth_target": HALFWIDTH_TARGET,
        "invalid_rule": "any required draw mean is nonpositive or nonfinite; retain in planned denominator",
        },
        "source_denominator": denominator.copy(),
        "configuration_denominator": {
            "unit": "paired saved gauge configuration", "planned": n_config,
            "valid": n_config, "failed": 0, "abstained": 0,
        },
        "draw_denominator": draw_denominator,
        "text_flow": [
            ("explicit C manifest + loop matrix + loop map + dependence/lineage receipt + reviewer receipt + canonical interval summary snapshots"
             if canonical_mode else
             "explicit C calibration manifest + loop matrix + interval summary snapshots"),
            "split/geometry/action/boundary/kernel/R/T/ID/hash preflight",
            ("bind uniform factor/kernel/loop/analysis error receipt; transfer each loop mean box through monotone signed-log Creutz and bootstrap endpoints"
             if canonical_mode else
             "select stout rho=0.1,n=5 and compute four paired ensemble loop means"),
            f"same circular-block indices at L={','.join(map(str, BLOCK_LENGTHS))}; retain invalid draws in all {planned_draws:,} planned slots",
            ("recompute canonical interval hull, numerical hull, mean floor and denominator; compare all saved values"
             if canonical_mode else
             "recompute equal-tail intervals and hull; compare every summary value and denominator"),
            "pass the same snapshot and derived summary to the C evidence gate; draft remains uncertified",
        ],
        "limitations": [
            "does not read raw gauge links or validate the measurement producer",
            "does not establish block-bootstrap coverage or dependence/gap/TV assumptions",
            "does not authenticate coverage, review, authorization, or HMC receipts",
            "finite-precision and independent-review fields are hash-bound declarations; hash checks do not prove the declared uniform bounds or reviewer independence",
            "is the finite-T Creutz C estimand and does not estimate the F ground-state force",
            "does not produce a physical score or certification",
        ],
        "certified": False,
        "physical_score": None,
    }


def apply_wilson_creutz_snapshot_gate(
    run_state: object,
    envelope: object,
    receipt: object,
    *,
    required_source_hashes: object,
    source_snapshot: SourceByteSnapshot,
) -> dict[str, Any]:
    """Recompute the C interval from captured bytes, then run its evidence gate."""
    split_id = None
    if isinstance(envelope, dict) and isinstance(envelope.get("chain"), dict):
        split_id = envelope["chain"].get("split_id")
    reader = read_creutz_calibration_snapshot(
        source_snapshot, split_id=split_id, required_source_hashes=required_source_hashes,
        require_canonical_transfer=True,
    )
    if reader.get("status") != "ARRAY_REDUCED_NOT_CERTIFIED":
        result = apply_wilson_creutz_gate(
            run_state, envelope, receipt, None,
            required_source_hashes=required_source_hashes,
            source_snapshot=source_snapshot,
        )
        result["creutz_snapshot_reader"] = reader
        return result
    result = apply_wilson_creutz_gate(
        run_state, envelope, receipt, reader["interval_summary"],
        required_source_hashes=required_source_hashes,
        source_snapshot=source_snapshot,
    )
    result["creutz_snapshot_reader"] = reader
    return result
