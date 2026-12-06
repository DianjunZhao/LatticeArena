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
import re
from collections.abc import Mapping
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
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


def _exact_float64_array(values: np.ndarray) -> np.ndarray:
    """Convert real source values to float64 only when the conversion is exact."""
    source = np.asarray(values)
    if source.dtype.kind not in "iuf":
        raise ValueError("loop values must be real numeric data")
    with np.errstate(over="ignore", invalid="ignore"):
        converted = np.asarray(source, dtype=np.float64)
    if source.dtype.kind == "f":
        with np.errstate(over="ignore", invalid="ignore"):
            restored = converted.astype(source.dtype)
        equal = np.equal(restored, source) | (np.isnan(restored) & np.isnan(source))
        if not np.all(equal):
            raise ValueError("loop values are not exactly representable as float64")
    else:
        for value in source.flat:
            integer = int(value)
            if int(float(integer)) != integer:
                raise ValueError("loop integer values are not exactly representable as float64")
    return converted.copy()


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
_COVERAGE_SCHEMA = "wilson-c-creutz-positive-mean-box-coverage-v1"
_COVERAGE_KEYS = frozenset({
    "schema", "target_contract_sha256", "manifest_sha256",
    "loop_measurements_sha256", "loop_map_sha256", "corner_order",
    "confirmation_design_sha256",
    "mean_box_exact", "coverage_probability_lower_bound_exact",
    "coverage_method_id", "planned_configuration_ids",
    "valid_configuration_ids", "failed_configuration_ids",
    "abstained_configuration_ids", "coverage_proof_sha256", "coverage_claim_sha256",
})
_COVERAGE_REVIEW_SCHEMA = "wilson-c-creutz-coverage-review-v1"
_COVERAGE_REVIEW_KEYS = frozenset({
    "schema", "coverage_claim_sha256", "coverage_source_root_sha256",
    "target_contract_sha256", "coverage_method_id", "source_owner_id",
    "reviewer_id", "review_status", "independence_attested",
    "review_scope", "decision",
})
_COVERAGE_REVIEW_SCOPE = (
    "target-alignment; coverage-method; simultaneous-four-mean-box; "
    "planned-failure-accounting"
)
_COVERAGE_REVIEW_BINDING = (
    "CLAIM_HASH_MATCHED_REVIEW_RECEIPT_NOT_IDENTITY_AUTHENTICATED"
)
_COVERAGE_CORNER_ORDER = ["W(3,6)", "W(2,5)", "W(3,5)", "W(2,6)"]
_CONFIRMATION_DESIGN_SCHEMA = "wilson-c-creutz-confirmation-design-v1"
_CONFIRMATION_DESIGN_KEYS = frozenset({
    "schema", "design_id", "target_contract_sha256",
    "lineage_source_root_sha256", "target_law", "independence_plan",
})
_RATIONAL = re.compile(r"^(?:0|[1-9][0-9]*)(?:/[1-9][0-9]*)?$")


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


def _coverage_fraction(value: object, label: str, *, positive: bool = False) -> Fraction:
    if (not isinstance(value, str) or len(value) > 256
            or _RATIONAL.fullmatch(value) is None):
        raise ValueError(f"{label} must be an exact nonnegative rational string")
    result = Fraction(value)
    if result < 0 or (positive and result == 0):
        raise ValueError(f"{label} must be {'positive' if positive else 'nonnegative'}")
    return result


def clopper_pearson_mbb_gate(misses: int, planned_panels: int) -> dict[str, Any]:
    """Replay the frozen one-sided C-lane CP miss-rate gate using integers.

    The caller must include failed, abstained, and unresolved planned panels in
    ``misses``. This function checks only the binomial arithmetic; it does not
    authenticate panel IDs, iid lineage, reference-box coverage, or review.
    """
    if (type(misses) is not int or type(planned_panels) is not int
            or planned_panels < 1 or not 0 <= misses <= planned_panels):
        raise ValueError("C CP gate requires integer misses within a positive planned denominator")
    tail_numerator = sum(
        math.comb(planned_panels, index) * 79 ** (planned_panels - index)
        for index in range(misses + 1)
    )
    tail_denominator = 80 ** planned_panels
    passed = 160 * tail_numerator <= tail_denominator
    return {
        "schema": "wilson-c-calibration-cp-miss-gate-v1",
        "misses_including_unresolved": misses,
        "planned_panels": planned_panels,
        "miss_rate_limit_exact": "1/80",
        "failure_probability_budget_exact": "1/160",
        "binomial_cdf_at_limit_exact": f"{tail_numerator}/{tail_denominator}",
        "arithmetic_gate": "PASS" if passed else "FAIL",
        "source_and_independence_replayed": False,
    }


def _validate_confirmation_design(
    payload: bytes,
    *,
    manifest: Mapping[str, Any],
    lineage: Mapping[str, Any],
    expected_target_contract_sha256: str,
    expected_source_sha256: str,
) -> dict[str, Any]:
    """Bind the predeclared confirmation target law without opening its data."""
    if hashlib.sha256(payload).hexdigest() != expected_source_sha256:
        raise ValueError("C confirmation design bytes do not match the captured source digest")
    design = _strict_json(payload, "C confirmation design")
    if (set(design) != _CONFIRMATION_DESIGN_KEYS
            or design.get("schema") != _CONFIRMATION_DESIGN_SCHEMA):
        raise ValueError("C confirmation design keys/schema differ from the frozen design contract")
    design_id = design.get("design_id")
    if not isinstance(design_id, str) or not design_id.strip():
        raise ValueError("C confirmation design_id must be nonempty")
    if design.get("target_contract_sha256") != expected_target_contract_sha256:
        raise ValueError("C confirmation design does not target the selected geometry/action/kernel/observable")
    comparisons = lineage.get("comparison_sources")
    confirmation = comparisons.get("confirmation_plan") if isinstance(comparisons, Mapping) else None
    if (not isinstance(confirmation, Mapping)
            or design.get("lineage_source_root_sha256")
            != confirmation.get("source_root_sha256")):
        raise ValueError("C confirmation design root differs from the reviewed lineage plan")

    target_law = design.get("target_law")
    expected_target_law = {
        "action": manifest.get("action"),
        "geometry": manifest.get("geometry"),
        "boundary_conditions": manifest.get("boundary_conditions"),
        "primary_kernel_id": manifest.get("primary_kernel_id"),
        "corner_order": _COVERAGE_CORNER_ORDER,
        "estimand_id": selected_protocol()["finite_T_Creutz"]["estimand"],
        "configuration_weighting": "equal saved-configuration weights for the stationary target-law mean",
        "units": "dimensionless ReTr/3 loop means and Creutz ratio",
    }
    if target_law != expected_target_law:
        raise ValueError("C confirmation design target law or configuration weighting differs from calibration")
    independence_plan = design.get("independence_plan")
    expected_independence_plan = {
        "predeclared": True,
        "calibration_data_used_for_fit_or_selection": False,
        "run_weighting_rule": (
            "one independently generated confirmation chain; equal weight per saved configuration; "
            "no random-length equal-run weighting"
        ),
        "shared_preprocessing_rule": (
            "fixed before both samples; any shared-data tuning is included in joint coverage"
        ),
    }
    if independence_plan != expected_independence_plan:
        raise ValueError("C confirmation independence/weighting plan is not frozen as required")
    return {
        "design_id": design_id,
        "design_sha256": expected_source_sha256,
        "target_law_matches_calibration": True,
        "calibration_exclusion_predeclared": True,
        "source_independence_authenticated": False,
    }


def _log_fraction_outward(value: Fraction) -> tuple[Decimal, Decimal]:
    """Bound log(value) using outward decimal division and one decimal ulp."""
    if value <= 0:
        raise ValueError("Creutz coverage-box ratios must be positive")
    with localcontext() as context:
        context.prec = 100
        context.rounding = ROUND_FLOOR
        ratio_lower = Decimal(value.numerator) / Decimal(value.denominator)
        log_lower = ratio_lower.ln().next_minus()
    with localcontext() as context:
        context.prec = 100
        context.rounding = ROUND_CEILING
        ratio_upper = Decimal(value.numerator) / Decimal(value.denominator)
        log_upper = ratio_upper.ln().next_plus()
    return log_lower, log_upper


def _decimal_float_outward(value: Decimal, *, lower: bool) -> float:
    result = float(value)
    if not math.isfinite(result):
        raise ValueError("Creutz coverage-box endpoint is outside finite binary64 range")
    represented = Decimal.from_float(result)
    if lower and represented > value:
        result = float(np.nextafter(result, -np.inf))
    elif not lower and represented < value:
        result = float(np.nextafter(result, np.inf))
    return result


def _read_creutz_coverage_box(
    payload: bytes,
    proof_payload: bytes,
    review_payload: bytes,
    *,
    manifest: Mapping[str, Any],
    required_source_hashes: Mapping[str, str],
    target_contract_sha256: str,
) -> dict[str, Any]:
    receipt = _strict_json(payload, "C simultaneous mean-box coverage receipt")
    proof_sha256 = hashlib.sha256(proof_payload).hexdigest()
    if not proof_payload or receipt.get("coverage_proof_sha256") != proof_sha256:
        raise ValueError("C coverage receipt does not bind nonempty captured proof bytes")
    if set(receipt) != _COVERAGE_KEYS or receipt.get("schema") != _COVERAGE_SCHEMA:
        raise ValueError("C coverage receipt keys/schema differ from the frozen mean-box contract")
    coverage_claim = {
        key: value for key, value in receipt.items() if key != "coverage_claim_sha256"
    }
    coverage_claim_sha256 = _canonical_json_sha256(coverage_claim)
    if receipt.get("coverage_claim_sha256") != coverage_claim_sha256:
        raise ValueError("C coverage claim digest does not match the canonical claim fields")
    for field in ("target_contract_sha256", "manifest_sha256",
                  "loop_measurements_sha256", "loop_map_sha256",
                  "confirmation_design_sha256"):
        expected = (target_contract_sha256 if field == "target_contract_sha256"
                    else required_source_hashes.get({
                        "manifest_sha256": "manifest",
                        "loop_measurements_sha256": "loop_measurements",
                        "loop_map_sha256": "loop_map",
                        "confirmation_design_sha256": "confirmation_design",
                    }[field]))
        if receipt.get(field) != expected:
            raise ValueError(f"C coverage receipt does not bind captured {field}")
    if receipt.get("corner_order") != _COVERAGE_CORNER_ORDER:
        raise ValueError("C coverage mean box has the wrong frozen four-corner order")
    probability = _coverage_fraction(
        receipt.get("coverage_probability_lower_bound_exact"),
        "coverage_probability_lower_bound_exact",
    )
    if probability < Fraction(39, 40) or probability > 1:
        raise ValueError("C simultaneous mean-box coverage is below the allocated 0.975")
    method = receipt.get("coverage_method_id")
    if not isinstance(method, str) or not method.strip():
        raise ValueError("C coverage_method_id must identify the reviewed coverage argument")
    expected_ids = manifest.get("config_ids")
    if (not isinstance(expected_ids, list)
            or any(type(item) is not int for item in expected_ids)):
        raise ValueError("captured C manifest has no valid planned configuration IDs")
    planned = receipt.get("planned_configuration_ids")
    valid = receipt.get("valid_configuration_ids")
    failed = receipt.get("failed_configuration_ids")
    abstained = receipt.get("abstained_configuration_ids")
    for name, values in (("planned", planned), ("valid", valid),
                         ("failed", failed), ("abstained", abstained)):
        if (not isinstance(values, list)
                or any(type(item) is not int for item in values)
                or len(values) != len(set(values))):
            raise ValueError(f"C coverage {name} configuration IDs must be unique integers")
    if planned != expected_ids or valid != expected_ids or failed or abstained:
        raise ValueError(
            "C coverage receipt must retain the full planned denominator; current reader requires every planned configuration valid"
        )
    if hashlib.sha256(review_payload).hexdigest() != required_source_hashes.get(
            "coverage_review_receipt"):
        raise ValueError("C coverage review bytes do not match the captured source hash")
    review = _strict_json(review_payload, "C coverage independent-review receipt")
    if (set(review) != _COVERAGE_REVIEW_KEYS
            or review.get("schema") != _COVERAGE_REVIEW_SCHEMA):
        raise ValueError("C coverage review receipt keys/schema differ from the frozen review contract")
    coverage_source_root_sha256 = _canonical_json_sha256({
        "target_contract_sha256": target_contract_sha256,
        "manifest_sha256": required_source_hashes.get("manifest"),
        "loop_measurements_sha256": required_source_hashes.get("loop_measurements"),
        "loop_map_sha256": required_source_hashes.get("loop_map"),
        "confirmation_design_sha256": required_source_hashes.get("confirmation_design"),
        "coverage_claim_sha256": coverage_claim_sha256,
        "coverage_proof_sha256": proof_sha256,
    })
    if (review.get("coverage_claim_sha256") != coverage_claim_sha256
            or review.get("coverage_source_root_sha256") != coverage_source_root_sha256
            or review.get("target_contract_sha256") != target_contract_sha256
            or review.get("coverage_method_id") != method):
        raise ValueError("C review receipt does not bind the exact coverage claim and source root")
    owner_id = review.get("source_owner_id")
    reviewer_id = review.get("reviewer_id")
    if (not isinstance(owner_id, str) or not owner_id.strip()
            or not isinstance(reviewer_id, str) or not reviewer_id.strip()
            or owner_id.strip() == reviewer_id.strip()):
        raise ValueError("C coverage review must attest a reviewer distinct from the source owner")
    if (review.get("review_status") != "independently_reviewed"
            or review.get("independence_attested") is not True
            or review.get("review_scope") != _COVERAGE_REVIEW_SCOPE
            or review.get("decision") != "accept"):
        raise ValueError("C coverage review status, independence attestation, scope, or decision is invalid")
    box = receipt.get("mean_box_exact")
    if not isinstance(box, list) or len(box) != 4:
        raise ValueError("C coverage mean_box_exact must contain four ordered intervals")
    intervals: list[tuple[Fraction, Fraction]] = []
    for index, pair in enumerate(box):
        if not isinstance(pair, list) or len(pair) != 2:
            raise ValueError(f"C mean_box_exact[{index}] must be a lower/upper pair")
        lower = _coverage_fraction(pair[0], f"mean_box_exact[{index}].lower", positive=True)
        upper = _coverage_fraction(pair[1], f"mean_box_exact[{index}].upper", positive=True)
        if lower > upper or upper > 1:
            raise ValueError(f"C mean_box_exact[{index}] must satisfy 0 < lower <= upper <= 1")
        intervals.append((lower, upper))
    lower_ratio = intervals[2][0] * intervals[3][0] / (intervals[0][1] * intervals[1][1])
    upper_ratio = intervals[2][1] * intervals[3][1] / (intervals[0][0] * intervals[1][0])
    lower_log, _ = _log_fraction_outward(lower_ratio)
    _, upper_log = _log_fraction_outward(upper_ratio)
    creutz_lower = _decimal_float_outward(lower_log, lower=True)
    creutz_upper = _decimal_float_outward(upper_log, lower=False)
    return {
        "schema": _COVERAGE_SCHEMA,
        "coverage_method_id": method,
        "coverage_probability_lower_bound_exact": str(probability),
        "mean_box_exact": [[str(lo), str(hi)] for lo, hi in intervals],
        "coverage_claim_sha256": coverage_claim_sha256,
        "coverage_proof_sha256": proof_sha256,
        "coverage_proof_authenticated": False,
        "coverage_review_binding": _COVERAGE_REVIEW_BINDING,
        "coverage_review_receipt_sha256": required_source_hashes["coverage_review_receipt"],
        "confirmation_design_sha256": required_source_hashes["confirmation_design"],
        "source_owner_id_claim": owner_id,
        "reviewer_id_claim": reviewer_id,
        "independence_attested": True,
        "review_identity_authenticated": False,
        "creutz_interval_dimensionless": {
            "lower": creutz_lower, "upper": creutz_upper,
        },
        "denominator": {
            "unit": "planned calibration configuration",
            "planned": len(planned), "valid": len(valid),
            "failed": len(failed), "abstained": len(abstained),
        },
        "coverage_authenticated": False,
    }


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
    reader_names = (*_NAMES, "loop_map", "review_receipt", "dependence_receipt",
                    "coverage_calibration_receipt", "coverage_proof",
                    "coverage_review_receipt", "confirmation_design") if canonical_mode else _NAMES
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
    confirmation_design_validation = None
    actual_target = None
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
        try:
            confirmation_design_validation = _validate_confirmation_design(
                payloads["confirmation_design"],
                manifest=manifest,
                lineage=lineage_document,
                expected_target_contract_sha256=expected_target,
                expected_source_sha256=required_source_hashes["confirmation_design"],
            )
        except (KeyError, TypeError, ValueError) as exc:
            return abstain("ABSTAIN_C_CONFIRMATION_DESIGN", str(exc))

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
    coverage_box = None
    if canonical_mode:
        try:
            coverage_box = _read_creutz_coverage_box(
                payloads["coverage_calibration_receipt"],
                payloads["coverage_proof"],
                payloads["coverage_review_receipt"],
                manifest=manifest,
                required_source_hashes=required_source_hashes,
                target_contract_sha256=actual_target,
            )
        except (TypeError, ValueError, OverflowError) as exc:
            return abstain(
                "ABSTAIN_C_COVERAGE_RECEIPT",
                str(exc), config_count=n_config,
            )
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
    try:
        loops = _exact_float64_array(loops)
    except (TypeError, ValueError, OverflowError, FloatingPointError) as exc:
        return abstain("ABSTAIN_C_LOOP_NUMERIC_CONVERSION", str(exc),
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
    if canonical_mode and coverage_box is not None:
        coverage_interval = coverage_box["creutz_interval_dimensionless"]
        contained = (
            float(coverage_interval["lower"]) >= float(hull_low)
            and float(coverage_interval["upper"]) <= float(hull_high)
        )
        if not contained:
            return abstain(
                "ABSTAIN_C_COVERAGE_NOT_CONTAINED",
                "mapped simultaneous mean-box Creutz interval is not contained in the paired MBB hull",
                config_count=n_config, draw_denominator=draw_denominator,
            )
        derived["coverage_box_interval_dimensionless"] = coverage_interval
        derived["coverage_mbb_containment"] = "PASS_STRUCTURAL_CLAIM"
        derived["coverage_receipt_sha256"] = required_source_hashes[
            "coverage_calibration_receipt"
        ]
        derived["coverage_proof_sha256"] = coverage_box["coverage_proof_sha256"]
        derived["coverage_review_binding"] = coverage_box["coverage_review_binding"]
        derived["coverage_claim_sha256"] = coverage_box["coverage_claim_sha256"]
        derived["coverage_review_claim_sha256"] = coverage_box["coverage_claim_sha256"]
        derived["coverage_review_receipt_sha256"] = coverage_box[
            "coverage_review_receipt_sha256"
        ]
        derived["confirmation_design_sha256"] = coverage_box[
            "confirmation_design_sha256"
        ]
        derived["coverage_box_diagnostics"] = coverage_box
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
        "confirmation_design_validation": confirmation_design_validation,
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
