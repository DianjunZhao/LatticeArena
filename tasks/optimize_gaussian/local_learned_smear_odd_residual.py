"""Exact composition of Clenshaw residuals through U=4Y(I-Y) actions."""
from __future__ import annotations

import re
from fractions import Fraction
from typing import Iterable


_HASH = re.compile(r"^[0-9a-f]{64}$")
_ACTION_FIELDS = (
    "y_first_action",
    "y_second_action",
    "u_arithmetic",
    "z_arithmetic",
)
_STAGE_FIELDS = _ACTION_FIELDS + (
    "clenshaw_double",
    "clenshaw_subtract",
    "coefficient_product",
    "clenshaw_add",
)
_OUTPUT_FIELDS = _ACTION_FIELDS + (
    "output_subtract",
    "coefficient_product",
    "output_add",
)


def _rational(value: object, name: str) -> Fraction:
    if isinstance(value, bool) or not isinstance(value, (int, Fraction)):
        raise ValueError(f"{name} must be an exact integer or Fraction bound")
    result = Fraction(value)
    if result < 0:
        raise ValueError(f"{name} must be nonnegative")
    return result


def _hash(value: object, name: str) -> str:
    if not isinstance(value, str) or _HASH.fullmatch(value) is None:
        raise ValueError(f"{name} must be a lowercase SHA-256 digest")
    if value == "0" * 64:
        raise ValueError(f"{name} cannot be an all-zero placeholder")
    return value


def _component_row(row: object, fields: tuple[str, ...], name: str) -> dict[str, Fraction]:
    if not isinstance(row, dict):
        raise ValueError(f"{name} must be a mapping")
    if set(row) != set(fields):
        missing = sorted(set(fields) - set(row))
        extra = sorted(set(row) - set(fields))
        raise ValueError(f"{name} fields mismatch; missing={missing}, extra={extra}")
    return {field: _rational(row[field], f"{name}.{field}") for field in fields}


def compose_odd_clenshaw_residual_bound(
    *,
    degree: int,
    stage_rows: Iterable[dict],
    output_row: dict,
    coefficient_l1_upper_bound: int | Fraction,
    input_vector_error_norm_upper_bound: int | Fraction,
    operator_hash: str,
    coefficient_hash: str,
    input_vector_hash: str,
    spectrum_receipt_sha256: str,
    spectrum_interval: tuple[int | Fraction, int | Fraction],
) -> dict:
    """Compose per-action outward residuals into a polynomial output bound.

    The hashed operator receipt must establish Hermitian 0 <= Y <= I. For
    U=4Y(I-Y) and Z=2U-I, two sequential Y actions with residual norms e1,e2,
    followed by U and Z arithmetic residuals eu,ez, give
    ||Zhat x - Zx|| <= 16 e1 + 8 e2 + 2 eu + ez. Clenshaw recurrence then
    multiplies this action bound by two at stages k>=1. The final polynomial
    combination uses it once. All arithmetic after receipt ingestion is exact.

    The function does not prove the supplied residuals or spectral receipt.
    """
    if isinstance(degree, bool) or not isinstance(degree, int) or degree < 1:
        raise ValueError("degree must be a positive integer")
    if isinstance(stage_rows, (str, bytes)):
        raise ValueError("stage_rows must contain one row for every k=d,...,1")
    try:
        raw_rows = tuple(stage_rows)
    except TypeError as exc:
        raise ValueError("stage_rows must be iterable") from exc
    if len(raw_rows) != degree:
        raise ValueError("stage_rows must contain one row for every k=d,...,1")

    exact_rows = []
    for index, row in enumerate(raw_rows):
        if not isinstance(row, dict) or set(row) != {"k", "residuals"}:
            raise ValueError(f"stage_rows[{index}] must contain exactly k and residuals")
        expected_k = degree - index
        if isinstance(row["k"], bool) or row["k"] != expected_k:
            raise ValueError(f"stage_rows[{index}].k must equal {expected_k}")
        components = _component_row(
            row["residuals"], _STAGE_FIELDS, f"stage_rows[{index}].residuals",
        )
        z_action = (
            16 * components["y_first_action"]
            + 8 * components["y_second_action"]
            + 2 * components["u_arithmetic"]
            + components["z_arithmetic"]
        )
        stage_bound = (
            2 * z_action
            + components["clenshaw_double"]
            + components["clenshaw_subtract"]
            + components["coefficient_product"]
            + components["clenshaw_add"]
        )
        exact_rows.append({
            "k": expected_k,
            "z_action_residual_upper_bound_exact": f"{z_action.numerator}/{z_action.denominator}",
            "clenshaw_stage_residual_upper_bound_exact": f"{stage_bound.numerator}/{stage_bound.denominator}",
        })

    output = _component_row(output_row, _OUTPUT_FIELDS, "output_row")
    output_z_action = (
        16 * output["y_first_action"]
        + 8 * output["y_second_action"]
        + 2 * output["u_arithmetic"]
        + output["z_arithmetic"]
    )
    output_bound = (
        output_z_action + output["output_subtract"]
        + output["coefficient_product"] + output["output_add"]
    )
    coefficient_l1 = _rational(
        coefficient_l1_upper_bound, "coefficient_l1_upper_bound",
    )
    input_error = _rational(
        input_vector_error_norm_upper_bound,
        "input_vector_error_norm_upper_bound",
    )
    input_contribution = coefficient_l1 * input_error
    total = sum(
        (Fraction(row["clenshaw_stage_residual_upper_bound_exact"])
         for row in exact_rows),
        Fraction(0),
    ) + output_bound + input_contribution
    if not isinstance(spectrum_interval, (tuple, list)) or len(spectrum_interval) != 2:
        raise ValueError("spectrum_interval must contain lower and upper rational bounds")
    spectral_lower = _rational(spectrum_interval[0], "spectrum_interval.lower")
    spectral_upper = _rational(spectrum_interval[1], "spectrum_interval.upper")
    if spectral_lower > spectral_upper or spectral_upper > 1:
        raise ValueError("the hashed operator receipt must bound spectrum inside [0,1]")

    return {
        "schema": "d11-odd-clenshaw-residual-composition-v1",
        "degree": degree,
        "operator_hash": _hash(operator_hash, "operator_hash"),
        "coefficient_hash": _hash(coefficient_hash, "coefficient_hash"),
        "input_vector_hash": _hash(input_vector_hash, "input_vector_hash"),
        "spectrum_receipt_sha256": _hash(
            spectrum_receipt_sha256, "spectrum_receipt_sha256",
        ),
        "operator_assumption": "Hermitian Y with spectrum contained in [0,1]; hence U=4Y(I-Y) and Z=2U-I are contractions",
        "spectrum_interval_exact": [str(spectral_lower), str(spectral_upper)],
        "stage_residuals": exact_rows,
        "output_z_action_residual_upper_bound_exact": (
            f"{output_z_action.numerator}/{output_z_action.denominator}"
        ),
        "output_residual_upper_bound_exact": (
            f"{output_bound.numerator}/{output_bound.denominator}"
        ),
        "coefficient_l1_upper_bound_exact": (
            f"{coefficient_l1.numerator}/{coefficient_l1.denominator}"
        ),
        "input_vector_error_norm_upper_bound_exact": (
            f"{input_error.numerator}/{input_error.denominator}"
        ),
        "input_vector_error_contribution_exact": (
            f"{input_contribution.numerator}/{input_contribution.denominator}"
        ),
        "total_output_error_norm_upper_bound_exact": (
            f"{total.numerator}/{total.denominator}"
        ),
        "total_output_error_norm_upper_bound_float_for_display": float(total),
        "status": "CONDITIONAL_ARITHMETIC_BOUND_REQUIRES_INDEPENDENT_RESIDUAL_AND_SPECTRUM_RECEIPTS",
        "scope": "only the residual and input error bounds listed in this record are composed; any omitted kernel, layout, or reduction residual invalidates the bound",
    }
