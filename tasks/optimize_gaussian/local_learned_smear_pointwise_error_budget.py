"""Exact arithmetic propagation for named-input absolute residual ledgers.

This helper composes caller-supplied pointwise residual bounds.  It does not
measure residuals, authenticate receipts, or imply a uniform operator bound.
"""
from __future__ import annotations

import re
from fractions import Fraction
from typing import Any


_SHA256_RE = re.compile(r"^[0-9a-f]{64}$")


def _exact_nonnegative(value: Any, name: str) -> Fraction:
    if isinstance(value, bool) or not isinstance(value, (int, Fraction)):
        raise ValueError(f"{name} must be an exact int or Fraction")
    result = Fraction(value)
    if result < 0:
        raise ValueError(f"{name} must be nonnegative")
    return result


def _sha256(value: Any, name: str) -> str:
    if not isinstance(value, str) or _SHA256_RE.fullmatch(value) is None:
        raise ValueError(f"{name} must be a lowercase SHA-256 hex digest")
    return value


def _fraction_text(value: Fraction) -> str:
    return f"{value.numerator}/{value.denominator}"


def propagate_pointwise_absolute_residuals(
    *,
    stage_rows: object,
    initial_input_error: int | Fraction,
    residual_scope: str,
    named_input_sha256: str,
    operator_chain_sha256: str,
    residual_receipt_sha256: str,
) -> dict[str, Any]:
    """Propagate pointwise L2 errors through a fixed ordered action chain.

    For each ideal linear action ``A_j`` and the computed action ``Ahat_j``,
    the caller supplies an outward absolute residual ``rho_j`` measured on the
    *actual floating-point input* to that stage. If ``e_j`` bounds the error
    between the actual and ideal stage inputs, then

    ``e_(j+1) <= ||A_j|| * e_j + rho_j``.

    The exact Fraction arithmetic only composes these caller-supplied numbers.
    Hash syntax and scope labels are checked; receipt contents and outwardness
    are not independently verified. This result is pointwise for the named
    input and cannot be passed off as an induced operator-norm bound.
    """
    if residual_scope != "pointwise_named_rhs":
        raise ValueError("residual_scope must be pointwise_named_rhs")
    if not isinstance(stage_rows, list) or not stage_rows:
        raise ValueError("stage_rows must be a nonempty ordered list")

    input_hash = _sha256(named_input_sha256, "named_input_sha256")
    operator_hash = _sha256(operator_chain_sha256, "operator_chain_sha256")
    residual_hash = _sha256(residual_receipt_sha256, "residual_receipt_sha256")
    error = _exact_nonnegative(initial_input_error, "initial_input_error")
    stage_bounds = []
    required = {"stage_index", "stage_name", "operator_norm_upper", "absolute_residual_upper"}
    for expected_index, row in enumerate(stage_rows):
        if not isinstance(row, dict) or set(row) != required:
            raise ValueError(f"stage row {expected_index} fields mismatch")
        index = row["stage_index"]
        if isinstance(index, bool) or not isinstance(index, int) or index != expected_index:
            raise ValueError("stage indices must be contiguous and ordered from zero")
        name = row["stage_name"]
        if not isinstance(name, str) or not name.strip():
            raise ValueError(f"stage {expected_index} requires a nonempty stage_name")
        norm = _exact_nonnegative(row["operator_norm_upper"], f"stage {index} operator_norm_upper")
        residual = _exact_nonnegative(
            row["absolute_residual_upper"], f"stage {index} absolute_residual_upper",
        )
        incoming = error
        error = norm * incoming + residual
        stage_bounds.append({
            "stage_index": index,
            "stage_name": name,
            "operator_norm_upper_exact": _fraction_text(norm),
            "absolute_residual_upper_exact": _fraction_text(residual),
            "input_error_upper_exact": _fraction_text(incoming),
            "output_error_upper_exact": _fraction_text(error),
        })

    return {
        "scope": "pointwise_named_rhs",
        "named_input_sha256": input_hash,
        "operator_chain_sha256": operator_hash,
        "residual_receipt_sha256": residual_hash,
        "initial_input_error_upper_exact": _fraction_text(
            _exact_nonnegative(initial_input_error, "initial_input_error"),
        ),
        "stage_count": len(stage_bounds),
        "stage_bounds": stage_bounds,
        "output_error_l2_upper_exact": _fraction_text(error),
        "physical_score": None,
        "scope_warning": (
            "Exact composition only: residual outwardness, named-input binding, "
            "operator caps, source identity, and runtime provenance remain caller-owned; "
            "this is not a uniform operator-norm certificate."
        ),
    }
