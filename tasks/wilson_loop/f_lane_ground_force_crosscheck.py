"""Signed-rectangle cross-check from finite-T Creutz to ground-state force.

This helper contains only positive-trace algebra and fail-closed metadata
checks. It does not establish the contamination, spectral, or coverage bounds.
"""
from __future__ import annotations

import math
from typing import Any

import numpy as np


CORNER_ORDER = ("W25", "W26", "W35", "W36")
SIGNS = np.asarray([-1.0, 1.0, 1.0, -1.0])
TRACE_NORMALIZATION = "ReTr(U)/3"
LOOP_SUPPORT = (-0.5, 1.0)
MATCHED_NT_PAIR = (16, 32)


def _real_vector(value: object, *, name: str, size: int = 4) -> np.ndarray:
    raw = np.asarray(value)
    if raw.shape != (size,) or raw.dtype.kind == "b" or not np.isrealobj(raw):
        raise ValueError(f"{name} must be a real vector of length {size}")
    array = np.asarray(raw, dtype=float)
    if not np.isfinite(array).all():
        raise ValueError(f"{name} must be finite")
    return array


def _interval(value: object, *, name: str) -> tuple[float, float]:
    values = _real_vector(value, name=name, size=2)
    if values[1] < values[0]:
        raise ValueError(f"{name} upper endpoint must be >= lower endpoint")
    return float(values[0]), float(values[1])


def finite_t_creutz_ground_force_crosscheck(
    corner_means: object,
    finite_t_interval: object,
    *,
    q_upper: object,
    remainder_ratio_upper: object,
    corner_order: object,
    kernel_ids: object,
    trace_normalization_ids: object,
    path_sha256_by_corner: object,
    finite_t_estimator_ids: object,
    contamination_estimator_ids: object,
    nt_pairs_by_corner: object,
) -> dict[str, Any]:
    """Compute finite-T Creutz and a ground-force cross-check interval.

    With ``d_i in [0,b_i]`` and
    ``b_i=log(1+q_U,i)-log(1-u_U,i)``, the fixed signed stencil gives
    ``chi_T-f_0 in [-b25-b36, b26+b35]``. Therefore
    ``f_0 in [chi_L-(b26+b35), chi_U+(b25+b36)]``.

    Here ``u_U`` bounds the combined thermal/mixed remainder ratio ``H/D``
    under the shared positive-trace ``N_t=16/32`` relation, not a thermal-only
    sector. The same corner order, kernel, trace normalization, saved path,
    estimator, and matched ``N_t=(16,32)`` pair are required. SHA-shaped path labels only
    compare caller claims; they do not authenticate source bytes or intervals.
    """
    means = _real_vector(corner_means, name="corner_means")
    interval = _interval(finite_t_interval, name="finite_t_interval")
    q = _real_vector(q_upper, name="q_upper")
    u = _real_vector(remainder_ratio_upper, name="remainder_ratio_upper")
    if np.any(means < LOOP_SUPPORT[0]) or np.any(means > LOOP_SUPPORT[1]):
        raise ValueError("corner_means must lie in normalized SU(3) trace support")
    if np.any(q < 0.0) or np.any(u < 0.0) or np.any(u >= 1.0):
        raise ValueError("q_upper must be >=0 and remainder_ratio_upper must lie in [0,1)")
    if not (len(corner_order) == len(kernel_ids) == len(trace_normalization_ids)
            == len(path_sha256_by_corner) == len(finite_t_estimator_ids)
            == len(contamination_estimator_ids) == len(nt_pairs_by_corner) == 4):
        raise ValueError("all corner metadata vectors must have length four")
    if tuple(corner_order) != CORNER_ORDER:
        raise ValueError(f"corner_order must be {CORNER_ORDER}")

    common = {
        "schema": "wilson-f-ground-force-creutz-crosscheck-v1",
        "estimand": "ground-state static force cross-check from finite-T Creutz interval",
        "corner_order": list(CORNER_ORDER),
        "signs": SIGNS.astype(int).tolist(),
        "trace_normalization": TRACE_NORMALIZATION,
        "matched_nt_pair": list(MATCHED_NT_PAIR),
        "physical_score": None,
        "certified": False,
        "data_access": "caller-supplied corner means and bounds only; no Wilson files read",
        "physical_evidence_denominator": {
            "planned": 1, "valid": 0, "failed": 0, "abstained": 1,
        },
    }
    path_hashes = tuple(path_sha256_by_corner)
    path_hashes_valid = all(
        isinstance(value, str) and len(value) == 64
        and all(char in "0123456789abcdef" for char in value)
        for value in path_hashes
    )
    nt_pairs = tuple(tuple(pair) for pair in nt_pairs_by_corner)
    metadata_match = (
        len(set(kernel_ids)) == 1
        and tuple(trace_normalization_ids) == (TRACE_NORMALIZATION,) * 4
        and len(set(finite_t_estimator_ids)) == 1
        and tuple(contamination_estimator_ids) == tuple(finite_t_estimator_ids)
        and path_hashes_valid and len(set(path_hashes)) == 1
        and nt_pairs == (MATCHED_NT_PAIR,) * 4
    )
    if not metadata_match:
        return {
            **common,
            "status": "ABSTAIN_ESTIMATOR_OR_PATH_MISMATCH",
            "finite_t_creutz_value": None,
            "ground_force_interval": None,
            "signed_contamination_rectangle": None,
            "metadata_checks": {
                "single_kernel": len(set(kernel_ids)) == 1,
                "trace_normalization_exact": tuple(trace_normalization_ids)
                    == (TRACE_NORMALIZATION,) * 4,
                "finite_and_contamination_estimators_match": (
                    len(set(finite_t_estimator_ids)) == 1
                    and tuple(contamination_estimator_ids) == tuple(finite_t_estimator_ids)
                ),
                "same_valid_path_sha256": path_hashes_valid and len(set(path_hashes)) == 1,
                "matched_nt_16_32": nt_pairs == (MATCHED_NT_PAIR,) * 4,
            },
        }
    if np.any(means <= 0.0):
        return {
            **common,
            "status": "ABSTAIN_NONPOSITIVE_TRACE_CORNER",
            "finite_t_creutz_value": None,
            "ground_force_interval": None,
            "signed_contamination_rectangle": None,
        }

    chi = float(np.dot(SIGNS, np.log(means)))
    if not interval[0] <= chi <= interval[1]:
        return {
            **common,
            "status": "ABSTAIN_FINITET_INTERVAL_EXCLUDES_POINT",
            "finite_t_creutz_value": chi,
            "finite_t_interval": list(interval),
            "ground_force_interval": None,
            "signed_contamination_rectangle": None,
        }
    b = np.log1p(q) - np.log1p(-u)
    correction = [
        float(np.nextafter(-(b[0] + b[3]), -math.inf)),
        float(np.nextafter(b[1] + b[2], math.inf)),
    ]
    ground_interval = [
        float(np.nextafter(interval[0] - correction[1], -math.inf)),
        float(np.nextafter(interval[1] - correction[0], math.inf)),
    ]
    return {
        **common,
        "status": "CONDITIONAL_GROUND_FORCE_CROSSCHECK",
        "finite_t_creutz_value": chi,
        "finite_t_interval": list(interval),
        "corner_contamination_log_upper": b.tolist(),
        "signed_contamination_rectangle": correction,
        "ground_force_interval": ground_interval,
        "max_absolute_contamination_shift": max(abs(correction[0]), abs(correction[1])),
        "metadata_checks": {
            "single_kernel": True,
            "trace_normalization_exact": True,
            "finite_and_contamination_estimators_match": True,
            "same_valid_path_sha256": True,
            "matched_nt_16_32": True,
        },
        "assumptions": [
            "the same positive forward spectrum and ground-state force apply to all four corners",
            "q_U bounds the excited forward ratio and u_U bounds the combined thermal/mixed H/D remainder on one joint positive-trace event",
            "each estimator-matched finite-T log contamination lies in [0, log(1+q_U)-log(1-u_U)]",
            "the supplied finite-T interval and q/u upper bounds have simultaneous source-matched coverage",
            "the finite-T Creutz observable remains a separate estimand; this interval is only a ground-state cross-check",
        ],
    }
