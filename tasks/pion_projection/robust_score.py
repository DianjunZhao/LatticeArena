"""Diagnostic score envelope over a finite, shared reference family.

This helper preserves paired resamples and applies a Bonferroni envelope over
all reference-family/comparator cells. It cannot establish reference-family
coverage or certify a physical score; outputs are always diagnostic-only.
"""
from __future__ import annotations

from typing import Any

import numpy as np


def _unique_strings(value: object, name: str) -> list[str]:
    if not isinstance(value, (list, tuple)) or not value:
        raise ValueError(f"{name} must be a nonempty ordered sequence")
    if any(not isinstance(item, str) or not item for item in value):
        raise ValueError(f"{name} entries must be nonempty strings")
    result = list(value)
    if len(set(result)) != len(result):
        raise ValueError(f"{name} entries must be unique")
    return result


def _alpha(value: object, name: str) -> float:
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, float, np.integer, np.floating)):
        raise ValueError(f"{name} must be a real probability")
    result = float(value)
    if not np.isfinite(result) or not 0.0 < result < 1.0:
        raise ValueError(f"{name} must be finite and strictly between 0 and 1")
    return result


def finite_reference_ratio_envelope(
    reference_ids: object,
    candidate_names: object,
    risk_draws: object,
    *,
    baseline: str,
    alpha_reference: float,
    alpha_score: float,
    total_alpha: float = 0.05,
) -> dict[str, Any]:
    """Compute simultaneous paired risk-ratio intervals over a finite set.

    Parameters
    ----------
    reference_ids:
        Ordered IDs for predeclared reference shapes. The same order must be
        used in ``risk_draws``.
    candidate_names:
        Ordered candidate names. ``baseline`` must be present.
    risk_draws:
        Positive finite risks with shape ``(n_reference, n_draw, n_candidate)``.
        Each draw index must be shared across all references and candidates;
        this helper can validate shape but cannot authenticate that pairing.
    alpha_reference, alpha_score:
        Separately reserved familywise error probabilities. Their sum must not
        exceed ``total_alpha``. Risk intervals use Bonferroni over every
        reference-by-nonbaseline-candidate cell.

    The ratio is ``risk(baseline) / risk(candidate)``; values above one favor
    the candidate. A candidate is robustly favored only if its full envelope is
    above one for every supplied reference ID. Since the shape family coverage
    is external and unauthenticated here, ``certified`` is always false and
    ``physical_score`` is always null.
    """
    try:
        references = _unique_strings(reference_ids, "reference_ids")
        names = _unique_strings(candidate_names, "candidate_names")
        if baseline not in names:
            raise ValueError("baseline must be one of candidate_names")
        if len(names) < 2:
            raise ValueError("at least one comparator is required")
        total = _alpha(total_alpha, "total_alpha")
        alpha_ref = _alpha(alpha_reference, "alpha_reference")
        alpha_risk = _alpha(alpha_score, "alpha_score")
        if alpha_ref + alpha_risk > total + 8 * np.finfo(float).eps:
            raise ValueError("reference and score alpha allocations exceed total_alpha")
        raw = np.asarray(risk_draws)
        if raw.dtype.kind not in "iuf" or raw.dtype.kind == "b" or np.iscomplexobj(raw):
            raise ValueError("risk_draws must be a real integer or floating array")
        values = raw.astype(np.float64, copy=False)
        expected_prefix = (len(references),)
        if values.ndim != 3 or values.shape[0] != expected_prefix[0] or values.shape[2] != len(names):
            raise ValueError("risk_draws must have shape (n_reference, n_draw, n_candidate)")
        if values.shape[1] < 2:
            raise ValueError("at least two paired risk draws are required")
        if not np.isfinite(values).all() or np.any(values < 0.0):
            raise ValueError("risk_draws must be finite and nonnegative")
        baseline_index = names.index(baseline)
        comparator_names = [name for name in names if name != baseline]
        comparator_indices = [names.index(name) for name in comparator_names]
        family_size = len(references) * len(comparator_names)
        alpha_per_interval = alpha_risk / family_size
        candidate_denominator = {
            "planned": family_size,
            "valid": 0,
            "failed": 0,
            "abstained": 0,
            "unit": "reference-shape x comparator interval",
        }
        if any(np.any(values[:, :, index] <= 0.0) for index in comparator_indices):
            candidate_denominator["abstained"] = family_size
            return {
                "schema": "pion-finite-reference-ratio-envelope-v1",
                "status": "ABSTAIN_ZERO_OR_UNRESOLVED_RISK_DENOMINATOR",
                "certified": False,
                "physical_score": None,
                "classification": "DIAGNOSTIC_ONLY_REFERENCE_COVERAGE_UNVERIFIED",
                "alpha_ledger": {
                    "total_alpha": total,
                    "alpha_reference": alpha_ref,
                    "alpha_score": alpha_risk,
                    "alpha_per_reference_comparator_interval": alpha_per_interval,
                },
                "denominators": candidate_denominator,
                "reasons": ["at least one candidate risk draw is zero; the ratio upper envelope is unbounded"],
            }
        rows = {}
        intervals = {}
        low_q = alpha_per_interval / 2.0
        high_q = 1.0 - low_q
        for candidate, candidate_index in zip(comparator_names, comparator_indices):
            per_reference = []
            for ref_index, ref_id in enumerate(references):
                denominator = values[ref_index, :, candidate_index]
                ratios = values[ref_index, :, baseline_index] / denominator
                lower, upper = np.quantile(ratios, [low_q, high_q])
                per_reference.append({
                    "reference_id": ref_id,
                    "risk_ratio_draw_mean": float(ratios.mean()),
                    "risk_ratio_draw_median": float(np.median(ratios)),
                    "simultaneous_ratio_interval": [float(lower), float(upper)],
                    "score_interval_100": [float(100.0 * lower), float(100.0 * upper)],
                    "paired_draw_count": int(len(ratios)),
                })
            robust_lower = min(row["simultaneous_ratio_interval"][0] for row in per_reference)
            robust_upper = max(row["simultaneous_ratio_interval"][1] for row in per_reference)
            if robust_lower > 1.0:
                status = "DIAGNOSTIC_ENVELOPE_FAVORS_CANDIDATE"
            elif robust_upper < 1.0:
                status = "DIAGNOSTIC_ENVELOPE_FAVORS_BASELINE"
            else:
                status = "DIAGNOSTIC_ENVELOPE_CROSSES_EQUALITY"
            rows[candidate] = {
                "status": status,
                "robust_risk_ratio_envelope": [float(robust_lower), float(robust_upper)],
                "robust_score_envelope_100": [float(100.0 * robust_lower), float(100.0 * robust_upper)],
                "per_reference": per_reference,
            }
            candidate_denominator["valid"] += len(references)
            intervals[candidate] = rows[candidate]["robust_risk_ratio_envelope"]
        candidate_denominator["abstained"] = (
            candidate_denominator["planned"] - candidate_denominator["valid"]
        )
        return {
            "schema": "pion-finite-reference-ratio-envelope-v1",
            "status": "DIAGNOSTIC_ENVELOPE_COMPUTED",
            "classification": "DIAGNOSTIC_ONLY_REFERENCE_COVERAGE_UNVERIFIED",
            "certified": False,
            "physical_score": None,
            "baseline": baseline,
            "reference_ids": references,
            "candidate_names": names,
            "paired_draw_count": int(values.shape[1]),
            "alpha_ledger": {
                "total_alpha": total,
                "alpha_reference": alpha_ref,
                "alpha_score": alpha_risk,
                "risk_family_size": family_size,
                "alpha_per_reference_comparator_interval": alpha_per_interval,
                "coverage_warning": "reference-family coverage and paired-resample provenance are not authenticated by this helper",
            },
            "denominators": candidate_denominator,
            "candidates": rows,
            "all_baseline_comparisons_decisive": all(
                interval[0] > 1.0 or interval[1] < 1.0 for interval in intervals.values()
            ),
            "text_flow": (
                "candidate-blind finite reference family -> paired risk draws for all candidates -> "
                "Bonferroni intervals over reference x comparator cells -> union envelope -> "
                "rank only if the complete envelope avoids ratio 1; otherwise diagnostic inconclusive"
            ),
        }
    except (TypeError, ValueError, OverflowError) as exc:
        return {
            "schema": "pion-finite-reference-ratio-envelope-v1",
            "status": "ABSTAIN_SCORE_INPUT",
            "classification": "DIAGNOSTIC_ONLY_REFERENCE_COVERAGE_UNVERIFIED",
            "certified": False,
            "physical_score": None,
            "reasons": [str(exc)],
            "denominators": {
                "planned": 0, "valid": 0, "failed": 0, "abstained": 0,
                "unit": "reference-shape x comparator interval",
            },
        }
