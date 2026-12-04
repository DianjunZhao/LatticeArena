"""Distribution-free inference for a separate bounded block-risk estimand.

This module deliberately does not replace ``risk_statistics.py``'s D04/D06
estimand.  It defines a clipped-loss risk over independent macroblocks and
offers one-sided Hoeffding and empirical-Bernstein lower bounds for the
fixed D06 effect threshold.
"""

from __future__ import annotations

import hashlib
import json
import math
from collections.abc import Mapping, Sequence
from fractions import Fraction
from typing import Any

import numpy as np

from core.numerics import as_real_float_array


TIMES = (2, 3, 4, 5)
ARMS = ("trainable_w", "same_budget_slsqp", "degree4_chebyshev")
R_STAR = 10.0 / 9.0
ALPHA_TOTAL = 0.05
FAMILY_SIZE = 2
BOUND_EVENTS = FAMILY_SIZE + 1  # two paired contrasts plus one shared denominator bound
DELTA_PER_BOUND = ALPHA_TOTAL / BOUND_EVENTS
LOSS_CAP = 1.0


def _failure_mask(value: object | None, n_blocks: int) -> np.ndarray:
    if value is None:
        return np.zeros((n_blocks, len(ARMS)), dtype=bool)
    mask = np.asarray(value)
    if mask.dtype.kind != "b" or mask.shape != (n_blocks, len(ARMS)):
        raise ValueError("arm_failure_mask must be boolean with shape (blocks, 3 arms)")
    return mask


def bounded_block_scores(
    q_by_block_arm_time: object,
    *,
    arm_failure_mask: object | None = None,
) -> np.ndarray:
    """Map q[b, arm, t] into block scores in [0, 1].

    Each block is one inferential unit.  The four time points are averaged
    within that unit and never counted as four independent observations.
    The clipping is part of this alternative estimand:
    ``ell(q) = min((q - 1)**2, 1)``.
    """
    raw = np.asarray(q_by_block_arm_time)
    if raw.ndim != 3 or raw.shape[1:] != (len(ARMS), len(TIMES)):
        raise ValueError("q input must have shape (blocks, 3 arms, 4 times)")
    if not np.isrealobj(raw):
        raise ValueError("q input must be real-valued")
    values = np.asarray(raw, dtype=np.float64)
    failures = _failure_mask(arm_failure_mask, int(values.shape[0]))
    finite = np.isfinite(values)
    # Missing/nonfinite q is tolerated only when that entire assigned arm's
    # optimization failed.  The failure outcome itself is scored below as 1.
    if np.any(~finite & ~failures[:, :, None]):
        raise ValueError("q input contains a non-finite value outside a failed arm")
    values = np.where(finite, values, 1.0)
    # Clip the deviation before squaring so even very large finite q values
    # cannot overflow.  This is exactly min((q-1)^2, 1).
    deviation = np.minimum(np.abs(values - 1.0), 1.0)
    losses = deviation * deviation
    scores = np.mean(losses, axis=2)
    scores[failures] = LOSS_CAP
    return scores


def _one_sided_lower(
    values: np.ndarray,
    *,
    lower: float,
    upper: float,
    delta: float,
    method: str,
) -> dict[str, float | str | int]:
    n = int(values.size)
    width = upper - lower
    if n < 2:
        raise ValueError("at least two independent blocks are required")
    if not (math.isfinite(lower) and math.isfinite(upper) and width > 0):
        raise ValueError("invalid support interval")
    if not (math.isfinite(delta) and 0.0 < delta < 1.0):
        raise ValueError("delta must be in (0, 1)")
    if not np.isfinite(values).all() or np.any(values < lower) or np.any(values > upper):
        raise ValueError("observations fall outside the declared finite support")

    mean = float(np.mean(values))
    sample_variance = float(np.var(values, ddof=1))
    if method == "hoeffding":
        radius = width * math.sqrt(math.log(1.0 / delta) / (2.0 * n))
    elif method == "empirical_bernstein":
        # Maurer-Pontil (2009), Theorem 4, rescaled from [0,1] to
        # [lower, upper].  The observations must be i.i.d. across blocks.
        log_term = math.log(2.0 / delta)
        radius = width * (
            math.sqrt(2.0 * (sample_variance / (width * width)) * log_term / n)
            + 7.0 * log_term / (3.0 * (n - 1))
        )
    else:
        raise ValueError("method must be 'hoeffding' or 'empirical_bernstein'")
    return {
        "method": method,
        "n_blocks": n,
        "mean": mean,
        "sample_variance": sample_variance,
        "delta": delta,
        "radius": radius,
        "lower_bound": mean - radius,
    }


def bounded_block_risk_decision(
    block_scores: object,
    *,
    method: str = "empirical_bernstein",
    arm_failure_mask: object | None = None,
) -> dict[str, Any]:
    """Test both fixed D06 effects for the bounded block-risk estimand.

    The familywise error budget is split over three one-sided bounds: the two
    paired contrasts ``E[X_c - r_star X_W]`` and a shared lower bound proving
    ``E[X_W] > 0``.  A positive contrast lower bound plus a positive W-risk
    lower bound is equivalent to a risk ratio above ``r_star``.  Failure to
    separate the denominator from zero is reported as abstention.
    """
    scores = as_real_float_array(block_scores, name="block scores")
    if scores.ndim != 2 or scores.shape[1] != len(ARMS):
        raise ValueError("block scores must have shape (blocks, 3 arms)")
    if not np.isfinite(scores).all() or np.any(scores < 0.0) or np.any(scores > LOSS_CAP):
        raise ValueError("block scores must be finite and lie in [0, 1]")
    n = int(scores.shape[0])
    failures = _failure_mask(arm_failure_mask, n)
    if np.any(scores[failures] != LOSS_CAP):
        raise ValueError("failed arm blocks must carry the maximum loss score 1")
    failure_counts = {
        arm: int(np.count_nonzero(failures[:, index]))
        for index, arm in enumerate(ARMS)
    }
    failure_summary = {
        "arm_failure_counts": failure_counts,
        "algorithm_failure_blocks_any_arm": int(np.count_nonzero(np.any(failures, axis=1))),
        "scored_blocks": n,
        "failure_score_rule": "an assigned arm optimization failure sets that arm's whole block score to 1; the block remains in n",
    }
    if n < 2:
        return {
            "schema": "optimize-bounded-block-risk-decision-v1",
            "status": "ABSTAIN_INSUFFICIENT_INDEPENDENT_BLOCKS",
            "method": method,
            "estimand": "mean block average of min((q-1)^2, 1) over t=2,3,4,5",
            "r_star": R_STAR,
            "planned_blocks": n,
            "valid_blocks": 0,
            "failed_blocks": 0,
            "abstained_blocks": n,
            **failure_summary,
            "physical_score": None,
        }

    delta = DELTA_PER_BOUND
    w_lower = _one_sided_lower(
        scores[:, 0], lower=0.0, upper=1.0, delta=delta, method=method,
    )
    comparisons: dict[str, Any] = {}
    for index, arm in ((1, ARMS[1]), (2, ARMS[2])):
        contrast = scores[:, index] - R_STAR * scores[:, 0]
        contrast_lower = _one_sided_lower(
            contrast, lower=-R_STAR, upper=1.0, delta=delta, method=method,
        )
        comparisons[arm] = {
            "empirical_risk": float(np.mean(scores[:, index])),
            "empirical_ratio_if_defined": (
                float(np.mean(scores[:, index]) / np.mean(scores[:, 0]))
                if float(np.mean(scores[:, 0])) > 0.0 else None
            ),
            "contrast": contrast_lower,
            "threshold_pass": float(contrast_lower["lower_bound"]) > 0.0,
        }

    positive_denominator = float(w_lower["lower_bound"]) > 0.0
    if not positive_denominator:
        status = "ABSTAIN_TRAINABLE_RISK_NOT_SEPARATED_FROM_ZERO"
        valid_blocks, abstained_blocks = 0, n
    else:
        all_pass = all(item["threshold_pass"] for item in comparisons.values())
        status = "PASS_BOTH_EFFECT_THRESHOLDS" if all_pass else "NO_FAMILYWISE_RELEASE"
        valid_blocks, abstained_blocks = n, 0

    return {
        "schema": "optimize-bounded-block-risk-decision-v1",
        "status": status,
        "method": method,
        "estimand": "mean block average of min((q-1)^2, 1) over t=2,3,4,5",
        "r_star": R_STAR,
        "family_size": FAMILY_SIZE,
        "alpha_total": ALPHA_TOTAL,
        "delta_per_bound": delta,
        "bound_event_count": BOUND_EVENTS,
        "planned_blocks": n,
        "valid_blocks": valid_blocks,
        "failed_blocks": 0,
        "abstained_blocks": abstained_blocks,
        **failure_summary,
        "trainable_w": {
            "empirical_risk": float(np.mean(scores[:, 0])),
            "positive_lower_bound": w_lower,
            "denominator_proved_positive": positive_denominator,
        },
        "comparisons": comparisons,
        "physical_score": None,
        "assumptions": [
            "macroblocks are independent draws from a fixed target distribution",
            "all three arms and four time points are paired inside each block",
            "optimizer failure is a scored arm outcome with maximum loss, not a dropped block",
            "missing/corrupt inputs outside a declared arm failure cause the run to abstain rather than being imputed",
            "candidate arms and the q-to-loss map are frozen before confirmation",
            "reference-fit uncertainty is handled separately and is not included here",
        ],
    }


def _score_endpoint_fraction(value: Any, *, name: str) -> Fraction:
    if isinstance(value, (bool, np.bool_)):
        raise ValueError(f"{name} must be a finite real endpoint")
    if isinstance(value, Fraction):
        result = value
    elif isinstance(value, (int, np.integer)):
        result = Fraction(int(value))
    elif isinstance(value, (float, np.floating)):
        numeric = float(value)
        if not math.isfinite(numeric):
            raise ValueError(f"{name} must be finite")
        result = Fraction.from_float(numeric)
    elif isinstance(value, str):
        try:
            result = Fraction(value)
        except (ValueError, ZeroDivisionError) as exc:
            raise ValueError(f"{name} must be an exact decimal or fraction") from exc
    else:
        raise ValueError(f"{name} must be a finite real endpoint")
    return result


def _fraction_to_float_outward(value: Fraction, *, lower: bool) -> float:
    try:
        rounded = float(value)
    except OverflowError as exc:
        raise ValueError("risk bound endpoint exceeds finite binary64") from exc
    if not math.isfinite(rounded):
        raise ValueError("risk bound endpoint exceeds finite binary64")
    represented = Fraction.from_float(rounded)
    if lower and represented > value:
        rounded = math.nextafter(rounded, -math.inf)
    elif not lower and represented < value:
        rounded = math.nextafter(rounded, math.inf)
    return rounded


def _fraction_log_upper(value: Fraction, *, terms: int = 96) -> Fraction:
    """Return a rational upper bound for log(value), for value >= 1.

    Range reduction writes ``value = 2**k * z`` with ``1 <= z < 2``.  For
    each logarithm, use ``log(x)=2*atanh((x-1)/(x+1))`` and bound the positive
    series tail geometrically.  This keeps the alpha calculation outward
    without calling a floating-point logarithm.
    """
    if value < 1:
        raise ValueError("log upper-bound input must be at least one")
    if isinstance(terms, bool) or not isinstance(terms, int) or terms < 1:
        raise ValueError("log series terms must be a positive integer")

    def unit_interval_log_upper(x: Fraction) -> Fraction:
        if not 1 <= x <= 2:
            raise ValueError("range-reduced logarithm argument must lie in [1,2]")
        y = (x - 1) / (x + 1)
        if y == 0:
            return Fraction(0)
        partial = sum(
            (y ** (2 * k + 1) / (2 * k + 1) for k in range(terms)),
            Fraction(0),
        ) * 2
        first_omitted_power = y ** (2 * terms + 1)
        tail_upper = (
            2 * first_omitted_power
            / ((2 * terms + 1) * (1 - y * y))
        )
        return partial + tail_upper

    exponent = max(0, value.numerator.bit_length() - value.denominator.bit_length())
    power = Fraction(1 << exponent)
    while value < power:
        exponent -= 1
        power /= 2
    while value >= 2 * power:
        exponent += 1
        power *= 2
    reduced = value / power
    return exponent * unit_interval_log_upper(Fraction(2)) + unit_interval_log_upper(reduced)


def _resolve_interval_alpha_ledger(
    alpha_ledger: Mapping[str, Any] | None,
) -> tuple[dict[str, Any], dict[str, Fraction], Fraction, Fraction]:
    """Validate the frozen event ledger for interval Hoeffding bounds.

    ``alpha_box`` and ``alpha_path`` reserve familywise error for external
    score-box and target-path coverage events.  The three positive per-bound
    allocations cover the trainable-risk denominator and the two paired
    comparisons.  The helper records those external allocations but cannot
    authenticate their source receipts.
    """
    if alpha_ledger is None:
        box = Fraction(0)
        path = Fraction(0)
        events = {"trainable_w": Fraction(1, 60)}
        events.update({arm: Fraction(1, 60) for arm in ARMS[1:]})
    else:
        if not isinstance(alpha_ledger, Mapping):
            raise ValueError("alpha_ledger must be a mapping")
        if set(alpha_ledger) != {"alpha_box", "alpha_path", "alpha_events"}:
            raise ValueError(
                "alpha_ledger must contain exactly alpha_box, alpha_path, and alpha_events"
            )
        box = _score_endpoint_fraction(alpha_ledger["alpha_box"], name="alpha_box")
        path = _score_endpoint_fraction(alpha_ledger["alpha_path"], name="alpha_path")
        raw_events = alpha_ledger["alpha_events"]
        expected_events = {"trainable_w", *ARMS[1:]}
        if not isinstance(raw_events, Mapping) or set(raw_events) != expected_events:
            raise ValueError(
                "alpha_events must allocate trainable_w, same_budget_slsqp, and degree4_chebyshev"
            )
        events = {
            key: _score_endpoint_fraction(value, name=f"alpha_events.{key}")
            for key, value in raw_events.items()
        }
    if not (0 <= box < 1 and 0 <= path < 1):
        raise ValueError("alpha_box and alpha_path must lie in [0,1)")
    if any(not 0 < allocation < 1 for allocation in events.values()):
        raise ValueError("each alpha event allocation must lie in (0,1)")
    allocated = box + path + sum(events.values(), Fraction(0))
    total = Fraction(1, 20)
    if allocated > total:
        raise ValueError("alpha ledger allocations exceed the frozen familywise total 1/20")
    canonical = {
        "alpha_total_exact": str(total),
        "alpha_box_exact": str(box),
        "alpha_path_exact": str(path),
        "alpha_events_exact": {key: str(events[key]) for key in sorted(events)},
        "alpha_unallocated_exact": str(total - allocated),
        "external_box_and_path_receipts_authenticated": False,
        "union_bound_valid_if_each_allocated_event_is_valid": True,
    }
    return canonical, events, box, path


def _resolve_finite_plan_tv_bias(
    value: object | None,
    *,
    n_blocks: int,
) -> tuple[list[Fraction], dict[str, Fraction], str]:
    """Convert per-block path-TV bounds into separate finite-plan mean biases."""
    if value is None:
        deltas = [Fraction(0)] * n_blocks
        status = "NOT_SUPPLIED_FIXED_TARGET_PREMISE"
    else:
        raw = np.asarray(value, dtype=object)
        if raw.ndim != 1 or raw.shape != (n_blocks,):
            raise ValueError("initial_tv_bounds_by_block must have one value per planned block")
        deltas = [
            _score_endpoint_fraction(item, name=f"initial_tv_bounds_by_block[{index}]")
            for index, item in enumerate(raw.tolist())
        ]
        if any(not 0 <= delta <= 1 for delta in deltas):
            raise ValueError("each initial TV bound must lie in [0,1]")
        status = "CALLER_SUPPLIED_UNAUTHENTICATED"
    mean_tv = sum(deltas, Fraction(0)) / max(1, n_blocks)
    contrast_width = Fraction(19, 9)
    biases = {
        "trainable_w": mean_tv,
        ARMS[1]: contrast_width * mean_tv,
        ARMS[2]: contrast_width * mean_tv,
    }
    return deltas, biases, status


def _sqrt_fraction_upper(value: Fraction, *, precision_bits: int = 192) -> Fraction:
    """Return a dyadic upper bound for sqrt(value) using integer arithmetic."""
    if value < 0:
        raise ValueError("square-root input must be nonnegative")
    if value == 0:
        return Fraction(0)
    scale = 1 << precision_bits
    scaled_numerator = value.numerator * scale * scale
    root = math.isqrt(scaled_numerator // value.denominator)
    if root * root * value.denominator < scaled_numerator:
        root += 1
    return Fraction(root, scale)


def _dependency_receipt_status(
    receipt: object | None,
    *,
    n_blocks: int,
    arm_failure_mask: np.ndarray,
    score_intervals_sha256: str,
    chromatic_upper: int,
) -> str:
    """Validate receipt structure and coloring, not the scientific graph claim."""
    if receipt is None:
        return "NOT_VERIFIED_BY_HELPER"
    if not isinstance(receipt, Mapping):
        raise ValueError("dependency_graph_receipt must be a mapping")
    required = {
        "schema", "ordered_block_ids", "score_intervals_sha256",
        "failure_mask_sha256", "arm_order", "joint_score_vector",
        "target_distribution_id", "source_snapshot_sha256",
        "dependency_method", "edges", "color_by_block",
        "chromatic_number_upper_bound", "receipt_sha256",
    }
    if not required <= set(receipt):
        raise ValueError("dependency_graph_receipt is missing required fields")
    if receipt["schema"] != "optimize-d06-dependency-graph-receipt-v1":
        raise ValueError("unsupported dependency graph receipt schema")
    block_ids = receipt["ordered_block_ids"]
    if (not isinstance(block_ids, Sequence)
            or isinstance(block_ids, (str, bytes))
            or len(block_ids) != n_blocks
            or any(not isinstance(block_id, str) or not block_id for block_id in block_ids)
            or len(set(block_ids)) != n_blocks):
        raise ValueError("dependency receipt must bind unique ordered block IDs")
    if receipt["score_intervals_sha256"] != score_intervals_sha256:
        raise ValueError("dependency receipt score interval hash does not match")
    failure_digest = hashlib.sha256(json.dumps(
        arm_failure_mask.astype(np.uint8).tolist(), separators=(",", ":"),
    ).encode()).hexdigest()
    if receipt["failure_mask_sha256"] != failure_digest:
        raise ValueError("dependency receipt failure mask hash does not match")
    if receipt["arm_order"] != list(ARMS):
        raise ValueError("dependency receipt must bind all three arms in canonical order")
    if receipt["joint_score_vector"] != "one block vector in canonical arm order":
        raise ValueError("dependency receipt must cover the paired three-arm score vector")
    for field in ("target_distribution_id", "dependency_method"):
        if not isinstance(receipt[field], str) or not receipt[field].strip():
            raise ValueError(f"dependency receipt {field} must be a non-empty string")
    source_hash = receipt["source_snapshot_sha256"]
    if (not isinstance(source_hash, str) or len(source_hash) != 64
            or any(character not in "0123456789abcdef" for character in source_hash)):
        raise ValueError("dependency receipt source snapshot hash must be lowercase SHA-256")
    receipt_chromatic = receipt["chromatic_number_upper_bound"]
    if (isinstance(receipt_chromatic, (bool, np.bool_))
            or not isinstance(receipt_chromatic, (int, np.integer))
            or int(receipt_chromatic) != chromatic_upper):
        raise ValueError("dependency receipt chromatic bound does not match requested bound")

    edges_raw = receipt["edges"]
    if not isinstance(edges_raw, Sequence) or isinstance(edges_raw, (str, bytes)):
        raise ValueError("dependency receipt edges must be a sequence of index pairs")
    edges: list[tuple[int, int]] = []
    for edge in edges_raw:
        if (not isinstance(edge, Sequence) or isinstance(edge, (str, bytes))
                or len(edge) != 2):
            raise ValueError("each dependency edge must contain two block indices")
        left, right = edge
        if (isinstance(left, (bool, np.bool_)) or isinstance(right, (bool, np.bool_))
                or not isinstance(left, (int, np.integer))
                or not isinstance(right, (int, np.integer))):
            raise ValueError("dependency edge indices must be integers")
        left, right = int(left), int(right)
        if not (0 <= left < right < n_blocks):
            raise ValueError("dependency edges must be canonical in-range index pairs")
        edges.append((left, right))
    if edges != sorted(set(edges)):
        raise ValueError("dependency edges must be unique and lexicographically ordered")

    colors_raw = receipt["color_by_block"]
    if (not isinstance(colors_raw, Sequence)
            or isinstance(colors_raw, (str, bytes))
            or len(colors_raw) != n_blocks):
        raise ValueError("dependency receipt needs one color label per ordered block")
    colors: list[int] = []
    for color in colors_raw:
        if (isinstance(color, (bool, np.bool_))
                or not isinstance(color, (int, np.integer))
                or not 0 <= int(color) < chromatic_upper):
            raise ValueError("dependency receipt color labels exceed the supplied bound")
        colors.append(int(color))
    if len(set(colors)) > chromatic_upper:
        raise ValueError("dependency receipt uses more colors than the supplied bound")
    if any(colors[left] == colors[right] for left, right in edges):
        raise ValueError("dependency receipt coloring is not proper for every edge")

    payload = dict(receipt)
    declared_digest = payload.pop("receipt_sha256")
    try:
        canonical_payload = json.dumps(
            payload, sort_keys=True, separators=(",", ":"), ensure_ascii=False,
        ).encode()
    except (TypeError, ValueError) as exc:
        raise ValueError("dependency receipt must be canonical JSON data") from exc
    actual_digest = hashlib.sha256(canonical_payload).hexdigest()
    if declared_digest != actual_digest:
        raise ValueError("dependency graph receipt SHA-256 does not match its payload")
    return "STRUCTURE_HASH_VALID_GRAPH_ASSUMPTION_UNAUTHENTICATED"


def bounded_block_risk_interval_hoeffding_decision(
    block_score_intervals: object,
    *,
    arm_failure_mask: object | None = None,
    dependency_chromatic_number_upper_bound: int = 1,
    dependency_graph_receipt: Mapping[str, Any] | None = None,
    alpha_ledger: Mapping[str, Any] | None = None,
    initial_tv_bounds_by_block: object | None = None,
) -> dict[str, Any]:
    """Apply the paired D06 contrast test uniformly over score intervals.

    Each entry encloses one true macroblock/arm bounded score in [0,1]. The
    caller may supply a chromatic-number upper bound for a dependency graph on
    the planned block-score vectors. A valid proper coloring must make each
    color class jointly independent. Janson's dependency-graph Hoeffding bound
    then gives radius ``width*sqrt(chi*log(1/alpha_j)/(2n))`` for each
    event-specific allocation. The default ledger retains alpha=1/60 for each
    of the three bounds. A caller can reserve part of the frozen 0.05 family
    budget for external score-box and path-coverage events; this helper records
    those reservations but does not authenticate their receipts. Rational
    range-reduced atanh bounds and an integer-square-root bracket make every
    Hoeffding radius outward. Optional per-block total-variation bounds shift
    the finite-plan centers by the observable support widths; this mean-bias
    correction is separate from any alpha payment for a path-coverage event.
    An optional receipt reader checks hash/shape consistency and proper coloring,
    but does not authenticate the graph model or establish joint independence;
    chi=1 recovers the existing independent-block premise.
    """
    if (isinstance(dependency_chromatic_number_upper_bound, (bool, np.bool_))
            or not isinstance(dependency_chromatic_number_upper_bound,
                              (int, np.integer))
            or int(dependency_chromatic_number_upper_bound) < 1):
        raise ValueError("dependency_chromatic_number_upper_bound must be a positive integer")
    chromatic_upper = int(dependency_chromatic_number_upper_bound)
    row_failure_mask = None
    if isinstance(block_score_intervals, Mapping):
        rows = block_score_intervals.get("score_interval_rows")
        if not isinstance(rows, Sequence) or isinstance(rows, (str, bytes)) or len(rows) % 3:
            raise ValueError("score_interval_rows must contain three rows per block")
        n_rows = len(rows)
        raw = np.empty((n_rows // 3, len(ARMS), 2), dtype=object)
        row_failure_mask = np.zeros((n_rows // 3, len(ARMS)), dtype=bool)
        seen: set[tuple[int, int]] = set()
        for row in rows:
            if not isinstance(row, Mapping):
                raise ValueError("each score interval row must be a mapping")
            block = row.get("block_index")
            arm = row.get("arm")
            if (isinstance(block, bool) or not isinstance(block, (int, np.integer))
                    or not 0 <= int(block) < raw.shape[0] or arm not in ARMS):
                raise ValueError("score interval row has an invalid block index or arm")
            arm_index = ARMS.index(arm)
            index = (int(block), arm_index)
            if index in seen:
                raise ValueError("score_interval_rows contains a duplicate block/arm")
            seen.add(index)
            if not {"exact_score_lower_fraction", "exact_score_upper_fraction"} <= set(row):
                raise ValueError("score interval row is missing exact score endpoints")
            raw[index[0], index[1], 0] = row["exact_score_lower_fraction"]
            raw[index[0], index[1], 1] = row["exact_score_upper_fraction"]
            failure = row.get("failure_override", False)
            if not isinstance(failure, (bool, np.bool_)):
                raise ValueError("failure_override must be boolean")
            row_failure_mask[index] = bool(failure)
        if len(seen) != raw.shape[0] * len(ARMS):
            raise ValueError("score_interval_rows must cover each planned block/arm once")
    else:
        raw = np.asarray(block_score_intervals, dtype=object)
    if raw.ndim != 3 or raw.shape[1:] != (len(ARMS), 2):
        raise ValueError("block_score_intervals must have shape (blocks, 3 arms, 2 endpoints)")
    n_blocks = int(raw.shape[0])
    alpha_ledger_json, alpha_events, alpha_box, alpha_path = (
        _resolve_interval_alpha_ledger(alpha_ledger)
    )
    tv_deltas, finite_plan_bias, tv_status = _resolve_finite_plan_tv_bias(
        initial_tv_bounds_by_block, n_blocks=n_blocks,
    )
    canonical_tv = [str(delta) for delta in tv_deltas]
    tv_digest = hashlib.sha256(
        json.dumps(canonical_tv, separators=(",", ":")).encode()
    ).hexdigest()
    if n_blocks > 0 and chromatic_upper > n_blocks:
        raise ValueError(
            "dependency chromatic-number upper bound cannot exceed planned blocks"
        )
    if row_failure_mask is None:
        failures = _failure_mask(arm_failure_mask, n_blocks)
    elif arm_failure_mask is None:
        failures = row_failure_mask
    else:
        failures = _failure_mask(arm_failure_mask, n_blocks)
        if not np.array_equal(failures, row_failure_mask):
            raise ValueError("arm_failure_mask conflicts with score interval failure overrides")
    intervals: list[list[tuple[Fraction, Fraction]]] = []
    canonical: list[list[list[str]]] = []
    for block in range(n_blocks):
        interval_row: list[tuple[Fraction, Fraction]] = []
        canonical_row: list[list[str]] = []
        for arm in range(len(ARMS)):
            lower = _score_endpoint_fraction(
                raw[block, arm, 0], name=f"block_score_intervals[{block},{arm},0]",
            )
            upper = _score_endpoint_fraction(
                raw[block, arm, 1], name=f"block_score_intervals[{block},{arm},1]",
            )
            if lower < 0 or upper > 1 or lower > upper:
                raise ValueError("score intervals must be ordered subsets of [0,1]")
            if failures[block, arm] and (lower != 1 or upper != 1):
                raise ValueError("failed arm intervals must equal the maximum loss score [1,1]")
            interval_row.append((lower, upper))
            canonical_row.append([str(lower), str(upper)])
        intervals.append(interval_row)
        canonical.append(canonical_row)

    input_hash = hashlib.sha256(
        json.dumps(canonical, separators=(",", ":")).encode()
    ).hexdigest()
    receipt_status = _dependency_receipt_status(
        dependency_graph_receipt,
        n_blocks=n_blocks,
        arm_failure_mask=failures,
        score_intervals_sha256=input_hash,
        chromatic_upper=chromatic_upper,
    )
    base_alpha = Fraction(1, 60)
    equal_default_alpha = (
        alpha_box == 0 and alpha_path == 0
        and all(allocation == base_alpha for allocation in alpha_events.values())
    )
    common = {
        "schema": "optimize-bounded-block-risk-interval-hoeffding-v1",
        "estimand": "paired macroblock mean of clipped q-loss, contrasts E[X_c - (10/9) X_W]",
        "r_star_exact": "10/9",
        "alpha_total_exact": "1/20",
        "alpha_per_bound_exact": "1/60" if equal_default_alpha else None,
        "alpha_ledger": alpha_ledger_json,
        "alpha_external_receipts_required": bool(alpha_box or alpha_path),
        "alpha_external_receipts_authenticated": False,
        "initial_tv_bounds_by_block_sha256": tv_digest,
        "initial_tv_bounds_status": tv_status,
        "initial_tv_mean_upper_exact": str(
            sum(tv_deltas, Fraction(0)) / max(1, n_blocks)
        ),
        "finite_plan_target_bias_bounds_exact": {
            key: str(finite_plan_bias[key]) for key in sorted(finite_plan_bias)
        },
        "finite_plan_bias_source_authenticated": False,
        "bound_event_count": BOUND_EVENTS,
        "planned_blocks": n_blocks,
        "input_score_intervals_sha256": input_hash,
        "physical_score": None,
        "certified": False,
        "data_access": "caller_supplied_score_intervals_only",
        "interval_premise": "each exact input endpoint interval outwardly encloses the true per-block score",
        "dependency_chromatic_number_upper_bound": chromatic_upper,
        "dependency_graph_receipt_status": receipt_status,
        "dependency_graph_model_authenticated": False,
        "statistical_premise": (
            "planned block vectors are independent under their declared laws; any path-law transfer is external"
            if chromatic_upper == 1 else
            "a valid dependency graph over planned block-score vectors has chromatic "
            f"number <= {chromatic_upper} and each color class is jointly independent; "
            "any path-law transfer is external"
        ),
    }
    if n_blocks < 2:
        return {
            **common,
            "status": (
                "ABSTAIN_INSUFFICIENT_INDEPENDENT_BLOCKS"
                if chromatic_upper == 1 else
                "ABSTAIN_INSUFFICIENT_BLOCKS_FOR_THIS_BOUND"
            ),
            "valid_blocks": 0,
            "failed_blocks": 0,
            "abstained_blocks": n_blocks,
            "trainable_w": None,
            "comparisons": None,
        }

    sqrt_terms: dict[str, Fraction] = {}
    log_upper_bounds: dict[str, Fraction] = {}
    for event, alpha in alpha_events.items():
        # Preserve the historical rational envelope for the default 1/60
        # ledger; nonuniform allocations use the generic atanh enclosure.
        log_upper = (
            Fraction(5) if equal_default_alpha
            else _fraction_log_upper(1 / alpha)
        )
        log_upper_bounds[event] = log_upper
        sqrt_terms[event] = _sqrt_fraction_upper(
            Fraction(chromatic_upper, 2 * n_blocks) * log_upper,
        )
    denominator_radius = sqrt_terms["trainable_w"]  # support [0,1]
    trainable_mean_lower = sum(
        (row[0][0] for row in intervals), Fraction(0),
    ) / n_blocks
    trainable_target_mean_lower = (
        trainable_mean_lower - finite_plan_bias["trainable_w"]
    )
    trainable_lcb = trainable_target_mean_lower - denominator_radius
    comparisons: dict[str, Any] = {}
    r_star = Fraction(10, 9)
    contrast_width = Fraction(1) + r_star  # X_c - r_star X_W in [-r_star, 1]
    for arm_index in (1, 2):
        arm = ARMS[arm_index]
        contrast_radius = contrast_width * sqrt_terms[arm]
        contrast_mean_lower = sum((
            intervals[block][arm_index][0]
            - r_star * intervals[block][0][1]
            for block in range(n_blocks)
        ), Fraction(0)) / n_blocks
        contrast_target_mean_lower = contrast_mean_lower - finite_plan_bias[arm]
        contrast_lcb = contrast_target_mean_lower - contrast_radius
        comparisons[arm] = {
            "paired_contrast_mean_lower_exact": str(contrast_mean_lower),
            "finite_plan_bias_bound_exact": str(finite_plan_bias[arm]),
            "target_contrast_mean_lower_exact": str(contrast_target_mean_lower),
            "hoeffding_radius_upper_exact": str(contrast_radius),
            "contrast_lower_bound_exact": str(contrast_lcb),
            "contrast_lower_bound_outward": _fraction_to_float_outward(
                contrast_lcb, lower=True,
            ),
            "threshold_pass": contrast_lcb > 0,
        }
    denominator_positive = trainable_lcb > 0
    all_contrasts_pass = all(item["threshold_pass"] for item in comparisons.values())
    if not denominator_positive:
        status = "ABSTAIN_TRAINABLE_RISK_NOT_SEPARATED_FROM_ZERO"
        valid_blocks, abstained_blocks = 0, n_blocks
    elif all_contrasts_pass:
        status = (
            "D06_INTERVAL_HOEFFDING_PASS_BOTH_EFFECT_THRESHOLDS_ARRAY_ONLY"
            if chromatic_upper == 1 else
            "D06_INTERVAL_HOEFFDING_PASS_BOTH_EFFECT_THRESHOLDS_ARRAY_ONLY_DEPENDENCE_ASSUMPTION"
        )
        valid_blocks, abstained_blocks = n_blocks, 0
    else:
        status = "D06_INTERVAL_HOEFFDING_NO_FAMILYWISE_RELEASE"
        valid_blocks, abstained_blocks = n_blocks, 0
    return {
        **common,
        "status": status,
        "valid_blocks": valid_blocks,
        "failed_blocks": 0,
        "abstained_blocks": abstained_blocks,
        "score_endpoint_failure_counts": {
            arm: int(np.count_nonzero(failures[:, index]))
            for index, arm in enumerate(ARMS)
        },
        "hoeffding_log_inverse_delta_upper": (
            "5, since log(60)<5"
            if equal_default_alpha else {
                event: str(log_upper_bounds[event]) for event in sorted(log_upper_bounds)
            }
        ),
        "dependency_graph_color_assumption": (
            None if chromatic_upper == 1 else {
                "chromatic_number_upper_bound": chromatic_upper,
                "color_classes_jointly_independent_required": True,
                "receipt_structure_validated": receipt_status.startswith(
                    "STRUCTURE_HASH_VALID_"
                ),
                "receipt_verified": False,
            }
        ),
        "square_root_term_upper_exact": (
            str(sqrt_terms["trainable_w"])
            if equal_default_alpha else {
                event: str(sqrt_terms[event]) for event in sorted(sqrt_terms)
            }
        ),
        "trainable_w": {
            "sample_mean_lower_exact": str(trainable_mean_lower),
            "finite_plan_bias_bound_exact": str(finite_plan_bias["trainable_w"]),
            "target_mean_lower_exact": str(trainable_target_mean_lower),
            "positive_lower_bound_exact": str(trainable_lcb),
            "positive_lower_bound_outward": _fraction_to_float_outward(
                trainable_lcb, lower=True,
            ),
            "denominator_proved_positive": denominator_positive,
        },
        "comparisons": comparisons,
        "assumptions": [
            "alpha_box + alpha_path + the three event-specific allocations are in the exact ledger and sum to at most 1/20",
            "reserved alpha_box/alpha_path events need valid external receipts; this helper does not authenticate them",
            "the same macroblock contributes all three paired arm scores",
            (
                "planned macroblock vectors are independent under their declared laws"
                if chromatic_upper == 1 else
                "a valid graph coloring with at most the supplied chromatic-number bound "
                "has jointly independent color classes for the vector of all arm scores"
            ),
            "the dependency graph and coloring are external and are not authenticated here",
            "failed optimization arms remain in the planned blocks with score interval [1,1]",
            "score intervals are deterministic outward boxes or have their own coverage alpha charged elsewhere",
            (
                "finite-plan center bias uses support-width times the mean of per-block TV bounds; supplied bounds are not authenticated"
                if initial_tv_bounds_by_block is not None else
                "zero finite-plan TV correction uses the fixed-target premise; no initial-TV receipt was supplied"
            ),
            "candidate arms and score definition are fixed before confirmation",
        ],
    }
