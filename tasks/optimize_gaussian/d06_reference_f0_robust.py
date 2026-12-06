"""Conservative D06 inference over a positive joint-reference f0 box.

The caller supplies q values computed with a frozen reference ``f0_hat`` and
an outward box for ``f0_true(t) / f0_hat(t)``.  The audit output retains the
older blockwise infimum.  The decision statistic now minimizes the aggregate
planned mean over one shared reference vector, as required by the independent
E-chain estimand.  Under the fixed-truth IUT, the confidence-set event implies
that this infimum is no larger than the empirical contrast at the fixed true
``f0``; therefore the fixed-null Markov radius needs no continuum-wide alpha
adjustment.  This is not valid if ``f0`` or the score maps are selected from
the scored chain or if amplitudes are refit as ``f0`` varies without including
those fit operands in the captured uncertainty set.

One-dimensional extrema are solved exactly over the stored binary64 inputs by
partitioning at clipping points of ell(q)=min((q-1)^2, 1) and checking interval
endpoints plus quadratic stationary points.  The shared-mean route sweeps
sorted breakpoints in O(N log N) exact Fraction work per time coordinate.  It
is a CPU helper, not a producer or a certification of f0 coverage/independence.
"""
from __future__ import annotations

import math
import re
from fractions import Fraction
from typing import Any, Iterable

import numpy as np

from core.numerics import as_finite_real

from .bounded_block_risk import ARMS, TIMES
from .bounded_block_risk_iut import _contrast_roundoff_margin
from .bounded_block_risk_markov import markov_bernstein_radius


SCHEMA = "optimize-d06-reference-f0-robust-iut-v1"
ALPHA_REFERENCE_DEFAULT = 0.01
_SHA256_RE = re.compile(r"^[0-9a-f]{64}$")
_R_STAR_EXACT = Fraction(10, 9)


def _as_fraction(value: float) -> Fraction:
    """Represent the supplied binary64 number exactly as a rational."""
    return Fraction.from_float(float(value))


def _directed_float(value: Fraction, *, direction: str) -> float:
    """Round a rational outward to binary64 in the requested direction."""
    result = float(value)
    represented = Fraction.from_float(result)
    if direction == "down" and represented > value:
        result = math.nextafter(result, -math.inf)
    elif direction == "up" and represented < value:
        result = math.nextafter(result, math.inf)
    elif direction not in {"down", "up"}:
        raise ValueError("direction must be 'down' or 'up'")
    return result


def _loss(q: Fraction, x: Fraction) -> Fraction:
    deviation = q * x - 1
    squared = deviation * deviation
    return min(squared, Fraction(1))


def _polynomial(
    terms: Iterable[tuple[Fraction, Fraction]], x_mid: Fraction,
) -> tuple[Fraction, Fraction, Fraction]:
    """Coefficients A,B,C for sum weight*ell(q*x) on an open cell."""
    a = b = c = Fraction(0)
    for q, weight in terms:
        qx = q * x_mid
        if q > 0 and 0 < qx < 2:
            a += weight * q * q
            b -= 2 * weight * q
            c += weight
        else:
            c += weight
    return a, b, c


def _extreme_loss_sum(
    terms: Iterable[tuple[Fraction, Fraction]],
    *,
    x_lower: Fraction,
    x_upper: Fraction,
    sense: str,
) -> Fraction:
    """Find an exact min/max of a weighted clipped-loss sum on an x interval."""
    terms = tuple(terms)
    if not terms:
        return Fraction(0)
    if x_lower <= 0 or x_upper < x_lower:
        raise ValueError("inverse-scale interval must be positive and ordered")
    if sense not in {"min", "max"}:
        raise ValueError("sense must be 'min' or 'max'")

    cuts = {x_lower, x_upper}
    for q, _ in terms:
        if q > 0:
            cutoff = Fraction(2, 1) / q
            if x_lower < cutoff < x_upper:
                cuts.add(cutoff)
    points = sorted(cuts)

    candidates = set(points)
    if x_lower < x_upper:
        for left, right in zip(points[:-1], points[1:]):
            midpoint = (left + right) / 2
            coefficients = _polynomial(terms, midpoint)
            a, b, _ = coefficients
            if (sense == "min" and a > 0) or (sense == "max" and a < 0):
                vertex = -b / (2 * a)
                if left < vertex < right:
                    candidates.add(vertex)

    values = [
        sum((weight * _loss(q, x) for q, weight in terms), Fraction(0))
        for x in candidates
    ]
    return min(values) if sense == "min" else max(values)


def _sweep_loss_sum_extreme(
    terms: Iterable[tuple[Fraction, Fraction]],
    *,
    x_lower: Fraction,
    x_upper: Fraction,
    sense: str,
) -> Fraction:
    """Find an exact clipped-loss extremum with a sorted breakpoint sweep.

    Each term is ``weight * min((q*x - 1)**2, 1)``.  Between breakpoints
    ``x=2/q`` the sum is quadratic.  Coefficients are updated when a term
    moves from its quadratic branch to its clipped constant, giving
    O(n log n) exact Fraction work rather than reevaluating all n terms in
    every interval.
    """
    terms = tuple(terms)
    if not terms:
        return Fraction(0)
    if x_lower <= 0 or x_upper < x_lower:
        raise ValueError("inverse-scale interval must be positive and ordered")
    if sense not in {"min", "max"}:
        raise ValueError("sense must be 'min' or 'max'")

    # For x just above the lower endpoint, positive-q terms with a later
    # clipping point are on their quadratic branch.  The constant coefficient
    # is the sum of all weights on either branch.
    a = Fraction(0)
    b = Fraction(0)
    c = sum((weight for _, weight in terms), Fraction(0))
    events: dict[Fraction, tuple[Fraction, Fraction]] = {}
    for q, weight in terms:
        if q <= 0:
            continue
        cutoff = Fraction(2, 1) / q
        if cutoff > x_lower:
            a += weight * q * q
            b -= 2 * weight * q
        if x_lower < cutoff < x_upper:
            removed_a, added_b = events.get(cutoff, (Fraction(0), Fraction(0)))
            events[cutoff] = (removed_a + weight * q * q,
                              added_b + 2 * weight * q)

    def value(x: Fraction, aa: Fraction, bb: Fraction) -> Fraction:
        return aa * x * x + bb * x + c

    extrema: list[Fraction] = []
    left = x_lower
    for right in (*sorted(events), x_upper):
        left_value = value(left, a, b)
        right_value = value(right, a, b)
        extrema.extend((left_value, right_value))
        if ((sense == "min" and a > 0)
                or (sense == "max" and a < 0)):
            vertex = -b / (2 * a)
            if left < vertex < right:
                extrema.append(value(vertex, a, b))
        if right != x_upper:
            removed_a, added_b = events[right]
            a -= removed_a
            b += added_b
        left = right
    return min(extrema) if sense == "min" else max(extrema)


def _validate_inputs(
    q_snapshot: object,
    f0_scale_bounds: object,
    arm_failure_mask: object | None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    raw = np.asarray(q_snapshot)
    if raw.ndim != 3 or raw.shape[1:] != (len(ARMS), len(TIMES)):
        raise ValueError("q_snapshot must have shape (blocks, 3 arms, 4 times)")
    if not np.isrealobj(raw):
        raise ValueError("q_snapshot must be real-valued")
    try:
        q = np.asarray(raw, dtype=np.float64)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError("q_snapshot must contain real binary64 values") from exc
    if q.shape[0] < 1:
        raise ValueError("at least one paired block is required")

    bounds_raw = np.asarray(f0_scale_bounds)
    if bounds_raw.shape != (len(TIMES), 2) or not np.isrealobj(bounds_raw):
        raise ValueError("f0_scale_bounds must have shape (4 times, [lower, upper])")
    try:
        bounds = np.asarray(bounds_raw, dtype=np.float64)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError("f0_scale_bounds must contain real binary64 values") from exc
    if not np.isfinite(bounds).all() or np.any(bounds[:, 0] <= 0.0):
        raise ValueError("f0 scale bounds must be finite and strictly positive")
    if np.any(bounds[:, 1] < bounds[:, 0]):
        raise ValueError("each f0 scale upper bound must be >= its lower bound")

    if arm_failure_mask is None:
        failures = np.zeros((q.shape[0], len(ARMS)), dtype=bool)
    else:
        failures = np.asarray(arm_failure_mask)
        if failures.dtype.kind != "b" or failures.shape != (q.shape[0], len(ARMS)):
            raise ValueError("arm_failure_mask must be boolean with shape (blocks, 3 arms)")
    finite = np.isfinite(q)
    if np.any(~finite & ~failures[:, :, None]):
        raise ValueError("non-finite q values are allowed only for failed arms")
    return q, bounds, failures


def _blockwise_exact_envelopes(
    q: np.ndarray,
    bounds: np.ndarray,
    failures: np.ndarray,
) -> tuple[list[Fraction], dict[str, list[Fraction]]]:
    # Use exact reciprocals of the stored bounds, not rounded binary64 division.
    x_intervals = [
        (Fraction(1, 1) / _as_fraction(float(bounds[t, 1])),
         Fraction(1, 1) / _as_fraction(float(bounds[t, 0])))
        for t in range(len(TIMES))
    ]
    w_lower: list[Fraction] = []
    d_lower: dict[str, list[Fraction]] = {
        ARMS[1]: [], ARMS[2]: [],
    }
    for block in range(q.shape[0]):
        w_time: list[Fraction] = []
        d_time: dict[str, list[Fraction]] = {ARMS[1]: [], ARMS[2]: []}
        for t, (x_lower, x_upper) in enumerate(x_intervals):
            w_failed = bool(failures[block, 0])
            if w_failed:
                w_loss_lower = Fraction(1)
                w_loss_upper = Fraction(1)
            else:
                q_w = _as_fraction(float(q[block, 0, t]))
                w_terms = ((q_w, Fraction(1)),)
                w_loss_lower = _extreme_loss_sum(
                    w_terms, x_lower=x_lower, x_upper=x_upper, sense="min",
                )
                w_loss_upper = _extreme_loss_sum(
                    w_terms, x_lower=x_lower, x_upper=x_upper, sense="max",
                )
            w_time.append(w_loss_lower)

            for arm in (ARMS[1], ARMS[2]):
                arm_index = ARMS.index(arm)
                arm_failed = bool(failures[block, arm_index])
                if arm_failed and w_failed:
                    contrast_lower = Fraction(1) - _R_STAR_EXACT
                elif arm_failed:
                    contrast_lower = Fraction(1) - _R_STAR_EXACT * w_loss_upper
                elif w_failed:
                    q_arm = _as_fraction(float(q[block, arm_index, t]))
                    arm_min = _extreme_loss_sum(
                        ((q_arm, Fraction(1)),),
                        x_lower=x_lower, x_upper=x_upper, sense="min",
                    )
                    contrast_lower = arm_min - _R_STAR_EXACT
                else:
                    q_arm = _as_fraction(float(q[block, arm_index, t]))
                    q_w = _as_fraction(float(q[block, 0, t]))
                    contrast_lower = _extreme_loss_sum(
                        ((q_arm, Fraction(1)), (q_w, -_R_STAR_EXACT)),
                        x_lower=x_lower, x_upper=x_upper, sense="min",
                    )
                d_time[arm].append(contrast_lower)

        w_lower.append(sum(w_time, Fraction(0)) / len(TIMES))
        for arm in (ARMS[1], ARMS[2]):
            d_lower[arm].append(sum(d_time[arm], Fraction(0)) / len(TIMES))
    return w_lower, d_lower


def reference_box_block_lower_envelopes(
    q_snapshot: object,
    *,
    f0_scale_bounds: object,
    arm_failure_mask: object | None = None,
) -> dict[str, Any]:
    """Return exact empirical lower-envelope functions for a product f0 box.

    ``f0_scale_bounds[t] = (lower, upper)`` bounds the positive ratio
    ``f0_true(t)/f0_hat(t)``.  The same scale is used for all arms at each t,
    retaining the shared-reference dependence in each paired contrast.  For
    concentration, each block independently chooses its least favorable
    scale vector.  This block-specific relaxation can only lower the result
    relative to one common scale vector across the whole scored chain.
    """
    q, bounds, failures = _validate_inputs(q_snapshot, f0_scale_bounds, arm_failure_mask)
    w_exact, d_exact = _blockwise_exact_envelopes(q, bounds, failures)
    n = int(q.shape[0])
    w_mean = sum(w_exact, Fraction(0)) / n
    d_means = {
        arm: sum(values, Fraction(0)) / n
        for arm, values in d_exact.items()
    }
    arm_failures = {
        arm: int(np.count_nonzero(failures[:, index]))
        for index, arm in enumerate(ARMS)
    }
    return {
        "schema": SCHEMA,
        "estimand": "blockwise least-favorable bounded block-risk over the positive f0 scale box",
        "f0_scale_bounds_by_time": bounds.tolist(),
        "f0_box_geometry": "axis-aligned product superset; joint correlations are discarded conservatively",
        "within_time_reference_rule": "same f0(t) is used for Trainable-W and both comparators within each block-time contrast",
        "across_block_rule": "each block may choose a different least-favorable f0 vector; this only lowers the aggregate risks/contrasts",
        "planned_blocks": n,
        "valid_blocks": n,
        "failed_arm_counts": arm_failures,
        "blockwise_trainable_risk_lower": [
            max(0.0, _directed_float(value, direction="down")) for value in w_exact
        ],
        "blockwise_contrast_lower": {
            arm: [_directed_float(value, direction="down") for value in values]
            for arm, values in d_exact.items()
        },
        "empirical_trainable_risk_lower": max(0.0, _directed_float(w_mean, direction="down")),
        "empirical_contrast_lower": {
            arm: _directed_float(value, direction="down")
            for arm, value in d_means.items()
        },
        "contrast_support_lower_outward": math.nextafter(
            -float(_R_STAR_EXACT), -math.inf,
        ),
        "contrast_support_upper": 1.0,
        "extremum_method": "exact Fraction arithmetic on stored binary64 inputs; clipping breakpoints plus endpoints and stationary points",
        "physical_score": None,
        "certified": False,
    }


def _shared_interval_minimum(terms, left: Fraction, right: Fraction) -> Fraction:
    """Lower envelope on one time slice over a common inverse f0 scale."""
    def branch(lo, hi, weight, x):
        if weight > 0 and lo * x <= 1 <= hi * x:
            return (0, 0, 0)
        pick = min if weight > 0 else max
        q = pick((lo, hi), key=lambda endpoint: abs(endpoint * x - 1))
        if 0 < q * x < 2:
            return (weight * q * q, -2 * weight * q, weight)
        return (0, 0, weight)

    # For each row find its own few branch switches, then sweep their union.
    # A negative weight maximizes the learned-arm loss before multiplying.
    coeffs = [Fraction(0)] * 3
    changes = {}
    for lo, hi, weight in terms:
        cuts = {Fraction(k, q) for q in (lo, hi) if q > 0 for k in (1, 2)}
        if lo + hi > 0:
            cuts.add(2 / (lo + hi))
        points = [left, *sorted(x for x in cuts if left < x < right), right]
        previous = (0, 0, 0)
        for start, end in zip(points, points[1:]):
            current = branch(lo, hi, weight, (start + end) / 2)
            update = coeffs if start == left else changes.setdefault(start, [Fraction(0)] * 3)
            for j in range(3):
                update[j] += current[j] - previous[j]
            previous = current

    minimum = None
    for end in [*sorted(changes), right]:
        a, b, c = coeffs
        candidates = [left, end]
        if a > 0 and left < -b / (2 * a) < end:
            candidates.append(-b / (2 * a))
        cell_min = min((a * x + b) * x + c for x in candidates)
        minimum = cell_min if minimum is None else min(minimum, cell_min)
        if end in changes:
            coeffs = [v + dv for v, dv in zip(coeffs, changes[end])]
        left = end
    return minimum


def _interval_shared_mean(boxes, scales, failure_mask, block_ids, planned_block_ids):
    if (boxes.ndim != 4 or boxes.shape[-1] != 2 or boxes.dtype != np.float64
            or np.asarray(scales).dtype != np.float64):
        raise ValueError("interval q and scale bounds must have binary64 endpoints")
    lo, bounds, failed = _validate_inputs(boxes[..., 0], scales, failure_mask)
    hi, _, _ = _validate_inputs(boxes[..., 1], scales, failure_mask)
    if np.any((lo > hi) & ~failed[:, :, None]):
        raise ValueError("nonfailed q bounds must be ordered")
    ids, plan = np.asarray(block_ids), np.asarray(planned_block_ids)
    if (ids.dtype.kind not in "iu" or plan.dtype.kind not in "iu"
            or ids.shape != (len(lo),) or not np.array_equal(ids, plan)
            or np.any(ids < 0) or len(np.unique(ids)) != len(ids)):
        raise ValueError("q rows must match all unique nonnegative planned block IDs in order")
    if failure_mask is None:
        raise ValueError("interval q rows require an explicit arm failure mask")

    totals = [Fraction(0) for _ in ARMS]
    for t, (scale_lo, scale_hi) in enumerate(bounds):
        xlo, xhi = 1 / _as_fraction(scale_hi), 1 / _as_fraction(scale_lo)
        arm_boxes = [[(Fraction(0), Fraction(0)) if failed[b, j] else
                      (_as_fraction(lo[b, j, t]), _as_fraction(hi[b, j, t]))
                      for b in range(len(lo))] for j in range(len(ARMS))]
        def terms(j, weight):
            return [(a, b, weight) for a, b in arm_boxes[j]]
        totals[0] += _shared_interval_minimum(terms(0, Fraction(1)), xlo, xhi)
        for j in range(1, len(ARMS)):
            totals[j] += _shared_interval_minimum(
                terms(j, Fraction(1)) + terms(0, -_R_STAR_EXACT), xlo, xhi)
    means = [_directed_float(v / (len(ids) * len(TIMES)), direction="down") for v in totals]
    return {
        "schema": "optimize-d06-reference-f0-shared-interval-mean-envelope-v1",
        "envelope_scope": "one joint source subdomain; one shared f0 vector across all planned rows",
        "block_ids": ids.tolist(),
        "planned_blocks": len(ids),
        "failed_blocks_by_arm": dict(zip(ARMS, failed.sum(axis=0).tolist())),
        "shared_reference_trainable_risk_lower": means[0],
        "shared_reference_contrast_lower": dict(zip(ARMS[1:], means[1:])),
        "extremum_method": "exact Fraction breakpoint sweep of row intervals",
    }


def reference_box_shared_mean_envelopes(
    q_snapshot: object,
    *,
    f0_scale_bounds: object,
    arm_failure_mask: object | None = None,
    block_ids: object | None = None,
    planned_block_ids: object | None = None,
) -> dict[str, Any]:
    """Minimize the *aggregate* planned mean over one shared F0 vector.

    Interval inputs append a final [lower, upper] axis to the point layout.
    They require binary64 outward bounds for q at the frozen reference, one
    resolved planned-ID join and its authenticated failure mask. The caller
    must bind all arms and f0 to one joint source subdomain before invoking
    this helper. Reduce distinct subdomains separately, then take their hull.
    An unresolved row has no valid encoding in this API.

    The same four scale coordinates apply to every paired block.  Because the
    product box is separable by time, each coordinate minimizes a single
    weighted piecewise-quadratic sum over all blocks.  The exact result is
    less conservative than allowing each block to choose its own scale.

    In the fixed-truth IUT, on the event ``f0_true in F0`` the shared-box
    infimum is no larger than the empirical contrast at the fixed true
    ``f0_true``.  Thus a joint release still implies rejection of any true
    null component, with the existing single fixed-null Markov alpha.  This
    implication requires the independently captured reference set and frozen
    score maps already enforced by the source reader.
    """
    raw = np.asarray(q_snapshot)
    if raw.ndim == 4:
        return _interval_shared_mean(raw, f0_scale_bounds, arm_failure_mask,
                                     block_ids, planned_block_ids)
    if block_ids is not None or planned_block_ids is not None:
        raise ValueError("block_ids and planned_block_ids arguments are for interval q rows")
    q, bounds, failures = _validate_inputs(q_snapshot, f0_scale_bounds, arm_failure_mask)
    n = int(q.shape[0])
    x_intervals = [
        (Fraction(1, 1) / _as_fraction(float(bounds[t, 1])),
         Fraction(1, 1) / _as_fraction(float(bounds[t, 0])))
        for t in range(len(TIMES))
    ]

    trainable_by_time: list[Fraction] = []
    contrast_by_time: dict[str, list[Fraction]] = {
        ARMS[1]: [], ARMS[2]: [],
    }
    for t, (x_lower, x_upper) in enumerate(x_intervals):
        trainable_terms = []
        for block in range(n):
            q_w = (Fraction(0) if failures[block, 0]
                   else _as_fraction(float(q[block, 0, t])))
            trainable_terms.append((q_w, Fraction(1)))
        trainable_by_time.append(_sweep_loss_sum_extreme(
            trainable_terms, x_lower=x_lower, x_upper=x_upper, sense="min",
        ))

        for arm in (ARMS[1], ARMS[2]):
            arm_index = ARMS.index(arm)
            terms: list[tuple[Fraction, Fraction]] = []
            for block in range(n):
                q_c = (Fraction(0) if failures[block, arm_index]
                       else _as_fraction(float(q[block, arm_index, t])))
                q_w = (Fraction(0) if failures[block, 0]
                       else _as_fraction(float(q[block, 0, t])))
                terms.extend(((q_c, Fraction(1)), (q_w, -_R_STAR_EXACT)))
            contrast_by_time[arm].append(_sweep_loss_sum_extreme(
                terms, x_lower=x_lower, x_upper=x_upper, sense="min",
            ))

    denominator = Fraction(n * len(TIMES))
    trainable_mean = sum(trainable_by_time, Fraction(0)) / denominator
    contrast_means = {
        arm: sum(values, Fraction(0)) / denominator
        for arm, values in contrast_by_time.items()
    }
    return {
        "schema": "optimize-d06-reference-f0-shared-mean-envelope-v1",
        "envelope_scope": "one shared f0 vector across every paired macroblock",
        "shared_reference_trainable_risk_lower": max(
            0.0, _directed_float(trainable_mean, direction="down"),
        ),
        "shared_reference_contrast_lower": {
            arm: _directed_float(value, direction="down")
            for arm, value in contrast_means.items()
        },
        "extremum_method": (
            "exact Fraction breakpoint sweep; O(N log N) per time coordinate; "
            "all planned blocks share the same f0 vector"
        ),
    }
def reference_robust_iut_decision(
    q_snapshot: object,
    *,
    f0_scale_bounds: object,
    block_ids: object,
    f0_confidence_set_receipt_sha256: str | None,
    reference_score_independence_receipt_sha256: str | None,
    numerical_error_receipt_sha256: str | None,
    alpha_reference: float = ALPHA_REFERENCE_DEFAULT,
    gamma_ps_lower: float | None,
    tv_bound_after_burn_in: float,
    burn_in_blocks: int,
    epsilon_num: float,
    alpha_total: float = 0.05,
    arm_failure_mask: object | None = None,
) -> dict[str, Any]:
    """Apply a reference-aware Markov IUT to shared-reference mean envelopes.

    The union event is ``f0_true in F0`` plus one fixed-null Markov failure
    plus the path-level TV event.  Conditional on the independent reference
    chain, ``f0_true`` is fixed.  If it lies in F0, the shared-box empirical
    infimum is at most the empirical contrast at that true reference.  Thus a
    joint release implies rejection of each fixed true null component, and
    the same concentration alpha is valid for both alternatives under IUT
    logic (no two-comparator Bonferroni).  The reference miss probability is
    charged separately as ``alpha_reference``.

    Receipt hashes bind caller-supplied evidence but are not validated for
    scientific content here.  A missing gap, receipt, or exhausted alpha
    budget returns ABSTAIN.  The helper never certifies production evidence.
    """
    envelopes = reference_box_block_lower_envelopes(
        q_snapshot, f0_scale_bounds=f0_scale_bounds,
        arm_failure_mask=arm_failure_mask,
    )
    n = int(envelopes["planned_blocks"])
    ids_raw = np.asarray(block_ids)
    if ids_raw.shape != (n,) or ids_raw.dtype.kind not in "iu":
        raise ValueError("block_ids must be an integer vector matching the paired blocks")
    if np.unique(ids_raw).size != n:
        raise ValueError("block_ids must be unique")
    if isinstance(burn_in_blocks, bool) or not isinstance(burn_in_blocks, int) or burn_in_blocks < 0:
        raise ValueError("burn_in_blocks must be a nonnegative integer")

    alpha = as_finite_real(alpha_total, name="alpha_total")
    alpha_ref = as_finite_real(alpha_reference, name="alpha_reference")
    tv = as_finite_real(tv_bound_after_burn_in, name="tv_bound_after_burn_in")
    epsilon = as_finite_real(epsilon_num, name="epsilon_num")
    if not 0.0 < alpha < 1.0:
        raise ValueError("alpha_total must be in (0, 1)")
    if not 0.0 <= alpha_ref < alpha:
        raise ValueError("alpha_reference must lie in [0, alpha_total)")
    if not 0.0 <= tv <= 1.0:
        raise ValueError("tv_bound_after_burn_in must lie in [0, 1]")
    if epsilon < 0.0:
        raise ValueError("epsilon_num must be nonnegative")

    receipt_fields = {
        "f0_confidence_set_receipt_sha256": f0_confidence_set_receipt_sha256,
        "reference_score_independence_receipt_sha256": reference_score_independence_receipt_sha256,
        "numerical_error_receipt_sha256": numerical_error_receipt_sha256,
    }
    missing_receipts = [
        name for name, digest in receipt_fields.items()
        if not isinstance(digest, str) or not _SHA256_RE.fullmatch(digest)
    ]
    alpha_markov = alpha - alpha_ref - tv
    common: dict[str, Any] = {
        **envelopes,
        "decision_scope": "joint pass/abstain only; no risk interval and no ratio interval",
        "r_star": float(_R_STAR_EXACT),
        "block_ids": ids_raw.tolist(),
        "alpha_total": alpha,
        "alpha_reference": alpha_ref,
        "alpha_markov_stationary": alpha_markov if alpha_markov > 0.0 else None,
        "alpha_path_tv": tv,
        "alpha_ledger": {
            "reference_set_miss": alpha_ref,
            "stationary_markov_iut": max(0.0, alpha_markov),
            "path_tv_once": tv,
            "total": alpha_ref + max(0.0, alpha_markov) + tv,
            "IUT_comparator_multiplicity_division": 1,
        },
        "gamma_ps_lower_assumed": gamma_ps_lower,
        "burn_in_blocks_excluded_from_scored_denominator": burn_in_blocks,
        "epsilon_num": epsilon,
        "receipt_sha256": receipt_fields,
        "missing_or_malformed_receipts": missing_receipts,
        "reference_independence_and_coverage_are_caller_assertions": True,
        "assumptions": [
            "each q_snapshot row is one planned paired macroblock shared by all three arms and four times",
            "the candidate-blind reference receipt supplies a joint positive f0(t) confidence set with miss probability at most alpha_reference",
            "any reference-model discrepancy envelope is included in the outward f0 scale bounds",
            "q(f0) is the frozen score-map rescaling q(f0_hat)*f0_hat/f0; amplitude and numerator fits are not refit over F0",
            "the reference chain and the scored macroblock chain are independent",
            "gamma_ps_lower and path-level TV receipts apply to the frozen paired macroblock score chain after upstream burn-in exclusion",
            "epsilon_num uniformly bounds each arm's score evaluation error over every f0 value in the supplied box",
            "all three arm choices and the bounded score map are frozen before the scored chain",
        ],
        "certified": False,
        "physical_score": None,
        "ratio_interval": None,
        "data_access": "caller-supplied q, scale bounds, and receipts only; reads no files",
    }
    if missing_receipts:
        return {
            **common,
            "status": "ABSTAIN_MISSING_OR_MALFORMED_RECEIPT",
            "decision_denominators": {"planned_components": 3, "evaluated_components": 0, "abstained": 3},
        }
    if gamma_ps_lower is None:
        return {
            **common,
            "status": "ABSTAIN_MISSING_BLOCK_CHAIN_GAP_RECEIPT",
            "decision_denominators": {"planned_components": 3, "evaluated_components": 0, "abstained": 3},
        }
    gamma = as_finite_real(gamma_ps_lower, name="gamma_ps_lower")
    if not 0.0 < gamma <= 1.0:
        raise ValueError("gamma_ps_lower must lie in (0, 1]")
    if alpha_markov <= 0.0:
        return {
            **common,
            "status": "ABSTAIN_REFERENCE_TV_EXHAUSTS_ALPHA",
            "decision_denominators": {"planned_components": 3, "evaluated_components": 0, "abstained": 3},
        }

    support_lower = float(envelopes["contrast_support_lower_outward"])
    radius = markov_bernstein_radius(
        blocks=n,
        gamma_ps_lower=gamma,
        alpha=alpha_markov,
        lower=support_lower,
        upper=1.0,
    )
    numeric_margin = _contrast_roundoff_margin(n, radius)
    score_error_fraction = (1 + _R_STAR_EXACT) * _as_fraction(float(epsilon))
    score_error_margin = _directed_float(score_error_fraction, direction="up")
    contrast_tests: dict[str, Any] = {}
    shared_envelopes = reference_box_shared_mean_envelopes(
        q_snapshot, f0_scale_bounds=f0_scale_bounds,
        arm_failure_mask=arm_failure_mask,
    )
    shared_envelopes["blockwise_contrast_lower_for_audit"] = envelopes[
        "empirical_contrast_lower"
    ]
    exact_by_arm = shared_envelopes["shared_reference_contrast_lower"]
    for arm in (ARMS[1], ARMS[2]):
        mean_lower = float(exact_by_arm[arm])
        lower_fraction = (
            _as_fraction(mean_lower)
            - _as_fraction(float(radius))
            - _as_fraction(float(score_error_margin))
            - _as_fraction(float(numeric_margin))
        )
        lower_bound = _directed_float(lower_fraction, direction="down")
        contrast_tests[arm] = {
            "sample_mean_blockwise_lower_envelope": envelopes[
                "empirical_contrast_lower"
            ][arm],
            "sample_mean_shared_reference_lower_envelope": mean_lower,
            "support": [support_lower, 1.0],
            "stationary_alpha_for_fixed_null_component": alpha_markov,
            "family_size_for_fixed_null_component": 1,
            "radius": radius,
            "score_error_margin_(1+r_star)*epsilon_num": score_error_margin,
            "float64_radius_and_reduction_margin": numeric_margin,
            "lower_bound": lower_bound,
            "pass": lower_bound > 0.0,
        }

    # Compare exact downward envelopes to the exact binary64 epsilon receipt.
    q, bounds, failures = _validate_inputs(
        q_snapshot, f0_scale_bounds, arm_failure_mask,
    )
    w_exact, _ = _blockwise_exact_envelopes(q, bounds, failures)
    epsilon_fraction = _as_fraction(float(epsilon))
    witness_rows = [i for i, value in enumerate(w_exact) if value > epsilon_fraction]
    positive_witness = bool(witness_rows)
    joint_pass = positive_witness and all(
        result["pass"] for result in contrast_tests.values()
    )
    common.update({
        "decision_envelope_scope": shared_envelopes["envelope_scope"],
        "shared_reference_envelopes": shared_envelopes,
        "status": "CONDITIONAL_F0_ROBUST_IUT_PASS" if joint_pass
        else "CONDITIONAL_F0_ROBUST_IUT_ABSTAIN",
        "markov_radius": radius,
        "float64_margin": numeric_margin,
        "score_error_margin": score_error_margin,
        "positive_denominator_witness": {
            "observed_for_every_reference_in_box": positive_witness,
            "epsilon_num": epsilon,
            "witness_block_ids": [int(ids_raw[i]) for i in witness_rows],
            "interpretation": "one block has worst-case Trainable-W score above the deterministic score-error cap",
        },
        "contrast_tests": contrast_tests,
        "iut_multiplicity_rule": "same alpha_markov applies to each fixed null component; any false component controls joint false release, so no Bonferroni division by two contrasts",
        "false_joint_release_bound_if_receipts_hold": min(1.0, alpha_ref + alpha_markov + tv),
        "decision_denominators": {
            "planned_components": 3,
            "evaluated_components": 3,
            "positive_denominator_witness": int(positive_witness),
            "contrast_components_passed": int(sum(x["pass"] for x in contrast_tests.values())),
            "joint_released": int(joint_pass),
            "abstained": int(not joint_pass),
        },
    })
    return common


def reference_union_robust_iut_decision(
    q_snapshot: object,
    *,
    f0_scale_boxes_by_id: object,
    block_ids: object,
    f0_confidence_set_receipt_sha256: str | None,
    reference_score_independence_receipt_sha256: str | None,
    numerical_error_receipt_sha256: str | None,
    alpha_reference: float = ALPHA_REFERENCE_DEFAULT,
    gamma_ps_lower: float | None,
    tv_bound_after_burn_in: float,
    burn_in_blocks: int,
    epsilon_num: float,
    alpha_total: float = 0.05,
    arm_failure_mask: object | None = None,
) -> dict[str, Any]:
    """Apply one fixed-null IUT to a reviewed finite union of F0 boxes.

    The box union is part of the independently reviewed candidate-blind
    reference receipt. Each box yields a deterministic empirical lower
    envelope; their minimum is taken before the single fixed-null Markov
    radius is applied. Conditional on the reference data, the true F0 is
    fixed and lies in at least one box, so a positive minimum implies a
    positive empirical contrast at that fixed true F0. No alpha is spent per
    box. For the denominator, each box must have at least one planned block
    whose outward lower risk bound exceeds the numerical-error cap uniformly
    over that whole box. The witness block may differ between boxes: conditional
    on the independent reference set, the true f0 is fixed in at least one
    covered box, and that box's own witness supplies the fixed-null
    contradiction. This helper validates structure and arithmetic only; it
    cannot prove the union covers the physical reference.
    """
    if not isinstance(f0_scale_boxes_by_id, (list, tuple)) or not f0_scale_boxes_by_id:
        raise ValueError("f0_scale_boxes_by_id must be a nonempty sequence")
    box_ids: list[str] = []
    bounds_by_id: list[object] = []
    for item in f0_scale_boxes_by_id:
        if not isinstance(item, dict) or set(item) != {"box_id", "bounds_by_time"}:
            raise ValueError("each F0 union box needs exactly box_id and bounds_by_time")
        box_id = item["box_id"]
        if not isinstance(box_id, str) or not box_id.strip():
            raise ValueError("F0 union box IDs must be nonempty strings")
        box_ids.append(box_id)
        bounds_by_id.append(item["bounds_by_time"])
    if len(set(box_ids)) != len(box_ids):
        raise ValueError("F0 union box IDs must be unique")

    decisions = [
        reference_robust_iut_decision(
            q_snapshot,
            f0_scale_bounds=bounds,
            block_ids=block_ids,
            f0_confidence_set_receipt_sha256=f0_confidence_set_receipt_sha256,
            reference_score_independence_receipt_sha256=(
                reference_score_independence_receipt_sha256
            ),
            numerical_error_receipt_sha256=numerical_error_receipt_sha256,
            alpha_reference=alpha_reference,
            gamma_ps_lower=gamma_ps_lower,
            tv_bound_after_burn_in=tv_bound_after_burn_in,
            burn_in_blocks=burn_in_blocks,
            epsilon_num=epsilon_num,
            alpha_total=alpha_total,
            arm_failure_mask=arm_failure_mask,
        )
        for bounds in bounds_by_id
    ]
    if any(decision.get("status") != "CONDITIONAL_F0_ROBUST_IUT_PASS"
           and decision.get("status") != "CONDITIONAL_F0_ROBUST_IUT_ABSTAIN"
           for decision in decisions):
        return {
            **decisions[0],
            "status": "ABSTAIN_INVALID_UNION_BOX_DECISION",
            "reference_union_box_ids": box_ids,
            "reference_union_box_count": len(box_ids),
            "boxwise_decisions": decisions,
            "decision_denominators": {
                "planned_components": 3, "evaluated_components": 0, "abstained": 3,
            },
        }

    arm_names = tuple(decisions[0]["contrast_tests"])
    if any(tuple(decision["contrast_tests"]) != arm_names for decision in decisions):
        raise ValueError("F0 union boxes produced inconsistent comparator sets")
    contrast_tests = {}
    for arm in arm_names:
        rows = [decision["contrast_tests"][arm] for decision in decisions]
        lower_bound = min(float(row["lower_bound"]) for row in rows)
        blockwise_lower = min(
            float(row["sample_mean_blockwise_lower_envelope"]) for row in rows
        )
        sample_lower = min(
            float(row["sample_mean_shared_reference_lower_envelope"]) for row in rows
        )
        contrast_tests[arm] = {
            **rows[0],
            "sample_mean_blockwise_lower_envelope": blockwise_lower,
            "sample_mean_shared_reference_lower_envelope": sample_lower,
            "lower_bound": lower_bound,
            "pass": lower_bound > 0.0,
        }

    witness_sets_by_box = {
        box_id: sorted(set(decision["positive_denominator_witness"]["witness_block_ids"]))
        for box_id, decision in zip(box_ids, decisions)
    }
    witness_sets = [set(ids) for ids in witness_sets_by_box.values()]
    common_witness_ids = sorted(set.intersection(*witness_sets))
    witness_ids_by_box = {
        box_id: ids for box_id, ids in witness_sets_by_box.items()
    }
    witness_ids = sorted(set.union(*witness_sets))
    positive_witness = bool(witness_sets) and all(witness_sets)
    joint_pass = positive_witness and all(row["pass"] for row in contrast_tests.values())

    # Keep the aggregate result separate from its per-box audit rows. Mutating
    # decisions[0] here would make boxwise_decisions[0] point back to the
    # aggregate, creating a recursive object that cannot be serialized.
    first = dict(decisions[0])
    first.pop("f0_scale_bounds_by_time", None)
    boxwise_envelopes = [
        decision["shared_reference_envelopes"] for decision in decisions
    ]
    union_blockwise_trainable = np.min(np.asarray([
        decision["blockwise_trainable_risk_lower"] for decision in decisions
    ], dtype=np.float64), axis=0).tolist()
    union_blockwise_contrasts = {
        arm: np.min(np.asarray([
            decision["blockwise_contrast_lower"][arm] for decision in decisions
        ], dtype=np.float64), axis=0).tolist()
        for arm in arm_names
    }
    union_empirical_contrasts = {
        arm: min(decision["empirical_contrast_lower"][arm] for decision in decisions)
        for arm in arm_names
    }
    shared_contrasts = {
        arm: min(
            item["shared_reference_contrast_lower"][arm]
            for item in boxwise_envelopes
        )
        for arm in arm_names
    }
    shared_trainable = min(
        item["shared_reference_trainable_risk_lower"] for item in boxwise_envelopes
    )
    union_envelopes = {
        "schema": "optimize-d06-reference-f0-union-envelope-v1",
        "envelope_scope": "minimum over a finite union of positive outer product boxes",
        "box_count": len(decisions),
        "box_ids": box_ids,
        "boxwise_shared_reference_envelopes": boxwise_envelopes,
        "shared_reference_trainable_risk_lower": shared_trainable,
        "shared_reference_contrast_lower": shared_contrasts,
        "union_blockwise_trainable_risk_lower": union_blockwise_trainable,
        "union_blockwise_contrast_lower": union_blockwise_contrasts,
        "box_cover_is_reviewed_receipt_claim": True,
        "certified": False,
        "physical_score": None,
    }
    first.update({
        "estimand": "finite-union worst-case bounded block risk with one shared F0 per aggregate",
        "f0_box_geometry": "finite union of positive outer product boxes",
        "decision_envelope_scope": union_envelopes["envelope_scope"],
        "shared_reference_envelopes": union_envelopes,
        "empirical_trainable_risk_lower": min(
            decision["empirical_trainable_risk_lower"] for decision in decisions
        ),
        "blockwise_trainable_risk_lower": union_blockwise_trainable,
        "blockwise_contrast_lower": union_blockwise_contrasts,
        "empirical_contrast_lower": union_empirical_contrasts,
        "reference_union_box_ids": box_ids,
        "reference_union_box_count": len(decisions),
        "union_inference_rule": (
            "take the deterministic minimum of empirical envelopes across boxes, "
            "then apply one fixed-null Markov radius; no alpha per box"
        ),
        "contrast_tests": contrast_tests,
        "positive_denominator_witness": {
            "observed_for_every_reference_in_union": positive_witness,
            "epsilon_num": first["epsilon_num"],
            "witness_block_ids": witness_ids,
            "witness_block_ids_by_box": witness_ids_by_box,
            "common_witness_block_ids": common_witness_ids,
            "witness_identity_may_vary_by_box": True,
            "interpretation": (
                "each box has at least one planned block whose worst-case "
                "Trainable-W score exceeds the deterministic score-error cap "
                "uniformly over that box; the true f0 lies in at least one "
                "covered box, so that box supplies a fixed-null witness"
            ),
        },
        "status": "CONDITIONAL_F0_ROBUST_IUT_PASS" if joint_pass
        else "CONDITIONAL_F0_ROBUST_IUT_ABSTAIN",
        "false_joint_release_bound_if_receipts_hold": first[
            "false_joint_release_bound_if_receipts_hold"
        ],
        "boxwise_decisions": decisions,
        "decision_denominators": {
            "planned_components": 3,
            "evaluated_components": 3,
            "positive_denominator_witness": int(positive_witness),
            "contrast_components_passed": int(sum(row["pass"] for row in contrast_tests.values())),
            "joint_released": int(joint_pass),
            "abstained": int(not joint_pass),
        },
    })
    return first
