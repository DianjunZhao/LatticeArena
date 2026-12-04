"""Conditional exact bounds from q-operand boxes to D06 bounded-score error."""
from __future__ import annotations

import hashlib
import json
import math
from collections.abc import Mapping, Sequence
from fractions import Fraction
from typing import Any

import numpy as np

from .bounded_block_risk import ARMS, TIMES, bounded_block_scores


def _float_array(value: object, *, name: str, shape: tuple[int, ...] | None = None) -> np.ndarray:
    raw = np.asarray(value)
    if raw.dtype.kind != "f" or raw.dtype.itemsize > 8:
        raise ValueError(f"{name} must use binary16/32/64 real floating inputs")
    array = np.asarray(raw, dtype=np.float64)
    if (shape is not None and array.shape != shape) or not np.isfinite(array).all():
        raise ValueError(f"{name} must be finite with shape {shape or 'matching the other inputs'}")
    return array


def _fraction(value: float) -> Fraction:
    return Fraction.from_float(float(value))


def _float_outward(value: Fraction, *, upward: bool) -> float:
    try:
        rounded = float(value)
    except OverflowError as exc:
        raise ValueError("certified endpoint overflows binary64") from exc
    if not math.isfinite(rounded):
        raise ValueError("certified endpoint overflows binary64")
    represented = Fraction.from_float(rounded)
    if upward and represented < value:
        rounded = math.nextafter(rounded, math.inf)
    elif not upward and represented > value:
        rounded = math.nextafter(rounded, -math.inf)
    if not math.isfinite(rounded):
        raise ValueError("outward endpoint overflows binary64")
    return rounded


def _loss(value: Fraction) -> Fraction:
    return min((value - 1) ** 2, Fraction(1))


def _loss_interval(lower: Fraction, upper: Fraction) -> tuple[Fraction, Fraction]:
    if lower > upper:
        raise ValueError("q interval endpoints must be ordered")
    loss_lower = (
        Fraction(0) if lower <= 1 <= upper
        else min(_loss(lower), _loss(upper))
    )
    loss_upper = (
        Fraction(1) if lower <= 0 or upper >= 2
        else max(_loss(lower), _loss(upper))
    )
    return loss_lower, loss_upper


def derive_q_interval_bounds(
    c_bounds: object,
    a_bounds: object,
    f0_bounds: object,
    *,
    nominal_q: object | None = None,
) -> dict[str, Any]:
    """Enclose ``q=C/(A*f0)`` from finite operand boxes.

    Operand endpoints are interpreted as their exact stored binary64 values.
    The positive denominator box is mandatory. If A or f0 can cross zero,
    no q interval is emitted. Optional observed binary64 q values are unioned
    into the exact ratio box so score-evaluation error is covered as well.
    """
    c = _float_array(c_bounds, name="c_bounds")
    a = _float_array(a_bounds, name="a_bounds", shape=c.shape)
    f0 = _float_array(f0_bounds, name="f0_bounds", shape=c.shape)
    if c.ndim != 4 or c.shape[0] < 1 or c.shape[1:] != (len(ARMS), len(TIMES), 2):
        raise ValueError("operand boxes must have shape (blocks, 3 arms, 4 times, 2 endpoints)")
    if np.any(c[..., 1] < c[..., 0]) or np.any(a[..., 1] < a[..., 0]) or np.any(f0[..., 1] < f0[..., 0]):
        raise ValueError("operand boxes must have ordered endpoints")
    if np.any(a[..., 0] <= 0.0) or np.any(f0[..., 0] <= 0.0):
        return {
            "schema": "optimize-d06-q-to-score-error-v1",
            "status": "ABSTAIN_DENOMINATOR_BOX_NOT_STRICTLY_POSITIVE",
            "q_interval_bounds": None,
            "epsilon_num": None,
            "physical_score": None,
            "reason": "A and f0 interval lower endpoints must both be strictly positive",
        }

    nominal = None
    if nominal_q is not None:
        nominal = _float_array(nominal_q, name="nominal_q", shape=c.shape[:-1])
    q_intervals = np.empty((*c.shape[:-1], 2), dtype=np.float64)
    exact_rows: list[dict[str, Any]] = []
    for index in np.ndindex(c.shape[:-1]):
        c_lo, c_hi = map(_fraction, c[index])
        a_lo, a_hi = map(_fraction, a[index])
        f_lo, f_hi = map(_fraction, f0[index])
        denominator_lo, denominator_hi = a_lo * f_lo, a_hi * f_hi
        if denominator_lo <= 0 or denominator_hi < denominator_lo:
            raise ValueError("positive operand boxes did not produce a positive denominator interval")
        candidates = (
            c_lo / denominator_lo, c_lo / denominator_hi,
            c_hi / denominator_lo, c_hi / denominator_hi,
        )
        q_lo, q_hi = min(candidates), max(candidates)
        observed_added = False
        if nominal is not None:
            q_observed = _fraction(nominal[index])
            if q_observed < q_lo or q_observed > q_hi:
                q_lo, q_hi = min(q_lo, q_observed), max(q_hi, q_observed)
                observed_added = True
        q_intervals[index] = (
            _float_outward(q_lo, upward=False),
            _float_outward(q_hi, upward=True),
        )
        exact_rows.append({
            "index": list(index),
            "q_lower_fraction": f"{q_lo.numerator}/{q_lo.denominator}",
            "q_upper_fraction": f"{q_hi.numerator}/{q_hi.denominator}",
            "observed_q_added_to_box": observed_added,
        })
    canonical = {
        "c_bounds": c.tolist(), "a_bounds": a.tolist(), "f0_bounds": f0.tolist(),
        "nominal_q": None if nominal is None else nominal.tolist(),
    }
    input_sha256 = hashlib.sha256(
        json.dumps(canonical, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()
    return {
        "schema": "optimize-d06-q-to-score-error-v1",
        "status": "OUTWARD_Q_INTERVALS_DERIVED",
        "q_interval_bounds": q_intervals,
        "q_interval_exact_fractions": exact_rows,
        "input_sha256": input_sha256,
        "arithmetic": "exact Fraction products, quotients, corner extrema, and outward binary64 endpoints",
        "operand_enclosure_assumption": "the supplied C, A and f0 binary64 boxes enclose the exact scored operands",
        "input_bytes_authenticated": False,
        "epsilon_num": None,
        "physical_score": None,
    }


def bound_bounded_score_roundoff(
    nominal_q: object,
    q_interval_bounds: object,
    *,
    arm_failure_mask: object | None = None,
) -> dict[str, Any]:
    """Bound every computed block score against its exact q-box image.

    For each non-failed cell, the image of ``ell(q)=min((q-1)^2,1)`` is
    enclosed exactly with rational arithmetic, then averaged over four times.
    Comparing that interval with the actual binary64 ``bounded_block_scores``
    result yields a single absolute per-arm/per-block error cap ``epsilon_num``.
    The result is conditional on the q boxes enclosing the true operands.
    """
    q = np.asarray(nominal_q)
    if (q.dtype.kind != "f" or q.dtype.itemsize > 8 or q.ndim != 3
            or q.shape[0] < 1 or q.shape[1:] != (3, 4)):
        raise ValueError("nominal_q must be binary floating data with shape (blocks,3,4)")
    q = np.asarray(q, dtype=np.float64)
    bounds = _float_array(
        q_interval_bounds, name="q_interval_bounds", shape=(*q.shape, 2),
    )
    if not np.isfinite(q).all():
        raise ValueError("nominal_q must be finite")
    if np.any(bounds[..., 1] < bounds[..., 0]):
        raise ValueError("q_interval_bounds must have ordered endpoints")
    if np.any(q < bounds[..., 0]) or np.any(q > bounds[..., 1]):
        raise ValueError("nominal_q lies outside its q interval")
    n_blocks = int(q.shape[0])
    if arm_failure_mask is None:
        failures = np.zeros((n_blocks, len(ARMS)), dtype=bool)
    else:
        failures = np.asarray(arm_failure_mask)
        if failures.dtype.kind != "b" or failures.shape != (n_blocks, len(ARMS)):
            raise ValueError("arm_failure_mask must be boolean with shape (blocks,3)")
    nominal_scores = bounded_block_scores(q, arm_failure_mask=failures)
    score_rows: list[dict[str, Any]] = []
    max_error = Fraction(0)
    worst_index: tuple[int, int] | None = None
    max_lipschitz_plus_eval = Fraction(0)
    for block in range(n_blocks):
        for arm in range(len(ARMS)):
            if failures[block, arm]:
                score_lower = score_upper = Fraction(1)
                lipschitz_plus_eval = Fraction(0)
            else:
                loss_boxes = [
                    _loss_interval(_fraction(bounds[block, arm, time, 0]),
                                   _fraction(bounds[block, arm, time, 1]))
                    for time in range(len(TIMES))
                ]
                score_lower = sum(row[0] for row in loss_boxes) / len(TIMES)
                score_upper = sum(row[1] for row in loss_boxes) / len(TIMES)
                nominal_exact = sum(
                    (_loss(_fraction(q[block, arm, time])) for time in range(len(TIMES))),
                    Fraction(0),
                ) / len(TIMES)
                eval_error = abs(_fraction(float(nominal_scores[block, arm])) - nominal_exact)
                q_radius = sum((
                    max(
                        _fraction(q[block, arm, time]) - _fraction(bounds[block, arm, time, 0]),
                        _fraction(bounds[block, arm, time, 1]) - _fraction(q[block, arm, time]),
                    ) for time in range(len(TIMES))
                ), Fraction(0)) / 2
                lipschitz_plus_eval = q_radius + eval_error
            nominal_exact_stored = _fraction(float(nominal_scores[block, arm]))
            error = max(abs(nominal_exact_stored - score_lower),
                        abs(score_upper - nominal_exact_stored))
            if error > max_error:
                max_error = error
                worst_index = (block, arm)
            max_lipschitz_plus_eval = max(max_lipschitz_plus_eval, lipschitz_plus_eval)
            score_rows.append({
                "block_index": block,
                "arm": ARMS[arm],
                "failure_override": bool(failures[block, arm]),
                "exact_score_lower_fraction": f"{score_lower.numerator}/{score_lower.denominator}",
                "exact_score_upper_fraction": f"{score_upper.numerator}/{score_upper.denominator}",
                "computed_score_binary64": float(nominal_scores[block, arm]),
                "absolute_error_upper_fraction": f"{error.numerator}/{error.denominator}",
            })
    epsilon_upper = _float_outward(max_error, upward=True)
    lipschitz_upper = _float_outward(max_lipschitz_plus_eval, upward=True)
    if max_error > max_lipschitz_plus_eval:
        raise ArithmeticError("exact score enclosure exceeds the global 2-Lipschitz check")
    q_bytes = np.ascontiguousarray(q).tobytes()
    bounds_bytes = np.ascontiguousarray(bounds).tobytes()
    failure_bytes = np.ascontiguousarray(failures).tobytes()
    scores_bytes = np.ascontiguousarray(nominal_scores).tobytes()
    return {
        "schema": "optimize-d06-bounded-score-error-bound-v1",
        "status": "CONDITIONAL_SCORE_ERROR_BOUND_DERIVED",
        "epsilon_num": epsilon_upper,
        "epsilon_num_exact_fraction": f"{max_error.numerator}/{max_error.denominator}",
        "global_lipschitz_plus_evaluation_error_upper": lipschitz_upper,
        "worst_block_index": None if worst_index is None else worst_index[0],
        "worst_arm": None if worst_index is None else ARMS[worst_index[1]],
        "denominators": {
            "planned_arm_block_scores": n_blocks * len(ARMS),
            "valid": n_blocks * len(ARMS),
            "failed_score_overrides": int(np.count_nonzero(failures)),
            "abstained": 0,
        },
        "score_interval_rows": score_rows,
        "source_hashes": {
            "d06_numeric_error_bound.py": hashlib.sha256(
                __import__("pathlib").Path(__file__).read_bytes()
            ).hexdigest(),
            "bounded_block_risk.py": hashlib.sha256(
                __import__("pathlib").Path(__file__).with_name("bounded_block_risk.py").read_bytes()
            ).hexdigest(),
            "bounded_block_risk_iut.py": hashlib.sha256(
                __import__("pathlib").Path(__file__).with_name("bounded_block_risk_iut.py").read_bytes()
            ).hexdigest(),
            "risk_statistics.py": hashlib.sha256(
                __import__("pathlib").Path(__file__).with_name("risk_statistics.py").read_bytes()
            ).hexdigest(),
            "contract.py": hashlib.sha256(
                __import__("pathlib").Path(__file__).with_name("contract.py").read_bytes()
            ).hexdigest(),
        },
        "input_hashes": {
            "nominal_q": hashlib.sha256(q_bytes).hexdigest(),
            "q_interval_bounds": hashlib.sha256(bounds_bytes).hexdigest(),
            "failure_mask": hashlib.sha256(failure_bytes).hexdigest(),
            "computed_scores": hashlib.sha256(scores_bytes).hexdigest(),
        },
        "q_interval_enclosure_verified": False,
        "input_bytes_authenticated": False,
        "physical_score": None,
        "premises": [
            "every true C/(A*f0) lies within its supplied outward q interval",
            "the nominal q matrix is the exact matrix passed to the fixed bounded_block_scores function",
            "per-arm algorithm failures are scored as exactly 1 and remain in the planned denominator",
            "the interval endpoints are exact stored binary64 dyadic inputs",
        ],
    }


def build_q_to_score_error_bound(
    c_bounds: object,
    a_bounds: object,
    f0_bounds: object,
    nominal_q: object,
    *,
    arm_failure_mask: object | None = None,
) -> dict[str, Any]:
    """Compose operand ratio enclosures and exact bounded-score error bound."""
    q_result = derive_q_interval_bounds(
        c_bounds, a_bounds, f0_bounds, nominal_q=nominal_q,
    )
    if q_result["status"] != "OUTWARD_Q_INTERVALS_DERIVED":
        return {
            "schema": "optimize-d06-q-to-score-error-v1",
            "status": q_result["status"],
            "q_interval_derivation": q_result,
            "epsilon_num": None,
            "physical_score": None,
        }
    score_result = bound_bounded_score_roundoff(
        nominal_q, q_result["q_interval_bounds"],
        arm_failure_mask=arm_failure_mask,
    )
    return {
        "schema": "optimize-d06-q-to-score-error-v1",
        "status": "CONDITIONAL_Q_TO_SCORE_ERROR_BOUND_DERIVED",
        "q_interval_derivation": q_result,
        "score_error_bound": score_result,
        "epsilon_num": score_result["epsilon_num"],
        "physical_score": None,
    }


def build_failure_aware_score_interval_rows(
    planned_keys: Sequence[Mapping[str, Any]],
    result_rows: Sequence[Mapping[str, Any]],
    *,
    verified_failure_event_hashes: Mapping[tuple[Any, Any, Any, str], str] | None = None,
) -> dict[str, Any]:
    """Build structural score rows; the caller must authenticate source/events."""
    fields = ("snapshot", "split", "block_id", "arm")
    operand_names = ("c_bounds", "a_bounds", "f0_bounds", "nominal_q")

    def key(row: Mapping[str, Any]) -> tuple[Any, ...]:
        value = tuple(row[name] for name in fields)
        snapshot, split, block_id, arm = value
        if (not snapshot or not split or not isinstance(snapshot, str)
                or not isinstance(split, str) or isinstance(block_id, bool)
                or not isinstance(block_id, (str, int)) or arm not in ARMS):
            raise ValueError("invalid planned/result key")
        return value

    n_planned = len(planned_keys)

    def abstain(status: str, reason: str, complete: int = 0, failed: int = 0) -> dict[str, Any]:
        return {
            "schema": "optimize-d06-failure-aware-score-intervals-v1",
            "status": status,
            "reason": reason,
            "denominators": {
                "planned_arm_block_scores": n_planned,
                "complete": complete,
                "failed_score_overrides": failed,
                "missing_or_invalid": n_planned - complete - failed,
                "abstained": n_planned,
            },
            "score_interval_rows": None,
            "input_bytes_authenticated": False,
            "failure_events_authenticated": False,
            "physical_score": None,
        }

    if not planned_keys:
        raise ValueError("planned_keys and result_rows must be nonempty row sequences")
    try:
        plan = [key(row) for row in planned_keys]
    except (KeyError, TypeError, ValueError) as exc:
        return abstain("ABSTAIN_INVALID_PLAN_KEY", str(exc))
    blocks = list(dict.fromkeys(item[2] for item in plan))
    expected = [(plan[0][0], plan[0][1], block, arm) for block in blocks for arm in ARMS]
    if len(blocks) < 2 or plan != expected:
        return abstain("ABSTAIN_INVALID_PLAN_ORDER", "expected ordered block × arm keys")

    failure_hashes = dict(verified_failure_event_hashes or {})
    if any(
        k not in plan or not isinstance(v, str) or len(v) != 64
        or any(ch not in "0123456789abcdefABCDEF" for ch in v)
        for k, v in failure_hashes.items()
    ):
        return abstain("ABSTAIN_INVALID_FAILURE_EVENT_HASH", "failure hashes must match planned keys")

    by_key: dict[tuple[Any, ...], Mapping[str, Any]] = {}
    try:
        for row in result_rows:
            k = key(row)
            if k in by_key:
                return abstain("ABSTAIN_DUPLICATE_RESULT_KEY", "duplicate result key")
            by_key[k] = row
    except (KeyError, TypeError, ValueError) as exc:
        return abstain("ABSTAIN_INVALID_RESULT_KEY", str(exc))
    if set(by_key) != set(plan):
        return abstain("ABSTAIN_RESULT_KEYS_NOT_EXACT", "results must match the planned keys exactly")

    rows: list[dict[str, Any]] = []
    n_complete = 0
    n_failed = 0
    for index, k in enumerate(plan):
        item = by_key[k]
        status = item.get("status")
        if status == "AUTHENTICATED_SOLVER_FAILURE":
            digest = failure_hashes.get(k)
            if digest is None or item.get("failure_event_sha256") != digest:
                return abstain("ABSTAIN_FAILURE_EVENT_NOT_VERIFIED", "failure key/hash mismatch", n_complete, n_failed)
            if any(name in item for name in operand_names):
                return abstain("ABSTAIN_FAILURE_ROW_HAS_OPERANDS", "failure rows must omit operands", n_complete, n_failed)
            low = high = Fraction(1)
            n_failed += 1
        elif status == "COMPLETE":
            if k in failure_hashes or item.get("failure_event_sha256") is not None:
                return abstain("ABSTAIN_SUCCESS_FAILURE_RECEIPT_CONFLICT", "success row conflicts with failure receipt", n_complete, n_failed)
            try:
                boxes = [
                    _float_array(item.get(name), name=name, shape=shape)
                    for name, shape in (("c_bounds", (4, 2)), ("a_bounds", (4, 2)),
                                        ("f0_bounds", (4, 2)), ("nominal_q", (4,)))
                ]
                c, a, f0, nominal = boxes
                if any(np.any(box[:, 1] < box[:, 0]) for box in (c, a, f0)):
                    raise ValueError("operand endpoints must be ordered")
                if np.any(a[:, 0] <= 0) or np.any(f0[:, 0] <= 0):
                    return abstain("ABSTAIN_NONPOSITIVE_DENOMINATOR", "A/f0 lower endpoint must be positive", n_complete, n_failed)
                losses = []
                for t in range(4):
                    c0, c1 = map(_fraction, c[t])
                    a0, a1 = map(_fraction, a[t])
                    f0_lo, f0_hi = map(_fraction, f0[t])
                    den0, den1 = a0 * f0_lo, a1 * f0_hi
                    q = (c0 / den0, c0 / den1, c1 / den0, c1 / den1, _fraction(nominal[t]))
                    losses.append(_loss_interval(min(q), max(q)))
                low = sum((x[0] for x in losses), Fraction()) / 4
                high = sum((x[1] for x in losses), Fraction()) / 4
            except (TypeError, ValueError, OverflowError) as exc:
                return abstain("ABSTAIN_INVALID_OPERAND_BOX", str(exc), n_complete, n_failed)
            n_complete += 1
        else:
            return abstain("ABSTAIN_UNRECOGNIZED_RESULT_STATUS", "expected COMPLETE or solver failure", n_complete, n_failed)

        row = {
            "block_index": index // len(ARMS), "block_id": k[2],
            "snapshot": k[0], "split": k[1], "arm": k[3],
            "failure_override": status == "AUTHENTICATED_SOLVER_FAILURE",
            "exact_score_lower_fraction": f"{low.numerator}/{low.denominator}",
            "exact_score_upper_fraction": f"{high.numerator}/{high.denominator}",
        }
        if row["failure_override"]:
            row["failure_event_sha256"] = failure_hashes[k]
        rows.append(row)

    return {
        "schema": "optimize-d06-failure-aware-score-intervals-v1",
        "status": "CONDITIONAL_SCORE_INTERVAL_ROWS_DERIVED",
        "denominators": {
            "planned_arm_block_scores": n_planned,
            "complete": n_complete,
            "failed_score_overrides": n_failed,
            "missing_or_invalid": 0,
            "abstained": 0,
        },
        "score_interval_rows": rows,
        "provenance_status": "STRUCTURAL_JOIN_ONLY_CALLER_MUST_AUTHENTICATE_SOURCE_AND_FAILURE_EVENTS",
        "input_bytes_authenticated": False,
        "failure_events_authenticated": False,
        "physical_score": None,
    }
