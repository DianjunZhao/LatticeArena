"""Conditional exact bounds from q-operand boxes to D06 bounded-score error."""
from __future__ import annotations

import hashlib
import json
import math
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


def _nonnegative_bound(value: object, *, name: str) -> tuple[float, Fraction]:
    raw = np.asarray(value)
    if raw.ndim != 0 or raw.dtype.kind != "f" or raw.dtype.itemsize > 8:
        raise ValueError(f"{name} must be a scalar binary16/32/64 upper bound")
    result = float(raw)
    if not math.isfinite(result) or result < 0.0:
        raise ValueError(f"{name} must be finite and nonnegative")
    return result, _fraction(result)


def derive_neumann_solution_error_bound(
    theta_upper: object,
    preconditioned_residual_norm_upper: object,
) -> dict[str, Any]:
    """Propagate a verified left-preconditioned residual bound to ``||x-xhat||``.

    The caller must independently establish ``||I-H D|| <= theta_upper < 1``
    and that the supplied ``||H(b-D xhat)||`` upper bound includes residual and
    arithmetic error, all in the same induced norm. This helper checks only
    the exact rational consequence of those premises.
    """
    theta_float, theta = _nonnegative_bound(theta_upper, name="theta_upper")
    residual_float, residual = _nonnegative_bound(
        preconditioned_residual_norm_upper,
        name="preconditioned_residual_norm_upper",
    )
    if theta >= 1:
        raise ValueError("theta_upper must be strictly less than one")
    exact = residual / (Fraction(1) - theta)
    try:
        outward = _float_outward(exact, upward=True)
    except ValueError:
        outward = None
    return {
        "schema": "optimize-d06-neumann-solution-error-v1",
        "status": "CONDITIONAL_SOLUTION_ERROR_BOUND_DERIVED" if outward is not None
                 else "ABSTAIN_SOLUTION_ERROR_BOUND_OUTSIDE_BINARY64",
        "norm_contract": "complex_euclidean_2",
        "theta_upper": theta_float,
        "preconditioned_residual_norm_upper": residual_float,
        "solution_error_norm_upper": outward,
        "solution_error_norm_upper_exact_fraction": f"{exact.numerator}/{exact.denominator}",
        "inputs_authenticated": False,
        "physical_score": None,
        "premises": [
            "the actual square system and left preconditioner share the declared induced norm",
            "theta_upper bounds ||I-H D|| and is strictly below one",
            "the residual is recomputed on the original system and ||H r|| includes arithmetic error",
        ],
    }


def derive_weighted_schur_contraction(
    absolute_entry_upper: object,
    left_weights: object,
    right_weights: object,
    row_factor_upper: object,
    column_factor_upper: object,
    theta_upper: object,
) -> dict[str, Any]:
    """Replay a weighted Schur certificate for a possibly non-Hermitian matrix.

    ``absolute_entry_upper`` must be an outward entrywise bound on
    ``abs(I - H @ D)`` for the same source snapshot. Positive vectors ``u,v``
    and nonnegative ``a,b`` must satisfy ``B v <= a u`` and ``B.T u <= b v``.
    Then ``||I-H D||_2 <= sqrt(a*b) <= theta < 1``. This helper replays the
    rational inequalities only; it does not authenticate the matrix or B.
    """
    raw = np.asarray(absolute_entry_upper)
    if raw.ndim != 2 or raw.shape[0] != raw.shape[1] or raw.shape[0] == 0:
        raise ValueError("absolute_entry_upper must be a nonempty square matrix")
    n = raw.shape[0]
    matrix = _float_array(raw, name="absolute_entry_upper", shape=(n, n))
    left = _float_array(left_weights, name="left_weights", shape=(n,))
    right = _float_array(right_weights, name="right_weights", shape=(n,))
    if np.any(matrix < 0.0) or np.any(left <= 0.0) or np.any(right <= 0.0):
        raise ValueError("entry bounds must be nonnegative and Schur weights strictly positive")
    a_float, a = _nonnegative_bound(row_factor_upper, name="row_factor_upper")
    b_float, b = _nonnegative_bound(column_factor_upper, name="column_factor_upper")
    theta_float, theta = _nonnegative_bound(theta_upper, name="theta_upper")
    if theta >= 1 or a * b > theta * theta:
        raise ValueError("weighted Schur factors do not prove a contraction below one")

    B = [[_fraction(matrix[i, j]) for j in range(n)] for i in range(n)]
    u = [_fraction(value) for value in left]
    v = [_fraction(value) for value in right]
    if any(sum(B[i][j] * v[j] for j in range(n)) > a * u[i] for i in range(n)):
        raise ValueError("weighted Schur row inequalities fail")
    if any(sum(B[i][j] * u[i] for i in range(n)) > b * v[j] for j in range(n)):
        raise ValueError("weighted Schur column inequalities fail")

    canonical = {
        "absolute_entry_upper": matrix.tolist(), "left_weights": left.tolist(),
        "right_weights": right.tolist(), "row_factor_upper": a_float,
        "column_factor_upper": b_float, "theta_upper": theta_float,
    }
    return {
        "schema": "optimize-d06-weighted-schur-contraction-v1",
        "status": "CONDITIONAL_WEIGHTED_SCHUR_CONTRACTION_DERIVED",
        "norm_contract": "induced_spectral_2",
        "row_factor_upper_exact": f"{a.numerator}/{a.denominator}",
        "column_factor_upper_exact": f"{b.numerator}/{b.denominator}",
        "factor_product_upper_exact": f"{(a * b).numerator}/{(a * b).denominator}",
        "operator_norm_upper_exact": f"{theta.numerator}/{theta.denominator}",
        "source_inputs_authenticated": False,
        "physical_score": None,
        "input_sha256": hashlib.sha256(
            json.dumps(canonical, sort_keys=True, separators=(",", ":")).encode()
        ).hexdigest(),
        "premises": [
            "absolute_entry_upper bounds abs(I-H D) for the actual same-source system",
            "left/right weights are strictly positive and all inequalities use exact stored binary64 values",
            "D, H, residual, layout, rounding and source hashes are authenticated separately",
        ],
    }


def derive_bilinear_form_error_bound(
    operator_norm_upper: object,
    xhat_norm_upper: object,
    yhat_norm_upper: object,
    x_error_norm_upper: object,
    y_error_norm_upper: object,
) -> dict[str, Any]:
    """Bound a bilinear-form error in Euclidean 2-norm and induced spectral norm.

    The vector bounds must be complex Euclidean norms and ``operator_norm_upper``
    must be the induced spectral 2-norm. An arbitrary common norm is not enough
    for the inner-product inequality used below.
    """
    named = {
        "operator_norm_upper": operator_norm_upper,
        "xhat_norm_upper": xhat_norm_upper,
        "yhat_norm_upper": yhat_norm_upper,
        "x_error_norm_upper": x_error_norm_upper,
        "y_error_norm_upper": y_error_norm_upper,
    }
    floats: dict[str, float] = {}
    exact: dict[str, Fraction] = {}
    for name, value in named.items():
        floats[name], exact[name] = _nonnegative_bound(value, name=name)
    gamma = exact["operator_norm_upper"]
    ex = exact["x_error_norm_upper"]
    ey = exact["y_error_norm_upper"]
    exact_error = gamma * (
        ex * exact["yhat_norm_upper"]
        + exact["xhat_norm_upper"] * ey
        + ex * ey
    )
    try:
        outward = _float_outward(exact_error, upward=True)
    except ValueError:
        outward = None
    return {
        "schema": "optimize-d06-bilinear-solution-error-v1",
        "status": "CONDITIONAL_BILINEAR_ERROR_BOUND_DERIVED" if outward is not None
                 else "ABSTAIN_BILINEAR_ERROR_BOUND_OUTSIDE_BINARY64",
        "norm_contract": "complex_euclidean_2; induced_spectral_2_for_operator",
        **floats,
        "bilinear_error_abs_upper": outward,
        "bilinear_error_abs_upper_exact_fraction": (
            f"{exact_error.numerator}/{exact_error.denominator}"
        ),
        "inputs_authenticated": False,
        "physical_score": None,
        "premises": [
            "xhat/yhat/error bounds use the complex Euclidean 2-norm and Gamma uses its induced spectral 2-norm",
            "xhat/yhat and their solution-error radii cover the same frozen contraction inputs",
            "operator_norm_upper bounds the exact contraction operator",
        ],
    }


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


def _checked_failure_mask(value: object | None, shape: tuple[int, ...]) -> np.ndarray:
    if value is None:
        return np.zeros(shape, dtype=bool)
    failures = np.asarray(value)
    if failures.dtype.kind != "b" or failures.shape != shape:
        raise ValueError(f"arm_failure_mask must be boolean with shape {shape}")
    return failures.copy()


def _input_digest(named_arrays: tuple[tuple[str, np.ndarray], ...], failures: np.ndarray) -> str:
    digest = hashlib.sha256()
    for name, value in named_arrays:
        array = np.ascontiguousarray(value)
        digest.update(name.encode("utf-8") + b"\0")
        digest.update(array.dtype.str.encode("ascii") + b"\0")
        digest.update(json.dumps(array.shape, separators=(",", ":")).encode("ascii") + b"\0")
        digest.update(array.tobytes())
    digest.update(b"arm_failure_mask\0")
    digest.update(np.ascontiguousarray(failures).tobytes())
    return digest.hexdigest()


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
    raw_q = np.asarray(nominal_q)
    if (raw_q.dtype.kind != "f" or raw_q.dtype.itemsize > 8 or raw_q.ndim != 3
            or raw_q.shape[0] < 1 or raw_q.shape[1:] != (3, 4)):
        raise ValueError("nominal_q must be binary floating data with shape (blocks,3,4)")
    raw_bounds = np.asarray(q_interval_bounds)
    if (raw_bounds.dtype.kind != "f" or raw_bounds.dtype.itemsize > 8
            or raw_bounds.shape != (*raw_q.shape, 2)):
        raise ValueError("q_interval_bounds must be binary floating data with shape (blocks,3,4,2)")
    failures = _checked_failure_mask(arm_failure_mask, (int(raw_q.shape[0]), len(ARMS)))
    complete_cells = np.broadcast_to(~failures[:, :, None], raw_q.shape)
    complete_bounds = np.broadcast_to(complete_cells[..., None], raw_bounds.shape)
    q = np.asarray(raw_q, dtype=np.float64).copy()
    bounds = np.asarray(raw_bounds, dtype=np.float64).copy()
    if not np.isfinite(q[complete_cells]).all() or not np.isfinite(bounds[complete_bounds]).all():
        raise ValueError("non-finite q or q interval values are allowed only for declared failed arms")
    if (np.any(bounds[..., 1][complete_cells] < bounds[..., 0][complete_cells])
            or np.any(q[complete_cells] < bounds[..., 0][complete_cells])
            or np.any(q[complete_cells] > bounds[..., 1][complete_cells])):
        raise ValueError("nominal_q lies outside its q interval")
    # Failed arms are represented by their fixed loss-one outcome; their
    # missing optimizer outputs and operand intervals do not enter arithmetic.
    q_failed = np.broadcast_to(failures[:, :, None], q.shape)
    q[q_failed] = 1.0
    bounds_failed = np.broadcast_to(q_failed[..., None], bounds.shape)
    bounds[bounds_failed] = 1.0
    n_blocks = int(q.shape[0])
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
        "masked_failed_arm_values": int(np.count_nonzero(q_failed)),
        "failure_mask_authenticated": False,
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
    raw_c = np.asarray(c_bounds)
    raw_a = np.asarray(a_bounds)
    raw_f0 = np.asarray(f0_bounds)
    raw_q = np.asarray(nominal_q)
    if (raw_c.dtype.kind != "f" or raw_c.dtype.itemsize > 8 or raw_c.ndim != 4
            or raw_c.shape[0] < 1 or raw_c.shape[1:] != (len(ARMS), len(TIMES), 2)):
        raise ValueError("c_bounds must have shape (blocks,3,4,2) and real binary floating values")
    if (raw_a.dtype.kind != "f" or raw_a.dtype.itemsize > 8 or raw_a.shape != raw_c.shape
            or raw_f0.dtype.kind != "f" or raw_f0.dtype.itemsize > 8 or raw_f0.shape != raw_c.shape):
        raise ValueError("a_bounds and f0_bounds must match c_bounds shape and use real binary floating values")
    if (raw_q.dtype.kind != "f" or raw_q.dtype.itemsize > 8
            or raw_q.shape != raw_c.shape[:-1]):
        raise ValueError("nominal_q must have shape (blocks,3,4) and real binary floating values")
    failures = _checked_failure_mask(arm_failure_mask, (int(raw_c.shape[0]), len(ARMS)))
    input_sha256 = _input_digest((
        ("c_bounds", raw_c), ("a_bounds", raw_a),
        ("f0_bounds", raw_f0), ("nominal_q", raw_q),
    ), failures)
    planned = int(raw_c.shape[0]) * len(ARMS)
    failed_count = int(np.count_nonzero(failures))
    c = np.asarray(raw_c, dtype=np.float64).copy()
    a = np.asarray(raw_a, dtype=np.float64).copy()
    f0 = np.asarray(raw_f0, dtype=np.float64).copy()
    q = np.asarray(raw_q, dtype=np.float64).copy()
    failed_operands = np.broadcast_to(failures[:, :, None, None], c.shape)
    failed_q = np.broadcast_to(failures[:, :, None], q.shape)
    # Placeholder values are used only to satisfy the complete-row array API;
    # the downstream failure mask replaces every such score with exactly one.
    c[failed_operands] = 1.0
    a[failed_operands] = 1.0
    f0[failed_operands] = 1.0
    q[failed_q] = 1.0
    q_result = derive_q_interval_bounds(
        c, a, f0, nominal_q=q,
    )
    if q_result["status"] != "OUTWARD_Q_INTERVALS_DERIVED":
        return {
            "schema": "optimize-d06-q-to-score-error-v1",
            "status": q_result["status"],
            "q_interval_derivation": q_result,
            "epsilon_num": None,
            "input_sha256": input_sha256,
            "input_sha256_semantics": "digest of caller-supplied arrays and failure mask; not a source-root or owner receipt",
            "masked_failed_arm_count": failed_count,
            "failure_mask_authenticated": False,
            "failure_mask_assumption": "the caller supplies only source-authenticated solver failures",
            "numeric_enclosure_denominator": {
                "planned_arm_block_scores": planned,
                "valid": failed_count,
                "failed_score_overrides": failed_count,
                "abstained": planned - failed_count,
            },
            "physical_score": None,
        }
    # The dense ratio helper saw harmless scratch values for failed rows. Do not
    # expose their synthetic q=1 result as an operand enclosure or provenance.
    masked_positions = [
        [block, arm]
        for block in range(failures.shape[0])
        for arm in range(failures.shape[1])
        if failures[block, arm]
    ]
    q_boxes = np.asarray(q_result["q_interval_bounds"], dtype=np.float64).copy()
    failed_q_cells = np.broadcast_to(failures[:, :, None], q_boxes.shape[:-1])
    q_boxes[np.broadcast_to(failed_q_cells[..., None], q_boxes.shape)] = np.nan
    q_result["q_interval_bounds"] = q_boxes
    q_result["input_sha256_semantics"] = "digest of sanitized scratch arrays passed to ratio helper; not source bytes"
    q_result["caller_input_sha256"] = input_sha256
    q_result["failure_mask_authenticated"] = False
    q_result["masked_failure_positions"] = masked_positions
    q_result["masked_failure_values_are_not_operand_enclosures"] = True
    for row in q_result["q_interval_exact_fractions"]:
        block, arm, _time = row["index"]
        if failures[block, arm]:
            row["q_lower_fraction"] = None
            row["q_upper_fraction"] = None
            row["observed_q_added_to_box"] = False
            row["masked_failure_override"] = True
    score_result = bound_bounded_score_roundoff(
        nominal_q, q_result["q_interval_bounds"],
        arm_failure_mask=failures,
    )
    return {
        "schema": "optimize-d06-q-to-score-error-v1",
        "status": "CONDITIONAL_Q_TO_SCORE_ERROR_BOUND_DERIVED",
        "q_interval_derivation": q_result,
        "score_error_bound": score_result,
        "epsilon_num": score_result["epsilon_num"],
        "input_sha256": input_sha256,
        "input_sha256_semantics": "digest of caller-supplied arrays and failure mask; not a source-root or owner receipt",
        "masked_failed_arm_count": failed_count,
        "failure_mask_authenticated": False,
        "failure_mask_assumption": "the caller supplies only source-authenticated solver failures",
        "numeric_enclosure_denominator": score_result["denominators"],
        "numeric_enclosure_provenance": {
            "input_endpoints": "exact values of the supplied binary16/32/64 arrays after exact widening to binary64",
            "ratio_extrema": "exact Fraction arithmetic on denominator and numerator box corners",
            "q_endpoints": "directed outward binary64 conversion of exact rational extrema",
            "score_map": "exact rational image of min((q-1)^2,1) over each outward q interval",
            "runtime_bytes_or_source_owner_authenticated": False,
        },
        "physical_score": None,
    }
