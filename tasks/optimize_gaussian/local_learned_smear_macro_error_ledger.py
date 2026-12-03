"""Non-overlapping, named-RHS macro-stage error ledger for D11 CPU probes."""
from __future__ import annotations

import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .local_learned_smear_same_y_diagnostic import (
    _bernstein_power_coefficients,
    _lower_sqrt_control,
    _neumann_power_coefficients,
)
from .local_learned_smear_same_y_full_diagnostic import (
    LENGTH,
    NCOLOR,
    _identity_sparse,
    _sparse_add,
    _sparse_matmul,
    _sparse_poly,
    _sparse_right_diag,
    _sparse_scale,
    _exact_g2,
    _exact_identity_y,
    _exact_polynomial_smear,
    _matrix_free_y,
    _method,
    _run_matrix_free,
)
from .local_learned_smear_fixed_neumann import apply_sqrt_u_fixed_neumann
from .local_learned_smear_odd_factorization import (
    apply_sqrt_u_bernstein_clenshaw,
)
from .local_learned_smear_subnormal_domain_diagnostic import _identity_fixture


ROOT = Path(__file__).resolve().parents[2]
TASK_DIR = Path(__file__).resolve().parent
DEFAULT_OUT = TASK_DIR / "local_learned_smear_macro_error_ledger_20261203_v1"
NORMAL_SEED = 20261203
METHODS = ("fixed_neumann", "bernstein_clenshaw")
SOURCE_PATHS = (
    "tasks/optimize_gaussian/local_learned_smear_macro_error_ledger.py",
    "tasks/optimize_gaussian/local_learned_smear_subnormal_domain_diagnostic.py",
    "tasks/optimize_gaussian/local_learned_smear_same_y_full_diagnostic.py",
    "tasks/optimize_gaussian/local_learned_smear_same_y_diagnostic.py",
    "tasks/optimize_gaussian/local_learned_smear_fixed_neumann.py",
    "tasks/optimize_gaussian/local_learned_smear_odd_factorization.py",
    "tasks/optimize_gaussian/local_learned_smear_clenshaw.py",
    "tasks/optimize_gaussian/kernels.py",
    "tests/test_optimize_local_learned_smear_macro_error_ledger.py",
)

ExactVector = list[tuple[Fraction, Fraction]]
Sparse = list[dict[int, Fraction]]


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _canonical_sha256(value: object) -> str:
    encoded = json.dumps(value, sort_keys=True, separators=(",", ":")).encode()
    return hashlib.sha256(encoded).hexdigest()


def _qtext(value: Fraction) -> str:
    return f"{value.numerator}/{value.denominator}"


def _float_vector_hash(value: np.ndarray) -> str:
    return hashlib.sha256(np.ascontiguousarray(value).tobytes()).hexdigest()


def _sparse_sha256(matrix: Sparse) -> str:
    return _canonical_sha256([
        [[column, _qtext(weight)] for column, weight in sorted(row.items())]
        for row in matrix
    ])


def _exact_vector(value: np.ndarray) -> ExactVector:
    flat = np.asarray(value).reshape(-1)
    if not np.isfinite(flat).all():
        raise ValueError("named RHS stage contains a non-finite component")
    return [
        (Fraction.from_float(float(item.real)), Fraction.from_float(float(item.imag)))
        for item in flat
    ]


def _apply_sparse(matrix: Sparse, vector: ExactVector) -> ExactVector:
    if len(matrix) != len(vector):
        raise ValueError("exact matrix/vector dimensions disagree")
    result: ExactVector = []
    for row in matrix:
        real = Fraction(0)
        imag = Fraction(0)
        for column, weight in row.items():
            real += weight * vector[column][0]
            imag += weight * vector[column][1]
        result.append((real, imag))
    return result


def _vector_add(left: ExactVector, right: ExactVector) -> ExactVector:
    if len(left) != len(right):
        raise ValueError("exact vector dimensions disagree")
    return [(a[0] + b[0], a[1] + b[1]) for a, b in zip(left, right)]


def _vector_sub(left: ExactVector, right: ExactVector) -> ExactVector:
    if len(left) != len(right):
        raise ValueError("exact vector dimensions disagree")
    return [(a[0] - b[0], a[1] - b[1]) for a, b in zip(left, right)]


def _vector_norm_squared(vector: ExactVector) -> Fraction:
    return sum((real * real + imag * imag for real, imag in vector), Fraction(0))


def _sqrt_upper(value: Fraction, digits: int = 30) -> Fraction:
    if value < 0:
        raise ValueError("squared norm must be nonnegative")
    if value == 0:
        return Fraction(0)
    scale = 10**digits
    scaled_numerator = value.numerator * scale * scale
    root = math.isqrt(scaled_numerator // value.denominator)
    if root * root * value.denominator < scaled_numerator:
        root += 1
    return Fraction(root, scale)


def _normal_rhs() -> tuple[np.ndarray, dict[str, Any]]:
    rng = np.random.default_rng(NORMAL_SEED)
    value = rng.standard_normal((LENGTH**3 * NCOLOR, 1))
    value = value + 1j * rng.standard_normal((LENGTH**3 * NCOLOR, 1))
    value = (value / np.linalg.norm(value)).astype(np.complex128)
    contract = {
        "seed": NORMAL_SEED,
        "normalization": "binary64 Euclidean norm to one",
    }
    return value, contract


def _method_coefficients() -> dict[str, list[Fraction]]:
    bernstein_controls = [_lower_sqrt_control(index, 4) for index in range(5)]
    return {
        "fixed_neumann": _neumann_power_coefficients(iterations=4),
        "bernstein_clenshaw": _bernstein_power_coefficients(bernstein_controls),
    }


def _exact_p_branches(
    y: Sparse, controls: np.ndarray, root_coefficients: list[Fraction],
) -> dict[str, Sparse]:
    identity = _identity_sparse(len(y))
    one_minus_y = _sparse_add(identity, y, b=Fraction(-1))
    y2 = _sparse_matmul(y, y)
    a = _sparse_matmul(y, one_minus_y)
    u = _sparse_scale(a, Fraction(4))
    root = _sparse_poly(u, root_coefficients)
    diagonal = [
        [Fraction(str(item)) for item in np.repeat(controls[index].reshape(-1), NCOLOR)]
        for index in range(5)
    ]
    r0 = _sparse_matmul(one_minus_y, one_minus_y)
    k = _sparse_add(
        _sparse_matmul(_sparse_right_diag(one_minus_y, diagonal[1]), one_minus_y),
        _sparse_matmul(_sparse_right_diag(y, diagonal[3]), y),
    )
    r0_branch = _sparse_matmul(_sparse_right_diag(r0, diagonal[0]), r0)
    odd_branch = _sparse_matmul(_sparse_matmul(root, k), root)
    r2_branch = _sparse_scale(
        _sparse_matmul(_sparse_right_diag(a, diagonal[2]), a), Fraction(6),
    )
    r4_branch = _sparse_matmul(_sparse_right_diag(y2, diagonal[4]), y2)
    return {
        "R0_D0_R0": r0_branch,
        "odd_shared_root_QKQ": odd_branch,
        "R2_D2_R2": r2_branch,
        "R4_D4_R4": r4_branch,
    }


def _instrumented_p_branches(
    method: str, apply_y, value: np.ndarray, controls: np.ndarray,
) -> tuple[np.ndarray, dict[str, np.ndarray]]:
    """Mirror the current P call order and expose its four branch outputs."""
    def y_checked(argument: np.ndarray) -> np.ndarray:
        result = np.asarray(apply_y(argument))
        if result.shape != argument.shape or not np.isfinite(result).all():
            raise ValueError("apply_y must return finite values matching the input shape")
        return result

    def apply_one_minus_y(argument: np.ndarray) -> np.ndarray:
        return argument - y_checked(argument)

    def apply_r0(argument: np.ndarray) -> np.ndarray:
        return apply_one_minus_y(apply_one_minus_y(argument))

    def apply_r2(argument: np.ndarray) -> np.ndarray:
        return math.sqrt(6.0) * y_checked(apply_one_minus_y(argument))

    def apply_r4(argument: np.ndarray) -> np.ndarray:
        return y_checked(y_checked(argument))

    if method == "fixed_neumann":
        root_action = lambda argument: apply_sqrt_u_fixed_neumann(
            y_checked, argument, iterations=4,
        )
    elif method == "bernstein_clenshaw":
        root_action = lambda argument: apply_sqrt_u_bernstein_clenshaw(
            y_checked, argument, degree=4,
        )
    else:
        raise ValueError(f"unsupported P method: {method}")

    diagonal = [np.repeat(controls[index].reshape(-1), NCOLOR)
                for index in range(5)]
    if value.ndim == 2:
        diagonal = [item[:, None] for item in diagonal]

    branch_outputs: dict[str, np.ndarray] = {}
    result = np.zeros_like(value, dtype=np.result_type(value.dtype, np.complex128))
    for index, name, apply_r in (
        (0, "R0_D0_R0", apply_r0),
        (2, "R2_D2_R2", apply_r2),
        (4, "R4_D4_R4", apply_r4),
    ):
        right = apply_r(value)
        branch = apply_r(diagonal[index] * right)
        branch_outputs[name] = branch
        result += branch

    root_right = root_action(value)
    k_right = apply_one_minus_y(
        diagonal[1] * apply_one_minus_y(root_right)
    )
    y_root = y_checked(root_right)
    k_right += y_checked(diagonal[3] * y_root)
    branch_outputs["odd_shared_root_QKQ"] = root_action(k_right)
    result += branch_outputs["odd_shared_root_QKQ"]
    return result, branch_outputs


def evaluate_macro_error_ledger() -> dict[str, Any]:
    """Evaluate the exact vector identity for left-P-right runtime errors."""
    shape, links, coefficients, controls = _identity_fixture()
    value, rhs_contract = _normal_rhs()
    named_input_metadata = {
        "rhs_name": "normal_complex_multicomponent",
        "rhs_contract": rhs_contract,
        "dtype": str(value.dtype),
        "shape": list(value.shape),
        "layout": "flattened site-major then color; one RHS",
    }
    input_hash = hashlib.sha256(
        value.tobytes() + json.dumps(named_input_metadata, sort_keys=True,
                                     separators=(",", ":")).encode()
    ).hexdigest()
    controls_hash = hashlib.sha256(
        controls.tobytes() + json.dumps({
            "dtype": str(controls.dtype), "shape": list(controls.shape),
            "seed": 20261205, "D4": "identity",
        }, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()

    exact_y = _exact_identity_y(LENGTH, NCOLOR)
    exact_g2 = _exact_g2(exact_y)
    exact_y_hash = _sparse_sha256(exact_y)
    exact_g2_hash = _sparse_sha256(exact_g2)
    source_hashes = {path: _sha256(ROOT / path) for path in SOURCE_PATHS}
    coefficients_by_method = _method_coefficients()
    rows: list[dict[str, Any]] = []

    for method in METHODS:
        exact_p = _exact_polynomial_smear(
            exact_y, controls, coefficients_by_method[method],
        )
        exact_branches = _exact_p_branches(
            exact_y, controls, coefficients_by_method[method],
        )
        exact_branch_sum: Sparse = [{} for _ in exact_y]
        for exact_branch in exact_branches.values():
            exact_branch_sum = _sparse_add(exact_branch_sum, exact_branch)
        if exact_branch_sum != exact_p:
            raise ArithmeticError(f"{method}: exact P branch matrices do not sum to P")
        exact_p_hash = _sparse_sha256(exact_p)
        root_coefficients_hash = _canonical_sha256(
            [_qtext(item) for item in coefficients_by_method[method]],
        )
        operator_chain_hash = _canonical_sha256({
            "exact_y_sha256": exact_y_hash,
            "exact_g2_sha256": exact_g2_hash,
            "exact_p_sha256": exact_p_hash,
            "root_coefficients_sha256": root_coefficients_hash,
            "controls_sha256": controls_hash,
            "named_input_sha256": input_hash,
            "source_sha256": source_hashes,
            "layout": "flattened site-major then color; one complex128 RHS",
            "method": method,
        })
        calls = 0

        def counted_y(argument: np.ndarray) -> np.ndarray:
            nonlocal calls
            calls += 1
            return _matrix_free_y(argument, links, coefficients, shape)

        def apply_g(argument: np.ndarray) -> np.ndarray:
            return 0.4 * argument + 1.2 * counted_y(argument)

        def apply_g2(argument: np.ndarray) -> np.ndarray:
            return apply_g(apply_g(argument))

        left = apply_g2(value)
        middle = _method(method, counted_y, left, controls)
        final = apply_g2(middle)
        traced_calls = calls

        replay, replay_calls = _run_matrix_free(
            method, value, links, coefficients, shape, controls, full=True,
        )
        if not np.array_equal(final, replay):
            raise ArithmeticError(f"{method}: macro trace differs from production path")
        if traced_calls != 36 or replay_calls != 36:
            raise ArithmeticError(f"{method}: expected 36 Y calls, got {traced_calls}/{replay_calls}")

        branch_calls = 0

        def branch_counted_y(argument: np.ndarray) -> np.ndarray:
            nonlocal branch_calls
            branch_calls += 1
            return _matrix_free_y(argument, links, coefficients, shape)

        branch_replay, actual_branches = _instrumented_p_branches(
            method, branch_counted_y, left, controls,
        )
        if not np.array_equal(branch_replay, middle):
            raise ArithmeticError(f"{method}: instrumented P branches differ from production P")
        if branch_calls != 32:
            raise ArithmeticError(f"{method}: expected 32 P Y calls, got {branch_calls}")

        exact_input = _exact_vector(value)
        exact_left_runtime = _exact_vector(left)
        exact_middle_runtime = _exact_vector(middle)
        exact_final_runtime = _exact_vector(final)

        delta_left = _vector_sub(
            exact_left_runtime, _apply_sparse(exact_g2, exact_input),
        )
        delta_middle = _vector_sub(
            exact_middle_runtime, _apply_sparse(exact_p, exact_left_runtime),
        )
        exact_branch_residuals = {}
        actual_branch_sum: ExactVector = [(Fraction(0), Fraction(0))
                                          for _ in range(len(exact_middle_runtime))]
        for name, exact_branch in exact_branches.items():
            actual_branch = _exact_vector(actual_branches[name])
            actual_branch_sum = _vector_add(actual_branch_sum, actual_branch)
            exact_branch_residuals[name] = _vector_sub(
                actual_branch, _apply_sparse(exact_branch, exact_left_runtime),
            )
        branch_accumulation_residual = _vector_sub(
            exact_middle_runtime, actual_branch_sum,
        )
        branch_recomposed = branch_accumulation_residual
        for residual in exact_branch_residuals.values():
            branch_recomposed = _vector_add(branch_recomposed, residual)
        p_branch_remainder = _vector_sub(delta_middle, branch_recomposed)
        p_branch_identity_exact_zero = all(real == 0 and imag == 0
                                           for real, imag in p_branch_remainder)
        if not p_branch_identity_exact_zero:
            raise ArithmeticError(f"{method}: P branch residuals do not sum to macro delta_P")
        delta_right = _vector_sub(
            exact_final_runtime, _apply_sparse(exact_g2, exact_middle_runtime),
        )

        propagated_left = _apply_sparse(
            exact_g2, _apply_sparse(exact_p, delta_left),
        )
        propagated_middle = _apply_sparse(exact_g2, delta_middle)
        propagated_p_branch_rows = {}
        propagated_p_branch_sum: ExactVector = [
            (Fraction(0), Fraction(0)) for _ in range(len(propagated_middle))
        ]
        for name, residual in exact_branch_residuals.items():
            propagated = _apply_sparse(exact_g2, residual)
            propagated_p_branch_sum = _vector_add(propagated_p_branch_sum, propagated)
            propagated_p_branch_rows[name] = {
                "residual_norm_squared_exact": _qtext(_vector_norm_squared(residual)),
                "residual_l2_upper_exact": _qtext(_sqrt_upper(_vector_norm_squared(residual))),
                "residual_vector_sha256": _canonical_sha256([
                    [_qtext(real), _qtext(imag)] for real, imag in residual
                ]),
                "after_right_g2_norm_squared_exact": _qtext(
                    _vector_norm_squared(propagated),
                ),
                "after_right_g2_l2_upper_exact": _qtext(
                    _sqrt_upper(_vector_norm_squared(propagated)),
                ),
                "after_right_g2_vector_sha256": _canonical_sha256([
                    [_qtext(real), _qtext(imag)] for real, imag in propagated
                ]),
            }
        propagated_accumulation = _apply_sparse(exact_g2, branch_accumulation_residual)
        propagated_p_branch_sum = _vector_add(
            propagated_p_branch_sum, propagated_accumulation,
        )
        p_propagation_remainder = _vector_sub(
            propagated_middle, propagated_p_branch_sum,
        )
        p_after_g2_identity_exact_zero = all(real == 0 and imag == 0
                                             for real, imag in p_propagation_remainder)
        if not p_after_g2_identity_exact_zero:
            raise ArithmeticError(f"{method}: propagated P branch ledger does not close")
        branch_accumulation_squared = _vector_norm_squared(branch_accumulation_residual)
        branch_accumulation_propagated_squared = _vector_norm_squared(
            propagated_accumulation,
        )
        total_target = _apply_sparse(
            exact_g2,
            _apply_sparse(exact_p, _apply_sparse(exact_g2, exact_input)),
        )
        total_error = _vector_sub(exact_final_runtime, total_target)
        recomposed = _vector_add(
            _vector_add(propagated_left, propagated_middle), delta_right,
        )
        identity_remainder = _vector_sub(total_error, recomposed)
        omitted_right_remainder = _vector_sub(
            total_error, _vector_add(propagated_left, propagated_middle),
        )
        wrong_left_propagation = _apply_sparse(exact_g2, delta_left)
        wrong_left_remainder = _vector_sub(
            total_error,
            _vector_add(
                _vector_add(wrong_left_propagation, propagated_middle), delta_right,
            ),
        )
        identity_exact_zero = all(real == 0 and imag == 0
                                  for real, imag in identity_remainder)
        if not identity_exact_zero:
            raise ArithmeticError(f"{method}: exact macro-stage error identity failed")
        missing_right_squared = _vector_norm_squared(omitted_right_remainder)
        wrong_left_squared = _vector_norm_squared(wrong_left_remainder)
        if missing_right_squared == 0 or wrong_left_squared == 0:
            raise ArithmeticError(f"{method}: macro-stage negative control did not detect the error")

        named_vectors = {
            "delta_left_local": delta_left,
            "delta_middle_local": delta_middle,
            "delta_right_local": delta_right,
            "left_error_after_P_and_right_G2": propagated_left,
            "middle_error_after_right_G2": propagated_middle,
            "right_error": delta_right,
            "total_error": total_error,
            "identity_remainder": identity_remainder,
            "P_branch_accumulation_residual": branch_accumulation_residual,
            "P_branch_accumulation_after_right_G2": propagated_accumulation,
            "P_branch_recomposition_remainder": p_branch_remainder,
            "P_branch_after_G2_recomposition_remainder": p_propagation_remainder,
        }
        norm_rows = {}
        for name, vector in named_vectors.items():
            squared = _vector_norm_squared(vector)
            upper = _sqrt_upper(squared)
            norm_rows[name] = {
                "norm_squared_exact": _qtext(squared),
                "norm_l2_upper_exact": _qtext(upper),
                "norm_l2_upper_decimal": f"{float(upper):.17g}",
                "vector_sha256": _canonical_sha256([
                    [_qtext(real), _qtext(imag)] for real, imag in vector
                ]),
            }

        triangle_upper = sum((Fraction(norm_rows[name]["norm_l2_upper_exact"])
                              for name in (
                                  "left_error_after_P_and_right_G2",
                                  "middle_error_after_right_G2",
                                  "right_error",
                              )), Fraction(0))
        total_squared = _vector_norm_squared(total_error)
        if triangle_upper * triangle_upper < total_squared:
            raise ArithmeticError(f"{method}: triangle upper bound underestimates total error")

        rows.append({
            "method": method,
            "named_input_sha256": input_hash,
            "controls_sha256": controls_hash,
            "exact_polynomial_target_sha256": _canonical_sha256({
                "matrix_sha256": exact_p_hash,
            }),
            "exact_y_sha256": exact_y_hash,
            "exact_g2_sha256": exact_g2_hash,
            "root_coefficients_sha256": root_coefficients_hash,
            "operator_chain_sha256": operator_chain_hash,
            "stage_output_sha256": {
                "after_left_G2": _float_vector_hash(left),
                "after_P": _float_vector_hash(middle),
                "after_right_G2": _float_vector_hash(final),
            },
            "y_action_calls": traced_calls,
            "production_path_byte_equal": True,
            "macro_identity_exact_zero": identity_exact_zero,
            "p_branch_identity_exact_zero": p_branch_identity_exact_zero,
            "p_branch_after_right_g2_identity_exact_zero": p_after_g2_identity_exact_zero,
            "p_branch_y_action_calls": branch_calls,
            "p_branch_ledger": {
                "exact_branch_operator_sha256": {
                    name: _sparse_sha256(matrix)
                    for name, matrix in exact_branches.items()
                },
                "branch_residuals": propagated_p_branch_rows,
                "accumulation_residual_norm_squared_exact": _qtext(
                    branch_accumulation_squared,
                ),
                "accumulation_residual_l2_upper_exact": _qtext(
                    _sqrt_upper(branch_accumulation_squared),
                ),
                "accumulation_after_right_g2_norm_squared_exact": _qtext(
                    branch_accumulation_propagated_squared,
                ),
                "accumulation_after_right_g2_l2_upper_exact": _qtext(
                    _sqrt_upper(branch_accumulation_propagated_squared),
                ),
                "after_right_g2_total_p_residual_l2_upper_exact": _qtext(
                    _sqrt_upper(_vector_norm_squared(propagated_middle)),
                ),
                "after_right_g2_triangle_upper_exact": _qtext(sum((
                    Fraction(item["after_right_g2_l2_upper_exact"])
                    for item in propagated_p_branch_rows.values()
                ), Fraction(0)) + _sqrt_upper(branch_accumulation_propagated_squared)),
                "branch_sum_matches_macro_delta_p": p_branch_identity_exact_zero,
                "propagated_branch_sum_matches_macro_g2_delta_p": p_after_g2_identity_exact_zero,
            },
            "negative_controls": {
                "omitted_right_residual_remainder_squared_exact": _qtext(missing_right_squared),
                "omitted_right_detected": True,
                "wrong_left_propagation_remainder_squared_exact": _qtext(wrong_left_squared),
                "wrong_left_propagation_detected": True,
            },
            "norms": norm_rows,
            "triangle_upper_exact": _qtext(triangle_upper),
            "triangle_upper_decimal": f"{float(triangle_upper):.17g}",
            "total_error_l2_upper_exact": norm_rows["total_error"]["norm_l2_upper_exact"],
        })

    return {
        "schema": "d11-pointwise-macro-error-ledger-v1",
        "evidence_class": "deterministic CPU identity-link fixture; exact dyadic stage vectors and exact Fraction operators",
        "production_status": "NOT_READY/UNCERTIFIED",
        "physical_score": None,
        "fixture": {
            "shape_zyx": list(shape),
            "ncolor": NCOLOR,
            "dtype": str(value.dtype),
            "links": "identity SU(3); periodic",
            "operator": "canonical Y=(K+5I)/12 and G=2/5 I+6/5Y",
            "controls": "seeded nonconstant dyadic values in {0,1/4,1/2,3/4,1}; D4=I",
            "rhs_contract": rhs_contract,
            "named_input_metadata": named_input_metadata,
            "named_input_sha256": input_hash,
            "controls_sha256": controls_hash,
        },
        "macro_error_identity": {
            "left_stage_residual": "delta_L = G2_hat(x) - G2_exact(x)",
            "middle_stage_residual": "delta_P = P_hat(x_L_hat) - P_exact(x_L_hat)",
            "right_stage_residual": "delta_R = G2_hat(x_P_hat) - G2_exact(x_P_hat)",
            "exact_vector_identity": "final_hat - G2 P_exact G2 x = G2 P_exact delta_L + G2 delta_P + delta_R",
            "scope": "pointwise named RHS; exact Fraction target operators and exact dyadic binary64 outputs",
            "excluded": "within-branch root/Y/U/D_i/K arithmetic breakdown, outward GPU/MPI receipt, uniform operator-norm certificate, approximation bias, and physical risk",
        },
        "action_contract": {
            "P_y_actions": 32,
            "left_G2_y_actions": 2,
            "right_G2_y_actions": 2,
            "total_y_actions": 36,
            "rhs_count": 1,
            "diagnostic_replays_per_method_arm": {
                "full_matrix_free_byte_match": 36,
                "P_branch_instrumentation": 32,
                "excluded_from_production_path_count": True,
            },
        },
        "rows": rows,
        "planned_valid_failed_abstained": {
            "diagnostic_method_arms": {"planned": 2, "valid": 2, "failed": 0, "abstained": 0},
            "production_physics_arms": {"planned": 1, "valid": 0, "failed": 0, "abstained": 1},
        },
        "conclusion": {
            "verified": "The two method-specific macro error decompositions recombine to their exact Fraction-target end-to-end vector residual; their four P branch residuals plus P accumulation residual also close before and after right-G2 propagation; all instrumented outputs match the existing matrix-free paths byte-for-byte.",
            "inferred": "The macro ledger avoids double-counting nested Y/G residual views by assigning one residual at each sequential G2, P, and G2 boundary; the additional branch ledger decomposes P into four exact-target branch residuals plus one accumulation residual.",
            "not_established": "The internal root recurrence and individual Y/U/D_i/K operations remain grouped inside their branch residuals; no outward production residuals, GPU/MPI behavior, source-bound SU(3) input, trained-W, SLSQP comparison, bounded physical risk, or production score was evaluated.",
        },
        "source_sha256": source_hashes,
    }


def _plot(path: Path, summary: dict[str, Any]) -> None:
    rows = summary["rows"]
    labels = ["left error propagated", "P error propagated", "right error", "total residual"]
    keys = [
        "left_error_after_P_and_right_G2",
        "middle_error_after_right_G2",
        "right_error",
        "total_error",
    ]
    colors = ["#4778a8", "#d18f32", "#5b9a72", "#5d4a83"]
    x = np.arange(len(rows))
    width = 0.18
    fig, axes = plt.subplots(1, 2, figsize=(12.4, 4.8))
    fig.subplots_adjust(left=0.08, right=0.98, top=0.84, bottom=0.25, wspace=0.30)
    for offset, (key, label, color) in enumerate(zip(keys, labels, colors)):
        values = [float(Fraction(row["norms"][key]["norm_l2_upper_exact"]))
                  for row in rows]
        axes[0].bar(x + (offset - 1.5) * width, values, width,
                    label=label, color=color)
    axes[0].set_yscale("log")
    axes[0].set_ylim(8.0e-17, 1.0e-15)
    axes[0].set_xticks(x, ["fixed Neumann", "Bernstein d=4"])
    axes[0].set_ylabel("exact dyadic/Fraction L2 norm upper bound")
    axes[0].set_title("Non-overlapping propagated error vectors", fontsize=10)
    axes[0].grid(axis="y", alpha=0.25)
    axes[0].legend(frameon=False, fontsize=7, loc="upper right")

    totals = [float(Fraction(row["norms"]["total_error"]["norm_l2_upper_exact"]))
              for row in rows]
    triangles = [float(Fraction(row["triangle_upper_exact"])) for row in rows]
    bars = axes[1].bar(x - 0.18, totals, 0.36, color="#5d4a83",
                       label="end-to-end residual")
    axes[1].bar(x + 0.18, triangles, 0.36, color="#7aa6c2",
                label="sum of propagated-vector norms")
    for bar, value in zip(bars, totals):
        axes[1].text(bar.get_x() + bar.get_width() / 2, value * 1.08,
                     f"{value:.1e}", ha="center", va="bottom", fontsize=8)
    axes[1].set_yscale("log")
    axes[1].set_ylim(8.0e-17, 1.0e-15)
    axes[1].set_xticks(x, ["fixed Neumann", "Bernstein d=4"])
    axes[1].set_ylabel("L2 norm upper bound")
    axes[1].set_title("Exact vector sum vs triangle envelope", fontsize=10)
    axes[1].grid(axis="y", alpha=0.25)
    axes[1].legend(frameon=False, fontsize=8)
    fig.suptitle("D11 pointwise macro-stage residual ledger | 36 Y calls per arm", fontsize=12)
    fig.text(0.5, 0.06,
             "Normal complex RHS seed 20261203; identity-link 4³ lattice; no GPU or production data",
             ha="center", fontsize=8.5)
    fig.savefig(path, dpi=180)
    plt.close(fig)


def _plot_p_branches(path: Path, summary: dict[str, Any]) -> None:
    rows = summary["rows"]
    branches = (
        ("R0_D0_R0", "R0 D0 R0"),
        ("odd_shared_root_QKQ", "odd shared-root QKQ"),
        ("R2_D2_R2", "R2 D2 R2"),
        ("R4_D4_R4", "R4 D4 R4"),
    )
    methods = (("fixed_neumann", "fixed Neumann", "#4778a8"),
               ("bernstein_clenshaw", "Bernstein d=4", "#d18f32"))
    x = np.arange(len(branches) + 1)
    width = 0.34
    fig, axes = plt.subplots(1, 2, figsize=(13.0, 4.9))
    fig.subplots_adjust(left=0.08, right=0.98, top=0.84, bottom=0.26, wspace=0.32)
    for method_index, (method_key, method_label, color) in enumerate(methods):
        row = next(item for item in rows if item["method"] == method_key)
        branch_rows = row["p_branch_ledger"]["branch_residuals"]
        values = [
            float(Fraction(branch_rows[name]["after_right_g2_l2_upper_exact"]))
            for name, _ in branches
        ]
        values.append(float(Fraction(
            row["p_branch_ledger"]["accumulation_after_right_g2_l2_upper_exact"],
        )))
        axes[0].bar(x + (method_index - 0.5) * width, values, width,
                    color=color, label=method_label)
    axes[0].set_yscale("log")
    axes[0].set_ylim(5.0e-18, 1.0e-15)
    axes[0].set_xticks(x, [label for _, label in branches] + ["P accumulation"],
                       rotation=18, ha="right")
    axes[0].set_ylabel("exact L2 residual upper bound after right G²")
    axes[0].set_title("P branch residuals propagated once", fontsize=10)
    axes[0].grid(axis="y", alpha=0.25)
    axes[0].legend(frameon=False, fontsize=8)

    total_values = []
    triangle_values = []
    for row in rows:
        branch_row = row["p_branch_ledger"]
        total_values.append(float(Fraction(
            branch_row["after_right_g2_total_p_residual_l2_upper_exact"],
        )))
        triangle_values.append(float(Fraction(
            branch_row["after_right_g2_triangle_upper_exact"],
        )))
    bars = axes[1].bar(x[:2] - 0.18, total_values, 0.36, color="#5d4a83",
                       label="exact vector-sum norm")
    axes[1].bar(x[:2] + 0.18, triangle_values, 0.36, color="#7aa6c2",
                label="sum of propagated branch norms")
    for bar, value in zip(bars, total_values):
        axes[1].text(bar.get_x() + bar.get_width() / 2, value * 1.08,
                     f"{value:.1e}", ha="center", va="bottom", fontsize=8)
    axes[1].set_yscale("log")
    axes[1].set_ylim(5.0e-17, 1.0e-15)
    axes[1].set_xticks(x[:2], ["fixed Neumann", "Bernstein d=4"])
    axes[1].set_ylabel("exact L2 residual upper bound")
    axes[1].set_title("P-stage vector identity and triangle envelope", fontsize=10)
    axes[1].grid(axis="y", alpha=0.25)
    axes[1].legend(frameon=False, fontsize=8)
    fig.suptitle("P-stage branch ledger inside the D11 pointwise residual flow", fontsize=12)
    fig.text(0.5, 0.055,
             "Each arm: 32 P Y calls; branch trace is a separate CPU replay",
             ha="center", fontsize=8.5)
    fig.savefig(path, dpi=180)
    plt.close(fig)


def build(output_dir: Path = DEFAULT_OUT) -> dict[str, Any]:
    output_dir = output_dir.resolve()
    if output_dir.exists():
        raise FileExistsError(f"refusing to overwrite macro-error report: {output_dir}")
    summary = evaluate_macro_error_ledger()
    output_dir.mkdir(parents=True)
    _plot(output_dir / "macro_error_ledger.png", summary)
    _plot_p_branches(output_dir / "p_branch_error_ledger.png", summary)
    readme = """# D11 pointwise macro-stage error ledger

Evidence class: deterministic CPU identity-link fixture with exact Fraction operators and exact dyadic representations of the observed binary64 stage vectors.

The run uses the existing 4^3 periodic identity-link Y stencil, three colors, the same seeded nonconstant dyadic controls, and the normalized complex multi-component RHS (seed 20261203) as the preceding normal-range probe. It evaluates fixed Neumann m=4 and Bernstein/Clenshaw d=4 as separate method-specific polynomial targets.

## Error flow

    x -> left G^2 -> xL -> P -> xP -> right G^2 -> final
          deltaL             deltaP                 deltaR

Each delta is the observed binary64 stage output minus the exact Fraction operator applied to that stage's exact dyadic input. The exact, non-overlapping vector identity is

    final - G^2 P G^2 x = G^2 P deltaL + G^2 deltaP + deltaR.

The first figure panel plots the three propagated error vectors and the total residual. The second compares the exact total-vector norm with the triangle envelope from the three propagated-vector norms. The component vectors are summed before taking the total norm; their scalar norms are not treated as additive errors.

![Macro-stage vector residual ledger](macro_error_ledger.png)

## P-stage branch ledger

The P execution order is replayed with the same matrix-free callback and checked byte-for-byte against the production P output. Its exact target is split into R0 D0 R0, the odd shared-root QKQ contribution, R2 D2 R2, and R4 D4 R4. For each branch, the runtime branch vector minus its exact sparse Fraction target is one local branch residual. A fifth residual is the final P output minus the exact sum of the four observed branch vectors, isolating branch-accumulation rounding.

    deltaP = epsilon_R0 + epsilon_odd + epsilon_R2 + epsilon_R4 + epsilon_acc
    G^2 deltaP = G^2 epsilon_R0 + G^2 epsilon_odd + G^2 epsilon_R2
                + G^2 epsilon_R4 + G^2 epsilon_acc

Both equations close component-by-component with exact Fraction arithmetic, including after propagation through the right G^2. Figure 2 shows each propagated vector norm and compares the vector-sum norm with the sum of component norms. The latter is only a triangle envelope; the component vectors are not assumed orthogonal.

![P-stage branch residual ledger](p_branch_error_ledger.png)

Both traced arms make 36 Y calls and match the existing full matrix-free path byte-for-byte. The operator application and decomposition use exact Fraction arithmetic; recorded runtime outputs are converted from their binary64 real/imaginary components to exact dyadic rationals. This is a pointwise fixture, not a uniform error certificate.

## Limits and next boundary

The branch residuals still group their internal Y callbacks, root recurrence, local D_i operations, and K construction; branch accumulation is now isolated. Thus this closes the macro and branch overlap boundaries, but not the primitive Y/U/Z/root-operation DAG or an outward runtime receipt. The plot compares arithmetic residuals against each arm's own exact polynomial target, so it does not rank approximation quality. No production SU(3) source, GPU/MPI path, physical risk, trained-W, or same-budget SLSQP comparison was run. Production remains NOT_READY/UNCERTIFIED, physical_score is null, and sealed inputs remain closed.

Reproduce from the repository root with:

    PYTHONPATH=. python -m tasks.optimize_gaussian.local_learned_smear_macro_error_ledger
    PYTHONPATH=. pytest -q tests/test_optimize_local_learned_smear_macro_error_ledger.py

The runner refuses to overwrite an existing versioned report. See summary.json for exact squared norms, outward 30-decimal norm upper bounds, vector hashes, target hashes, operator-chain hashes, negative controls, and source hashes.
"""
    (output_dir / "README.md").write_text(readme, encoding="utf-8")
    (output_dir / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    artifact_paths = (
        "README.md", "summary.json", "macro_error_ledger.png",
        "p_branch_error_ledger.png",
    )
    (output_dir / "SHA256SUMS").write_text(
        "".join(f"{_sha256(output_dir / name)}  {name}\n" for name in artifact_paths),
        encoding="utf-8",
    )
    return summary


if __name__ == "__main__":
    result = build()
    print(json.dumps({
        "output_directory": str(DEFAULT_OUT),
        "rows": [{
            "method": row["method"],
            "identity_exact_zero": row["macro_identity_exact_zero"],
            "total_residual": row["total_error_l2_upper_exact"],
            "triangle_upper": row["triangle_upper_exact"],
            "y_calls": row["y_action_calls"],
            "p_branch_identity_exact_zero": row["p_branch_identity_exact_zero"],
            "p_branch_g2_identity_exact_zero": row[
                "p_branch_after_right_g2_identity_exact_zero"
            ],
        } for row in result["rows"]],
        "production_status": result["production_status"],
    }, indent=2, sort_keys=True))
