"""Exact-rational propagation of D11 operator residual bounds to G^2 P G^2.

The helper composes caller-supplied uniform operator-norm bounds. Hash syntax
and exact arithmetic do not verify that a production receipt is true.
"""
from __future__ import annotations

import hashlib
import json
import re
from fractions import Fraction
from math import isqrt

from .local_learned_smear_clenshaw import (
    _CONTROL_SCALE,
    bernstein_sqrt_chebyshev_coefficients,
)
from .local_learned_smear_fixed_neumann import (
    combine_fixed_neumann_uniform_residuals,
)
from .local_learned_smear_rational_sqrt import fixed_neumann_root_error_upper


_HASH = re.compile(r"^[0-9a-f]{64}$")
_DIRECT_NAMES = ("R0", "R2", "R4")
_DIRECT_FIELDS = {"root_error", "control_error", "sandwich_arithmetic_error"}
_STAGE_FIELDS = {
    "y_first_action", "y_second_action", "u_arithmetic", "z_arithmetic",
    "clenshaw_double", "clenshaw_subtract", "coefficient_product",
    "clenshaw_add",
}
_OUTPUT_FIELDS = {
    "y_first_action", "y_second_action", "u_arithmetic", "z_arithmetic",
    "output_subtract", "coefficient_product", "output_add",
}


def _q(value: object, name: str) -> Fraction:
    if isinstance(value, bool) or not isinstance(value, (int, Fraction)):
        raise ValueError(f"{name} must be an exact integer or Fraction bound")
    result = Fraction(value)
    if result < 0:
        raise ValueError(f"{name} must be nonnegative")
    return result


def _hash(value: object, name: str) -> str:
    if not isinstance(value, str) or _HASH.fullmatch(value) is None or value == "0" * 64:
        raise ValueError(f"{name} must be a nonzero lowercase SHA-256 digest")
    return value


def _fraction_text(value: Fraction) -> str:
    return f"{value.numerator}/{value.denominator}"


def _json_exact(value):
    """Serialize exact values recursively without converting them to float."""
    if isinstance(value, Fraction):
        return _fraction_text(value)
    if isinstance(value, list):
        return [_json_exact(item) for item in value]
    if isinstance(value, dict):
        return {key: _json_exact(item) for key, item in value.items()}
    return value


def _sandwich_error(*, root_error: Fraction, control_error: Fraction,
                    arithmetic_error: Fraction) -> Fraction:
    """Bound S_hat D_hat S_hat - S D S for contraction S,D,D_hat."""
    # ||S_hat|| <= 1 + eS, ||D_hat||,||D|| <= 1.
    return (2 * root_error + root_error * root_error
            + control_error * (1 + root_error) + arithmetic_error)


def bernstein_sqrt_error_components(degree: int) -> dict[str, Fraction]:
    """Exact scalar root-approximation and coefficient-conversion bounds.

    The scalar Bernstein controls are floor-rounded at ``1/_CONTROL_SCALE``.
    The exact Bernstein approximation obeys the repository's 1/sqrt(2d)
    bound; the floor of the square root in the denominator makes that bound
    outward.  Coefficient conversion is bounded separately by the exact L1
    difference between each rational Chebyshev coefficient and its binary64
    value.  Runtime recurrence residuals are supplied by a separate ledger.
    """
    if isinstance(degree, bool) or not isinstance(degree, int) or degree < 1:
        raise ValueError("degree must be a positive integer")
    denominator = isqrt(2 * degree * _CONTROL_SCALE * _CONTROL_SCALE)
    bernstein = Fraction(_CONTROL_SCALE, denominator) + Fraction(1, _CONTROL_SCALE)
    coefficients = bernstein_sqrt_chebyshev_coefficients(degree)
    conversion = sum(
        (abs(Fraction.from_float(float(value)) - value) for value in coefficients),
        Fraction(0),
    )
    return {
        "bernstein_scalar_approximation_error": bernstein,
        "binary64_coefficient_conversion_error": conversion,
    }


def compose_uniform_clenshaw_residual_bound(
    *,
    degree: int,
    stage_rows: list[dict],
    output_row: dict,
    residual_bound_scope: str,
    operator_hash: str,
    coefficient_hash: str,
    residual_receipt_sha256: str,
    spectrum_receipt_sha256: str,
    spectrum_interval: tuple[int | Fraction, int | Fraction],
) -> dict:
    """Compose stage receipts only when every residual is a uniform op bound.

    This deliberately differs from the earlier fixed-vector residual helper:
    the downstream sandwich needs ``||S_hat-S||`` in operator norm.  Residuals
    measured on one vector do not supply that quantity.  The supplied receipt
    values and scope claim remain caller-owned; hashes only identify them.
    """
    if isinstance(degree, bool) or not isinstance(degree, int) or degree < 1:
        raise ValueError("degree must be a positive integer")
    if residual_bound_scope != "uniform_operator_norm":
        raise ValueError("downstream sandwich propagation requires uniform_operator_norm residuals")
    if not isinstance(stage_rows, list) or len(stage_rows) != degree:
        raise ValueError("stage_rows must contain one row for each k=degree,...,1")
    if not isinstance(output_row, dict) or set(output_row) != _OUTPUT_FIELDS:
        raise ValueError("output_row fields mismatch")
    if not isinstance(spectrum_interval, (tuple, list)) or len(spectrum_interval) != 2:
        raise ValueError("spectrum_interval must contain exactly two bounds")
    lower, upper = (_q(spectrum_interval[0], "spectrum_interval.lower"),
                    _q(spectrum_interval[1], "spectrum_interval.upper"))
    if lower > upper or lower < 0 or upper > 1:
        raise ValueError("the spectrum receipt must place Y inside [0,1]")

    stage_results = []
    total = Fraction(0)
    for index, row in enumerate(stage_rows):
        expected_k = degree - index
        if not isinstance(row, dict) or set(row) != {"k", "residuals"}:
            raise ValueError(f"stage_rows[{index}]: expected exactly k and residuals")
        if isinstance(row["k"], bool) or row["k"] != expected_k:
            raise ValueError(f"stage_rows[{index}].k must equal {expected_k}")
        residuals = row["residuals"]
        if not isinstance(residuals, dict) or set(residuals) != _STAGE_FIELDS:
            raise ValueError(f"stage_rows[{index}].residuals fields mismatch")
        values = {name: _q(value, f"stage_rows[{index}].{name}")
                  for name, value in residuals.items()}
        z_action = (16 * values["y_first_action"]
                    + 8 * values["y_second_action"]
                    + 2 * values["u_arithmetic"]
                    + values["z_arithmetic"])
        stage_bound = (2 * z_action + values["clenshaw_double"]
                       + values["clenshaw_subtract"]
                       + values["coefficient_product"]
                       + values["clenshaw_add"])
        stage_results.append({
            "k": expected_k,
            "Z_action_error_upper_exact": _fraction_text(z_action),
            "Clenshaw_stage_error_upper_exact": _fraction_text(stage_bound),
        })
        total += stage_bound

    output_values = {name: _q(value, f"output_row.{name}")
                     for name, value in output_row.items()}
    output_z = (16 * output_values["y_first_action"]
                + 8 * output_values["y_second_action"]
                + 2 * output_values["u_arithmetic"]
                + output_values["z_arithmetic"])
    output_bound = (output_z + output_values["output_subtract"]
                    + output_values["coefficient_product"]
                    + output_values["output_add"])
    total += output_bound
    return {
        "schema": "d11-uniform-clenshaw-residual-bound-v1",
        "status": "CONDITIONAL_UNIFORM_OPERATOR_RESIDUAL_SUM_REQUIRES_SOURCE_BOUND_RECEIPTS",
        "residual_bound_scope": residual_bound_scope,
        "degree": degree,
        "operator_hash": _hash(operator_hash, "operator_hash"),
        "coefficient_hash": _hash(coefficient_hash, "coefficient_hash"),
        "residual_receipt_sha256": _hash(residual_receipt_sha256,
                                         "residual_receipt_sha256"),
        "spectrum_receipt_sha256": _hash(spectrum_receipt_sha256,
                                          "spectrum_receipt_sha256"),
        "spectrum_interval_exact": [_fraction_text(lower), _fraction_text(upper)],
        "stage_bounds": stage_results,
        "output_Z_action_error_upper_exact": _fraction_text(output_z),
        "output_error_upper_exact": _fraction_text(output_bound),
        "uniform_Clenshaw_operator_error_upper_exact": _fraction_text(total),
        "scope_warning": "the helper checks the declared scope label and exact arithmetic; it does not prove that residual values are uniform or outward",
    }


def propagate_factorized_d11_operator_error(
    *,
    direct_terms: dict,
    shared_root_approximation_error: int | Fraction,
    shared_root_implementation_error: int | Fraction,
    y_operator_error: int | Fraction,
    d1_control_error: int | Fraction,
    d3_control_error: int | Fraction,
    k_arithmetic_error: int | Fraction,
    odd_sandwich_arithmetic_error: int | Fraction,
    p_accumulation_error: int | Fraction,
    gaussian_norm_upper: int | Fraction,
    gaussian_operator_error: int | Fraction,
    g2_application_arithmetic_error: int | Fraction,
    outer_sandwich_arithmetic_error: int | Fraction,
    uniform_bound_scope: str,
    operator_hash: str,
    controls_hash: str,
    factorization_receipt_sha256: str,
    residual_receipt_sha256: str,
    spectrum_receipt_sha256: str,
    gaussian_receipt_sha256: str,
) -> dict:
    """Propagate exact uniform residual bounds through odd-factorized D11.

    The exact operator is

    ``P = R0 D0 R0 + S K S + R2 D2 R2 + R4 D4 R4``

    with ``S=sqrt(U)``, ``U=4Y(I-Y)``, and
    ``K=(I-Y)D1(I-Y)+Y D3 Y``. Under ``0<=Y<=I`` and ``0<=D_i<=I``,
    ``||S||, ||R_i||, ||K||, ||P|| <= 1``. If the shared Y operator has
    uniform error ``eY`` and the control errors are ``d1,d3``, then

    ``eK <= 4 eY + 2 eY^2 + (d1+d3)(1+eY) + eK_arithmetic``.

    For any contraction sandwich, ``e(SDS) <= 2eS+eS^2+dD(1+eS)``.
    The exact Bernstein lower polynomial Q is itself a contraction and has
    approximation error ``eQ`` to S. Coefficient-conversion and runtime
    residuals perturb Q by ``eI``. Splitting those terms gives
    ``e(Q K Q - S K S)<=2 eQ`` and
    ``e(Shat Khat Shat - Q Khat Q)<=eI(1+eK)(2+eI)``; add ``eK`` and the
    odd-sandwich arithmetic residual. This is sharper than treating all root
    error as an unconstrained perturbation of S.
    The three direct sandwich errors and P accumulation error give ``eP``.

    Finally, with ``H=G^2``, ``||G||<=g``, ``||G_hat-G||<=eG`` and an
    additional outward H-application error ``aH``,
    ``eH <= eG(2g+eG)+aH`` and ``||H_hat||<=g^2+eH``. A telescoping product
    bounds ``G_hat^2 P_hat G_hat^2 - G^2 P G^2``. The stated Gaussian norm
    cap is the task contract ``g<=8/5``. Every numeric operation below is
    exact Fraction arithmetic; source and proof receipts remain caller-owned.
    """
    if not isinstance(direct_terms, dict) or set(direct_terms) != set(_DIRECT_NAMES):
        raise ValueError("direct_terms must contain exactly R0, R2, and R4")
    if uniform_bound_scope != "uniform_operator_norm":
        raise ValueError("all downstream residual inputs must be uniform operator-norm bounds")
    direct = {}
    direct_total = Fraction(0)
    for name in _DIRECT_NAMES:
        row = direct_terms[name]
        if not isinstance(row, dict) or set(row) != _DIRECT_FIELDS:
            raise ValueError(f"direct_terms.{name} fields mismatch")
        e_root = _q(row["root_error"], f"direct_terms.{name}.root_error")
        e_control = _q(row["control_error"], f"direct_terms.{name}.control_error")
        e_arithmetic = _q(
            row["sandwich_arithmetic_error"],
            f"direct_terms.{name}.sandwich_arithmetic_error",
        )
        contribution = _sandwich_error(
            root_error=e_root, control_error=e_control,
            arithmetic_error=e_arithmetic,
        )
        direct[name] = {
            "root_error": _fraction_text(e_root),
            "control_error": _fraction_text(e_control),
            "sandwich_arithmetic_error": _fraction_text(e_arithmetic),
            "operator_error_upper": _fraction_text(contribution),
        }
        direct_total += contribution

    e_s_approx = _q(shared_root_approximation_error,
                    "shared_root_approximation_error")
    e_s_impl = _q(shared_root_implementation_error,
                  "shared_root_implementation_error")
    e_s = e_s_approx + e_s_impl
    e_y = _q(y_operator_error, "y_operator_error")
    d1 = _q(d1_control_error, "d1_control_error")
    d3 = _q(d3_control_error, "d3_control_error")
    e_k_arith = _q(k_arithmetic_error, "k_arithmetic_error")
    e_odd_arith = _q(odd_sandwich_arithmetic_error,
                     "odd_sandwich_arithmetic_error")
    e_p_accum = _q(p_accumulation_error, "p_accumulation_error")

    e_k = 4 * e_y + 2 * e_y * e_y + (d1 + d3) * (1 + e_y) + e_k_arith
    e_odd = (e_s_impl * (1 + e_k) * (2 + e_s_impl)
             + e_k + 2 * e_s_approx + e_odd_arith)
    e_p = direct_total + e_odd + e_p_accum

    g = _q(gaussian_norm_upper, "gaussian_norm_upper")
    if g > Fraction(8, 5):
        raise ValueError("gaussian_norm_upper exceeds the frozen 8/5 contract")
    e_g = _q(gaussian_operator_error, "gaussian_operator_error")
    e_h_apply = _q(g2_application_arithmetic_error,
                   "g2_application_arithmetic_error")
    e_outer_arith = _q(outer_sandwich_arithmetic_error,
                       "outer_sandwich_arithmetic_error")
    h = g * g
    e_h = e_g * (2 * g + e_g) + e_h_apply
    h_hat_norm = h + e_h
    gaussian_error = (
        e_h * (1 + e_p) * h_hat_norm
        + h * e_p * h_hat_norm
        + h * e_h
        + e_outer_arith
    )

    outer_terms = {
        "left_G2_error_exact": _fraction_text(e_h * (1 + e_p) * h_hat_norm),
        "P_error_exact": _fraction_text(h * e_p * h_hat_norm),
        "right_G2_error_exact": _fraction_text(h * e_h),
        "outer_arithmetic_error_exact": _fraction_text(e_outer_arith),
    }

    return {
        "schema": "d11-factorized-full-operator-error-budget-v1",
        "status": "CONDITIONAL_EXACT_RATIONAL_ERROR_PROPAGATION_REQUIRES_SOURCE_BOUND_RECEIPTS",
        "uniform_bound_scope": uniform_bound_scope,
        "operator_hash": _hash(operator_hash, "operator_hash"),
        "controls_hash": _hash(controls_hash, "controls_hash"),
        "factorization_receipt_sha256": _hash(
            factorization_receipt_sha256, "factorization_receipt_sha256",
        ),
        "residual_receipt_sha256": _hash(residual_receipt_sha256,
                                         "residual_receipt_sha256"),
        "spectrum_receipt_sha256": _hash(spectrum_receipt_sha256,
                                         "spectrum_receipt_sha256"),
        "gaussian_receipt_sha256": _hash(gaussian_receipt_sha256,
                                         "gaussian_receipt_sha256"),
        "contract": {
            "Y": "Hermitian contraction with externally receipted spectrum [0,1]",
            "D_i": "each exact and computed local control is a positive contraction",
            "R_i": "each exact direct Bernstein root is a contraction",
            "shared_root": "S=sqrt(4Y(I-Y)); uniform operator-norm error supplied",
            "K": "(I-Y)D1(I-Y)+YD3Y; exact norm <= 1 under the preceding contractions",
            "P": "exact degree-four Bernstein partition, controls in [0,1], and D4=I; this gives ||P||<=1",
            "G": "operator norm upper bound <= 8/5",
            "receipt_scope": "every supplied residual and arithmetic bound is a uniform operator-norm bound",
        },
        "direct_sandwich_terms": direct,
        "direct_sandwich_sum_error_upper_exact": _fraction_text(direct_total),
        "odd_factorization": {
            "y_operator_error_upper_exact": _fraction_text(e_y),
            "d1_control_error_upper_exact": _fraction_text(d1),
            "d3_control_error_upper_exact": _fraction_text(d3),
            "k_arithmetic_error_upper_exact": _fraction_text(e_k_arith),
            "K_operator_error_upper_exact": _fraction_text(e_k),
            "shared_root_error_upper_exact": _fraction_text(e_s),
            "shared_root_approximation_error_upper_exact": _fraction_text(e_s_approx),
            "shared_root_implementation_error_upper_exact": _fraction_text(e_s_impl),
            "odd_sandwich_arithmetic_error_upper_exact": _fraction_text(e_odd_arith),
            "odd_sandwich_error_upper_exact": _fraction_text(e_odd),
        },
        "P_operator_error_upper_exact": _fraction_text(e_p),
        "P_accumulation_error_upper_exact": _fraction_text(e_p_accum),
        "gaussian_outer": {
            "G_norm_upper_exact": _fraction_text(g),
            "G_operator_error_upper_exact": _fraction_text(e_g),
            "G2_arithmetic_error_upper_exact": _fraction_text(e_h_apply),
            "G2_operator_error_upper_exact": _fraction_text(e_h),
            "G2_exact_norm_upper_exact": _fraction_text(h),
            "G2_approx_norm_upper_exact": _fraction_text(h_hat_norm),
            "outer_sandwich_arithmetic_error_upper_exact": _fraction_text(e_outer_arith),
            "G2_P_G2_error_terms_exact": outer_terms,
        },
        "G2_P_G2_operator_error_upper_exact": _fraction_text(gaussian_error),
        "G2_P_G2_operator_error_upper_float_for_display": float(gaussian_error),
        "physical_score": None,
        "scope": "exact composition only; receipt contents, uniformity, source identity, GPU/MPI arithmetic, and missing stages are not independently verified",
    }


def propagate_fixed_neumann_factorized_d11_operator_error(
    *,
    iterations: int,
    stage_residuals: object,
    output_residual: int | Fraction,
    input_error: int | Fraction = 0,
    u_norm_upper: int | Fraction = 1,
    e_norm_upper: int | Fraction = Fraction(1, 2),
    polynomial_norm_upper: int | Fraction = 1,
    uniform_bound_scope: str,
    **factorized_inputs: object,
) -> dict:
    """Join the fixed-Neumann root residual ledger to the full D11 budget.

    ``input_error`` must be zero because the downstream reducer consumes an
    induced operator-norm error for the root action on an exact arbitrary
    input. Errors in the actual upstream vector belong to the surrounding
    ``Y/G`` action ledger. Every residual remains caller-supplied and
    unauthenticated; this adapter only composes exact rational bounds.

    ``factorized_inputs`` must contain exactly the non-root inputs accepted by
    :func:`propagate_factorized_d11_operator_error`. The root's analytic
    approximation error is taken from the fixed-Neumann all-spectrum proof;
    its implementation error comes from the recurrence residual identity.
    """
    required_inputs = {
        "direct_terms", "y_operator_error", "d1_control_error",
        "d3_control_error", "k_arithmetic_error",
        "odd_sandwich_arithmetic_error", "p_accumulation_error",
        "gaussian_norm_upper", "gaussian_operator_error",
        "g2_application_arithmetic_error", "outer_sandwich_arithmetic_error",
        "operator_hash", "controls_hash", "factorization_receipt_sha256",
        "residual_receipt_sha256", "spectrum_receipt_sha256",
        "gaussian_receipt_sha256",
    }
    if set(factorized_inputs) != required_inputs:
        raise ValueError("factorized_inputs must contain exactly the full-budget non-root fields")
    if uniform_bound_scope != "uniform_operator_norm":
        raise ValueError("all root and downstream bounds must be uniform operator-norm bounds")
    if _q(input_error, "input_error") != 0:
        raise ValueError("input_error must be zero for an induced root operator-norm budget")

    root_residual = combine_fixed_neumann_uniform_residuals(
        iterations,
        stage_residuals,
        output_residual=output_residual,
        input_error=0,
        u_norm_upper=u_norm_upper,
        e_norm_upper=e_norm_upper,
        polynomial_norm_upper=polynomial_norm_upper,
        uniform_bound_scope=uniform_bound_scope,
    )
    approximation_error = fixed_neumann_root_error_upper(iterations)
    implementation_error = _q(
        root_residual["total_uniform_root_error_exact"],
        "root_residual.total_uniform_root_error_exact",
    )
    result = propagate_factorized_d11_operator_error(
        **factorized_inputs,
        shared_root_approximation_error=approximation_error,
        shared_root_implementation_error=implementation_error,
        uniform_bound_scope=uniform_bound_scope,
    )
    root_contract = {
        "method": "fixed_neumann_Q_m",
        "iterations": int(iterations),
        "E": "(I-U)/2",
        "Q_m": "U*sum_(j=0)^(m-1) E^j",
        "action_cost_per_root_per_rhs": "2*m Y actions",
        "assumption": "Hermitian Y with spectrum in [0,1]; 0<=Q_m<=sqrt(U)<=I",
    }
    root_contract_hash = hashlib.sha256(
        json.dumps(root_contract, sort_keys=True, separators=(",", ":")).encode(),
    ).hexdigest()
    result["fixed_neumann_root"] = {
        **root_contract,
        "root_contract_sha256": root_contract_hash,
        "approximation_error_upper_exact": _fraction_text(approximation_error),
        "implementation_error_upper_exact": _fraction_text(implementation_error),
        "total_shared_root_error_upper_exact": _fraction_text(
            approximation_error + implementation_error,
        ),
        "residual_composition": _json_exact(root_residual),
    }
    result["cost_contract"] = {
        "P_Y_actions_per_rhs": 4 * int(iterations) + 16,
        "G2_P_G2_Y_actions_per_rhs": 4 * int(iterations) + 20,
        "basis": "two shared-root applications plus exact R0/R2/R4 terms, K, and four outer G actions",
    }
    return result
