"""Conservative conversion of an Nt ratio into combined thermal/mixed bounds."""
from __future__ import annotations

import math
import sys
from decimal import ROUND_CEILING, ROUND_FLOOR, Decimal, localcontext
from typing import Any

from core.numerics import as_finite_real


def combined_hx_upper_from_nt_ratio(
    *,
    q_upper: float,
    ratio_upper: float,
) -> dict[str, Any]:
    """Return the conditional bound ``h+x <= (1+q_U)u_U/(1-u_U)``.

    The conversion assumes the jointly supported positive-trace Nt relation
    stated in the F-lane TODO. It does not authenticate that relation or its
    inputs. For compatibility with consumers that require separate fields,
    the same bound is copied to both ``h_upper`` and ``x_upper``; this is
    conservative but yields a ``2*S`` sum in a field-factorized budget.
    """
    q = as_finite_real(q_upper, name="q_upper")
    u = as_finite_real(ratio_upper, name="ratio_upper")
    if q < 0.0:
        raise ValueError("q_upper must be nonnegative")
    if not 0.0 <= u < 1.0:
        raise ValueError("ratio_upper must be in [0, 1)")

    if u == 0.0:
        shared = 0.0
    else:
        q_decimal = Decimal.from_float(q)
        u_decimal = Decimal.from_float(u)
        with localcontext() as context:
            # Exact binary-float inputs need at most about 2,200 decimal
            # digits for the products/subtractions used here. Directed
            # rounding keeps the Decimal envelope on the conservative side.
            context.prec = 2500
            context.rounding = ROUND_CEILING
            numerator_upper = (Decimal(1) + q_decimal) * u_decimal
            context.rounding = ROUND_FLOOR
            denominator_lower = Decimal(1) - u_decimal
            context.rounding = ROUND_CEILING
            shared_upper_decimal = numerator_upper / denominator_lower
        if shared_upper_decimal > Decimal.from_float(sys.float_info.max):
            return {
                "schema": "wilson-f-lane-combined-hx-bound-v1",
                "status": "ABSTAIN_COMBINED_HX_BOUND_OVERFLOW",
                "q_upper": q,
                "ratio_upper": u,
                "h_plus_x_upper": None,
                "h_upper": None,
                "x_upper": None,
                "certified": False,
                "physical_score": None,
            }
        shared = float(shared_upper_decimal)
        if Decimal.from_float(shared) < shared_upper_decimal:
            # Round a positive underflowed bound upward to the least positive
            # float (or one ULP above a finite rounded-down value).
            shared = math.nextafter(0.0, math.inf)
            rounded_down = float(shared_upper_decimal)
            if rounded_down > 0.0:
                shared = math.nextafter(rounded_down, math.inf)

    if shared > sys.float_info.max / 2.0:
        return {
            "schema": "wilson-f-lane-combined-hx-bound-v1",
            "status": "CONDITIONAL_COMBINED_HX_BOUND_JOINT_ONLY",
            "relation": "h+x <= (1+q_upper)*ratio_upper/(1-ratio_upper)",
            "q_upper": q,
            "ratio_upper": u,
            "h_plus_x_upper": shared,
            "h_upper": None,
            "x_upper": None,
            "duplicated_field_sum_upper": None,
            "separately_identified": False,
            "field_expansion_status": "ABSTAIN_DUPLICATED_HX_SUM_OVERFLOW",
            "coverage_status": "joint input event and Nt relation not authenticated by this helper",
            "certified": False,
            "physical_score": None,
            "text_flow": [
                "combined h+x bound is finite but duplicating it into legacy h/x fields overflows float64",
                "retain the joint h+x bound only; use a joint-budget consumer or abstain",
            ],
        }

    duplicated_sum = shared * 2.0
    return {
        "schema": "wilson-f-lane-combined-hx-bound-v1",
        "status": "CONDITIONAL_COMBINED_HX_BOUND_ONLY",
        "relation": "h+x <= (1+q_upper)*ratio_upper/(1-ratio_upper)",
        "q_upper": q,
        "ratio_upper": u,
        "h_plus_x_upper": shared,
        "rounding": "directed Decimal upper envelope then upward float64 rounding",
        "h_upper": shared,
        "x_upper": shared,
        "separately_identified": False,
        "duplicated_field_sum_upper": duplicated_sum,
        "coverage_status": "joint input event and Nt relation not authenticated by this helper",
        "certified": False,
        "physical_score": None,
        "text_flow": [
            "joint matched-Nt positive-trace event supplies q_upper and ratio_upper < 1",
            "convert to the conditional nonnegative combined bound S=(1+q_upper)*ratio_upper/(1-ratio_upper)",
            "retain h+x <= S without claiming separate identification",
            "if a legacy consumer requires separate h/x fields, copy S to each and account for the resulting conservative 2*S budget",
            "if S or 2*S misses the force budget, abstain or develop a joint-budget reader; do not infer h/x from the same Nt ratio",
        ],
    }
