"""Conservative propagation of finite-Nt q/h/x envelopes into a force bound.

The helper is algebra-only. It accepts *assumed or independently measured*
nonnegative loop-level bounds and never reads Wilson data or certifies a lane.
"""
from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from fractions import Fraction

from core.numerics import as_finite_real


COMPONENT_FRACTIONS = {"q": 0.015, "h": 0.015, "x": 0.01}
FORCE_CORNER_COUNT = 8  # 2 kernels x (R=2,3) x (t,t+1)
ABSOLUTE_FORCE_CORNER_COUNT = 4  # stout kernel x (R=2,3) x (t,t+1)


def _positive(value: float, name: str, *, allow_zero: bool = False) -> float:
    result = as_finite_real(value, name=name)
    invalid = result < 0 if allow_zero else result <= 0
    if invalid:
        qualifier = "nonnegative" if allow_zero else "positive"
        raise ValueError(f"{name} must be finite and {qualifier}")
    return result


def _flatten_corner_bounds(values: Sequence[Sequence[float]], name: str) -> list[float]:
    if isinstance(values, (str, bytes)) or len(values) != 2:
        raise ValueError(f"{name} must contain two kernels")
    flattened: list[float] = []
    for kernel_index, row in enumerate(values):
        if isinstance(row, (str, bytes)) or len(row) != 4:
            raise ValueError(f"{name}[{kernel_index}] must contain four loop corners")
        for corner_index, value in enumerate(row):
            flattened.append(_positive(
                value, f"{name}[{kernel_index}][{corner_index}]", allow_zero=True
            ))
    return flattened


def uniform_loop_cap(force_fraction: float, reference_force_lower: float) -> float:
    """Maximum equal per-corner q, h, or x bound for one force budget.

    The cap uses ``log1p(c) <= c`` and exact dyadic arithmetic, so four/eight
    corner callers may compare it without relying on libm rounding.
    """
    fraction = _positive(force_fraction, "force_fraction", allow_zero=True)
    reference = _positive(reference_force_lower, "reference_force_lower")
    exact = Fraction(str(fraction)) * Fraction.from_float(reference) / FORCE_CORNER_COUNT
    return _fraction_to_binary64_outward(exact, upward=False)


def _flatten_absolute_corner_bounds(values: Sequence[float], name: str) -> list[float]:
    if isinstance(values, (str, bytes)) or len(values) != ABSOLUTE_FORCE_CORNER_COUNT:
        raise ValueError(f"{name} must contain four stout loop corners")
    return [
        _positive(value, f"{name}[{corner_index}]", allow_zero=True)
        for corner_index, value in enumerate(values)
    ]


REFERENCE_FORCE_BRIDGE_METHOD = (
    "paired_lcb_of_min_identity_stout_finite_T_force_minus_signed_bias_envelopes-v1"
)
REFERENCE_FORCE_STATISTICAL_ESTIMAND = (
    "paired_circular_block_bootstrap_hull_lcb0.00625_min(identity_finite_T_force,stout_finite_T_force)_block_lengths_2_5_10-v1"
)


def _fraction_to_binary64_outward(value: Fraction, *, upward: bool) -> float:
    """Round an exact rational outward to a finite binary64 endpoint."""
    try:
        result = float(value)
    except (OverflowError, ValueError) as exc:
        raise ValueError("reference-force bridge endpoint exceeds binary64 range") from exc
    if not math.isfinite(result):
        raise ValueError("reference-force bridge endpoint exceeds binary64 range")
    represented = Fraction.from_float(result)
    if upward and represented < value:
        result = math.nextafter(result, math.inf)
    elif not upward and represented > value:
        result = math.nextafter(result, -math.inf)
    if not math.isfinite(result):
        raise ValueError("reference-force bridge endpoint exceeds binary64 range")
    return result


def sum_nonnegative_bounds_outward(values: Sequence[float]) -> float:
    """Sum nonnegative binary64 bounds exactly and round the result upward."""
    exact = Fraction(0)
    for index, value in enumerate(values):
        bound = _positive(value, f"bound[{index}]", allow_zero=True)
        exact += Fraction.from_float(bound)
    return _fraction_to_binary64_outward(exact, upward=True)


def within_fraction_budget(bound: float, fraction: float, reference_lower: float) -> bool:
    """Compare an upper bound to a decimal fraction of a lower reference."""
    upper = _positive(bound, "bound", allow_zero=True)
    limit = Fraction(str(_positive(fraction, "fraction", allow_zero=True)))
    reference = Fraction.from_float(_positive(reference_lower, "reference_lower"))
    return Fraction.from_float(upper) <= limit * reference


def _ratio_upper(numerator: float, denominator: float) -> float:
    numerator_value = _positive(numerator, "numerator", allow_zero=True)
    denominator_value = _positive(denominator, "denominator")
    return _fraction_to_binary64_outward(
        Fraction.from_float(numerator_value) / Fraction.from_float(denominator_value),
        upward=True,
    )


def derive_positive_force_reference_bridge(
    statistical_min_lower: float,
    qhx_bounds_by_kernel: Mapping[str, Mapping[str, Sequence[float]]],
    model_bounds_by_kernel: Mapping[str, float],
) -> dict:
    """Derive a conservative positive scale from a paired two-kernel LCB.

    ``statistical_min_lower`` must be a source-bound one-sided lower confidence
    bound for ``min(g_identity, g_stout)`` on the same paired bootstrap draw.
    For each kernel, the four-corner finite-T force bias is bounded in absolute
    value by ``sum(q+h+x)`` because ``log(1+x) <= x`` for ``x >= 0``; the
    supplied model bound is then added.  Subtracting each bias upper endpoint
    gives a lower bound for that kernel's ground-state force.  The minimum is
    a conservative lower bound for their common positive reference scale.

    This is exact rational propagation of the declared binary64 endpoints,
    not evidence that the statistical or spectral inputs cover production.
    """
    statistical_lower = _positive(
        statistical_min_lower,
        "statistical_min_lower",
    )
    kernels = {"identity", "stout"}
    if (not isinstance(qhx_bounds_by_kernel, Mapping)
            or set(qhx_bounds_by_kernel) != kernels
            or not isinstance(model_bounds_by_kernel, Mapping)
            or set(model_bounds_by_kernel) != kernels):
        raise ValueError("reference bridge requires identity and stout q/h/x/model bounds")

    bias_upper: dict[str, float] = {}
    lower_by_kernel: dict[str, float] = {}
    for kernel in ("identity", "stout"):
        components = qhx_bounds_by_kernel[kernel]
        if not isinstance(components, Mapping) or set(components) != {"q", "h", "x"}:
            raise ValueError(f"{kernel} reference bridge requires q, h, and x corners")
        exact_bias = Fraction(0)
        for component in ("q", "h", "x"):
            values = _flatten_absolute_corner_bounds(
                components[component], f"{kernel}.{component}",
            )
            exact_bias += sum((Fraction.from_float(value) for value in values), Fraction(0))
        model = _positive(
            model_bounds_by_kernel[kernel],
            f"{kernel}.model_truncation_bound",
            allow_zero=True,
        )
        exact_bias += Fraction.from_float(model)
        bias = _fraction_to_binary64_outward(exact_bias, upward=True)
        lower = _fraction_to_binary64_outward(
            Fraction.from_float(statistical_lower) - Fraction.from_float(bias),
            upward=False,
        )
        bias_upper[kernel] = bias
        lower_by_kernel[kernel] = lower

    scale_lower = min(lower_by_kernel.values())
    return {
        "schema": "wilson-f-positive-reference-bridge-v1",
        "method": REFERENCE_FORCE_BRIDGE_METHOD,
        "status": "COMPUTED_FROM_DECLARED_BOUNDS_NOT_COVERAGE_CERTIFIED",
        "statistical_min_lower": statistical_lower,
        "systematic_bias_interval_by_kernel": {
            kernel: [-bias_upper[kernel], bias_upper[kernel]]
            for kernel in ("identity", "stout")
        },
        "ground_force_lower_by_kernel": lower_by_kernel,
        "positive_force_scale_lower": scale_lower,
        "inequality": "log1p(q+h+x) <= q+h+x for nonnegative q/h/x, summed over four force corners",
        "certified": False,
        "physical_score": None,
    }


def uniform_absolute_loop_cap(force_fraction: float,
                              positive_force_scale_lower: float) -> float:
    """Conservative equal per-corner cap for one stout-force component budget."""
    fraction = _positive(force_fraction, "force_fraction", allow_zero=True)
    reference = _positive(positive_force_scale_lower, "positive_force_scale_lower")
    exact = Fraction(str(fraction)) * Fraction.from_float(reference) / ABSOLUTE_FORCE_CORNER_COUNT
    # log1p(c) <= c, so this slightly conservative cap is safe without libm.
    return _fraction_to_binary64_outward(exact, upward=False)


def _log1p_nonnegative_sum(left: float, right: float) -> float:
    """Compute log(1+left+right) without overflowing an intermediate sum."""
    total = left + right
    if math.isfinite(total):
        return math.log1p(total)
    log_left = math.log1p(left)
    log_right = math.log1p(right)
    largest = max(log_left, log_right)
    log_one_plus_sum = largest + math.log1p(
        math.exp(min(log_left, log_right) - largest)
    )
    return log_one_plus_sum + math.log1p(-math.exp(-log_one_plus_sum))


def propagate_absolute_force_budget(
    qhx_bounds: Mapping[str, Sequence[float]],
    positive_force_scale_lower: float,
    *,
    model_truncation_bound: float = 0.0,
    statistical_halfwidth: float = 0.0,
    component_fractions: Mapping[str, float] | None = None,
    model_fraction: float = 0.01,
    statistical_fraction: float = 0.05,
    total_fraction: float = 0.10,
) -> dict:
    """Propagate q/h/x through the four stout corners of the absolute force.

    The primary force is ``U0_stout(R+1)-U0_stout(R)``. Identity-kernel
    corners belong to the separate shared-spectrum consistency diagnostic and
    must not double the primary uncertainty by entering this sum.
    """
    if not isinstance(qhx_bounds, Mapping) or set(qhx_bounds) != {"q", "h", "x"}:
        raise ValueError("qhx_bounds must contain exactly q, h, and x")
    reference = _positive(positive_force_scale_lower,
                          "positive_force_scale_lower")
    qhx = {name: _flatten_absolute_corner_bounds(qhx_bounds[name], name)
           for name in ("q", "h", "x")}
    fractions = dict(COMPONENT_FRACTIONS if component_fractions is None
                     else component_fractions)
    if set(fractions) != {"q", "h", "x"}:
        raise ValueError("component_fractions must specify exactly q, h, and x")
    fractions = {name: _positive(value, f"{name}_fraction", allow_zero=True)
                 for name, value in fractions.items()}
    model_fraction = _positive(model_fraction, "model_fraction", allow_zero=True)
    statistical_fraction = _positive(statistical_fraction, "statistical_fraction",
                                     allow_zero=True)
    total_fraction = _positive(total_fraction, "total_fraction", allow_zero=True)
    model = _positive(model_truncation_bound, "model_truncation_bound",
                      allow_zero=True)
    statistical = _positive(statistical_halfwidth, "statistical_halfwidth",
                             allow_zero=True)

    # log1p(z) <= z for z >= 0. Use this exact algebraic upper bound and exact
    # dyadic accumulation instead of nearest-rounded libm/log summation.
    component_bounds = {
        name: sum_nonnegative_bounds_outward(values)
        for name, values in qhx.items()
    }
    combined_corner_bounds = [
        sum_nonnegative_bounds_outward([q, h, x])
        for q, h, x in zip(qhx["q"], qhx["h"], qhx["x"])
    ]
    combined_corner_bound = sum_nonnegative_bounds_outward(combined_corner_bounds)
    component_sum = sum_nonnegative_bounds_outward(list(component_bounds.values()))
    systematic_bound = sum_nonnegative_bounds_outward(
        [*component_bounds.values(), model]
    )
    total_bound = sum_nonnegative_bounds_outward([systematic_bound, statistical])
    relative = {name: _ratio_upper(bound, reference)
                for name, bound in component_bounds.items()}
    relative["model_truncation"] = _ratio_upper(model, reference)
    relative["statistical"] = _ratio_upper(statistical, reference)
    systematic_relative = _ratio_upper(systematic_bound, reference)
    total_relative = _ratio_upper(total_bound, reference)
    component_pass = all(
        within_fraction_budget(component_bounds[name], fractions[name], reference)
        for name in ("q", "h", "x")
    )
    model_pass = within_fraction_budget(model, model_fraction, reference)
    statistical_pass = within_fraction_budget(statistical, statistical_fraction, reference)
    total_pass = within_fraction_budget(total_bound, total_fraction, reference)
    return {
        "physical_score": None,
        "force_estimand": "absolute_stout_ground_state_discrete_static_force",
        "force_corner_count": ABSOLUTE_FORCE_CORNER_COUNT,
        "positive_force_scale_lower": reference,
        "component_force_bounds": component_bounds,
        "combined_log_corner_bound": combined_corner_bound,
        "factorized_qhx_bound": component_sum,
        "systematic_force_bound": systematic_bound,
        "total_force_bound": total_bound,
        "component_relative_bounds": relative,
        "systematic_relative_bound": systematic_relative,
        "total_relative_bound": total_relative,
        "limits": {
            "component_fractions": fractions,
            "model_fraction": model_fraction,
            "statistical_fraction": statistical_fraction,
            "total_fraction": total_fraction,
        },
        "component_gates_pass": component_pass,
        "model_gate_pass": model_pass,
        "statistical_gate_pass": statistical_pass,
        "total_gate_pass": total_pass,
        "assumption_only_numeric_gate_pass": (
            component_pass and model_pass and statistical_pass and total_pass
        ),
        "certification_status": "NOT_CERTIFIED_REQUIRES_INDEPENDENT_RECEIPTS_AND_REVIEW",
    }


def propagate_absolute_force_budget_with_combined_hx(
    q_bounds: Sequence[float],
    h_plus_x_bounds: Sequence[float],
    positive_force_scale_lower: float,
    *,
    model_truncation_bound: float = 0.0,
    statistical_halfwidth: float = 0.0,
    component_fractions: Mapping[str, float] | None = None,
    model_fraction: float = 0.01,
    statistical_fraction: float = 0.05,
    total_fraction: float = 0.10,
) -> dict:
    """Propagate a joint ``h+x`` envelope through absolute stout force.

    This route consumes four stout-corner ``q_U`` values and four simultaneous
    ``S_U >= h+x`` values. Because ``h,x >= 0``, the same force-unit envelope
    for ``S_U`` bounds each component individually. It is compared against
    both original component limits, so the tighter limit controls. The joint
    ``h+x`` envelope is counted once in the total systematic bound, since the
    input bounds their sum rather than two unrelated effects.
    """
    reference = _positive(
        positive_force_scale_lower, "positive_force_scale_lower",
    )
    q_values = _flatten_absolute_corner_bounds(q_bounds, "q")
    hx_values = _flatten_absolute_corner_bounds(h_plus_x_bounds, "h_plus_x")
    fractions = dict(COMPONENT_FRACTIONS if component_fractions is None
                     else component_fractions)
    if set(fractions) != {"q", "h", "x"}:
        raise ValueError("component_fractions must specify exactly q, h, and x")
    fractions = {
        name: _positive(value, f"{name}_fraction", allow_zero=True)
        for name, value in fractions.items()
    }
    model_fraction = _positive(model_fraction, "model_fraction", allow_zero=True)
    statistical_fraction = _positive(
        statistical_fraction, "statistical_fraction", allow_zero=True,
    )
    total_fraction = _positive(total_fraction, "total_fraction", allow_zero=True)
    model = _positive(model_truncation_bound, "model_truncation_bound", allow_zero=True)
    statistical = _positive(statistical_halfwidth, "statistical_halfwidth", allow_zero=True)

    q_force_bound = math.fsum(math.log1p(value) for value in q_values)
    hx_force_bound = math.fsum(math.log1p(value) for value in hx_values)
    component_bounds = {
        "q": q_force_bound,
        # Since h,x are nonnegative and h+x <= S, this same S envelope
        # conservatively bounds either component; it is not added twice.
        "h": hx_force_bound,
        "x": hx_force_bound,
    }
    combined_corner_bound = math.fsum(
        _log1p_nonnegative_sum(q, hx)
        for q, hx in zip(q_values, hx_values)
    )
    component_sum = math.fsum((q_force_bound, hx_force_bound))
    relative = {
        name: bound / reference for name, bound in component_bounds.items()
    }
    relative["model_truncation"] = model / reference
    relative["statistical"] = statistical / reference
    systematic_relative = (component_sum + model) / reference
    total_relative = (component_sum + model + statistical) / reference
    component_pass = all(
        relative[name] <= fractions[name] + 1e-14
        for name in ("q", "h", "x")
    )
    model_pass = relative["model_truncation"] <= model_fraction + 1e-14
    statistical_pass = relative["statistical"] <= statistical_fraction + 1e-14
    total_pass = total_relative <= total_fraction + 1e-14
    return {
        "physical_score": None,
        "force_estimand": "absolute_stout_ground_state_discrete_static_force",
        "force_corner_count": ABSOLUTE_FORCE_CORNER_COUNT,
        "positive_force_scale_lower": reference,
        "contamination_route": "joint_nonnegative_h_plus_x_upper",
        "budget_variant": "joint_h_plus_x_bound_with_existing_separate_component_limits",
        "component_gate_scope": "shared_hx_upper_bounds_each_original_h_and_x_gate",
        "component_force_bounds": component_bounds,
        "joint_hx_force_bound": hx_force_bound,
        "combined_log_corner_bound": combined_corner_bound,
        "factorized_q_hx_bound": component_sum,
        "component_relative_bounds": relative,
        "systematic_relative_bound": systematic_relative,
        "total_relative_bound": total_relative,
        "limits": {
            "component_fractions": fractions,
            "model_fraction": model_fraction,
            "statistical_fraction": statistical_fraction,
            "total_fraction": total_fraction,
        },
        "component_gates_pass": component_pass,
        "model_gate_pass": model_pass,
        "statistical_gate_pass": statistical_pass,
        "total_gate_pass": total_pass,
        "assumption_only_numeric_gate_pass": (
            component_pass and model_pass and statistical_pass and total_pass
        ),
        "certification_status": "NOT_CERTIFIED_REQUIRES_INDEPENDENT_RECEIPTS_AND_REVIEW",
        "text_flow": [
            "four stout corners receive simultaneous q_U and combined S_U >= h+x bounds",
            "compute a conservative linear q/h/x envelope with exact outward sums",
            "apply that envelope to both original h and x gates; the tighter x limit controls",
            "count the joint h+x envelope once in the total bound, then add q, model, and statistics",
            "retain the same force-unit and positive-reference requirements",
            "coverage, matched-Nt source identity, and reviewer receipts remain external gates",
        ],
    }


def propagate_absolute_force_budget_with_monotone_q(
    q_corner_bounds: Sequence[float],
    h_plus_x_corner_bounds: Sequence[float],
    positive_force_scale_lower: float,
    *,
    model_truncation_bound: float = 0.0,
    statistical_halfwidth: float = 0.0,
    component_fractions: Mapping[str, float] | None = None,
    model_fraction: float = 0.01,
    statistical_fraction: float = 0.05,
    total_fraction: float = 0.10,
) -> dict:
    """Apply a conditional tighter bound using monotone positive-spectrum q.

    The input corner order is ``R2/T5, R2/T6, R3/T5, R3/T6``.  For the
    forward excited-state term ``q_R(T)=sum_n a_n exp(-gap_n*T)`` with
    ``a_n >= 0`` and ``gap_n > 0``, the effective-energy bias at ``T=5`` is
    ``log1p(q_R(5))-log1p(q_R(6))`` and lies in
    ``[0, log1p(q_R(5))]``.  Its force difference therefore lies in
    ``[-log1p(q_R2(5)), log1p(q_R3(5))]``.  This replaces four q-corner
    triangle terms with the maximum of the two T=5 bounds.

    Write ``s=h+x`` and
    ``log1p(q+s)=log1p(q)+log1p(s/(1+q))``.  The residual is nonnegative and
    bounded by ``log1p(s)`` at each time, without assuming monotonicity of
    thermal/mixed terms.  The resulting force interval is bounded using the
    two crossed endpoint sums.  This is an algebra-only conditional route:
    callers must independently establish positive forward-spectrum q and
    simultaneous coverage of all supplied bounds before using it for a gate.
    """
    reference = _positive(
        positive_force_scale_lower, "positive_force_scale_lower",
    )
    q_values = _flatten_absolute_corner_bounds(q_corner_bounds, "q")
    hx_values = _flatten_absolute_corner_bounds(
        h_plus_x_corner_bounds, "h_plus_x",
    )
    fractions = dict(COMPONENT_FRACTIONS if component_fractions is None
                     else component_fractions)
    if set(fractions) != {"q", "h", "x"}:
        raise ValueError("component_fractions must specify exactly q, h, and x")
    fractions = {
        name: _positive(value, f"{name}_fraction", allow_zero=True)
        for name, value in fractions.items()
    }
    model_fraction = _positive(model_fraction, "model_fraction", allow_zero=True)
    statistical_fraction = _positive(
        statistical_fraction, "statistical_fraction", allow_zero=True,
    )
    total_fraction = _positive(total_fraction, "total_fraction", allow_zero=True)
    model = _positive(model_truncation_bound, "model_truncation_bound", allow_zero=True)
    statistical = _positive(statistical_halfwidth, "statistical_halfwidth", allow_zero=True)

    q_logs = [math.log1p(value) for value in q_values]
    hx_logs = [math.log1p(value) for value in hx_values]
    q_t5_r2, q_t5_r3 = q_logs[0], q_logs[2]
    q_interval = [-q_t5_r2, q_t5_r3]
    q_force_bound = max(q_t5_r2, q_t5_r3)

    hx_interval = [
        -(hx_logs[3] + hx_logs[0]),
        hx_logs[2] + hx_logs[1],
    ]
    hx_force_bound = max(abs(hx_interval[0]), abs(hx_interval[1]))
    component_bounds = {
        "q": q_force_bound,
        # A joint h+x envelope bounds either nonnegative component and is
        # counted only once in the total systematic envelope.
        "h": hx_force_bound,
        "x": hx_force_bound,
    }
    component_relative = {
        name: bound / reference for name, bound in component_bounds.items()
    }
    component_relative["model_truncation"] = model / reference
    component_relative["statistical"] = statistical / reference
    systematic_relative = (q_force_bound + hx_force_bound + model) / reference
    total_relative = (q_force_bound + hx_force_bound + model + statistical) / reference
    component_pass = all(
        component_relative[name] <= fractions[name] + 1e-14
        for name in ("q", "h", "x")
    )
    model_pass = component_relative["model_truncation"] <= model_fraction + 1e-14
    statistical_pass = component_relative["statistical"] <= statistical_fraction + 1e-14
    total_pass = total_relative <= total_fraction + 1e-14
    return {
        "physical_score": None,
        "force_estimand": "absolute_stout_ground_state_discrete_static_force",
        "corner_order": ["R2_T5", "R2_T6", "R3_T5", "R3_T6"],
        "positive_force_scale_lower": reference,
        "contamination_route": "positive_forward_q_monotonicity_plus_joint_hx",
        "q_force_bias_interval": q_interval,
        "q_force_bound": q_force_bound,
        "q_T6_bounds_used_for_audit_only": [q_values[1], q_values[3]],
        "h_plus_x_force_bias_interval": hx_interval,
        "joint_hx_force_bound": hx_force_bound,
        "component_force_bounds": component_bounds,
        "component_relative_bounds": component_relative,
        "systematic_relative_bound": systematic_relative,
        "total_relative_bound": total_relative,
        "limits": {
            "component_fractions": fractions,
            "model_fraction": model_fraction,
            "statistical_fraction": statistical_fraction,
            "total_fraction": total_fraction,
        },
        "component_gates_pass": component_pass,
        "model_gate_pass": model_pass,
        "statistical_gate_pass": statistical_pass,
        "total_gate_pass": total_pass,
        "assumption_only_numeric_gate_pass": (
            component_pass and model_pass and statistical_pass and total_pass
        ),
        "certification_status": "CONDITIONAL_NOT_CERTIFIED_REQUIRES_SPECTRAL_RECEIPTS_AND_REVIEW",
        "assumptions": [
            "q is a nonnegative forward spectral sum with strictly positive gaps",
            "q/h+x bounds jointly cover the four stout corners and match the estimator",
            "thermal and mixed residuals are nonnegative; no time monotonicity is assumed for them",
            "the positive force-scale lower bound and model/statistical bounds are independently covered",
        ],
    }


def propagate_absolute_force_budget_with_joint_monotone_q_log(
    q_corner_bounds: Sequence[float],
    h_plus_x_corner_bounds: Sequence[float],
    positive_force_scale_lower: float,
    *,
    model_truncation_bound: float = 0.0,
    statistical_halfwidth: float = 0.0,
    component_fractions: Mapping[str, float] | None = None,
    model_fraction: float = 0.01,
    statistical_fraction: float = 0.05,
    total_fraction: float = 0.10,
) -> dict:
    """Use a joint log interval for positive ``q`` and nonnegative ``h+x``.

    With ``u=q_R(5)``, ``v=q_R(6)``, ``0 <= v <= u <= Q5`` and
    ``0 <= s_j=(h+x)_R(j) <= S_j``,

        log((1+u+s5)/(1+v+s6)) in [-log1p(S6), log1p(Q5+S5)].

    The lower endpoint follows from ``(1+u)/(1+v+S6) >= 1/(1+S6)``;
    the upper endpoint follows by dropping the denominator excess. Subtracting
    the R=2 interval from the R=3 interval gives the force correction. This
    preserves the existing separate q and h+x component gates and only
    replaces their summed contribution to the total gate. All bounds must
    already be simultaneous, estimator-matched and independently covered.
    """
    reference = _positive(
        positive_force_scale_lower, "positive_force_scale_lower",
    )
    q_values = _flatten_absolute_corner_bounds(q_corner_bounds, "q")
    hx_values = _flatten_absolute_corner_bounds(
        h_plus_x_corner_bounds, "h_plus_x",
    )
    fractions = dict(COMPONENT_FRACTIONS if component_fractions is None
                     else component_fractions)
    if set(fractions) != {"q", "h", "x"}:
        raise ValueError("component_fractions must specify exactly q, h, and x")
    fractions = {
        name: _positive(value, f"{name}_fraction", allow_zero=True)
        for name, value in fractions.items()
    }
    model_fraction = _positive(model_fraction, "model_fraction", allow_zero=True)
    statistical_fraction = _positive(
        statistical_fraction, "statistical_fraction", allow_zero=True,
    )
    total_fraction = _positive(total_fraction, "total_fraction", allow_zero=True)
    model = _positive(model_truncation_bound, "model_truncation_bound", allow_zero=True)
    statistical = _positive(statistical_halfwidth, "statistical_halfwidth", allow_zero=True)

    q_t5_r2, q_t5_r3 = math.log1p(q_values[0]), math.log1p(q_values[2])
    q_interval = [-q_t5_r2, q_t5_r3]
    q_force_bound = max(q_t5_r2, q_t5_r3)
    hx_logs = [math.log1p(value) for value in hx_values]
    hx_interval = [-(hx_logs[3] + hx_logs[0]), hx_logs[2] + hx_logs[1]]
    hx_force_bound = max(abs(hx_interval[0]), abs(hx_interval[1]))

    # Per-R interval order is [R2 lower, R2 upper, R3 lower, R3 upper].
    r2_interval = [-hx_logs[1], _log1p_nonnegative_sum(q_values[0], hx_values[0])]
    r3_interval = [-hx_logs[3], _log1p_nonnegative_sum(q_values[2], hx_values[2])]
    force_interval = [r3_interval[0] - r2_interval[1],
                      r3_interval[1] - r2_interval[0]]
    joint_force_bound = max(abs(force_interval[0]), abs(force_interval[1]))

    component_bounds = {
        "q": q_force_bound,
        "h": hx_force_bound,
        "x": hx_force_bound,
    }
    relative = {name: value / reference for name, value in component_bounds.items()}
    relative["model_truncation"] = model / reference
    relative["statistical"] = statistical / reference
    systematic_relative = (joint_force_bound + model) / reference
    total_relative = (joint_force_bound + model + statistical) / reference
    component_pass = all(
        relative[name] <= fractions[name] + 1e-14
        for name in ("q", "h", "x")
    )
    model_pass = relative["model_truncation"] <= model_fraction + 1e-14
    statistical_pass = relative["statistical"] <= statistical_fraction + 1e-14
    total_pass = total_relative <= total_fraction + 1e-14
    return {
        "physical_score": None,
        "force_estimand": "absolute_stout_ground_state_discrete_static_force",
        "corner_order": ["R2_T5", "R2_T6", "R3_T5", "R3_T6"],
        "positive_force_scale_lower": reference,
        "contamination_route": "joint_log_interval_positive_forward_q_plus_nonnegative_hx",
        "q_force_bias_interval": q_interval,
        "q_force_bound": q_force_bound,
        "q_T6_bounds_used_for_audit_only": [q_values[1], q_values[3]],
        "h_plus_x_force_bias_interval": hx_interval,
        "joint_hx_force_bound": hx_force_bound,
        "per_R_total_log_intervals": {
            "R2": r2_interval,
            "R3": r3_interval,
        },
        "joint_force_bias_interval": force_interval,
        "joint_force_bound": joint_force_bound,
        "component_force_bounds": component_bounds,
        "component_relative_bounds": relative,
        "systematic_relative_bound": systematic_relative,
        "total_relative_bound": total_relative,
        "factorized_total_relative_bound": (
            q_force_bound + hx_force_bound + model + statistical
        ) / reference,
        "limits": {
            "component_fractions": fractions,
            "model_fraction": model_fraction,
            "statistical_fraction": statistical_fraction,
            "total_fraction": total_fraction,
        },
        "component_gates_pass": component_pass,
        "model_gate_pass": model_pass,
        "statistical_gate_pass": statistical_pass,
        "total_gate_pass": total_pass,
        "assumption_only_numeric_gate_pass": (
            component_pass and model_pass and statistical_pass and total_pass
        ),
        "certification_status": "CONDITIONAL_NOT_CERTIFIED_REQUIRES_SPECTRAL_RECEIPTS_AND_REVIEW",
        "assumptions": [
            "q is a nonnegative forward spectral sum with strictly positive gaps, hence q(6) <= q(5)",
            "q/h+x bounds jointly cover the four stout corners and match the estimator",
            "thermal and mixed residual s=h+x are nonnegative; no time monotonicity is assumed for s",
            "the positive force-scale lower bound and model/statistical bounds are independently covered",
        ],
        "text_flow": [
            "bound each R correction by [-log1p(S6), log1p(Q5+S5)]",
            "form the R=3 minus R=2 interval using crossed endpoints",
            "keep q and h+x component gates, but replace their factorized total sum by the joint force interval",
            "coverage, matched-Nt source identity, and reviewer receipts remain external gates",
        ],
    }


def propagate_absolute_force_budget_with_monotone_qh_joint_log(
    q_corner_bounds: Sequence[float],
    h_corner_bounds: Sequence[float],
    x_corner_bounds: Sequence[float],
    positive_force_scale_lower: float,
    *,
    model_truncation_bound: float = 0.0,
    statistical_halfwidth: float = 0.0,
    component_fractions: Mapping[str, float] | None = None,
    model_fraction: float = 0.01,
    statistical_fraction: float = 0.05,
    total_fraction: float = 0.10,
) -> dict:
    """Use positive forward-q and backward-thermal monotonicity jointly.

    The four input corners are ordered ``R2/T5, R2/T6, R3/T5, R3/T6``.
    Under a positive finite-Nt transfer representation, ``q(6) <= q(5)``
    and ``h(5) <= h(6)``; the mixed contribution ``x`` is nonnegative but
    has no assumed time monotonicity. For one radius, the total log correction

        D_R = log((1+q5+h5+x5)/(1+q6+h6+x6))

    lies in ``[-log1p(H6+X6), log1p(Q5+X5)]``. The lower bound uses
    ``q5 >= q6`` and ``h6 >= h5``; the upper bound uses ``h6 >= h5`` and
    drops the nonnegative denominator excess. The returned force interval is
    the R=3 interval minus the R=2 interval.

    Separate component screens are retained: q uses its forward monotonicity,
    h uses monotonicity of ``h/(1+q)``, and x uses only its nonnegative
    corner caps. The tighter joint force interval replaces the sum of these
    separate bounds only for the total systematic gate. All supplied bounds
    must already be simultaneous, estimator-matched and independently
    covered; this routine does not check the spectral premises or certify a
    production force.
    """
    reference = _positive(
        positive_force_scale_lower, "positive_force_scale_lower",
    )
    q_values = _flatten_absolute_corner_bounds(q_corner_bounds, "q")
    h_values = _flatten_absolute_corner_bounds(h_corner_bounds, "h")
    x_values = _flatten_absolute_corner_bounds(x_corner_bounds, "x")
    fractions = dict(COMPONENT_FRACTIONS if component_fractions is None
                     else component_fractions)
    if set(fractions) != {"q", "h", "x"}:
        raise ValueError("component_fractions must specify exactly q, h, and x")
    fractions = {
        name: _positive(value, f"{name}_fraction", allow_zero=True)
        for name, value in fractions.items()
    }
    model_fraction = _positive(model_fraction, "model_fraction", allow_zero=True)
    statistical_fraction = _positive(
        statistical_fraction, "statistical_fraction", allow_zero=True,
    )
    total_fraction = _positive(total_fraction, "total_fraction", allow_zero=True)
    model = _positive(model_truncation_bound, "model_truncation_bound",
                      allow_zero=True)
    statistical = _positive(statistical_halfwidth, "statistical_halfwidth",
                             allow_zero=True)

    q_logs = [math.log1p(value) for value in q_values]
    h_logs = [math.log1p(value) for value in h_values]
    x_logs = [math.log1p(value) for value in x_values]
    q_interval = [-q_logs[0], q_logs[2]]
    h_interval = [-h_logs[3], h_logs[1]]
    x_interval = [-(x_logs[3] + x_logs[0]), x_logs[2] + x_logs[1]]
    component_bounds = {
        "q": max(abs(q_interval[0]), abs(q_interval[1])),
        "h": max(abs(h_interval[0]), abs(h_interval[1])),
        "x": max(abs(x_interval[0]), abs(x_interval[1])),
    }

    r2_interval = [
        -_log1p_nonnegative_sum(h_values[1], x_values[1]),
        _log1p_nonnegative_sum(q_values[0], x_values[0]),
    ]
    r3_interval = [
        -_log1p_nonnegative_sum(h_values[3], x_values[3]),
        _log1p_nonnegative_sum(q_values[2], x_values[2]),
    ]
    force_interval = [
        r3_interval[0] - r2_interval[1],
        r3_interval[1] - r2_interval[0],
    ]
    joint_force_bound = max(abs(force_interval[0]), abs(force_interval[1]))

    component_sum = math.fsum(component_bounds.values())
    relative = {name: value / reference
                for name, value in component_bounds.items()}
    relative["model_truncation"] = model / reference
    relative["statistical"] = statistical / reference
    systematic_relative = (joint_force_bound + model) / reference
    total_relative = (joint_force_bound + model + statistical) / reference
    component_pass = all(
        relative[name] <= fractions[name] + 1e-14
        for name in ("q", "h", "x")
    )
    model_pass = relative["model_truncation"] <= model_fraction + 1e-14
    statistical_pass = relative["statistical"] <= statistical_fraction + 1e-14
    total_pass = total_relative <= total_fraction + 1e-14
    return {
        "physical_score": None,
        "force_estimand": "absolute_stout_ground_state_discrete_static_force",
        "contamination_route": "positive_forward_q_plus_backward_h_monotonicity_joint_log",
        "corner_order": ["R2_T5", "R2_T6", "R3_T5", "R3_T6"],
        "positive_force_scale_lower": reference,
        "q_force_bias_interval": q_interval,
        "h_force_bias_interval": h_interval,
        "x_force_bias_interval": x_interval,
        "component_force_bounds": component_bounds,
        "factorized_component_sum": component_sum,
        "per_R_total_log_intervals": {"R2": r2_interval, "R3": r3_interval},
        "joint_force_bias_interval": force_interval,
        "joint_force_bound": joint_force_bound,
        "q_T6_bounds_used_for_audit_only": [q_values[1], q_values[3]],
        "h_T5_bounds_used_for_audit_only": [h_values[0], h_values[2]],
        "component_relative_bounds": relative,
        "systematic_relative_bound": systematic_relative,
        "total_relative_bound": total_relative,
        "factorized_total_relative_bound": (
            component_sum + model + statistical
        ) / reference,
        "limits": {
            "component_fractions": fractions,
            "model_fraction": model_fraction,
            "statistical_fraction": statistical_fraction,
            "total_fraction": total_fraction,
        },
        "component_gates_pass": component_pass,
        "model_gate_pass": model_pass,
        "statistical_gate_pass": statistical_pass,
        "total_gate_pass": total_pass,
        "assumption_only_numeric_gate_pass": (
            component_pass and model_pass and statistical_pass and total_pass
        ),
        "certification_status": "CONDITIONAL_NOT_CERTIFIED_REQUIRES_SPECTRAL_RECEIPTS_AND_REVIEW",
        "assumptions": [
            "q is nonnegative forward spectrum, so q(6) <= q(5)",
            "h is a nonnegative backward thermal spectrum, so h(5) <= h(6)",
            "x is nonnegative but has no assumed monotonicity",
            "q/h/x bounds jointly cover the four stout corners and match the estimator",
            "positive force-scale lower bound and model/statistical bounds are independently covered",
        ],
        "text_flow": [
            "factor each total log correction into q, h/(1+q), and x/(1+q+h)",
            "use q decreasing and h increasing to form separate component screens",
            "use the joint per-R interval [-log1p(H6+X6), log1p(Q5+X5)]",
            "cross R=3 and R=2 endpoints for the total force interval",
            "keep component gates and replace only the total systematic sum",
            "missing spectral, source, coverage, or reviewer receipt -> ABSTAIN",
        ],
    }


def propagate_force_budget(
    qhx_bounds: Mapping[str, Sequence[Sequence[float]]],
    reference_force_lower: float,
    *,
    model_truncation_bound: float = 0.0,
    statistical_halfwidth: float = 0.0,
    component_fractions: Mapping[str, float] | None = None,
    model_fraction: float = 0.01,
    statistical_fraction: float = 0.05,
    total_fraction: float = 0.10,
) -> dict:
    """Propagate eight loop-level q/h/x bounds through the force contrast.

    For each kernel, the finite-Nt correction is
    `delta=log(1+q+h+x)`. The candidate-minus-reference force contrast has
    eight signed loop-corner terms. Triangle inequality and
    `log(1+q+h+x) <= log(1+q)+log(1+h)+log(1+x)` yield separate, conservative
    q/h/x force-unit envelopes suitable for comparison with allocated budgets.
    """
    if not isinstance(qhx_bounds, Mapping) or set(qhx_bounds) != {"q", "h", "x"}:
        raise ValueError("qhx_bounds must contain exactly q, h, and x")
    reference = _positive(reference_force_lower, "reference_force_lower")
    qhx = {name: _flatten_corner_bounds(qhx_bounds[name], name)
           for name in ("q", "h", "x")}
    fractions = dict(COMPONENT_FRACTIONS if component_fractions is None
                     else component_fractions)
    if set(fractions) != {"q", "h", "x"}:
        raise ValueError("component_fractions must specify exactly q, h, and x")
    fractions = {name: _positive(value, f"{name}_fraction", allow_zero=True)
                 for name, value in fractions.items()}
    model_fraction = _positive(model_fraction, "model_fraction", allow_zero=True)
    statistical_fraction = _positive(statistical_fraction, "statistical_fraction",
                                     allow_zero=True)
    total_fraction = _positive(total_fraction, "total_fraction", allow_zero=True)
    model = _positive(model_truncation_bound, "model_truncation_bound",
                      allow_zero=True)
    statistical = _positive(statistical_halfwidth, "statistical_halfwidth",
                             allow_zero=True)

    component_bounds = {
        name: math.fsum(math.log1p(value) for value in values)
        for name, values in qhx.items()
    }
    combined_corner_bound = math.fsum(
        math.log1p(q + h + x)
        for q, h, x in zip(qhx["q"], qhx["h"], qhx["x"])
    )
    component_sum = math.fsum(component_bounds.values())
    relative = {name: bound / reference
                for name, bound in component_bounds.items()}
    relative["model_truncation"] = model / reference
    relative["statistical"] = statistical / reference
    systematic_relative = (component_sum + model) / reference
    total_relative = (component_sum + model + statistical) / reference
    component_pass = all(relative[name] <= fractions[name] + 1e-14
                         for name in ("q", "h", "x"))
    model_pass = relative["model_truncation"] <= model_fraction + 1e-14
    statistical_pass = relative["statistical"] <= statistical_fraction + 1e-14
    total_pass = total_relative <= total_fraction + 1e-14
    return {
        "physical_score": None,
        "force_corner_count": FORCE_CORNER_COUNT,
        "reference_force_lower": reference,
        "component_force_bounds": component_bounds,
        "combined_log_corner_bound": combined_corner_bound,
        "factorized_qhx_bound": component_sum,
        "component_relative_bounds": relative,
        "systematic_relative_bound": systematic_relative,
        "total_relative_bound": total_relative,
        "limits": {
            "component_fractions": fractions,
            "model_fraction": model_fraction,
            "statistical_fraction": statistical_fraction,
            "total_fraction": total_fraction,
        },
        "component_gates_pass": component_pass,
        "model_gate_pass": model_pass,
        "statistical_gate_pass": statistical_pass,
        "total_gate_pass": total_pass,
        "assumption_only_numeric_gate_pass": (
            component_pass and model_pass and statistical_pass and total_pass
        ),
        "certification_status": "NOT_CERTIFIED_REQUIRES_INDEPENDENT_RECEIPTS_AND_REVIEW",
    }
