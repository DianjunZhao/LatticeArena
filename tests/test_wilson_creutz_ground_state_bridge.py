from __future__ import annotations

import itertools
import math

import pytest

from tasks.wilson_loop.creutz_ground_state_bridge import (
    creutz_ground_state_log_residual_bound,
)


def _creutz(w: dict[tuple[int, int], float], r: int, t: int) -> float:
    return (math.log(w[r + 1, t]) - math.log(w[r + 1, t + 1])
            - math.log(w[r, t]) + math.log(w[r, t + 1]))


def test_all_four_cell_endpoint_residuals_fit_log_envelope() -> None:
    r, t = 2, 5
    energies = {r: 0.41, r + 1: 0.66}
    amplitudes = {r: 0.83, r + 1: 1.24}
    epsilons = [0.02, 0.05, 0.03, 0.01]
    result = creutz_ground_state_log_residual_bound(
        epsilons, reference_force_lower=0.20,
    )
    assert result["status"] == "CONDITIONAL_NOT_CERTIFIED"
    assert result["corner_order"] == ["Rplus_T", "Rplus_Tplus1", "R_T", "R_Tplus1"]
    assert result["physical_score"] is None
    assert result["relative_force_bias_bound"] == pytest.approx(
        result["absolute_force_bias_bound"] / 0.20
    )

    observed_biases = []
    signed_interval = result["signed_force_bias_interval"]
    for signs in itertools.product((-1.0, 1.0), repeat=4):
        residual = dict(zip(result["corner_order"],
                            (sign * eps for sign, eps in zip(signs, epsilons))))
        loops = {}
        for radius in (r, r + 1):
            for time in (t, t + 1):
                key = ("Rplus_" if radius == r + 1 else "R_") + (
                    "Tplus1" if time == t + 1 else "T"
                )
                loops[radius, time] = (
                    amplitudes[radius] * math.exp(-energies[radius] * time)
                    * (1.0 + residual[key])
                )
        truth = energies[r + 1] - energies[r]
        bias = _creutz(loops, r, t) - truth
        observed_biases.append(abs(bias))
        assert abs(bias) <= result["absolute_force_bias_bound"] + 2e-14
        assert signed_interval[0] - 2e-14 <= bias <= signed_interval[1] + 2e-14
    assert max(observed_biases) <= result["absolute_force_bias_bound"] + 2e-14
    assert (result["signed_force_absolute_bias_bound"]
            <= result["symmetric_force_bias_bound_outward"])
    zero = creutz_ground_state_log_residual_bound([0.0] * 4)
    assert zero["signed_force_bias_interval"] == [0.0, 0.0]
    assert zero["symmetric_force_bias_bound_outward"] == 0.0
    assert result["signed_relative_force_absolute_bias_bound"] == pytest.approx(
        result["signed_force_absolute_bias_bound"] / 0.20,
    )
    assert (result["signed_relative_force_absolute_bias_bound"]
            <= result["symmetric_relative_force_bias_bound_outward"])


@pytest.mark.parametrize("bad", [-1e-6, 1.0, math.inf, math.nan, True])
def test_relative_error_domain_fails_closed(bad: float) -> None:
    with pytest.raises((TypeError, ValueError)):
        creutz_ground_state_log_residual_bound([0.01, bad, 0.01, 0.01])


def test_near_unit_error_remains_finite_but_nonpositive_reference_is_rejected() -> None:
    near_one = math.nextafter(1.0, 0.0)
    result = creutz_ground_state_log_residual_bound([near_one, 0.0, 0.0, 0.0])
    assert math.isfinite(result["absolute_force_bias_bound"])
    assert result["absolute_force_bias_bound"] >= -math.log1p(-near_one)
    assert result["absolute_force_bias_bound"] - -math.log1p(-near_one) < 1e-12
    assert len(result["signed_force_bias_interval"]) == 2
    assert (result["signed_force_absolute_bias_bound"]
            <= result["symmetric_force_bias_bound_outward"])
    with pytest.raises(ValueError, match="reference_force_lower"):
        creutz_ground_state_log_residual_bound([0.01] * 4, reference_force_lower=0.0)
    with pytest.raises(ValueError, match="four signed-log cells"):
        creutz_ground_state_log_residual_bound([0.01] * 3)
