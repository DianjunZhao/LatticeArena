import math

import pytest

from tasks.pion_projection.anchor_spectral_interval import (
    propagate_ground_mass_second_moment_interval,
)


def _two_state_c(time: int) -> float:
    masses = (0.15, 0.90)
    t4_weights = (0.70, 0.30)
    return math.fsum(
        weight * math.cosh(mass * (8 - time)) / math.cosh(4.0 * mass)
        for mass, weight in zip(masses, t4_weights)
    )


def _degenerate_interval(value: float) -> tuple[float, float]:
    return value, value


def test_overlap_floor_boundary_matches_exact_two_state_fixture():
    means = {time: _two_state_c(time) for time in range(2, 7)}

    valid_floor = propagate_ground_mass_second_moment_interval(
        c2_mean_interval=_degenerate_interval(means[2]),
        c3_mean_interval=_degenerate_interval(means[3]),
        c4_mean_interval=_degenerate_interval(means[4]),
        c5_mean_interval=_degenerate_interval(means[5]),
        c6_mean_interval=_degenerate_interval(means[6]),
        ground_weight_floor=0.70,
        score_scale_R=2.9,
    )
    false_floor = propagate_ground_mass_second_moment_interval(
        c2_mean_interval=_degenerate_interval(means[2]),
        c3_mean_interval=_degenerate_interval(means[3]),
        c4_mean_interval=_degenerate_interval(means[4]),
        c5_mean_interval=_degenerate_interval(means[5]),
        c6_mean_interval=_degenerate_interval(means[6]),
        ground_weight_floor=0.75,
        score_scale_R=2.9,
    )

    valid_interval = valid_floor["ground_mass_identified_interval"]
    false_interval = false_floor["ground_mass_identified_interval"]
    assert valid_interval[0] == pytest.approx(0.15, abs=1e-10)
    assert valid_interval[1] == pytest.approx(0.519156214, abs=1e-9)
    assert 0.70 < 0.75  # the latter claimed floor contradicts the known toy weight
    assert not (false_interval[0] <= 0.15 <= false_interval[1])
    assert false_interval[0] == pytest.approx(0.228473747, abs=1e-9)


def test_small_eigenvalue_tail_moment_and_clipping_constants():
    q = 1.0 * 2.0
    nu = 2.01
    A, s0, K, R, tau = 1.0, 1.0, 0.01, 2.9, 10.0
    moment = A**2 * (s0 ** (-q) + K * nu / (nu - q) * s0 ** (nu - q))
    clipping_constant = (2.0 - 1.0) ** (2.0 - 1.0) / 2.0**2
    bias_at_tau = moment * tau ** (1.0 - 2.0) * clipping_constant
    tau_for_budget = (moment * clipping_constant / (0.01 * R)) ** (1.0 / (2.0 - 1.0))
    near_boundary_moment = A**2 * (1.0 + K * 2.0001 / (2.0001 - q))

    assert moment == pytest.approx(3.01)
    assert bias_at_tau == pytest.approx(0.07525)
    assert tau_for_budget == pytest.approx(25.948275862068964)
    assert q == 2.0
    assert near_boundary_moment > 200.0
