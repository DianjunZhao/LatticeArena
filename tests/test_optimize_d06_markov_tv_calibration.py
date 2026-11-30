import numpy as np
import pytest

from tasks.optimize_gaussian.bounded_block_risk import R_STAR
from tasks.optimize_gaussian.d06_markov_tv_calibration import (
    ALPHA_TOTAL,
    GAMMA_PS,
    INITIAL_TV,
    PI,
    P,
    known_chain_contract,
    score_maps,
    simulate,
    _wilson_interval,
)


def test_synthetic_nonreversible_macroblock_contract_is_exact():
    details = known_chain_contract()
    assert np.allclose(P.sum(axis=1), 1.0)
    assert np.allclose(PI @ P, PI)
    assert details["reversible"] is False
    assert details["nontrivial_squared_singular_value"] == pytest.approx(0.31)
    assert details["gamma_ps"] == pytest.approx(GAMMA_PS)
    assert details["gamma_ps_supremum_at_k"] == 1
    assert details["first_saved_state_tv_exact"] == pytest.approx(INITIAL_TV)


def test_synthetic_score_maps_hit_threshold_and_strict_effect_cases():
    maps = score_maps()
    boundary = maps["threshold_boundary"]
    strong = maps["strong_effect"]
    assert boundary.shape == strong.shape == (3, 3)
    assert np.all((boundary >= 0.0) & (boundary <= 1.0))
    assert np.all((strong >= 0.0) & (strong <= 1.0))
    boundary_means = PI @ boundary
    boundary_contrasts = boundary_means[1:] - R_STAR * boundary_means[0]
    assert boundary_contrasts == pytest.approx([0.0, 0.0], abs=2e-16)
    strong_means = PI @ strong
    strong_contrasts = strong_means[1:] - R_STAR * strong_means[0]
    assert np.all(strong_contrasts > 0.0)


def test_screen_is_seed_reproducible_and_keeps_synthetic_score_unset():
    first = simulate(n_paths=12, n_blocks=100, seed=7)
    second = simulate(n_paths=12, n_blocks=100, seed=7)
    assert first == second
    assert first["physical_score"] is None
    assert first["certified"] is False
    assert first["alpha_stationary"] == pytest.approx(ALPHA_TOTAL - INITIAL_TV)
    assert first["alpha_per_event"] == pytest.approx((ALPHA_TOTAL - INITIAL_TV) / 3)
    assert first["aggregate_denominators"]["planned"] == 24
    assert first["aggregate_denominators"]["failed"] == 0
    assert (
        first["aggregate_denominators"]["valid"]
        + first["aggregate_denominators"]["abstained"]
        == first["aggregate_denominators"]["planned"]
    )


def test_wilson_monte_carlo_interval_contains_observed_rate_at_boundaries():
    assert _wilson_interval(0, 2000)[0] == 0.0
    assert _wilson_interval(2000, 2000)[1] == 1.0
    for successes in (0, 1, 999, 1000):
        lower, upper = _wilson_interval(successes, 1000)
        assert lower <= successes / 1000 <= upper
