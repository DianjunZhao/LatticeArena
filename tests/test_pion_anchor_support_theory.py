"""Checks for the T=16 one-state anchor-ratio support counterexample."""
import numpy as np
import pytest

from tasks.pion_projection.anchor_support_theory_diagnostic import (
    MASS_SUPPORT,
    anchor_ratio_from_correlator,
    one_state_correlator,
)


@pytest.mark.parametrize("energy", [0.0, 0.1, 0.5, 2.0, 3.0, 4.0, 6.0])
def test_periodic_single_state_anchor_ratio_is_cosh_energy(energy):
    ratio = anchor_ratio_from_correlator(energy)
    assert np.isclose(ratio, np.cosh(energy), rtol=2e-12, atol=2e-12)
    assert np.isclose(np.arccosh(ratio), energy, rtol=2e-12, atol=2e-12)


def test_frozen_support_is_not_implied_by_positive_periodic_spectral_form():
    assert np.arccosh(anchor_ratio_from_correlator(0.0)) < MASS_SUPPORT[0]
    assert np.arccosh(anchor_ratio_from_correlator(4.0)) > MASS_SUPPORT[1]
    assert anchor_ratio_from_correlator(4.0) > np.cosh(MASS_SUPPORT[1])
    assert one_state_correlator(4.0, 4) > 0.0


@pytest.mark.parametrize("energy", [-0.1, float("inf"), float("nan")])
def test_single_state_correlator_rejects_invalid_energy(energy):
    with pytest.raises(ValueError):
        one_state_correlator(energy, 4)
