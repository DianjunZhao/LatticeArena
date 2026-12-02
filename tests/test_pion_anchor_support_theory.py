"""Checks for the T=16 one-state anchor-ratio support counterexample."""
import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

from tasks.pion_projection.anchor_support_theory_diagnostic import (
    MASS_SUPPORT,
    anchor_ratio_from_correlator,
    one_state_correlator,
    run,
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


def test_support_diagnostic_writes_complete_hash_bound_report(tmp_path):
    output = tmp_path / "support"
    result = run(output)
    assert result["certified"] is False
    assert result["physical_evidence_denominator"] == {
        "planned": 1, "valid": 0, "failed": 0, "abstained": 1,
    }
    assert result["selected_policy"]["clip_out_of_support_states"] is False
    assert (output / "anchor_ratio_support.png").is_file()
    manifest = json.loads((output / "artifact_hashes.json").read_text())["artifacts"]
    for name, expected in manifest.items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == expected
    source_hashes = json.loads((output / "source_hashes.json").read_text())
    for name, expected in source_hashes.items():
        assert hashlib.sha256(Path(name).read_bytes()).hexdigest() == expected


@pytest.mark.parametrize("energy", [-0.1, float("inf"), float("nan")])
def test_single_state_correlator_rejects_invalid_energy(energy):
    with pytest.raises(ValueError):
        one_state_correlator(energy, 4)
