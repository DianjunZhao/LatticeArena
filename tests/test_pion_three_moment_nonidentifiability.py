from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from tasks.pion_projection.third_moment_nonidentifiability_diagnostic import (
    BASE_NODES,
    BASE_WEIGHTS,
    GROUND_NODE,
    GROUND_WEIGHT,
    LAGRANGE_AT_GROUND,
    _moments,
    build,
)


ROOT = Path(__file__).resolve().parents[1]


def test_positive_alternative_has_exactly_equal_moments_through_degree_three():
    adjusted = tuple(
        weight - GROUND_WEIGHT * coefficient
        for weight, coefficient in zip(BASE_WEIGHTS, LAGRANGE_AT_GROUND)
    )
    alternative_nodes = (GROUND_NODE, *BASE_NODES)
    alternative_weights = (GROUND_WEIGHT, *adjusted)
    assert all(weight > 0 for weight in alternative_weights)
    assert sum(BASE_WEIGHTS) == sum(alternative_weights) == Fraction(1)
    assert _moments(BASE_NODES, BASE_WEIGHTS, 3) == _moments(
        alternative_nodes, alternative_weights, 3,
    )
    assert min(alternative_nodes) == Fraction(5, 4)
    assert min(BASE_NODES) == Fraction(3, 2)


def test_report_records_exact_identity_plot_and_physical_abstention(tmp_path):
    output = tmp_path / "pion-three-moment-alias"
    summary = build(output)
    assert summary["status"] == "EXACT_NONIDENTIFIABILITY_WITNESS_FOR_MOMENTS_0_TO_3"
    assert all(row["difference"] == "0/1" for row in summary["moments_m0_to_m3"])
    assert summary["ground_energy_gap"] > 0.26
    assert summary["denominators"]["physical_anchor_inputs"] == {
        "planned": 1, "valid": 0, "failed": 0, "abstained": 1,
    }
    assert (output / "three_moment_ground_alias.png").is_file()
    protocol = json.loads((output / "protocol.json").read_text())
    assert hashlib.sha256(
        (ROOT / "tasks/pion_projection/third_moment_nonidentifiability_diagnostic.py").read_bytes()
    ).hexdigest() == protocol["source_hashes"]["diagnostic"]
    assert hashlib.sha256((ROOT / "tests/test_pion_three_moment_nonidentifiability.py").read_bytes()).hexdigest() == protocol["source_hashes"]["test"]
    artifacts = json.loads((output / "artifact_hashes.json").read_text())
    assert all(
        hashlib.sha256((output / name).read_bytes()).hexdigest() == digest
        for name, digest in artifacts.items()
    )
