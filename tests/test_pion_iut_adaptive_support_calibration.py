from __future__ import annotations

import hashlib
import json
from pathlib import Path

from tasks.pion_projection.iut_adaptive_support_calibration_diagnostic import (
    _SOURCES,
    build as build_diagnostic,
)


def test_iid_calibration_reports_null_power_coverage_and_hashes(tmp_path):
    output = tmp_path / "adaptive-calibration"
    summary = build_diagnostic(output)
    assert summary["status"] == "SYNTHETIC_IID_CALIBRATION_ONLY"
    assert len(summary["scenarios"]) == 6
    scenarios = {row["scenario"]: row for row in summary["scenarios"]}
    one_null = scenarios["one fixed true null; two positive components"]
    for route in ("adaptive", "fixed_support"):
        assert one_null["route_results"][route]["joint_release_rate"] < 0.001

    dependent = scenarios[
        "single null; score-dependent target interval with full coverage"
    ]
    assert dependent["target_set_coverage_empirical"] == 1.0
    assert dependent["target_set_miss_count"] == 0
    miss = scenarios["single null; score-dependent target interval with 0.9% miss"]
    assert 0.985 < miss["target_set_coverage_empirical"] < 0.997
    assert 0.004 < miss["route_results"]["adaptive"]["joint_release_rate"] < 0.02

    near_alt = scenarios["near alternative mean 0.09"]
    assert near_alt["route_results"]["adaptive"]["joint_release_rate"] > (
        near_alt["route_results"]["fixed_support"]["joint_release_rate"]
    )
    assert summary["physical_evidence_denominator"]["valid"] == 0
    assert summary["physical_score"] is None

    protocol = json.loads((output / "protocol.json").read_text())
    for name, path in _SOURCES.items():
        assert hashlib.sha256(path.read_bytes()).hexdigest() == protocol["source_hashes"][name]
    artifacts = json.loads((output / "artifact_hashes.json").read_text())
    assert all(
        hashlib.sha256((output / name).read_bytes()).hexdigest() == digest
        for name, digest in artifacts.items()
    )
    assert (output / "synthetic_null_power.png").is_file()
