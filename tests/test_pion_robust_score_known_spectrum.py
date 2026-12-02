"""Known-spectrum edge controls for the synthetic Pion score envelope."""
import hashlib
import json
from pathlib import Path

from tasks.pion_projection.robust_score_known_spectrum_diagnostic import run


def test_known_spectrum_inside_boundary_outside_signed_and_low_overlap(tmp_path):
    output = tmp_path / "known-spectrum"
    summary = run(output)
    assert summary["classification"] == "SYNTHETIC_KNOWN_SPECTRUM_AND_PANEL_STRESS_ONLY"
    assert summary["certified"] is False and summary["physical_score"] is None
    assert summary["reference_cell_denominator"] == {
        "planned": 24, "valid": 24, "failed": 0, "abstained": 0,
    }
    assert summary["score_panel_replica_denominator"]["planned"] == 3072
    cases = summary["case_results"]
    for case_id in (
        "true_mass_inside_F0", "true_mass_on_F0_boundary",
        "true_mass_outside_F0", "signed_excited_cancellation_at_t2",
    ):
        assert cases[case_id]["score_status"] in {
            "DIAGNOSTIC_ENVELOPE_FAVORS_CANDIDATE",
            "DIAGNOSTIC_ENVELOPE_FAVORS_BASELINE",
            "DIAGNOSTIC_ENVELOPE_CROSSES_EQUALITY",
        }
        assert len(cases[case_id]["per_reference"]) == 6
    for case_id in ("true_mass_inside_F0", "true_mass_on_F0_boundary"):
        ratios = cases[case_id]["oracle_point_ratio_by_reference"]
        assert min(ratios) < 1.0 < max(ratios)
    outside = cases["true_mass_outside_F0"]["oracle_point_ratio_by_reference"]
    assert max(outside) < 1.0
    signed = cases["signed_excited_cancellation_at_t2"]
    assert signed["candidate_excited_ratio"] < 0.0
    assert abs(signed["oracle_correlation_at_t2"]) < 1e-14

    failed = summary["low_overlap_failure_denominator"]
    assert failed["planned"] == 1 and failed["valid"] == 0 and failed["failed"] == 1
    assert "Amplitude not identified" in failed["failure_reason"]
    assert (output / "known_spectrum_reference_scores.png").is_file()
    for name, expected in json.loads((output / "source_hashes.json").read_text()).items():
        assert hashlib.sha256(Path(name).read_bytes()).hexdigest() == expected
    for name, expected in json.loads((output / "artifact_hashes.json").read_text())["artifacts"].items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == expected
