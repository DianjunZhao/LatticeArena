from __future__ import annotations

import hashlib
import json
from pathlib import Path

from tasks.pion_projection.anchor_ground_overlap_tail_diagnostic import build


def test_anchor_overlap_tail_diagnostic_records_truth_and_abstention(tmp_path):
    output = tmp_path / "anchor-tail"
    summary = build(output)

    assert summary["status"] == "SYNTHETIC_THEORY_BOUNDARY_DIAGNOSTIC_ONLY"
    anchor = summary["anchor_fixture"]["cases"]
    assert len(anchor) == 6
    exact_floor = next(row for row in anchor if row["eta_floor"] == 0.70)
    assert exact_floor["identified_set_contains_toy_truth"]
    assert exact_floor["ground_mass_lower"] <= 0.15
    false_floor = next(row for row in anchor if row["eta_floor"] == 0.75)
    assert not false_floor["premise_holds_for_toy"]
    assert not false_floor["identified_set_contains_toy_truth"]
    assert false_floor["status"] == "ABSTAIN_FALSE_ETA_PREMISE"

    tail = summary["tail_envelope"]["cases"]
    no_moment = next(row for row in tail if row["nu"] == 2.0)
    assert no_moment["moment_upper"] is None
    finite = next(row for row in tail if row["nu"] == 2.01)
    assert finite["moment_upper"] > 3.0
    assert finite["tau_needed_for_full_C_over_R_0.01"] > 25.0

    protocol = json.loads((output / "protocol.json").read_text())
    root = Path(__file__).resolve().parents[1]
    for relative, expected in protocol["source_hashes"].items():
        assert hashlib.sha256((root / relative).read_bytes()).hexdigest() == expected
    artifacts = json.loads((output / "artifact_hashes.json").read_text())
    for relative, expected in artifacts.items():
        assert hashlib.sha256((output / relative).read_bytes()).hexdigest() == expected
    assert (output / "overlap_tail_sensitivity.png").is_file()
