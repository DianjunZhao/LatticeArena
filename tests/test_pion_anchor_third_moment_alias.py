from __future__ import annotations

import hashlib
import json
from pathlib import Path

from tasks.pion_projection.anchor_third_moment_alias_diagnostic import (
    _moment_rows,
    build,
)


ROOT = Path(__file__).resolve().parents[1]


def test_added_third_moment_separates_the_saved_alias_pair_conditionally():
    rows = _moment_rows()
    assert len(rows) == 2
    assert abs(rows[0]["moments_m1_m2_m3"][0] - rows[1]["moments_m1_m2_m3"][0]) < 1e-12
    assert abs(rows[0]["moments_m1_m2_m3"][1] - rows[1]["moments_m1_m2_m3"][1]) < 1e-12
    gap = abs(rows[0]["moments_m1_m2_m3"][2] - rows[1]["moments_m1_m2_m3"][2])
    assert gap > 0.0039
    assert all(row["m3_identity_abs_error"] < 1e-12 for row in rows)
    assert all(row["lambda_min_float64_diagnostic"] > 1.0 for row in rows)
    assert all(row["mass_from_lambda_min_float64_diagnostic"] > 0.0 for row in rows)


def test_higher_moment_report_hashes_graph_and_physical_boundary(tmp_path):
    output = tmp_path / "third-moment-alias"
    summary = build(output)
    assert summary["status"] == "SYNTHETIC_ALIAS_SENSITIVITY_ONLY"
    assert "no outward error enclosure" in summary["method"]["numerical_method"]
    assert any("not a numerically certified upper bound" in item for item in summary["limitations"])
    assert summary["denominators"]["synthetic_spectra"] == {
        "planned": 2, "valid": 2, "failed": 0, "abstained": 0,
    }
    assert summary["denominators"]["physical_anchor_inputs"] == {
        "planned": 1, "valid": 0, "failed": 0, "abstained": 1,
    }
    assert (output / "third_moment_alias_sensitivity.png").is_file()
    protocol = json.loads((output / "protocol.json").read_text())
    assert all(
        hashlib.sha256((ROOT / relative).read_bytes()).hexdigest() == expected
        for relative, expected in protocol["source_hashes"].items()
    )
    artifacts = json.loads((output / "artifact_hashes.json").read_text())
    assert all(
        hashlib.sha256((output / name).read_bytes()).hexdigest() == expected
        for name, expected in artifacts.items()
    )
