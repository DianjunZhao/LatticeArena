import hashlib
import json

import pytest

from tasks.optimize_gaussian.d04_continuous_profile_gap_bound_diagnostic import build
from tasks.optimize_gaussian.d04_continuous_profile_interval import (
    continuous_profile_box_lower_bound,
    synthetic_profile_region,
)


ROOT = __import__("pathlib").Path(__file__).resolve().parents[1]


def test_equal_rank_projector_gap_tightens_local_exclusion_without_changing_default():
    region, _ = synthetic_profile_region()
    box = (0.59925, 0.60075, 0.89925, 0.90075)
    legacy = continuous_profile_box_lower_bound(region, box, precision_dps=50)
    tight = continuous_profile_box_lower_bound(
        region, box, precision_dps=50, projector_gap_mode="equal_rank_wedin_1x",
    )
    assert legacy["projector_gap_mode"] == "legacy_symmetric_2x"
    assert legacy["status"] == "UNRESOLVED_BOX_NOT_EXCLUDED"
    assert tight["status"] == "BOX_CERTIFIED_OUTSIDE_STORED_HOTELLING_ELLIPSOID"
    assert tight["quadratic_lower"] > tight["cutoff_upper"]
    assert tight["projector_difference_upper"] < legacy["projector_difference_upper"]


def test_projector_gap_mode_rejects_unknown_route():
    region, _ = synthetic_profile_region()
    with pytest.raises(ValueError, match="unsupported projector_gap_mode"):
        continuous_profile_box_lower_bound(
            region, (0.5995, 0.6005, 0.8995, 0.9005), projector_gap_mode="guess",
        )


def test_tighter_gap_report_hashes_and_retains_global_abstention(tmp_path):
    output = build(tmp_path / "d04-gap-report")
    source_hashes = json.loads((output / "source_hashes.json").read_text())
    for source in source_hashes.values():
        path = ROOT / source["path"]
        assert hashlib.sha256(path.read_bytes()).hexdigest() == source["sha256"]
    artifacts = json.loads((output / "artifact_hashes.json").read_text())
    for name, expected in artifacts.items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == expected
    summary = json.loads((output / "summary.json").read_text())
    assert summary["comparison"]["largest_newly_excluded_width"] == 0.0015
    assert summary["denominators"]["local_box_mode_evaluations"] == {
        "planned": 12, "valid": 12, "failed": 0, "abstained": 0,
    }
    assert summary["coarse_tail_grid"]["box_count"] == 49
    assert summary["coarse_tail_grid"]["excluded_count"] == 0
    assert summary["coarse_tail_grid"]["unresolved_count"] == 49
    assert summary["denominators"]["coarse_tail_box_disposition"] == {
        "planned": 49, "valid": 0, "failed": 0, "abstained": 49,
    }
    assert summary["denominators"]["global_mass_domain_coverage"]["abstained"] == 1
    assert (output / "projector_gap_comparison.png").is_file()
    assert (output / "coarse_tail_grid.png").is_file()
    assert len((output / "coarse_tail_boxes.csv").read_text().splitlines()) == 50
    assert "equal-rank subspace-gap bound" in (output / "README.md").read_text()
