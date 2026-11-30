import hashlib
import json

import numpy as np

from tasks.optimize_gaussian import d04_raw_reference as reader
from tasks.optimize_gaussian.d04_continuous_profile_box_diagnostic import build
from tasks.optimize_gaussian.d04_continuous_profile_interval import (
    continuous_profile_box_lower_bound,
    synthetic_profile_region,
)


ROOT = __import__("pathlib").Path(__file__).resolve().parents[1]


def test_interval_box_bound_excludes_only_narrow_local_rectangle():
    region, _ = synthetic_profile_region()
    narrow = continuous_profile_box_lower_bound(
        region, (0.5995, 0.6005, 0.8995, 0.9005), precision_dps=50,
    )
    wide = continuous_profile_box_lower_bound(
        region, (0.5985, 0.6015, 0.8985, 0.9015), precision_dps=50,
    )
    assert narrow["status"] == "BOX_CERTIFIED_OUTSIDE_STORED_HOTELLING_ELLIPSOID"
    assert narrow["quadratic_lower"] > narrow["cutoff_upper"]
    assert wide["status"] == "UNRESOLVED_BOX_NOT_EXCLUDED"
    assert wide["quadratic_lower"] == 0.0

    center_design, _ = reader._design(np.array([0.60, 0.90]), 2, 2)
    lower = np.linalg.cholesky(region.feature_scatter)
    amplitudes, *_ = np.linalg.lstsq(
        np.linalg.solve(lower, center_design),
        np.linalg.solve(lower, region.mean),
        rcond=None,
    )
    center_q = region.statistic(center_design @ amplitudes)
    assert narrow["quadratic_lower"] <= center_q


def test_d04_box_report_hashes_and_global_abstention(tmp_path):
    output = build(tmp_path / "d04-box-report")
    source_hashes = json.loads((output / "source_hashes.json").read_text())
    for source in source_hashes.values():
        path = ROOT / source["path"]
        assert hashlib.sha256(path.read_bytes()).hexdigest() == source["sha256"]
    artifacts = json.loads((output / "artifact_hashes.json").read_text())
    for name, expected in artifacts.items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == expected
    summary = json.loads((output / "summary.json").read_text())
    assert summary["global_profile_status"].endswith("CONTINUOUS_UPPER_ENDPOINT_UNRESOLVED")
    assert summary["denominators"]["global_mass_domain_boxes"]["abstained"] == 1
    assert (output / "continuous_profile_box_pilot.png").is_file()
    assert "do not imply a continuous upper endpoint" in (
        output / "README.md"
    ).read_text()
