import json

import numpy as np
import pytest

from tasks.wilson_loop.c_lane_development_shadow import (
    FROZEN_PRIMARY_DIR,
    _verify_frozen_primary_archive,
    six_event_percentile_bounds,
)


def test_six_event_bounds_use_frozen_alpha_allocation_and_same_indices():
    rows = np.asarray([
        [0.20, 0.21, 0.19, 0.18],
        [0.22, 0.20, 0.21, 0.17],
        [0.19, 0.23, 0.20, 0.16],
        [0.21, 0.22, 0.18, 0.19],
    ])
    indices = np.asarray([[0, 1, 2, 3], [3, 2, 1, 0], [0, 0, 1, 1]], dtype=np.int64)
    result = six_event_percentile_bounds(rows, indices)

    assert result["event_count"] == 6
    assert result["alpha_per_event"] == pytest.approx(0.025 / 6)
    assert result["two_sided_event_tail_probability"] == pytest.approx(0.025 / 12)
    assert result["projection_upper_tail_probability"] == pytest.approx(0.025 / 6)
    assert result["corner_order"] == ["W25", "W26", "W35", "W36"]
    assert len(result["loop_mean_bounds"]) == 4
    assert result["projected_mean_interval"][0] <= result["projected_mean_interval"][1]
    assert result["projected_second_moment_upper"] >= 0
    assert result["coverage_verified"] is False


@pytest.mark.parametrize("bad_indices", [
    np.asarray([[0, 1, 2]], dtype=np.int64),
    np.asarray([[0, 1, 4, 2]], dtype=np.int64),
    np.asarray([[0.0, 1.0, 2.0, 3.0]]),
])
def test_six_event_bounds_reject_wrong_bootstrap_indices(bad_indices):
    rows = np.full((4, 4), 0.2, dtype=np.float64)
    with pytest.raises(ValueError):
        six_event_percentile_bounds(rows, bad_indices)


def test_six_event_bounds_reject_non_su3_or_nonfinite_values():
    indices = np.tile(np.arange(4, dtype=np.int64), (3, 1))
    rows = np.full((4, 4), 0.2, dtype=np.float64)
    rows[0, 0] = 1.01
    with pytest.raises(ValueError):
        six_event_percentile_bounds(rows, indices)
    rows[0, 0] = np.nan
    with pytest.raises(ValueError):
        six_event_percentile_bounds(rows, indices)


def test_existing_frozen_primary_archive_is_bound_to_its_input_hashes():
    archived = json.loads((FROZEN_PRIMARY_DIR / "summary.json").read_text())
    _, identity = _verify_frozen_primary_archive(
        archived["data_hashes"], archived["block_intervals"], archived["point_estimate"],
    )
    assert identity["input_hashes_match"] is True
    assert identity["max_endpoint_recompute_difference"] == 0.0
    assert identity["summary_sha256"]
