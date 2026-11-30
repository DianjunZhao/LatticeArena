import hashlib
import json

import numpy as np
import pytest

from tasks.path_block_markov_operator_screen import (
    KERNELS,
    _block_kernel,
    _stationary,
    build,
    evaluate,
)


def test_length_one_path_kernel_is_the_original_transition():
    for transition in KERNELS.values():
        stationary = _stationary(transition)
        _, _, block_kernel = _block_kernel(transition, stationary, length=1)
        np.testing.assert_allclose(block_kernel, transition, atol=2e-14, rtol=0)


def test_finite_state_operator_and_tv_identities_hold():
    evidence = evaluate()
    assert len(evidence["operator_rows"]) == 36
    assert len(evidence["gap_rows"]) == 9
    assert len(evidence["tv_rows"]) == 9
    assert max(row["absolute_difference"] for row in evidence["operator_rows"]) < 5e-13
    assert max(row["absolute_difference"] for row in evidence["tv_rows"]) < 5e-13
    assert all(row["lower_bound_is_below_observed_k_grid"] for row in evidence["gap_rows"])
    assert all(row["bound_is_below_selected_k_contribution"]
               for row in evidence["gap_rows"])
    assert evidence["denominators"]["production_receipts"] == {
        "planned": 1, "valid": 0, "failed": 0, "abstained": 1,
    }


def test_report_has_complete_hashes_and_keeps_physical_gate_open(tmp_path):
    output = tmp_path / "report"
    result = build(output)
    hashes = json.loads((output / "artifact_hashes.json").read_text())
    assert "README.md" in hashes
    assert "path_block_identities.png" in hashes
    assert set(hashes) == {
        path.relative_to(output).as_posix()
        for path in output.rglob("*")
        if path.is_file() and path.name != "artifact_hashes.json"
    }
    for relative, expected in hashes.items():
        actual = hashlib.sha256((output / relative).read_bytes()).hexdigest()
        assert actual == expected
    protocol = json.loads((output / "protocol.json").read_text())
    assert protocol["physical_score"] is None
    assert protocol["production_data_read"] is False
    assert protocol["denominators"]["production_receipts"]["abstained"] == 1
    assert result["physical_score"] is None
    with pytest.raises(FileExistsError):
        build(output)
