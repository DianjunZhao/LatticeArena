import json

from tasks.pion_projection.bounded_block_risk_markov_varying_receipt import (
    SOURCE_REPORT,
    build_report,
)


def test_saved_markov_varying_receipt_does_not_rerun_diagnostic(tmp_path, monkeypatch):
    from tasks.pion_projection import bounded_block_risk_markov_varying_diagnostic as diagnostic

    def unexpected_rerun(*args, **kwargs):
        raise AssertionError("receipt overlay must not rerun the formula diagnostic")

    monkeypatch.setattr(diagnostic, "build_report", unexpected_rerun)
    output = tmp_path / "markov-varying-receipt"
    result = build_report(output, source=SOURCE_REPORT)

    assert result["status"] == "SAVED_SYNTHETIC_REPORT_RECEIPT_ONLY"
    assert result["physical_score"] is None
    receipt = json.loads((output / "run_receipt.json").read_text())
    assert receipt["status"] == "complete"
    expected = {
        "analytic_grid_cells": (72, 5, 0, 67),
        "tv_sensitivity_cells": (6, 0, 0, 6),
        "partial_block_slots": (20, 18, 2, 0),
        "partial_comparison_result": (1, 1, 0, 0),
        "all_failed_block_slots": (4, 0, 4, 0),
        "all_failed_comparison_result": (1, 0, 0, 1),
    }
    assert set(receipt["denominators"]) == set(expected)
    for name, counts in expected.items():
        row = receipt["denominators"][name]
        assert tuple(row[key] for key in ("planned", "valid", "failed", "abstained")) == counts
    assert (output / "source_report/markov_varying_sensitivity.png").is_file()
    readme = (output / "README.md").read_text()
    assert "complete means accounting only" in readme
    assert "physical_score remains null" in readme
