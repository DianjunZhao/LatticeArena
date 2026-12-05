import json

from tasks.pion_projection.bounded_block_risk_anchor_coverage_receipt import (
    SOURCE_REPORT,
    build_report,
)


def test_joint_score_anchor_receipt_uses_saved_report_without_running_mc(
    tmp_path, monkeypatch,
):
    from tasks.pion_projection import bounded_block_risk_anchor_coverage_mc as mc

    def unexpected_simulation(*args, **kwargs):
        raise AssertionError("receipt overlay must not rerun the Monte Carlo")

    monkeypatch.setattr(mc, "simulate_cell", unexpected_simulation)
    output = tmp_path / "anchor-coverage-receipt"
    result = build_report(output, source=SOURCE_REPORT)

    assert result["status"] == "SAVED_SYNTHETIC_REPORT_RECEIPT_ONLY"
    assert result["physical_score"] is None
    receipt = json.loads((output / "run_receipt.json").read_text())
    assert receipt["status"] == "complete"
    denominators = receipt["denominators"]
    assert len(denominators) == 81
    assert denominators["scenario_cells"] == {
        "unit": "synthetic joint-coverage scenario cell",
        "planned": 16, "valid": 16, "failed": 0, "abstained": 0,
        "not_run": 0,
    }

    replicate_rows = [row for key, row in denominators.items() if key.startswith("mc_replicate::")]
    assert len(replicate_rows) == 16
    assert all(row["planned"] == row["valid"] == 5000 for row in replicate_rows)
    failed_events = [row["failed"] for key, row in denominators.items()
                     if key.startswith("paired_block_event::")]
    assert len(failed_events) == 16 and sum(failed_events) > 0
    assert (output / "source_report/coverage_and_utility.png").is_file()
    assert "80,000 Monte Carlo replicates were not rerun" in (output / "README.md").read_text()
