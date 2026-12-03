from __future__ import annotations

import hashlib
import json
from fractions import Fraction

from tasks.optimize_gaussian.local_learned_smear_total_roundoff_envelope import (
    _factorized_d11_envelope,
    build,
)
from tasks.optimize_gaussian.local_learned_smear_y_roundoff_bound import (
    y_componentwise_envelope,
)


def test_full_factorized_bound_covers_all_source_actions_and_is_finite_range():
    y = y_componentwise_envelope(volume=64, nrhs=1, link_radius=Fraction(0))
    builder, result, details = _factorized_d11_envelope(
        Fraction(y["alpha_per_input_norm"]),
        Fraction(y["beta_absolute"]),
        complex_components=192,
    )
    assert result.norm == Fraction(707281, 160000)
    assert len(result.y_inputs) >= 36
    assert result.alpha > details["Y_callback_only_alpha"]
    assert result.beta > 0
    assert builder.safe_input_norm_cap() > 1
    assert details["K_exact_norm_upper"] == Fraction(25, 32)
    assert details["P_exact_norm_upper"] == 1


def test_full_total_roundoff_report_has_plot_and_exact_pointwise_check(tmp_path):
    output = tmp_path / "total-envelope"
    summary = build(output)
    assert summary["production_status"] == "NOT_READY/UNCERTIFIED"
    assert summary["physical_score"] is None
    assert summary["runtime_uniform_receipt"] is False
    assert summary["full_chain"]["Y_callback_count"] == 36
    assert summary["falsification"]["planned"] == 1
    assert summary["falsification"]["within_bound"] == 1
    assert summary["falsification"]["failed"] == 0
    assert (output / "total_roundoff_envelope.png").stat().st_size > 5_000
    saved = json.loads((output / "summary.json").read_text(encoding="utf-8"))
    for name, digest in saved["artifact_sha256"].items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == digest
    root = __import__("pathlib").Path(__file__).resolve().parents[1]
    for name, digest in saved["source_sha256"].items():
        assert hashlib.sha256((root / name).read_bytes()).hexdigest() == digest
