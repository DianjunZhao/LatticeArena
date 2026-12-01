from __future__ import annotations

import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path

import pytest

from tasks.pion_projection.ground_overlap_moment_cone_diagnostic import (
    LOW_GROUND_NODE,
    LOW_GROUND_WEIGHT,
    _gauss_two_atom_residual,
    _sqrt_interval,
    build,
)
from tasks.pion_projection.third_moment_nonidentifiability_diagnostic import (
    BASE_NODES,
    BASE_WEIGHTS,
    _moments,
)


def test_rational_sqrt_enclosure_contains_square_root() -> None:
    value = Fraction(17, 23)
    lower, upper = _sqrt_interval(value, digits=24)
    assert lower * lower <= value < upper * upper
    assert upper - lower == Fraction(1, 10**24)


def test_low_ground_residual_quadrature_is_strictly_positive_and_in_support() -> None:
    moments = _moments(BASE_NODES, BASE_WEIGHTS, 3)
    result = _gauss_two_atom_residual(moments, LOW_GROUND_NODE, LOW_GROUND_WEIGHT)
    node_lo, node_hi = result["node_intervals"]
    assert node_lo[0] > LOW_GROUND_NODE
    assert node_hi[1] < 7
    assert all(low > 0 and high < 1 for low, high in result["normalized_weights"])
    assert all(low > 0 for low, _ in result["absolute_weight_intervals"])
    assert sum((low + high) / 2 for low, high in result["absolute_weight_intervals"]) + LOW_GROUND_WEIGHT == pytest.approx(1.0)


def test_overlap_floor_slightly_above_saved_alias_still_keeps_lower_ground_witness(
    tmp_path,
) -> None:
    out = tmp_path / "moment-cone-report"
    summary = build(out)
    rows = [row for row in summary["eta_sensitivity"] if row["eta_floor"] == "17/512"]
    admissible = {row["spectrum"]: row["admissible"] for row in rows}
    assert admissible == {
        "base": True,
        "saved_alias": False,
        "low_ground_gauss_witness": True,
    }
    assert summary["gaps"]["low_ground_vs_base"] > 0.8
    assert summary["gaps"]["low_ground_gap_over_two_sided_C"] > 10
    assert summary["physical_score"] is None
    assert summary["physical_status"] == "NOT_READY/UNCERTIFIED"
    assert summary["sealed_inputs_opened"] is False

    stored = json.loads((out / "summary.json").read_text())
    assert stored["moments_m0_to_m3_exact"] == ["1/1", "15/8", "115/32", "225/32"]
    assert stored["spectra"]["low_ground_gauss_witness"][
        "moments_m0_to_m3_equal_exactly_by_gaussian_quadrature"
    ]
    support = stored["gauss_residual_certificate"]
    assert Fraction(support["cosh_lower_endpoint_upper"]) < LOW_GROUND_NODE
    assert Fraction(support["cosh_upper_endpoint_lower"]) > 7
    hashes = json.loads((out / "artifact_hashes.json").read_text())
    protocol = json.loads((out / "protocol.json").read_text())
    source_manifest = protocol["source_hashes"]
    for relative_name, digest in source_manifest.items():
        current_source = Path(__file__).parents[1] / relative_name
        snapshotted_source = out / "source_snapshot" / relative_name
        assert hashlib.sha256(current_source.read_bytes()).hexdigest() == digest
        assert hashlib.sha256(snapshotted_source.read_bytes()).hexdigest() == digest
    manifest_digest = hashlib.sha256(
        json.dumps(source_manifest, sort_keys=True).encode("utf-8")
    ).hexdigest()
    assert hashes["source_snapshot_manifest"] == manifest_digest
    for name, digest in hashes.items():
        if name == "source_snapshot_manifest":
            continue
        assert hashlib.sha256((out / name).read_bytes()).hexdigest() == digest
    assert (out / "moment_cone_overlap_floor.png").stat().st_size > 10_000


def test_witness_ground_energy_respects_frozen_mass_support() -> None:
    assert math.acosh(float(LOW_GROUND_NODE)) > 0.1
    assert math.acosh(float(LOW_GROUND_NODE)) < 3.0
    assert LOW_GROUND_WEIGHT == Fraction(83, 1000)


def test_report_builder_refuses_to_overwrite_existing_directory(tmp_path) -> None:
    out = tmp_path / "existing"
    out.mkdir()
    with pytest.raises(FileExistsError):
        build(out)
