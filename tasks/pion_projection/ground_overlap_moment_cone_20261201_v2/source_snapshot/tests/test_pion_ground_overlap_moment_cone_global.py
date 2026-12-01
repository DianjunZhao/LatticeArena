from __future__ import annotations

import hashlib
import json
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path

import pytest

from tasks.pion_projection.ground_overlap_moment_cone_global_diagnostic import (
    DEFAULT_OUT,
    ETA_VALUES,
    HIGH_X,
    LOW_X,
    WITNESS_X,
    _candidate_alias,
    _global_point_moment_solution,
    _sqrt_interval,
    _support_envelope_certificate,
    build,
)
from tasks.pion_projection.third_moment_nonidentifiability_diagnostic import (
    BASE_NODES,
    BASE_WEIGHTS,
    _moments,
)


def _decimal(value: Fraction) -> Decimal:
    return Decimal(value.numerator) / Decimal(value.denominator)


def test_conservative_rational_support_envelope_contains_frozen_mass_support() -> None:
    certificate = _support_envelope_certificate()
    assert certificate["x_envelope"] == (LOW_X, HIGH_X)
    assert certificate["cosh_lower_endpoint_lower"] == LOW_X
    assert certificate["cosh_lower_endpoint_strict_gap"] > 0
    assert certificate["cosh_upper_endpoint_upper"] < HIGH_X


def test_exact_point_moment_cone_has_closed_form_upper_node_and_eta_threshold() -> None:
    moments = _moments(BASE_NODES, BASE_WEIGHTS, 3)
    solution = _global_point_moment_solution(moments, ETA_VALUES)
    lo, hi = map(Fraction, solution["ground_node_upper_root_interval"])
    assert lo < hi < Fraction(8, 5)
    assert all(Fraction(eta["eta_floor"]) < Fraction(solution["wmax_at_lower_envelope"])
               for eta in solution["eta_rows"])
    monotonicity = solution["wmax_monotonicity_certificate"]
    assert Fraction(monotonicity["F_derivative_at_8_over_5"]) < 0
    assert Fraction(monotonicity["F_at_8_over_5"]) > 0
    assert solution["upper_localizing_matrix"]["det_b0"] == "27029/5120"


@pytest.mark.parametrize("eta", ETA_VALUES)
def test_each_eta_has_an_exact_moment_alias_inside_the_physical_support(eta: Fraction) -> None:
    moments = _moments(BASE_NODES, BASE_WEIGHTS, 3)
    witness = _candidate_alias(moments, eta)
    assert witness["ground_node"] == WITNESS_X
    assert witness["ground_weight"] == eta
    assert witness["residual_node_intervals"][0][0] > WITNESS_X
    assert witness["residual_node_intervals"][1][1] < 8
    assert all(lo > 0 for lo, _ in witness["residual_absolute_weight_intervals"])

    residual = tuple(moments[j] - eta * WITNESS_X**j for j in range(4))
    mass = residual[0]
    mean = residual[1] / mass
    second = residual[2] / mass
    third = residual[3] / mass
    variance = second - mean**2
    central_third = third - 3 * mean * second + 2 * mean**3
    discriminant = central_third**2 + 4 * variance**3
    with localcontext() as context:
        context.prec = 90
        d = _decimal(discriminant).sqrt()
        mu_d, variance_d, kappa_d = map(_decimal, (mean, variance, central_third))
        yminus = mu_d + (kappa_d - d) / (2 * variance_d)
        yplus = mu_d + (kappa_d + d) / (2 * variance_d)
        qminus = (d + kappa_d) / (2 * d)
        qplus = (d - kappa_d) / (2 * d)
        residual_raw = [
            qminus * yminus**j + qplus * yplus**j for j in range(4)
        ]
        for j, observed in enumerate(residual):
            assert abs(residual_raw[j] - _decimal(observed / mass)) < Decimal("1e-75")


def test_rational_square_root_interval_and_default_report_path() -> None:
    lower, upper = _sqrt_interval(Fraction(5), digits=30)
    assert lower**2 <= 5 < upper**2
    assert upper - lower == Fraction(1, 10**30)
    assert DEFAULT_OUT.name == "ground_overlap_moment_cone_20261201_v2"


def test_report_hashes_and_no_clobber(tmp_path) -> None:
    out = tmp_path / "global-cone-report"
    summary = build(out)
    assert summary["physical_status"] == "NOT_READY/UNCERTIFIED"
    assert summary["physical_score"] is None
    assert summary["sealed_inputs_opened"] is False
    assert summary["physical_alias_witness"]["gap_over_two_sided_C"] > 10

    protocol = json.loads((out / "protocol.json").read_text())
    for relative_name, digest in protocol["source_hashes"].items():
        current = Path(__file__).parents[1] / relative_name
        snapshot = out / "source_snapshot" / relative_name
        assert hashlib.sha256(current.read_bytes()).hexdigest() == digest
        assert hashlib.sha256(snapshot.read_bytes()).hexdigest() == digest
    hashes = json.loads((out / "artifact_hashes.json").read_text())
    assert hashes["source_snapshot_manifest"] == hashlib.sha256(
        json.dumps(protocol["source_hashes"], sort_keys=True).encode("utf-8")
    ).hexdigest()
    for name, digest in hashes.items():
        if name != "source_snapshot_manifest":
            assert hashlib.sha256((out / name).read_bytes()).hexdigest() == digest
    assert (out / "moment_cone_global.png").stat().st_size > 10_000

    with pytest.raises(FileExistsError):
        build(out)
