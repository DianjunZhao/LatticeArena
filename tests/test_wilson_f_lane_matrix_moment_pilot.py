from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

from tasks.wilson_loop.f_lane_matrix_moment_pilot import matrix_moment_pencil
from tasks.wilson_loop.f_lane_matrix_moment_pilot_diagnostic import build


def _rank_one(vector, scale=1.0):
    vector = np.asarray(vector, dtype=np.complex128)
    return scale * np.outer(vector, vector.conj())


def _moments_from_spectrum(ground_node, ground_weight, excited):
    result = []
    for j in range(4):
        moment = (ground_node**j) * ground_weight
        for node, weight in excited:
            moment = moment + (node**j) * weight
        result.append(moment)
    return np.asarray(result)


def _positive_fixture():
    x = 0.78
    ground = _rank_one([1.0, 0.35j], 0.20)
    moments = _moments_from_spectrum(
        x,
        ground,
        [
            (0.51, _rank_one([0.6, 1.0], 1.2)),
            (0.19, _rank_one([1.0, 0.2j], 0.3)),
        ],
    )
    return x, ground, moments


def test_positive_common_matrix_spectrum_passes_necessary_pencils():
    x, ground, moments = _positive_fixture()
    result = matrix_moment_pencil(
        moments, ground_node=x, ground_weight=ground
    )
    assert result["status"] == "NECESSARY_FIXED_GROUND_PENCIL_PASS"
    assert min(result["constraint_min_eigenvalues"].values()) >= -1e-10
    assert result["necessary_conditions_only"] is True
    assert result["certified"] is False
    assert result["physical_score"] is None


def test_rank_deficient_weak_ground_weight_is_allowed():
    x = 0.7
    ground = _rank_one([1.0, 0.0], 1e-3)
    moments = _moments_from_spectrum(
        x,
        ground,
        [(0.4, _rank_one([0.2j, 1.0], 1.0))],
    )
    result = matrix_moment_pencil(
        moments, ground_node=x, ground_weight=ground
    )
    assert result["status"] == "NECESSARY_FIXED_GROUND_PENCIL_PASS"
    assert result["ground_weight_min_eigenvalue"] == pytest.approx(0.0, abs=1e-14)


def test_common_unitary_congruence_preserves_pencil_eigenvalues():
    x, ground, moments = _positive_fixture()
    theta, phi = 0.41, -0.73
    unitary = np.asarray(
        [
            [np.cos(theta), np.exp(1j * phi) * np.sin(theta)],
            [-np.exp(-1j * phi) * np.sin(theta), np.cos(theta)],
        ],
        dtype=np.complex128,
    )
    transformed_moments = np.asarray(
        [unitary.conj().T @ matrix @ unitary for matrix in moments]
    )
    transformed_ground = unitary.conj().T @ ground @ unitary
    original = matrix_moment_pencil(
        moments, ground_node=x, ground_weight=ground
    )
    transformed = matrix_moment_pencil(
        transformed_moments,
        ground_node=x,
        ground_weight=transformed_ground,
    )
    for key in ("A_eigenvalues", "B_eigenvalues", "xA_minus_B_eigenvalues"):
        assert transformed[key] == pytest.approx(original[key], abs=2e-14)


def test_matrix_negative_control_passes_diagonal_checks_but_fails_joint_B():
    identity = np.eye(2)
    off_diagonal = np.asarray([[0.0, 0.1], [0.1, 0.0]])
    moments = np.asarray(
        [
            identity,
            0.5 * identity,
            0.25 * identity + off_diagonal,
            0.125 * identity,
        ]
    )
    # Every M_j is positive definite; each diagonal entry sequence is the
    # scalar one-node measure at x=1/2 with weight one.
    assert min(np.linalg.eigvalsh(matrix)[0] for matrix in moments) > 0.0
    for channel in range(2):
        scalar = np.asarray([matrix[channel, channel] for matrix in moments])
        assert scalar == pytest.approx([1.0, 0.5, 0.25, 0.125])

    rejected = matrix_moment_pencil(
        moments, ground_node=0.5, ground_weight=identity
    )
    assert rejected["status"] == "FIXED_GROUND_PENCIL_FAIL"
    assert rejected["constraint_min_eigenvalues"]["B"] < -0.08

    # The full B after subtracting any PSD ground atom is B(M)-B_ground,
    # where B_ground = x [[I],[xI]] G [[I,xI]] is PSD. Hence the negative
    # Rayleigh direction cannot be repaired by such a subtraction.
    raw_b = np.block(
        [
            [moments[1], moments[2]],
            [moments[2], moments[3]],
        ]
    )
    raw_min = float(np.linalg.eigvalsh(raw_b)[0])
    for candidate in (
        np.zeros((2, 2)),
        0.1 * identity,
        0.1 * _rank_one([1.0, 1.0j]),
    ):
        result = matrix_moment_pencil(
            moments, ground_node=0.5, ground_weight=candidate
        )
        assert result["constraint_min_eigenvalues"]["B"] <= raw_min + 1e-14
        assert result["constraint_min_eigenvalues"]["B"] < 0.0


@pytest.mark.parametrize(
    "moments,ground,x,match",
    [
        (
            np.asarray([np.eye(2)] * 4),
            np.asarray([[1.0, 1.0], [0.0, 1.0]]),
            0.5,
            "ground_weight must be Hermitian",
        ),
        (
            np.asarray([np.eye(2)] * 4),
            np.diag([1.0, -0.1]),
            0.5,
            "ground_weight must be positive semidefinite",
        ),
        (
            np.asarray([np.eye(2)] * 4, dtype=object),
            np.eye(2),
            0.5,
            "moments must be finite numeric",
        ),
        (
            np.asarray([np.eye(2)] * 4),
            np.eye(2),
            0.0,
            "ground_node must be finite",
        ),
    ],
)
def test_malformed_candidate_fails_closed(moments, ground, x, match):
    with pytest.raises(ValueError, match=match):
        matrix_moment_pencil(
            moments, ground_node=x, ground_weight=ground
        )


def test_diagnostic_writes_text_figure_and_hash_bound_receipt(tmp_path):
    output = tmp_path / "matrix-moment-report"
    summary = build(output)
    assert summary["status"] == "SYNTHETIC_MATRIX_MOMENT_DIAGNOSTIC_ONLY"
    assert summary["scenario_denominator"] == {
        "planned": 3,
        "valid": 3,
        "failed": 0,
        "abstained": 0,
    }
    assert summary["physical_evidence_denominator"] == {
        "planned": 1,
        "valid": 0,
        "failed": 0,
        "abstained": 1,
    }
    assert summary["negative_control"]["constraint_min_eigenvalues"]["B"] < 0.0
    assert summary["toy_force"]["physical_estimate"] is False
    exact = summary["exact_rational_crosscheck"]
    assert exact["positive"]["status"] == "EXACT_NECESSARY_FIXED_GROUND_PENCIL_PASS"
    assert exact["negative_control"]["constraints"]["B"][
        "minimum_principal_minor"
    ] == "-1/100"
    assert (output / "matrix_moment_pencil.png").stat().st_size > 1000
    assert b"\r" not in (output / "cases.csv").read_bytes()
    assert b"\r" not in (output / "moments.csv").read_bytes()
    assert "Text flow" in (output / "README.md").read_text(encoding="utf-8")

    root = Path(__file__).resolve().parents[1]
    protocol = json.loads((output / "protocol.json").read_text(encoding="utf-8"))
    for source in protocol["source_files"]:
        assert hashlib.sha256((root / source["path"]).read_bytes()).hexdigest() == (
            source["sha256"]
        )
    artifacts = json.loads(
        (output / "artifact_hashes.json").read_text(encoding="utf-8")
    )
    assert all(
        hashlib.sha256((output / name).read_bytes()).hexdigest() == digest
        for name, digest in artifacts.items()
    )
    assert set(artifacts) == {
        "README.md",
        "cases.csv",
        "matrix_moment_pencil.png",
        "moments.csv",
        "protocol.json",
        "summary.json",
    }
