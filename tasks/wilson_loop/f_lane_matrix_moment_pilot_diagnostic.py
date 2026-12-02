"""Build an auditable synthetic diagnostic for F-lane matrix moment pencils."""
from __future__ import annotations

import csv
import hashlib
import json
import math
from fractions import Fraction as F
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tasks.wilson_loop.f_lane_matrix_moment_pilot import matrix_moment_pencil
from tasks.wilson_loop.f_lane_matrix_moment_exact import (
    exact_matrix_moment_pencil,
)


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUTPUT = (
    Path(__file__).resolve().parent / "f_lane_matrix_moment_pilot_20261202_v1"
)
TOLERANCE = 1e-10


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _rank_one(vector, scale=1.0):
    vector = np.asarray(vector, dtype=np.complex128)
    return scale * np.outer(vector, vector.conj())


def _complex_matrix_payload(matrix):
    matrix = np.asarray(matrix, dtype=np.complex128)
    return {"real": matrix.real.tolist(), "imag": matrix.imag.tolist()}


def _exact_rational_crosscheck():
    x = F(4, 5)
    ground = [[F(1, 5), F(1, 20)], [F(1, 20), F(1, 10)]]
    excited = [
        (
            F(1, 2),
            [[F(2, 3), F(1, 10)], [F(1, 10), F(1, 2)]],
        ),
        (
            F(1, 5),
            [[F(1, 2), F(-1, 20)], [F(-1, 20), F(2, 5)]],
        ),
    ]
    moments = []
    for j in range(4):
        moment = [
            [x**j * ground[i][k] for k in range(2)]
            for i in range(2)
        ]
        for node, weight in excited:
            moment = [
                [
                    moment[i][k] + node**j * weight[i][k]
                    for k in range(2)
                ]
                for i in range(2)
            ]
        moments.append(moment)
    positive = exact_matrix_moment_pencil(
        moments, ground_node=x, ground_weight=ground
    )

    identity = [[F(1), F(0)], [F(0), F(1)]]
    negative_moments = [
        identity,
        [[F(1, 2), F(0)], [F(0), F(1, 2)]],
        [[F(1, 4), F(1, 10)], [F(1, 10), F(1, 4)]],
        [[F(1, 8), F(0)], [F(0), F(1, 8)]],
    ]
    negative = exact_matrix_moment_pencil(
        negative_moments, ground_node=F(1, 2), ground_weight=identity
    )
    if positive["status"] != "EXACT_NECESSARY_FIXED_GROUND_PENCIL_PASS":
        raise RuntimeError("exact rational positive fixture failed its pencils")
    if negative["status"] != "EXACT_FIXED_GROUND_PENCIL_FAIL":
        raise RuntimeError("exact rational negative control was not rejected")
    return {"positive": positive, "negative_control": negative}


def _moments_from_spectrum(ground_node, ground_weight, excited):
    moments = []
    for j in range(4):
        value = (ground_node**j) * ground_weight
        for node, weight in excited:
            value = value + (node**j) * weight
        moments.append(value)
    return np.asarray(moments)


def _positive_case(r, node, ground_scale, ground_vector, excited):
    ground = _rank_one(ground_vector, ground_scale)
    moments = _moments_from_spectrum(node, ground, excited)
    return {
        "R": r,
        "node": node,
        "ground": ground,
        "moments": moments,
        "result": matrix_moment_pencil(
            moments,
            ground_node=node,
            ground_weight=ground,
            tolerance=TOLERANCE,
        ),
    }


def _negative_control():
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
    result = matrix_moment_pencil(
        moments,
        ground_node=0.5,
        ground_weight=identity,
        tolerance=TOLERANCE,
    )
    raw_b = np.block([[moments[1], moments[2]], [moments[2], moments[3]]])
    raw_b_min = float(np.linalg.eigvalsh(raw_b)[0])
    diagonal_results = []
    for channel in range(2):
        scalar_moments = np.asarray(
            [np.asarray([[moment[channel, channel]]]) for moment in moments]
        )
        diagonal_results.append(
            matrix_moment_pencil(
                scalar_moments,
                ground_node=0.5,
                ground_weight=np.ones((1, 1)),
                tolerance=TOLERANCE,
            )
        )
    return {
        "moments": moments,
        "result": result,
        "raw_B_min_eigenvalue": raw_b_min,
        "diagonal_results": diagonal_results,
    }


def _write_moments(path: Path, cases):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(
            ["scenario", "R", "moment_j", "row", "column", "real", "imag"]
        )
        for name, r, moments in cases:
            for j, moment in enumerate(moments):
                for row in range(moment.shape[0]):
                    for column in range(moment.shape[1]):
                        value = moment[row, column]
                        writer.writerow(
                            [
                                name,
                                "" if r is None else r,
                                j,
                                row,
                                column,
                                float(np.real(value)),
                                float(np.imag(value)),
                            ]
                        )


def _write_figure(path: Path, positive, negative, force, diagonal_force):
    figure, axes = plt.subplots(1, 3, figsize=(15, 4.8), constrained_layout=True)

    labels = [
        ("N0", "N0"),
        ("A", "A"),
        ("B", "B"),
        ("xA-B", "xA_minus_B"),
    ]
    cases = [
        ("R=2 positive", positive[0]["result"]["constraint_min_eigenvalues"]),
        ("R=3 positive", positive[1]["result"]["constraint_min_eigenvalues"]),
        ("negative control", negative["result"]["constraint_min_eigenvalues"]),
    ]
    width = 0.19
    positions = np.arange(len(cases))
    for index, (label, key) in enumerate(labels):
        values = [case[1][key] for case in cases]
        axes[0].bar(
            positions + (index - 1.5) * width,
            values,
            width,
            label=label,
        )
    axes[0].axhline(0.0, color="black", linewidth=0.8)
    axes[0].set_xticks(positions, [case[0] for case in cases], rotation=14)
    axes[0].set_ylabel("minimum eigenvalue")
    axes[0].set_title("Necessary PSD pencil checks")
    axes[0].legend(fontsize=8, ncol=2)

    moments = negative["moments"]
    moment_mins = [float(np.linalg.eigvalsh(moment)[0]) for moment in moments]
    diagonal_b_mins = [
        case["constraint_min_eigenvalues"]["B"]
        for case in negative["diagonal_results"]
    ]
    categories = ["min eig(Mj), j=0..3", "scalar residual B", "joint residual B"]
    values = [
        min(moment_mins),
        min(diagonal_b_mins),
        negative["result"]["constraint_min_eigenvalues"]["B"],
    ]
    colors = ["#4C78A8", "#72B7B2", "#E45756"]
    axes[1].bar(np.arange(3), values, color=colors)
    axes[1].axhline(0.0, color="black", linewidth=0.8)
    axes[1].set_xticks(np.arange(3), categories, rotation=13)
    axes[1].set_ylabel("minimum eigenvalue")
    axes[1].set_title("Diagonal checks miss matrix failure")
    axes[1].text(
        0.02,
        0.98,
        "Each Mj is positive; full B is indefinite\nexact B minor = -1/100",
        transform=axes[1].transAxes,
        ha="left",
        va="top",
        fontsize=8,
    )

    axes[2].axhline(0.0, color="black", linewidth=0.8)
    axes[2].scatter([0], [force], color="#4C78A8", s=60, zorder=3)
    axes[2].scatter(
        [1], [diagonal_force], color="#E45756", marker="x", s=80, zorder=3
    )
    axes[2].set_xticks(
        [0, 1],
        ["positive toy nodes", "diagonal-only\nrejected control"],
    )
    axes[2].set_ylabel("log(x_R2/x_R3)")
    axes[2].set_title("Toy node contrast (no interval)")
    axes[2].annotate(
        f"{force:.4f}",
        (0, force),
        xytext=(7, 7),
        textcoords="offset points",
        fontsize=8,
    )
    axes[2].text(
        0.02,
        0.98,
        "Synthetic values only; not a force estimate",
        transform=axes[2].transAxes,
        ha="left",
        va="top",
        fontsize=8,
    )

    figure.suptitle("Wilson F-lane matrix moment pilot — synthetic CPU fixtures")
    figure.savefig(path, dpi=180)
    plt.close(figure)


def build(output: Path | str = DEFAULT_OUTPUT) -> dict:
    output = Path(output)
    output.mkdir(parents=True, exist_ok=False)

    excited_weight_1 = np.asarray(
        [[0.8, 0.15j], [-0.15j, 0.5]], dtype=np.complex128
    )
    excited_weight_2 = np.asarray(
        [[0.4, 0.08], [0.08, 0.7]], dtype=np.complex128
    )
    positive = [
        _positive_case(
            r=2,
            node=0.78,
            ground_scale=0.20,
            ground_vector=[1.0, 0.35j],
            excited=[
                (0.51, excited_weight_1),
                (0.19, excited_weight_2),
            ],
        ),
        _positive_case(
            r=3,
            node=0.71,
            ground_scale=0.12,
            ground_vector=[0.4 + 0.2j, 1.0],
            excited=[
                (0.40, 0.8 * excited_weight_1),
                (0.12, 0.5 * excited_weight_2),
            ],
        ),
    ]
    if any(
        item["result"]["status"] != "NECESSARY_FIXED_GROUND_PENCIL_PASS"
        for item in positive
    ):
        raise RuntimeError("positive synthetic spectral fixture failed its pencils")

    negative = _negative_control()
    if negative["result"]["status"] != "FIXED_GROUND_PENCIL_FAIL":
        raise RuntimeError("matrix negative control did not fail the joint pencil")
    if any(
        result["status"] != "NECESSARY_FIXED_GROUND_PENCIL_PASS"
        for result in negative["diagonal_results"]
    ):
        raise RuntimeError("diagonal-only scalar controls were expected to pass")

    theta, phi = 0.41, -0.73
    unitary = np.asarray(
        [
            [math.cos(theta), np.exp(1j * phi) * math.sin(theta)],
            [-np.exp(-1j * phi) * math.sin(theta), math.cos(theta)],
        ],
        dtype=np.complex128,
    )
    original = positive[0]["result"]
    transformed_moments = np.asarray(
        [unitary.conj().T @ moment @ unitary for moment in positive[0]["moments"]]
    )
    transformed_ground = unitary.conj().T @ positive[0]["ground"] @ unitary
    transformed = matrix_moment_pencil(
        transformed_moments,
        ground_node=positive[0]["node"],
        ground_weight=transformed_ground,
        tolerance=TOLERANCE,
    )
    covariance_deltas = {
        key: float(
            np.max(
                np.abs(np.asarray(original[key]) - np.asarray(transformed[key]))
            )
        )
        for key in ("A_eigenvalues", "B_eigenvalues", "xA_minus_B_eigenvalues")
    }
    exact_crosscheck = _exact_rational_crosscheck()

    force = math.log(positive[0]["node"] / positive[1]["node"])
    diagonal_force = math.log(0.5 / 0.5)
    scenario_rows = [
        {
            "case": "R=2 positive common spectrum",
            "status": positive[0]["result"]["status"],
            "ground_node": positive[0]["node"],
            "constraint_min_eigenvalues": positive[0]["result"][
                "constraint_min_eigenvalues"
            ],
        },
        {
            "case": "R=3 positive common spectrum",
            "status": positive[1]["result"]["status"],
            "ground_node": positive[1]["node"],
            "constraint_min_eigenvalues": positive[1]["result"][
                "constraint_min_eigenvalues"
            ],
        },
        {
            "case": "matrix negative control",
            "status": negative["result"]["status"],
            "ground_node": 0.5,
            "constraint_min_eigenvalues": negative["result"][
                "constraint_min_eigenvalues"
            ],
        },
    ]
    summary = {
        "schema": "wilson-f-lane-matrix-moment-pilot-report-v1",
        "status": "SYNTHETIC_MATRIX_MOMENT_DIAGNOSTIC_ONLY",
        "case_count": len(scenario_rows),
        "scenario_denominator": {
            "planned": 3,
            "valid": 3,
            "failed": 0,
            "abstained": 0,
        },
        "physical_evidence_denominator": {
            "planned": 1,
            "valid": 0,
            "failed": 0,
            "abstained": 1,
        },
        "positive_cases": scenario_rows[:2],
        "negative_control": {
            **scenario_rows[2],
            "moment_min_eigenvalues": [
                float(np.linalg.eigvalsh(moment)[0])
                for moment in negative["moments"]
            ],
            "raw_B_min_eigenvalue": negative["raw_B_min_eigenvalue"],
            "diagonal_scalar_statuses": [
                item["status"] for item in negative["diagonal_results"]
            ],
            "diagonal_scalar_B_min_eigenvalues": [
                item["constraint_min_eigenvalues"]["B"]
                for item in negative["diagonal_results"]
            ],
            "subtraction_cannot_repair_negative_B": True,
        },
        "common_unitary_congruence_max_eigenvalue_deltas": covariance_deltas,
        "exact_rational_crosscheck": exact_crosscheck,
        "toy_force": {
            "formula": "log(x_R2/x_R3)",
            "x_R2": positive[0]["node"],
            "x_R3": positive[1]["node"],
            "value": force,
            "diagonal_only_negative_control_value": diagonal_force,
            "has_uncertainty_interval": False,
            "physical_estimate": False,
        },
        "arithmetic": "float64/complex128 eigensolver, tolerance=1e-10; no outward enclosure",
        "limitations": [
            "The fixtures are deterministic synthetic positive spectral measures.",
            "The fixed-node PSD checks are necessary, not sufficient, for full matrix moment feasibility.",
            "The exact rational checker covers real-symmetric fixed candidates only; it does not handle complex matrix intervals.",
            "No joint matrix interval, covariance, coverage, q/h/x contamination receipt, or real Nt=16/32 matrix input was read.",
            "The toy log(x_R2/x_R3) is not a physical force estimate or uncertainty interval.",
            "No production score or gate is changed.",
        ],
    }

    _write_moments(
        output / "moments.csv",
        [
            ("positive_R2", 2, positive[0]["moments"]),
            ("positive_R3", 3, positive[1]["moments"]),
            ("negative_control", None, negative["moments"]),
        ],
    )
    with (output / "cases.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(
            stream,
            lineterminator="\n",
            fieldnames=[
                "case",
                "status",
                "ground_node",
                "N0_min_eigenvalue",
                "A_min_eigenvalue",
                "B_min_eigenvalue",
                "xA_minus_B_min_eigenvalue",
            ],
        )
        writer.writeheader()
        for row in scenario_rows:
            values = row["constraint_min_eigenvalues"]
            writer.writerow(
                {
                    "case": row["case"],
                    "status": row["status"],
                    "ground_node": row["ground_node"],
                    "N0_min_eigenvalue": values["N0"],
                    "A_min_eigenvalue": values["A"],
                    "B_min_eigenvalue": values["B"],
                    "xA_minus_B_min_eigenvalue": values["xA_minus_B"],
                }
            )
    (output / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    _write_figure(
        output / "matrix_moment_pencil.png",
        positive,
        negative,
        force,
        diagonal_force,
    )
    source_paths = [
        Path(__file__).resolve(),
        (ROOT / "tasks/wilson_loop/f_lane_matrix_moment_pilot.py").resolve(),
        (ROOT / "tasks/wilson_loop/f_lane_matrix_moment_exact.py").resolve(),
    ]
    protocol = {
        "protocol": "fixed synthetic spectral fixtures; no data-dependent fit",
        "source_files": [
            {
                "path": path.relative_to(ROOT).as_posix(),
                "sha256": _sha256(path),
            }
            for path in source_paths
        ],
        "numpy_version": np.__version__,
        "matplotlib_version": matplotlib.__version__,
        "tolerance": TOLERANCE,
        "positive_nodes": {"R2": [0.78, 0.51, 0.19], "R3": [0.71, 0.40, 0.12]},
        "exact_rational_positive_node": "4/5",
        "exact_rational_excited_nodes": ["1/2", "1/5"],
        "positive_models": {
            "R2": {
                "ground_weight": _complex_matrix_payload(positive[0]["ground"]),
                "excited_weights": [
                    _complex_matrix_payload(excited_weight_1),
                    _complex_matrix_payload(excited_weight_2),
                ],
            },
            "R3": {
                "ground_weight": _complex_matrix_payload(positive[1]["ground"]),
                "excited_weights": [
                    _complex_matrix_payload(0.8 * excited_weight_1),
                    _complex_matrix_payload(0.5 * excited_weight_2),
                ],
            },
        },
        "negative_control": {
            "M0": "I",
            "M1": "I/2",
            "M2": "I/4+E, E12=E21=1/10",
            "M3": "I/8",
        },
        "common_unitary_parameters": {"theta": theta, "phi_radians": phi},
        "seed": None,
        "command": (
            "python -m tasks.wilson_loop.f_lane_matrix_moment_pilot_diagnostic"
        ),
    }
    (output / "protocol.json").write_text(
        json.dumps(protocol, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    readme = f"""# Wilson F-lane matrix-moment pilot

This is a deterministic synthetic CPU diagnostic for necessary matrix
Hausdorff-pencil conditions. It does not read Wilson-loop data.

## Result

- Synthetic scenario denominator: planned/valid/failed/abstained =
  3/3/0/0 (two positive common-spectrum fixtures and one correctly rejected
  matrix negative control).
- Physical-evidence denominator: 1/0/0/1; the production F gate remains
  GROUND_STATE_FORCE_UNCERTIFIED, with physical_score=null.
- Positive synthetic nodes: x(R=2)={positive[0]['node']:.2f},
  x(R=3)={positive[1]['node']:.2f}. Their toy contrast is
  log(x2/x3)={force:.8f}. It has no uncertainty interval and is not a force
  estimate.
- In the negative control, every M_j is positive definite and both diagonal
  scalar sequences pass at x=1/2; the full ground-subtracted B has minimum
  eigenvalue {negative['result']['constraint_min_eigenvalues']['B']:.8f}.
  A PSD ground subtraction cannot repair that direction because its block
  contribution to B is PSD.
- Common unitary congruence changes the checked pencil spectra by at most
  {max(covariance_deltas.values()):.3e} in this float64 fixture.
- Independent exact rational real-symmetric cross-check: the positive fixture
  passes, while the matrix negative control is rejected with exact B principal
  minor {exact_crosscheck['negative_control']['constraints']['B']['minimum_principal_minor']}
  on indices {exact_crosscheck['negative_control']['constraints']['B']['minimum_principal_minor_indices']}.

## Text flow

fixed synthetic positive matrix spectra -> subtract x^j G -> check N0, A,
B, xA-B -> diagonal scalar counterexample passes but full B fails -> common
unitary basis change preserves eigenvalues -> record toy log(x2/x3) only ->
no real Nt=16/32 matrices or coverage receipts -> F remains
GROUND_STATE_FORCE_UNCERTIFIED.

## Scope and limits

The conditions A >= 0, B >= 0, and x A - B >= 0 are necessary for the
residual positive matrix measure on [0,x]; passing them is not sufficient
for full moment feasibility. Computation uses a dense float64/complex128
eigensolver with absolute tolerance {TOLERANCE:g} and no outward eigenvalue
enclosure. The exact rational companion checks all principal minors for
real-symmetric fixed inputs; it does not enclose complex measurement intervals
or search candidate nodes/weights. The fixtures do not provide a joint matrix interval, cross-chain
covariance, simultaneous coverage, kernel-indexed q, matched-Nt=32
thermal/mixed contamination, omitted-state envelope, or the absolute-force
error budget. No source or sealed data were opened.

Reproduce with the command:

    python -m tasks.wilson_loop.f_lane_matrix_moment_pilot_diagnostic

moments.csv contains every complex matrix entry as real and imaginary
columns; cases.csv, summary.json, and protocol.json record the checks,
denominators, and source hashes. artifact_hashes.json covers the generated
report files except itself.
"""
    (output / "README.md").write_text(readme, encoding="utf-8")
    artifact_hashes = {
        path.name: _sha256(path)
        for path in sorted(output.iterdir())
        if path.is_file() and path.name != "artifact_hashes.json"
    }
    (output / "artifact_hashes.json").write_text(
        json.dumps(artifact_hashes, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return summary


def main():
    summary = build()
    print(json.dumps(summary, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
