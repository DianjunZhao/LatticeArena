"""Pointwise binary64 residual probe for the canonical identity-link Y stencil.

This development diagnostic compares the existing complex128 CPU path against
an exact Fraction reference on one-hot inputs spanning the subnormal range.
It characterizes the input-domain limit of a scale-free residual contract; it
does not certify GPU arithmetic or a production gauge field.
"""
from __future__ import annotations

import hashlib
import json
import math
import platform
import sys
from fractions import Fraction
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .local_learned_smear_same_y_full_diagnostic import (
    LENGTH as BASE_LENGTH,
    NCOLOR as BASE_NCOLOR,
    _exact_identity_y,
    _matrix_free_y,
)
from .local_learned_smear_pointwise_error_budget import (
    propagate_pointwise_absolute_residuals,
)


ROOT = Path(__file__).resolve().parents[2]
TASK_DIR = Path(__file__).resolve().parent
DEFAULT_OUT = TASK_DIR / "local_learned_smear_subnormal_domain_20261203_v4"
LENGTH = BASE_LENGTH
NCOLOR = BASE_NCOLOR
EXPONENTS = tuple(range(-1074, -1009))
SOURCE_PATHS = (
    "tasks/optimize_gaussian/local_learned_smear_subnormal_domain_diagnostic.py",
    "tasks/optimize_gaussian/local_learned_smear_same_y_full_diagnostic.py",
    "tasks/optimize_gaussian/kernels.py",
    "tasks/optimize_gaussian/local_learned_smear_pointwise_error_budget.py",
    "tests/test_optimize_local_learned_smear_subnormal_domain.py",
    "tests/test_optimize_local_learned_smear_pointwise_error_budget.py",
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _qtext(value: Fraction) -> str:
    return f"{value.numerator}/{value.denominator}"


def _fraction_sqrt(value: Fraction) -> float:
    return math.sqrt(float(value))


def _sqrt_upper(value: Fraction, decimal_digits: int = 18) -> Fraction:
    if value < 0:
        raise ValueError("square root input must be nonnegative")
    scale = 10**decimal_digits
    scaled_numerator = value.numerator * scale * scale
    root = math.isqrt(scaled_numerator // value.denominator)
    if root * root * value.denominator < scaled_numerator:
        root += 1
    return Fraction(root, scale)


def _canonical_sha256(value: object) -> str:
    encoded = json.dumps(value, sort_keys=True, separators=(",", ":")).encode()
    return hashlib.sha256(encoded).hexdigest()


def _exact_column_times_amplitude(
    matrix: list[dict[int, Fraction]], column: int, amplitude: Fraction,
) -> list[Fraction]:
    return [row.get(column, Fraction(0)) * amplitude for row in matrix]


def evaluate_exponent(exponent: int) -> dict[str, Any]:
    """Run one one-hot input and measure its exact pointwise Y residual."""
    if exponent not in EXPONENTS:
        raise ValueError(f"exponent outside frozen scan: {exponent}")
    shape = (LENGTH, LENGTH, LENGTH)
    dimension = LENGTH**3 * NCOLOR
    links = np.broadcast_to(
        np.eye(NCOLOR, dtype=np.complex128),
        (3, *shape, NCOLOR, NCOLOR),
    ).copy()
    coefficients = np.ones((3, *shape), dtype=np.float64)
    amplitude = math.ldexp(1.0, exponent)
    amplitude_q = Fraction.from_float(amplitude)
    vector = np.zeros((dimension, 1), dtype=np.complex128)
    vector[0, 0] = amplitude

    actual = _matrix_free_y(vector, links, coefficients, shape)[:, 0]
    if not np.isfinite(actual).all():
        raise ArithmeticError("canonical Y output contains a non-finite value")

    exact_matrix = _exact_identity_y(LENGTH, NCOLOR)
    expected = _exact_column_times_amplitude(exact_matrix, 0, amplitude_q)
    actual_exact = [
        (Fraction.from_float(float(value.real)),
         Fraction.from_float(float(value.imag)))
        for value in actual
    ]
    residual2 = Fraction(0)
    expected2 = Fraction(0)
    support = []
    for index, ((observed_real, observed_imag), reference) in enumerate(
        zip(actual_exact, expected)
    ):
        real_error = observed_real - reference
        imag_error = observed_imag
        residual2 += real_error * real_error + imag_error * imag_error
        expected2 += reference * reference
        if reference:
            support.append(index)

    input2 = amplitude_q * amplitude_q
    ratio2 = residual2 / input2
    output_ratio2 = residual2 / expected2
    eta = math.ldexp(1.0, -1074)
    eta_q = Fraction.from_float(eta)
    residual2_in_eta_units = residual2 / (eta_q * eta_q)
    lower_bound2 = Fraction(7, 24)
    return {
        "exponent": exponent,
        "amplitude_hex": amplitude.hex(),
        "amplitude_over_min_subnormal": _qtext(amplitude_q / eta_q),
        "expected_support_size": len(support),
        "actual_nonzero_count": int(np.count_nonzero(actual)),
        "absolute_residual_squared_exact": _qtext(residual2),
        "absolute_residual_l2": _fraction_sqrt(ratio2) * amplitude,
        "absolute_residual_l2_over_min_subnormal": _fraction_sqrt(residual2_in_eta_units),
        "squared_residual_over_input_norm_exact": _qtext(ratio2),
        "relative_residual_over_input_norm": _fraction_sqrt(ratio2),
        "relative_output_error": _fraction_sqrt(output_ratio2),
        "expected_norm_over_input_norm": _fraction_sqrt(expected2 / input2),
        "quantization_floor_over_input_norm": _fraction_sqrt(lower_bound2),
        "at_smallest_subnormal": exponent == -1074,
        "named_input_sha256": hashlib.sha256(
            vector.tobytes() + json.dumps({
                "dtype": str(vector.dtype), "shape": list(vector.shape),
                "layout": "flattened site-major then color; one RHS",
            }, sort_keys=True, separators=(",", ":")).encode()
        ).hexdigest(),
        "expected_support_coefficients_over_input": [
            _qtext(expected[index] / amplitude_q) for index in support
        ],
        "observed_support_over_min_subnormal": [
            float(actual[index].real / eta) for index in support
        ],
    }


def _plot(path: Path, rows: list[dict[str, Any]]) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.5), constrained_layout=True)
    exponents = [row["exponent"] for row in rows]
    relative = [row["relative_residual_over_input_norm"] for row in rows]
    axes[0].semilogy(exponents, relative, marker="o", ms=3.0, lw=1.2,
                     color="#315a8a", label=r"$\|\widehat{Y}x-Yx\|_2/\|x\|_2$")
    floor = math.sqrt(7.0 / 24.0)
    axes[0].scatter([-1074], [floor], marker="X", s=58, color="#b3443c",
                    zorder=4,
                    label=rf"floor only at $e=-1074$: $\sqrt{{7/24}}={floor:.4f}$")
    axes[0].axvline(-1022, color="#555555", ls=":", lw=1.0,
                    label="smallest normal exponent")
    axes[0].set_xlabel(r"one-hot amplitude $2^e$ (binary64), exponent $e$")
    axes[0].set_ylabel("residual normalized by input norm")
    axes[0].set_title("Pointwise residual across the subnormal boundary")
    axes[0].grid(True, which="both", alpha=0.22)
    axes[0].legend(fontsize=8)

    row = rows[0]
    expected = np.asarray([0.5] + [1.0 / 12.0] * 6)
    observed = np.asarray(row["observed_support_over_min_subnormal"])
    indices = np.arange(7)
    axes[1].bar(indices - 0.18, expected, width=0.36, color="#5b8e7d",
                label=r"exact $Yx/\eta$")
    axes[1].bar(indices + 0.18, observed, width=0.36, color="#d28b48",
                label=r"float64 output $\widehat{Y}x/\eta$")
    axes[1].set_xticks(indices, ["center"] + [f"neighbor {i}" for i in range(1, 7)],
                       rotation=35, ha="right")
    axes[1].set_ylabel(r"component divided by $\eta=2^{-1074}$")
    axes[1].set_title("Smallest-subnormal input: exact vs stored output")
    axes[1].grid(True, axis="y", alpha=0.22)
    axes[1].legend(fontsize=8)
    fig.savefig(path, dpi=180)
    plt.close(fig)


def build(output_dir: Path = DEFAULT_OUT) -> dict[str, Any]:
    output_dir = output_dir.resolve()
    if output_dir.exists():
        raise FileExistsError(f"refusing to overwrite subnormal report: {output_dir}")
    output_dir.mkdir(parents=True)

    rows = [evaluate_exponent(exponent) for exponent in EXPONENTS]
    smallest = rows[0]
    if smallest["expected_support_size"] != 7:
        raise ArithmeticError("exact periodic Y basis column no longer has seven entries")
    if smallest["relative_residual_over_input_norm"] < math.sqrt(7.0 / 24.0) - 1e-14:
        raise ArithmeticError("observed smallest-subnormal residual violated quantization floor")

    source_hashes = {
        relative: _sha256(ROOT / relative)
        for relative in SOURCE_PATHS
    }
    relative_residual_upper = _sqrt_upper(
        Fraction(smallest["squared_residual_over_input_norm_exact"]),
    )
    amplitude_q = Fraction.from_float(math.ldexp(1.0, -1074))
    y_residual_upper = relative_residual_upper * amplitude_q
    pointwise_stage_rows = [{
        "stage_index": 0,
        "stage_name": "canonical identity-link Y action",
        "operator_norm_upper": Fraction(1),
        "absolute_residual_upper": y_residual_upper,
    }]
    operator_chain_hash = _canonical_sha256({
        "operator": "Y=(K+5I)/12",
        "periodic_shape": [LENGTH, LENGTH, LENGTH],
        "links": "identity SU(3)",
        "direction_coefficients": "all one",
        "analytic_spectrum": "[0,1] from periodic Fourier symbol",
        "kernel_sha256": source_hashes["tasks/optimize_gaussian/kernels.py"],
    })
    residual_receipt_hash = _canonical_sha256({
        "scope": "pointwise_named_rhs",
        "named_input_sha256": smallest["named_input_sha256"],
        "operator_chain_sha256": operator_chain_hash,
        "stage_rows": [{
            **row,
            "operator_norm_upper": _qtext(row["operator_norm_upper"]),
            "absolute_residual_upper": _qtext(row["absolute_residual_upper"]),
        } for row in pointwise_stage_rows],
    })
    pointwise_budget = propagate_pointwise_absolute_residuals(
        stage_rows=pointwise_stage_rows,
        initial_input_error=Fraction(0),
        residual_scope="pointwise_named_rhs",
        named_input_sha256=smallest["named_input_sha256"],
        operator_chain_sha256=operator_chain_hash,
        residual_receipt_sha256=residual_receipt_hash,
    )
    summary = {
        "title": "Canonical CPU Y stencil: pointwise subnormal-domain residual",
        "evidence_class": "deterministic CPU development fixture; not production or GPU evidence",
        "run_contract": {
            "goal": "quantify how the exact pointwise residual changes across the binary64 subnormal range",
            "inputs": "canonical periodic identity-link Y stencil and exact Fraction reference",
            "deliverable": "65-point amplitude scan, two-panel figure, source-bound summary, and exact residual test",
            "pass_rule": "smallest-subnormal point has seven exact support entries and residual/input norm >= sqrt(7/24)",
            "lattice_shape": [LENGTH, LENGTH, LENGTH],
            "ncolor": NCOLOR,
            "dtype": "complex128 input/output; binary64 real and imaginary components",
            "operator": "Y=(K+5I)/12, periodic unit identity links and unit direction coefficients",
            "rhs": "single real one-hot component at flattened index 0",
            "amplitude_exponents_inclusive": [-1074, -1010],
            "output_directory": str(output_dir),
        },
        "analytic_result": {
            "smallest_subnormal": float(math.ldexp(1.0, -1074)),
            "exact_Y_column_over_input": ["1/2"] + ["1/12"] * 6,
            "exact_column_norm_over_input": "sqrt(7/24)",
            "any_binary64_output_component_quantization_lower_bound": "sqrt(7/24)",
            "derivation": "At eta=2^-1074, the center 1/2 eta is midway between 0 and eta; each neighbor eta/12 is nearest to 0. Componentwise nearest binary64 output therefore leaves squared error at least (1/2)^2+6(1/12)^2=7/24 times ||x||^2.",
            "scope_condition": "This lower bound applies to a binary64-valued output and the specified exact stencil/input; it is not a bound for wider output formats or a restricted dynamic-range domain.",
        },
        "runtime": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "platform": platform.platform(),
            "byteorder": sys.byteorder,
            "float64_smallest_normal": float(np.finfo(np.float64).tiny),
            "float64_smallest_subnormal": float(np.nextafter(0.0, 1.0)),
            "smallest_subnormal_observed_nonzero_count": smallest["actual_nonzero_count"],
            "smallest_subnormal_residual_over_input_norm": smallest["relative_residual_over_input_norm"],
            "scan_min_relative_residual": min(row["relative_residual_over_input_norm"] for row in rows),
            "scan_max_relative_residual": max(row["relative_residual_over_input_norm"] for row in rows),
        },
        "source_sha256": source_hashes,
        "pointwise_named_rhs_budget": pointwise_budget,
        "rows": rows,
        "conclusion": {
            "verified": "The existing complex128 canonical CPU stencil was evaluated against exact rational Yx for all 65 one-hot amplitudes; the minimum-subnormal input reaches the exact quantization floor.",
            "inferred": "A small scale-free residual proportional to ||x|| cannot hold on the full binary64 input domain for this operator with binary64 outputs.",
            "next_contract": "Either declare and validate an input dynamic-range domain and outward absolute underflow term, or issue a pointwise receipt for named RHS/stages and propagate absolute residuals using proved operator-norm envelopes. Neither is a uniform operator-norm certificate.",
            "not_established": "No SU(3) gauge ensemble, D11 full-smear pipeline, GPU/MPI kernel, fused-operation audit, physical score, or production residual cap was tested.",
        "pointwise_stage_coverage": "The measured Y residual is converted to a rational outward L2 bound and passed through a one-stage pointwise_named_rhs budget receipt; all later D11 stages remain uncovered.",
        },
    }
    _plot(output_dir / "subnormal_residual_domain.png", rows)
    (output_dir / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    (output_dir / "README.md").write_text(
        "# Canonical CPU Y stencil: subnormal-domain residual\n\n"
        "**Evidence class:** deterministic identity-link CPU development fixture.\n\n"
        "The run scans a one-hot `complex128` RHS with amplitudes `2^e`, "
        "`e=-1074,...,-1010`, through the existing periodic identity-link stencil "
        "`Y=(K+5I)/12`. Each returned component is compared with an exact `Fraction` "
        "application of the seven-entry periodic Y column. The saved `summary.json` "
        "binds the runner, reference implementation, kernel, and test by SHA-256.\n\n"
        "## What the figure shows\n\n"
        "Left: pointwise Euclidean residual divided by the input norm across the "
        "subnormal-to-normal range. The dashed line is the exact quantization floor "
        "for the smallest-subnormal point. Right: for that point the exact output "
        "has center coefficient `1/2` and six neighbor coefficients `1/12`, all "
        "measured in units of the smallest subnormal `eta`; the float64 output is "
        "shown from the actual stencil execution.\n\n"
        "![Pointwise Y residual through the binary64 subnormal range]"
        "(subnormal_residual_domain.png)\n\n"
        "## Interpretation\n\n"
        "For `x=eta e_0`, exact rational arithmetic gives `Yx/eta = "
        "(1/2,1/12,...,1/12)` on seven sites. No binary64 output can represent "
        "these components more closely than squared error `7/24 * ||x||_2^2`: "
        "the center is halfway between 0 and eta, and each neighbor is closer to "
        "0 than to eta. The runtime probe attains this floor on the current host. "
        "This excludes a small scale-free residual proportional to `||x||` over "
        "the entire binary64 input domain for this output format. It does not "
        "exclude a restricted dynamic-range contract or an input-specific absolute "
        "residual receipt.\n\n"
        "## Reproduction\n\n"
        "From the repository root run:\n\n"
        "```sh\n"
        "python -m tasks.optimize_gaussian.local_learned_smear_subnormal_domain_diagnostic\n"
        "PYTHONPATH=. pytest -q tests/test_optimize_local_learned_smear_subnormal_domain.py\n"
        "```\n\n"
        "The diagnostic refuses to overwrite an existing versioned report.\n\n"
        "## Limits and next action\n\n"
        "This does not measure a gauge ensemble, the full D11 path, GPU/MPI "
        "rounding, or a physical risk. A full-domain uniform operator residual "
        "reader should therefore remain fail-closed. The measured Y residual "
        "is converted from exact squared error to a rational outward L2 bound, "
        "then passed to a one-stage `pointwise_named_rhs` composer with the "
        "analytic `||Y||<=1` cap. The composer applies `e_next <= ||A|| e + "
        "rho`, checks ordered stage rows and SHA-256 syntax, and never emits a "
        "uniform certificate. Continue this pointwise ledger through every D11 "
        "stage using outward residuals on the same named RHS, or separately "
        "prove a restricted dynamic-range contract plus absolute underflow "
        "terms; the present receipt covers Y only.\n",
        encoding="utf-8",
    )
    artifact_paths = ("README.md", "summary.json", "subnormal_residual_domain.png")
    artifacts = {name: _sha256(output_dir / name) for name in artifact_paths}
    (output_dir / "artifact_hashes.json").write_text(
        json.dumps({"sha256": artifacts}, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return summary


def main() -> None:
    summary = build()
    print(json.dumps({
        "output_directory": str(DEFAULT_OUT),
        "smallest_subnormal_residual_over_input_norm": summary["runtime"][
            "smallest_subnormal_residual_over_input_norm"
        ],
        "scan_range": summary["run_contract"]["amplitude_exponents_inclusive"],
        "scan_min_relative_residual": summary["runtime"]["scan_min_relative_residual"],
        "scan_max_relative_residual": summary["runtime"]["scan_max_relative_residual"],
    }, sort_keys=True))


if __name__ == "__main__":
    main()
