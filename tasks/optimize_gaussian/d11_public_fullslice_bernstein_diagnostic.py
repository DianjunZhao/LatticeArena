"""Exact Bernstein-basis cross-check of D11 on the pinned public Q0 slice.

This evaluates the degree-four Bernstein polynomial directly by exact
de Casteljau recursion and compares it with the exact rational Chebyshev
transform used by the CPU Clenshaw path.  It is a public-data arithmetic
diagnostic, not an Optimize score or production-source validation.
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import shutil
from fractions import Fraction
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tasks.optimize_gaussian.chebyshev_baseline import (
    apply_gaussian_sandwich_cpu,
    validate_control_points,
)
from tasks.optimize_gaussian.d11_clenshaw_rounding_bound import (
    _qfloat,
    _sqrt_upper,
    _transform_controls_exact,
    to_jsonable,
)
from tasks.optimize_gaussian.d11_matrix_free_clenshaw_rounding import (
    QComplex,
    _cadd,
    _cscale,
    _csub,
    _qcomplex,
)
from tasks.optimize_gaussian.d11_public_fullslice_matrix_free_diagnostic import (
    CPU_RESIDUAL_CAP,
    FIELD_SEED,
    ROOT,
    SOURCE_PATHS as FULLSLICE_SOURCE_PATHS,
    SPATIAL_SHAPE,
    TIME_SLICE,
    _build_sparse_exact_x,
    _exact_matvec,
)
from tasks.optimize_gaussian.d11_public_fullslice_sandwich_diagnostic import (
    ALPHA,
    DEFAULT_OUT as PRIOR_REPORT,
    STEPS,
    _exact_g_power,
    _exact_polynomial_apply,
)
from tasks.optimize_gaussian.d11_spectral_fraction_certificate import (
    _float_outward,
    certify_stored_link_residuals,
)
from tasks.wilson_loop.public_selected_config_audit import safe_load_configuration


TASK_DIR = Path(__file__).resolve().parent
DEFAULT_OUT = TASK_DIR / "d11_public_fullslice_bernstein_20261201_v2"
CONTROLS = [0.2, 0.4, 0.6, 0.8, 1.0]
EXPECTED_SOURCE_SHA256 = "de765fdf1cd7cfe310f5ac1c82a18da98606ce0f4170b1b142378e2ceb0c1bc9"
SOURCE_PATHS = {
    **{name: path for name, path in FULLSLICE_SOURCE_PATHS.items()
       if name != "diagnostic"},
    "matrix_free_diagnostic": "tasks/optimize_gaussian/d11_public_fullslice_matrix_free_diagnostic.py",
    "sandwich_diagnostic": "tasks/optimize_gaussian/d11_public_fullslice_sandwich_diagnostic.py",
    "diagnostic": "tasks/optimize_gaussian/d11_public_fullslice_bernstein_diagnostic.py",
}


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _write_json(path: Path, value: Any) -> None:
    path.write_text(json.dumps(to_jsonable(value), indent=2, sort_keys=True,
                               allow_nan=False) + "\n", encoding="utf-8")


def _norm_upper(vector: list[QComplex]) -> Fraction:
    squared = sum((real * real + imag * imag for real, imag in vector), Fraction(0))
    return _sqrt_upper(squared)


def _decasteljau_exact(
    rows: list[dict[int, QComplex]],
    vector: list[QComplex],
    controls: list[Fraction],
) -> tuple[list[QComplex], int]:
    """Evaluate sum b_k B_{k,n}(Y) vector exactly, with Y=(I+X)/2."""
    if len(controls) < 1 or len(vector) != len(rows):
        raise ValueError("controls and vector must be nonempty and operator-sized")
    levels = [[_cscale(value, control) for value in vector] for control in controls]
    exact_matvec_calls = 0
    for remaining in range(len(controls) - 1, 0, -1):
        updated: list[list[QComplex]] = []
        for index in range(remaining):
            # (I-Y) a + Y b = a + (I+X)(b-a)/2.  One exact sparse
            # matvec therefore implements each de Casteljau interpolation.
            delta = [_csub(right, left)
                     for left, right in zip(levels[index], levels[index + 1])]
            x_delta = _exact_matvec(rows, delta)
            exact_matvec_calls += 1
            updated.append([
                _cadd(left, _cscale(_cadd(difference, value), Fraction(1, 2)))
                for left, difference, value in zip(levels[index], delta, x_delta)
            ])
        levels = updated
    return levels[0], exact_matvec_calls


def _plot(path: Path, bernstein_error: Fraction,
          output_error: Fraction, prior_bound: Fraction) -> None:
    floor = 1e-18
    values = [float(bernstein_error), float(output_error), float(prior_bound)]
    labels = ["exact Bernstein −\nexact Chebyshev", "binary64 sandwich −\nexact Bernstein",
              "prior exact-dyadic\nerror bound"]
    colors = ["#4d8c74", "#bd934a", "#6676a6"]
    fig, ax = plt.subplots(figsize=(9.2, 4.7), constrained_layout=True)
    bars = ax.bar(np.arange(3), [max(value, floor) for value in values], color=colors)
    ax.set_yscale("log")
    ax.set_ylabel("exact norm upper bound (zero shown at plotting floor)")
    ax.set_xticks(np.arange(3), labels)
    ax.set_title("Q0 t=10 full 16³ slice: independent polynomial-basis check")
    ax.grid(axis="y", alpha=0.25)
    for bar, value in zip(bars, values):
        label = "exactly zero" if value == 0 else f"{value:.3e}"
        ax.text(bar.get_x() + bar.get_width() / 2,
                max(value, floor) * 1.25, label, ha="center", fontsize=9)
    ax.text(0.02, 0.98,
            "Direct Fraction de Casteljau equals Fraction Chebyshev target;\n"
            "the CPU sandwich output stays inside the previously derived bound.",
            transform=ax.transAxes, va="top", fontsize=9,
            bbox={"boxstyle": "round,pad=0.35", "facecolor": "white", "alpha": 0.9})
    fig.savefig(path, dpi=180)
    plt.close(fig)


def build(output: Path = DEFAULT_OUT) -> dict[str, Any]:
    output = output.resolve()
    if output.exists():
        raise FileExistsError(f"refusing to overwrite existing report directory: {output}")
    prior_path = PRIOR_REPORT / "summary.json"
    prior = json.loads(prior_path.read_text(encoding="utf-8"))
    if (prior.get("schema") != "d11-public-q0-full-spatial-slice-g2p4g2-v1"
            or prior.get("source", {}).get("input_sha256") != EXPECTED_SOURCE_SHA256
            or prior.get("field_seed") != FIELD_SEED
            or prior.get("controls") != CONTROLS
            or prior.get("alpha") != ALPHA
            or prior.get("steps_each_side") != STEPS):
        raise ValueError("prior exact-dyadic report does not match this diagnostic protocol")

    tensor, source = safe_load_configuration("Q0")
    if source.get("input_sha256") != EXPECTED_SOURCE_SHA256:
        raise ValueError("allow-listed Q0 bytes differ from the pinned source")
    links = tensor[:3, :, :, :, TIME_SLICE, :, :].transpose(0, 3, 2, 1, 4, 5).copy()
    if links.shape != (3, *SPATIAL_SHAPE, 3, 3) or links.dtype != np.dtype("<c16"):
        raise ValueError("pinned Q0 full-slice link layout/dtype changed")
    link_receipt = certify_stored_link_residuals(links.reshape(-1, 3, 3))
    if link_receipt["link_count"] != 3 * math.prod(SPATIAL_SHAPE):
        raise AssertionError("link residual receipt omitted full-slice links")
    operator = _build_sparse_exact_x(links)
    rows: list[dict[int, QComplex]] = operator["rows"]

    rng = np.random.default_rng(FIELD_SEED)
    field = (rng.standard_normal(size=(*SPATIAL_SHAPE, 3, 1))
             + 1j * rng.standard_normal(size=(*SPATIAL_SHAPE, 3, 1))).astype(np.complex128)
    source_exact = [_qcomplex(value) for value in field.reshape(-1)]
    alpha = Fraction.from_float(ALPHA)
    control_fractions = [_qfloat(float(value)) for value in CONTROLS]
    exact_matvec_calls = 0

    pre = _exact_g_power(rows, source_exact, alpha, STEPS)
    bernstein_filtered, decasteljau_calls = _decasteljau_exact(
        rows, pre, control_fractions,
    )
    chebyshev_coefficients = _transform_controls_exact(control_fractions)
    chebyshev_filtered = _exact_polynomial_apply(rows, pre, chebyshev_coefficients)
    filter_equal = bernstein_filtered == chebyshev_filtered
    if not filter_equal:
        raise ArithmeticError("exact Bernstein and Chebyshev filter outputs differ")
    bernstein_output = _exact_g_power(rows, bernstein_filtered, alpha, STEPS)
    chebyshev_output = _exact_g_power(rows, chebyshev_filtered, alpha, STEPS)
    output_equal = bernstein_output == chebyshev_output
    if not output_equal:
        raise ArithmeticError("exact G^2 Bernstein G^2 and Chebyshev sandwich differ")

    cpu_output = apply_gaussian_sandwich_cpu(
        CONTROLS, links, field, alpha=ALPHA, steps=STEPS,
        unitarity_residual_bound=CPU_RESIDUAL_CAP,
    )
    cpu_exact = [_qcomplex(value) for value in cpu_output.reshape(-1)]
    cpu_delta = [_csub(value, target)
                 for value, target in zip(cpu_exact, bernstein_output)]
    cpu_error_squared = sum((real * real + imag * imag for real, imag in cpu_delta),
                            Fraction(0))
    cpu_error = _sqrt_upper(cpu_error_squared)
    prior_error_squared = Fraction(prior["audit"]["actual_error_squared_fraction"])
    prior_bound = Fraction(prior["audit"]["total_error_bound_fraction"])
    if cpu_error_squared != prior_error_squared:
        raise ArithmeticError("fresh candidate-to-target error differs from prior exact receipt")
    if cpu_error_squared > prior_bound * prior_bound:
        raise ArithmeticError("fresh candidate output exceeds prior exact-dyadic bound")

    output.mkdir(parents=True)
    snapshot_dir = output / "source_snapshot"
    snapshot_dir.mkdir()
    source_hashes: dict[str, str] = {}
    for name, relative in SOURCE_PATHS.items():
        source_path = ROOT / relative
        destination = snapshot_dir / f"{name}.py"
        shutil.copyfile(source_path, destination)
        source_hashes[relative] = _sha256(source_path)
        if _sha256(destination) != source_hashes[relative]:
            raise AssertionError(f"snapshot hash mismatch: {relative}")
    _write_json(output / "source_hashes.json", source_hashes)

    bernstein_zero = Fraction(0)
    _plot(output / "bernstein_crosscheck.png", bernstein_zero, cpu_error, prior_bound)
    summary = {
        "schema": "d11-public-q0-full-slice-bernstein-chebyshev-crosscheck-v1",
        "status": "CONDITIONAL_EXACT_DYADIC_POLYNOMIAL_BASIS_MATCH",
        "physical_status": "NOT_READY/UNCERTIFIED",
        "physical_score": None,
        "source": source,
        "selection": {
            "configuration": "LATTICE2025 Q0 / configuration 282 / Q=0",
            "time_slice": TIME_SLICE,
            "spatial_shape_zyx": list(SPATIAL_SHAPE),
            "source_axes": "U[mu,x,y,z,t,color,color]",
            "consumer_axes": "links[direction,z,y,x,color,color]",
            "topology_selected_gauge_only_development_fixture": True,
        },
        "stored_link_residual": {
            "link_count": link_receipt["link_count"],
            "planned_valid_failed_abstained": [link_receipt["link_count"],
                                                link_receipt["link_count"], 0, 0],
            "epsilon_upper_fraction": link_receipt["epsilon_upper_fraction"],
            "epsilon_binary64_upper": link_receipt["epsilon_binary64_upper"],
        },
        "field_seed": FIELD_SEED,
        "controls_binary64": CONTROLS,
        "controls_exact_fractions": control_fractions,
        "alpha_binary64": ALPHA,
        "steps_each_side": STEPS,
        "operator": {
            "dimension": operator["dimension"],
            "nonzero_entries": operator["nonzero_entries"],
            "hermiticity_checks": operator["hermiticity_checks"],
            "row_sum_norm_upper_binary64": _float_outward(
                operator["row_sum_norm_upper"], upward=True,
            ),
        },
        "polynomial_crosscheck": {
            "bernstein_degree": len(control_fractions) - 1,
            "basis_coordinate": "Y=(I+X)/2, X=sum_i(T_i+T_i^dagger)/6",
        "method": "exact Fraction de Casteljau: p_i <- p_i + (I+X)(p_{i+1}-p_i)/2",
            "exact_sparse_matvecs": decasteljau_calls,
            "filter_output_exactly_matches_chebyshev_transform": filter_equal,
            "G2_sandwich_exactly_matches_chebyshev_target": output_equal,
            "exact_output_difference_norm_upper_fraction": bernstein_zero,
        },
        "candidate_output": {
            "matches_prior_exact_target_error_squared": True,
            "error_squared_fraction": cpu_error_squared,
            "error_norm_upper_fraction": cpu_error,
            "prior_propagated_bound_fraction": prior_bound,
            "within_prior_propagated_bound": True,
        },
        "prior_report": {
            "path": str(prior_path.relative_to(ROOT)),
            "schema": prior["schema"],
            "input_sha256": prior["source"]["input_sha256"],
        },
        "limits": [
            "the exact comparison validates the polynomial-basis implementation for one pinned Q0 slice and deterministic RHS only",
            "Q0 remains a topology-selected public quenched gauge-only development fixture, not an authorized Optimize RunSpec or independent risk sample",
            "the prior norm bound remains scoped to the current CPU periodic G^2 P4 G^2 path; this report adds no GPU/MPI or production-kernel evidence",
            "D04 E-reference, D06 bounded block-risk calibration, trainable-W/SLSQP/degree-4 paired outcomes and production cost receipts remain open",
        ],
    }
    _write_json(output / "summary.json", summary)
    rows_csv = [
        {"quantity": "exact_Bernstein_minus_exact_Chebyshev_filter_norm_upper",
         "exact_fraction": "0/1", "binary64_upper": 0.0},
        {"quantity": "fresh_CPU_G2P4G2_minus_exact_target_norm_upper",
         "exact_fraction": str(cpu_error), "binary64_upper": _float_outward(cpu_error, upward=True)},
        {"quantity": "prior_propagated_norm_bound",
         "exact_fraction": str(prior_bound), "binary64_upper": _float_outward(prior_bound, upward=True)},
    ]
    with (output / "crosscheck.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows_csv[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows_csv)
    _write_json(output / "protocol.json", {
        "source_path": source["input_path"],
        "source_sha256": source["input_sha256"],
        "time_slice": TIME_SLICE,
        "spatial_shape_zyx": list(SPATIAL_SHAPE),
        "field_seed": FIELD_SEED,
        "controls_binary64": CONTROLS,
        "alpha_binary64": ALPHA,
        "steps_each_side": STEPS,
        "direct_formula": "Y=(I+X)/2; de Casteljau p_i <- p_i + (I+X)(p_{i+1}-p_i)/2; G=I+6 alpha X",
        "comparison": "exact Fraction Bernstein output == exact Fraction transformed-Chebyshev output; fresh binary64 CPU result is compared to the exact Bernstein output",
        "prior_bound_report": str(prior_path.relative_to(ROOT)),
        "physical_score": None,
    })
    readme = f"""# D11 full-slice Bernstein / Chebyshev cross-check

**Evidence class: public-data CPU arithmetic development.** The allow-listed reader authenticated LATTICE2025 Q0 bytes (`{source['input_sha256']}`); this check uses every spatial link in the complete `{SPATIAL_SHAPE[0]}³` slice at `t={TIME_SLICE}`. The selected object is one topology-labelled quenched gauge-only configuration, not an Optimize RunSpec source.

![Direct Bernstein and Chebyshev cross-check](bernstein_crosscheck.png)

The exact sparse `X=Σ(Tᵢ+Tᵢ†)/6` has dimension `{operator['dimension']}` and `{operator['nonzero_entries']}` entries. With stored binary64 controls `{CONTROLS}`, the direct Bernstein coordinate is `Y=(I+X)/2`; exact de Casteljau uses `pᵢ ← pᵢ + (I+X)(pᵢ₊₁−pᵢ)/2`. Its `{decasteljau_calls}` exact sparse vector updates produce a filter output exactly equal, component by component, to the exact rational Chebyshev transform. Applying two exact `G=I+0.6X` steps on both sides preserves the equality.

The fresh binary64 `G²P₄G²` CPU result differs from the exact direct Bernstein target by norm at most `{float(cpu_error):.12e}`. This equals the earlier exact-dyadic squared-error receipt, and is below its propagated bound `{float(prior_bound):.12e}`. The figure places the exact zero on a plotting floor solely to display it beside nonzero quantities; `crosscheck.csv` and `summary.json` retain the exact fractions.

Text flow: `pinned Q0 bytes -> full-slice exact sparse X -> direct exact Bernstein de Casteljau -> exact Chebyshev coefficient path -> componentwise equality -> fresh CPU sandwich error checked against existing bound`.

## Limits

This check independently validates the control-point basis conversion and polynomial evaluation for one source slice and one deterministic RHS. It does not establish determinant-one SU(3), source authorization, GPU/MPI equivalence, a physical risk sample, trained-W performance, or solver/runtime cost. D04/D06 production gates remain open; Optimize remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed data remain closed.

Reproduce with `python -m tasks.optimize_gaussian.d11_public_fullslice_bernstein_diagnostic`; output creation is no-clobber.
"""
    (output / "README.md").write_text(readme, encoding="utf-8")
    artifacts = {
        path.relative_to(output).as_posix(): _sha256(path)
        for path in sorted(output.rglob("*")) if path.is_file()
    }
    _write_json(output / "artifact_hashes.json", artifacts)
    return summary


def main() -> int:
    report = build()
    print(json.dumps(to_jsonable(report), indent=2, sort_keys=True, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
