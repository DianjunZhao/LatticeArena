"""Exact-dyadic full-slice CPU replay of the public-byte G^2 P4 G^2 path."""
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
    _chebyshev_scalar_bounds,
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
    CONTROL_POINTS,
    CPU_RESIDUAL_CAP,
    DEFAULT_OUT as CLENSHAW_OUT,
    FIELD_SEED,
    ROOT,
    SOURCE_PATHS as CLENSHAW_SOURCE_PATHS,
    SPATIAL_SHAPE,
    TIME_SLICE,
    _audit_fullslice_clenshaw,
    _build_sparse_exact_x,
    _exact_matvec,
)
from tasks.optimize_gaussian.d11_spectral_fraction_certificate import (
    _float_outward,
    certify_stored_link_residuals,
)
from tasks.optimize_gaussian.kernels import apply_kernel
from tasks.wilson_loop.public_selected_config_audit import safe_load_configuration


TASK_DIR = Path(__file__).resolve().parent
DEFAULT_OUT = TASK_DIR / "d11_public_fullslice_sandwich_20261201_v1"
ALPHA = 0.1
STEPS = 2
SOURCE_PATHS = {
    **CLENSHAW_SOURCE_PATHS,
    "sandwich_diagnostic": "tasks/optimize_gaussian/d11_public_fullslice_sandwich_diagnostic.py",
    "sandwich_contract": "tasks/optimize_gaussian/chebyshev_baseline.py",
}
ZERO: QComplex = (Fraction(0), Fraction(0))


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _write_json(path: Path, value: Any) -> None:
    path.write_text(json.dumps(to_jsonable(value), indent=2, sort_keys=True,
                               allow_nan=False) + "\n", encoding="utf-8")


def _vector_add(left: list[QComplex], right: list[QComplex]) -> list[QComplex]:
    return [_cadd(a, b) for a, b in zip(left, right)]


def _vector_sub(left: list[QComplex], right: list[QComplex]) -> list[QComplex]:
    return [_csub(a, b) for a, b in zip(left, right)]


def _vector_norm_upper(vector: list[QComplex]) -> Fraction:
    squared = sum((real * real + imag * imag for real, imag in vector), Fraction(0))
    return _sqrt_upper(squared)


def _exact_g_apply(rows: list[dict[int, QComplex]], vector: list[QComplex],
                   alpha: Fraction) -> list[QComplex]:
    """Apply G=I+alpha*sum(T_i+T_i^dag)=I+6aX exactly."""
    x_vector = _exact_matvec(rows, vector)
    identity_scale = Fraction(1)
    hopping_scale = 6 * alpha
    return [
        _cadd(_cscale(value, identity_scale), _cscale(x_value, hopping_scale))
        for value, x_value in zip(vector, x_vector)
    ]


def _exact_g_power(rows: list[dict[int, QComplex]], vector: list[QComplex],
                   alpha: Fraction, steps: int) -> list[QComplex]:
    result = vector
    for _ in range(steps):
        result = _exact_g_apply(rows, result, alpha)
    return result


def _exact_polynomial_apply(
    rows: list[dict[int, QComplex]], vector: list[QComplex],
    coefficients: list[Fraction],
) -> list[QComplex]:
    responses = [vector]
    if len(coefficients) > 1:
        responses.append(_exact_matvec(rows, vector))
    for _ in range(2, len(coefficients)):
        product = _exact_matvec(rows, responses[-1])
        responses.append([
            _csub(_cscale(value, Fraction(2)), previous)
            for value, previous in zip(product, responses[-2])
        ])
    result = [ZERO] * len(vector)
    for coefficient, response in zip(coefficients, responses):
        result = [
            _cadd(value, _cscale(component, coefficient))
            for value, component in zip(result, response)
        ]
    return result


def _audit_sandwich(links: np.ndarray, field: np.ndarray,
                    operator: dict[str, Any]) -> dict[str, Any]:
    b = validate_control_points(CONTROL_POINTS)
    alpha = Fraction.from_float(ALPHA)
    target_coefficients = _transform_controls_exact([_qfloat(float(value)) for value in b])
    rows: list[dict[int, QComplex]] = operator["rows"]
    alpha_field = np.full((3, *SPATIAL_SHAPE), ALPHA, dtype=np.float64)
    base = field
    for _ in range(STEPS):
        base = apply_kernel(base, links, alpha_field)

    filter_audit = _audit_fullslice_clenshaw(
        links, base, CONTROL_POINTS, residual_cap=CPU_RESIDUAL_CAP,
        operator=operator, retain_private_vectors=True,
    )
    private = filter_audit.pop("_private_vectors")
    filtered = private["filter_output_float"]
    result = filtered
    for _ in range(STEPS):
        result = apply_kernel(result, links, alpha_field)
    baseline = apply_gaussian_sandwich_cpu(
        CONTROL_POINTS, links, field, alpha=ALPHA, steps=STEPS,
        unitarity_residual_bound=CPU_RESIDUAL_CAP,
    )
    if result.tobytes() != baseline.tobytes():
        raise ArithmeticError("instrumented full-slice sandwich differs bytewise from CPU baseline")

    source_exact = [_qcomplex(value) for value in field.reshape(-1)]
    pre_target = _exact_g_power(rows, source_exact, alpha, STEPS)
    pre_float_exact = [_qcomplex(value) for value in base.reshape(-1)]
    d_pre = _vector_sub(pre_float_exact, pre_target)

    filter_target_for_exact_pre = _exact_polynomial_apply(rows, pre_target, target_coefficients)
    target_output = _exact_g_power(rows, filter_target_for_exact_pre, alpha, STEPS)
    d_filter = private["filter_error_exact"]

    filter_float_exact = [_qcomplex(value) for value in filtered.reshape(-1)]
    post_exact_for_float_filter = _exact_g_power(rows, filter_float_exact, alpha, STEPS)
    output_exact = [_qcomplex(value) for value in result.reshape(-1)]
    d_post = _vector_sub(output_exact, post_exact_for_float_filter)

    propagated_pre = _exact_polynomial_apply(rows, d_pre, target_coefficients)
    propagated_pre = _exact_g_power(rows, propagated_pre, alpha, STEPS)
    propagated_filter = _exact_g_power(rows, d_filter, alpha, STEPS)
    identity_rhs = _vector_add(_vector_add(propagated_pre, propagated_filter), d_post)
    actual_error = _vector_sub(output_exact, target_output)
    if actual_error != identity_rhs:
        raise ArithmeticError("exact full-slice G^2 P4 G^2 error identity failed")

    norm_upper = max(Fraction(1), operator["row_sum_norm_upper"])
    t_bounds = _chebyshev_scalar_bounds(norm_upper, len(target_coefficients) - 1)
    p_norm_upper = sum((abs(coefficient) * t_bound
                        for coefficient, t_bound in zip(target_coefficients, t_bounds)),
                       Fraction(0))
    g_norm_upper = 1 + 6 * abs(alpha) * norm_upper
    pre_norm = _vector_norm_upper(d_pre)
    filter_norm = _vector_norm_upper(d_filter)
    post_norm = _vector_norm_upper(d_post)
    pre_contribution = g_norm_upper**STEPS * p_norm_upper * pre_norm
    filter_contribution = g_norm_upper**STEPS * filter_norm
    post_contribution = post_norm
    total_bound = pre_contribution + filter_contribution + post_contribution
    error_squared = sum((real * real + imag * imag for real, imag in actual_error), Fraction(0))
    actual_error_norm = _sqrt_upper(error_squared)
    if error_squared > total_bound * total_bound:
        raise ArithmeticError("exact sandwich output error exceeds propagated stage bound")

    return {
        "status": "CONDITIONAL_EXACT_DYADIC_FULLSLICE_G2P4G2_BOUND",
        "operator": {
            "dimension": operator["dimension"],
            "nonzero_entries": operator["nonzero_entries"],
            "hermitian": operator["hermitian"],
            "hermiticity_checks": operator["hermiticity_checks"],
            "row_sum_norm_upper_fraction": operator["row_sum_norm_upper"],
            "row_sum_norm_upper_binary64": _float_outward(
                operator["row_sum_norm_upper"], upward=True,
            ),
        },
        "alpha_fraction": alpha,
        "steps_each_side": STEPS,
        "filter_norm_upper_fraction": p_norm_upper,
        "gaussian_norm_upper_fraction": g_norm_upper,
        "pre_filter_error_norm_upper_fraction": pre_norm,
        "filter_error_norm_upper_fraction": filter_norm,
        "post_filter_error_norm_upper_fraction": post_norm,
        "pre_filter_propagated_bound_fraction": pre_contribution,
        "filter_propagated_bound_fraction": filter_contribution,
        "post_filter_bound_fraction": post_contribution,
        "total_error_bound_fraction": total_bound,
        "actual_error_norm_upper_fraction": actual_error_norm,
        "actual_error_squared_fraction": error_squared,
        "exact_stage_error_identity_verified": True,
        "bound_contains_exact_output": True,
        "instrumented_matches_cpu_baseline_bytewise": True,
        "stage_planned_valid_failed_abstained": {
            "pre_G_steps": [STEPS, STEPS, 0, 0],
            "degree4_filter": [5, 5, 0, 0],
            "post_G_steps": [STEPS, STEPS, 0, 0],
        },
        "filter_audit": filter_audit,
        "assumptions": [
            "the exact stored-link operator and field values are binary64 dyadic inputs",
            "G=I+alpha*sum_i(T_i+T_i^dagger) follows the current CPU helper with periodic spatial shifts",
            "the degree-4 target coefficients are the exact rational Bernstein transform of stored control values",
            "the pre/filter/post identity is exact Fraction arithmetic; norm propagation uses the exact row-sum bound for X",
            "public Q0 provenance is not a production Optimize source authorization, and GPU/MPI kernels are excluded",
        ],
    }


def _plot(path: Path, audit: dict[str, Any], link_epsilon: Fraction) -> None:
    actual = float(audit["actual_error_norm_upper_fraction"])
    total = float(audit["total_error_bound_fraction"])
    components = [
        float(audit["pre_filter_propagated_bound_fraction"]),
        float(audit["filter_propagated_bound_fraction"]),
        float(audit["post_filter_bound_fraction"]),
    ]
    floor = 1e-300
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.4), constrained_layout=True)
    axes[0].bar(["exact sandwich\noutput error", "stage-propagated\nupper bound"],
                [max(actual, floor), max(total, floor)], color=["#3982a8", "#bd684a"])
    axes[0].set_yscale("log")
    axes[0].set_ylabel("L2 norm (fraction-backed; decimal display)")
    axes[0].set_title("Exact-dyadic end-to-end comparison")
    axes[0].grid(axis="y", alpha=0.25)
    axes[0].text(0, max(actual, floor) * 1.25, f"{actual:.2e}", ha="center", fontsize=9)
    axes[0].text(1, max(total, floor) * 0.65, f"{total:.2e}", ha="center", va="center",
                 fontsize=9, color="white", fontweight="bold")

    names = ["pre G² propagated\nthrough P₄ and post G²",
             "filter error\nthrough post G²", "post G² residual"]
    positions = np.arange(3)
    axes[1].bar(positions, [max(value, floor) for value in components],
                color=["#627f58", "#bd934a", "#7772a8"])
    axes[1].set_yscale("log")
    axes[1].set_xticks(positions, names)
    axes[1].set_ylabel("stage-propagated upper-bound contribution")
    axes[1].set_title("Pre / filter / post error budget")
    axes[1].grid(axis="y", alpha=0.25)
    fig.suptitle(
        f"Q0 selected t={TIME_SLICE}, full 16³ slice; stored-link epsilon≤{float(link_epsilon):.2e}"
    )
    fig.savefig(path, dpi=180)
    plt.close(fig)


def build(output: Path = DEFAULT_OUT) -> dict[str, Any]:
    output = output.resolve()
    if output.exists():
        raise FileExistsError(f"refusing to overwrite existing report directory: {output}")
    print(json.dumps({"event": "public_reader_start", "label": "Q0"}), flush=True)
    tensor, source = safe_load_configuration("Q0")
    links = tensor[:3, :, :, :, TIME_SLICE, :, :].transpose(0, 3, 2, 1, 4, 5).copy()
    if links.shape != (3, *SPATIAL_SHAPE, 3, 3) or links.dtype != np.dtype("<c16"):
        raise ValueError("pinned Q0 full-slice link layout/dtype changed")
    link_receipt = certify_stored_link_residuals(links.reshape(-1, 3, 3))
    if link_receipt["link_count"] != 3 * math.prod(SPATIAL_SHAPE):
        raise AssertionError("exact residual receipt omitted links from the selected slice")
    epsilon = Fraction(link_receipt["epsilon_upper_fraction"])
    if Fraction.from_float(CPU_RESIDUAL_CAP) < epsilon:
        raise ValueError("selected Q0 slice exceeds the configured CPU consumer residual cap")
    worst_index = int(link_receipt["worst_link_index"])
    volume = math.prod(SPATIAL_SHAPE)
    direction, site = divmod(worst_index, volume)
    z, remainder = divmod(site, SPATIAL_SHAPE[1] * SPATIAL_SHAPE[2])
    y, x = divmod(remainder, SPATIAL_SHAPE[2])
    worst_link = {
        "flat_index_in_direction_zyx_order": worst_index,
        "direction": direction,
        "site_zyx": [z, y, x],
        "certificate": link_receipt["per_link"][worst_index],
    }

    rng = np.random.default_rng(FIELD_SEED)
    field = (rng.standard_normal(size=(*SPATIAL_SHAPE, 3, 1))
             + 1j * rng.standard_normal(size=(*SPATIAL_SHAPE, 3, 1))).astype(np.complex128)
    print(json.dumps({"event": "exact_sparse_operator_start", "shape": SPATIAL_SHAPE}), flush=True)
    operator = _build_sparse_exact_x(links)
    print(json.dumps({
        "event": "exact_sparse_operator_ready",
        "dimension": operator["dimension"],
        "entries": operator["nonzero_entries"],
    }), flush=True)
    audit = _audit_sandwich(links, field, operator)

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
            raise AssertionError(f"source snapshot hash mismatch: {relative}")
    _write_json(output / "source_hashes.json", source_hashes)
    _plot(output / "fullslice_sandwich_error.png", audit, epsilon)
    summary = {
        "schema": "d11-public-q0-full-spatial-slice-g2p4g2-v1",
        "status": audit["status"],
        "physical_status": "NOT_READY/UNCERTIFIED",
        "physical_score": None,
        "source": source,
        "selection": {
            "configuration": "LATTICE2025 Q0 / configuration 282 / Q=0",
            "selected_time_slice": TIME_SLICE,
            "spatial_shape_zyx": list(SPATIAL_SHAPE),
            "input_axes": "U[mu,x,y,z,t,color,color]",
            "consumer_axes": "links[direction,z,y,x,color,color]",
            "topology_selected_public_gauge_only_development_fixture": True,
            "periodic_spatial_boundary_matches_current_cpu_helper": True,
        },
        "stored_link_residual": {
            "link_count": link_receipt["link_count"],
            "planned_valid_failed_abstained": [link_receipt["link_count"], link_receipt["link_count"], 0, 0],
            "epsilon_upper_fraction": epsilon,
            "epsilon_binary64_upper": link_receipt["epsilon_binary64_upper"],
            "worst_link": worst_link,
            "determinant_su3_certified": False,
            "source_bytes_authenticated_by_allowlisted_reader": True,
        },
        "field_seed": FIELD_SEED,
        "controls": CONTROL_POINTS,
        "alpha": ALPHA,
        "steps_each_side": STEPS,
        "audit": audit,
        "limits": [
            "one time slice and one deterministic RHS are arithmetic probes, not a risk sample or independent Markov blocks",
            "stored-value link residual does not prove determinant-one SU(3) or authorize Q0 as an Optimize production input",
            "the error bound covers the current periodic CPU G^2 P4 G^2 implementation on this slice; it excludes GPU/MPI and other hardware kernels",
            "D04 reference, D06 bounded block-risk calibration, paired solver comparisons, objective evidence and production cost receipts remain absent",
        ],
    }
    _write_json(output / "summary.json", summary)
    error_rows = [
        {"stage": "pre_G2_through_P4_and_post_G2",
         "measured_error_norm_upper_fraction": str(audit["pre_filter_error_norm_upper_fraction"]),
         "propagated_bound_fraction": str(audit["pre_filter_propagated_bound_fraction"])},
        {"stage": "P4_filter_through_post_G2",
         "measured_error_norm_upper_fraction": str(audit["filter_error_norm_upper_fraction"]),
         "propagated_bound_fraction": str(audit["filter_propagated_bound_fraction"])},
        {"stage": "post_G2",
         "measured_error_norm_upper_fraction": str(audit["post_filter_error_norm_upper_fraction"]),
         "propagated_bound_fraction": str(audit["post_filter_bound_fraction"])},
    ]
    with (output / "error_budget.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(error_rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(error_rows)
    _write_json(output / "protocol.json", {
        "source_path": source["input_path"],
        "source_sha256": source["input_sha256"],
        "selected_time_slice": TIME_SLICE,
        "spatial_shape_zyx": list(SPATIAL_SHAPE),
        "field_seed": FIELD_SEED,
        "controls": CONTROL_POINTS,
        "alpha": ALPHA,
        "steps_each_side": STEPS,
        "residual_cap": CPU_RESIDUAL_CAP,
        "operator_contract": "X=sum(T_i+T_i^dag)/6; G=I+alpha*sum(T_i+T_i^dag)=I+6*alpha*X; P4 is the exact rational Bernstein degree-4 target",
        "exact_stage_identity": "computed - G^2 P4(X) G^2 psi = G^2 P4(X) d_pre + G^2 d_filter + d_post",
        "physical_score": None,
    })
    readme = f"""# D11 full-slice public-byte `G² P₄(H) G²` CPU arithmetic diagnostic

**Evidence class: public-data CPU arithmetic development.** The allow-listed reader authenticated the pinned Q0 archive bytes (`{source['input_sha256']}`), then the diagnostic used all 3 spatial directions and all `{link_receipt['link_count']}` links in the selected `t={TIME_SLICE}` slice of shape `16³`. It converts `(mu,x,y,z,t,c,c)` to the consumer's `(direction,z,y,x,c,c)` layout without cropping, rewrapping or interpolation.

![Full-slice exact-dyadic sandwich error budget](fullslice_sandwich_error.png)

The exact-dyadic stored-link residual satisfies `epsilon <= {float(epsilon):.12e}`, with `planned/valid/failed/abstained = {link_receipt['link_count']}/{link_receipt['link_count']}/0/0`; the supplied `{CPU_RESIDUAL_CAP:.1e}` CPU acceptance cap exceeds it. The full `X` matrix-free operator has dimension `{audit['operator']['dimension']}`, `{audit['operator']['nonzero_entries']}` nonzero entries and `{audit['operator']['hermiticity_checks']}` exact Hermiticity comparisons. Its row-sum norm upper endpoint is `{audit['operator']['row_sum_norm_upper_binary64']:.12g}`.

For a deterministic RHS (seed `{FIELD_SEED}`), controls `{CONTROL_POINTS}`, `alpha={ALPHA}` and two `G` steps on each side, the instrumented pre/filter/post CPU output equals `apply_gaussian_sandwich_cpu` bytewise. Exact Fraction arithmetic verifies

```text
computed − G² P₄(X) G² ψ = G² P₄(X) d_pre + G² d_filter + d_post
```

The exact output-error norm upper is `{float(audit['actual_error_norm_upper_fraction']):.6e}`; the propagated pre/filter/post upper bound is `{float(audit['total_error_bound_fraction']):.6e}`. `error_budget.csv` and `summary.json` preserve the exact rational endpoints and each stage's full denominator. The graph's decimal labels are for readability only.

Text flow: `pinned Q0 bytes -> full spatial slice link receipt -> exact sparse periodic X -> CPU pre-G² / degree-4 Clenshaw / post-G² -> exact stage-error identity and norm bound -> stop before production inference`.

## Scope

This extends the prior full-slice Clenshaw arithmetic screen to the outer Gaussian stages for one complete spatial slice. It remains a CPU arithmetic exercise on a topology-selected quenched gauge-only development fixture: it does not certify determinant-one SU(3), production source authorization or hardware kernels; it does not sample the task's bounded block-risk estimand, train W, run SLSQP, or compare costs and scores. Q0 is not an Optimize RunSpec source and does not close D04/D06/D11 production gates. Keep `NOT_READY/UNCERTIFIED`, `physical_score=null` and sealed data closed.

Reproduce with `python -m tasks.optimize_gaussian.d11_public_fullslice_sandwich_diagnostic`. Output creation is no-clobber.
"""
    (output / "README.md").write_text(readme, encoding="utf-8")
    artifacts = {
        path.relative_to(output).as_posix(): _sha256(path)
        for path in sorted(output.rglob("*")) if path.is_file()
    }
    _write_json(output / "artifact_hashes.json", artifacts)
    return summary


def main() -> None:
    summary = build()
    print(json.dumps(to_jsonable({
        "status": summary["status"],
        "source_sha256": summary["source"]["input_sha256"],
        "links": summary["stored_link_residual"]["planned_valid_failed_abstained"],
        "operator": summary["audit"]["operator"],
        "actual_error_norm_upper_fraction": summary["audit"]["actual_error_norm_upper_fraction"],
        "total_error_bound_fraction": summary["audit"]["total_error_bound_fraction"],
        "identity_verified": summary["audit"]["exact_stage_error_identity_verified"],
        "cpu_baseline_bytewise": summary["audit"]["instrumented_matches_cpu_baseline_bytewise"],
        "physical_score": None,
    }), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
