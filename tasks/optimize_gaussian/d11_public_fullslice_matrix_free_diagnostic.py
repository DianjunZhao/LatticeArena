"""Exact-dyadic D11 Clenshaw replay on a full public Q0 spatial slice.

The input is a topology-selected, public, gauge-only development fixture.  The
report binds its original bytes and arithmetic to the current periodic CPU
stencil; it does not certify an Optimize production source or physical score.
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
    DEGREE,
    apply_hopping_filter_cpu,
    bernstein_to_chebyshev,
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
    _cconj,
    _cmul,
    _cscale,
    _csub,
    _qcomplex,
)
from tasks.optimize_gaussian.d11_spectral_fraction_certificate import (
    _float_outward,
    certify_stored_link_residuals,
)
from tasks.optimize_gaussian.kernels import _divide_complex_by_real, apply_kernel
from tasks.wilson_loop.public_selected_config_audit import safe_load_configuration


TASK_DIR = Path(__file__).resolve().parent
ROOT = TASK_DIR.parents[1]
DEFAULT_OUT = TASK_DIR / "d11_public_fullslice_matrix_free_20261201_v1"
SOURCE_PATHS = {
    "diagnostic": "tasks/optimize_gaussian/d11_public_fullslice_matrix_free_diagnostic.py",
    "matrix_free_audit": "tasks/optimize_gaussian/d11_matrix_free_clenshaw_rounding.py",
    "spectral_certificate": "tasks/optimize_gaussian/d11_spectral_fraction_certificate.py",
    "clenshaw_bound": "tasks/optimize_gaussian/d11_clenshaw_rounding_bound.py",
    "chebyshev_baseline": "tasks/optimize_gaussian/chebyshev_baseline.py",
    "kernels": "tasks/optimize_gaussian/kernels.py",
    "features": "tasks/optimize_gaussian/features.py",
    "public_reader": "tasks/wilson_loop/public_selected_config_audit.py",
}
SPATIAL_SHAPE = (16, 16, 16)
TIME_SLICE = 10
FIELD_SEED = 20261203
CPU_RESIDUAL_CAP = 1e-7
CONTROL_POINTS = [0.2, 0.4, 0.6, 0.8, 1.0]
SIXTH = Fraction(1, 6)
TWO = Fraction(2)
ZERO: QComplex = (Fraction(0), Fraction(0))


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _write_json(path: Path, value: Any) -> None:
    path.write_text(json.dumps(to_jsonable(value), indent=2, sort_keys=True,
                               allow_nan=False) + "\n", encoding="utf-8")


def _site_index(z: int, y: int, x: int, shape: tuple[int, int, int]) -> int:
    _, ny, nx = shape
    return (z * ny + y) * nx + x


def _shifted(site: tuple[int, int, int], direction: int, amount: int,
             shape: tuple[int, int, int]) -> tuple[int, int, int]:
    coord = list(site)
    axis = 2 - direction
    coord[axis] = (coord[axis] + amount) % shape[axis]
    return tuple(coord)


def _add_entry(row: dict[int, QComplex], column: int, value: QComplex) -> None:
    row[column] = _cadd(row[column], value) if column in row else value


def _build_sparse_exact_x(links: np.ndarray) -> dict[str, Any]:
    """Build sparse rows for exact X=S/6 without allocating a dense matrix."""
    raw = np.asarray(links)
    if (raw.shape != (3, *SPATIAL_SHAPE, 3, 3)
            or raw.dtype != np.dtype(np.complex128)
            or not np.isfinite(raw).all()):
        raise ValueError("links must be finite complex128 (3,16,16,16,3,3)")
    volume = math.prod(SPATIAL_SHAPE)
    dimension = 3 * volume
    qcache: dict[complex, QComplex] = {}
    scaled_cache: dict[complex, QComplex] = {}

    def exact_scaled(value: Any) -> QComplex:
        key = complex(value)
        if key not in scaled_cache:
            exact = qcache.setdefault(key, _qcomplex(key))
            scaled_cache[key] = _cscale(exact, SIXTH)
        return scaled_cache[key]

    stored: list[list[list[list[QComplex]]]] = []
    for direction in range(3):
        direction_values: list[list[list[QComplex]]] = []
        for z in range(SPATIAL_SHAPE[0]):
            for y in range(SPATIAL_SHAPE[1]):
                for x in range(SPATIAL_SHAPE[2]):
                    direction_values.append([
                        [exact_scaled(raw[direction, z, y, x, color, source_color])
                         for source_color in range(3)]
                        for color in range(3)
                    ])
        stored.append(direction_values)

    rows: list[dict[int, QComplex]] = [dict() for _ in range(dimension)]
    for z in range(SPATIAL_SHAPE[0]):
        for y in range(SPATIAL_SHAPE[1]):
            for x in range(SPATIAL_SHAPE[2]):
                site = (z, y, x)
                site_id = _site_index(z, y, x, SPATIAL_SHAPE)
                for direction in range(3):
                    plus = _shifted(site, direction, 1, SPATIAL_SHAPE)
                    minus = _shifted(site, direction, -1, SPATIAL_SHAPE)
                    plus_id = _site_index(*plus, SPATIAL_SHAPE)
                    minus_id = _site_index(*minus, SPATIAL_SHAPE)
                    forward_link = stored[direction][site_id]
                    backward_link = stored[direction][minus_id]
                    for color in range(3):
                        row = rows[3 * site_id + color]
                        for source_color in range(3):
                            _add_entry(
                                row, 3 * plus_id + source_color,
                                forward_link[color][source_color],
                            )
                            _add_entry(
                                row, 3 * minus_id + source_color,
                                _cconj(backward_link[source_color][color]),
                            )

    hermiticity_checks = 0
    for row_index, row in enumerate(rows):
        for column, value in row.items():
            if value != _cconj(rows[column].get(row_index, ZERO)):
                raise ArithmeticError("exact full-slice hopping X is not Hermitian")
            hermiticity_checks += 1

    magnitude_cache: dict[tuple[Fraction, Fraction], Fraction] = {}
    row_sum_bounds: list[Fraction] = []
    for row in rows:
        total = Fraction(0)
        for real, imag in row.values():
            key = (abs(real), abs(imag))
            if key not in magnitude_cache:
                magnitude_cache[key] = _sqrt_upper(real * real + imag * imag)
            total += magnitude_cache[key]
        row_sum_bounds.append(total)
    return {
        "rows": rows,
        "dimension": dimension,
        "nonzero_entries": sum(len(row) for row in rows),
        "hermiticity_checks": hermiticity_checks,
        "hermitian": True,
        "row_sum_norm_upper": max(row_sum_bounds),
        "spatial_shape": list(SPATIAL_SHAPE),
        "magnitude_cache_size": len(magnitude_cache),
    }


def _exact_matvec(rows: list[dict[int, QComplex]], vector: list[QComplex]) -> list[QComplex]:
    if len(vector) != len(rows):
        raise ValueError("vector dimension does not match sparse operator")
    output: list[QComplex] = []
    for row in rows:
        real = Fraction(0)
        imag = Fraction(0)
        for column, coefficient in row.items():
            product_real, product_imag = _cmul(coefficient, vector[column])
            real += product_real
            imag += product_imag
        output.append((real, imag))
    return output


def _exact_vector(values: np.ndarray) -> list[QComplex]:
    return [_qcomplex(value) for value in np.asarray(values).reshape(-1)]


def _zero_vector(size: int) -> list[QComplex]:
    return [ZERO] * size


def _vector_norm_upper(vector: list[QComplex]) -> Fraction:
    squared = sum((real * real + imag * imag for real, imag in vector), Fraction(0))
    return _sqrt_upper(squared)


def _audit_fullslice_clenshaw(
    links: np.ndarray,
    field: np.ndarray,
    controls: list[float],
    *,
    residual_cap: float,
    operator: dict[str, Any] | None = None,
    retain_private_vectors: bool = False,
) -> dict[str, Any]:
    print(json.dumps({"event": "exact_sparse_operator_start", "shape": SPATIAL_SHAPE}), flush=True)
    operator = _build_sparse_exact_x(links) if operator is None else operator
    print(json.dumps({
        "event": "exact_sparse_operator_ready",
        "dimension": operator["dimension"],
        "entries": operator["nonzero_entries"],
        "hermiticity_checks": operator["hermiticity_checks"],
    }), flush=True)
    rows: list[dict[int, QComplex]] = operator["rows"]
    if tuple(field.shape) != (*SPATIAL_SHAPE, 3, 1):
        raise ValueError("field must be complex128 (16,16,16,3,1)")
    b = validate_control_points(controls)
    coefficients = bernstein_to_chebyshev(b)
    coefficient_exact = [_qfloat(float(value)) for value in coefficients]
    coefficient_target = _transform_controls_exact([_qfloat(float(value)) for value in b])
    coefficient_delta = [actual - target
                         for actual, target in zip(coefficient_exact, coefficient_target)]
    psi_exact = _exact_vector(field)
    if len(psi_exact) != operator["dimension"]:
        raise ValueError("field flattening does not match full-slice operator dimension")

    u = links.astype(np.complex128, copy=False)
    psi = field.astype(np.complex128, copy=False)
    unit_coefficients = np.ones((3, *SPATIAL_SHAPE), dtype=np.float64)

    def x_apply_float(vector: np.ndarray) -> np.ndarray:
        return _divide_complex_by_real(
            apply_kernel(vector, u, unit_coefficients) - vector, 6.0,
        )

    exact_matvec_calls = 0

    def counted_exact_matvec(vector: list[QComplex]) -> list[QComplex]:
        nonlocal exact_matvec_calls
        exact_matvec_calls += 1
        print(json.dumps({"event": "exact_matvec", "completed": exact_matvec_calls}), flush=True)
        return _exact_matvec(rows, vector)

    b_plus_1 = np.zeros_like(psi)
    b_plus_2 = np.zeros_like(psi)
    local_residuals: dict[int, list[QComplex]] = {}
    for k in range(DEGREE, 0, -1):
        computed = 2.0 * x_apply_float(b_plus_1) - b_plus_2 + coefficients[k] * psi
        exact_x_b = counted_exact_matvec(_exact_vector(b_plus_1))
        exact_b2 = _exact_vector(b_plus_2)
        exact_update = [
            _cadd(_csub(_cscale(value_x, TWO), old),
                  _cscale(value_psi, coefficient_exact[k]))
            for value_x, old, value_psi in zip(exact_x_b, exact_b2, psi_exact)
        ]
        local_residuals[k] = [
            _csub(actual, expected)
            for actual, expected in zip(_exact_vector(computed), exact_update)
        ]
        b_plus_2, b_plus_1 = b_plus_1, computed

    computed_output = x_apply_float(b_plus_1) - b_plus_2 + coefficients[0] * psi
    baseline_output = apply_hopping_filter_cpu(
        controls, links, field, unitarity_residual_bound=residual_cap,
    )
    if computed_output.tobytes() != baseline_output.tobytes():
        raise ArithmeticError("instrumented full-slice output differs bytewise from CPU baseline")
    exact_final = [
        _cadd(_csub(value_x, old), _cscale(value_psi, coefficient_exact[0]))
        for value_x, old, value_psi in zip(
            counted_exact_matvec(_exact_vector(b_plus_1)),
            _exact_vector(b_plus_2), psi_exact,
        )
    ]
    local_residuals[0] = [
        _csub(actual, expected)
        for actual, expected in zip(_exact_vector(computed_output), exact_final)
    ]

    responses = [psi_exact, counted_exact_matvec(psi_exact)]
    for _ in range(2, DEGREE + 1):
        product = counted_exact_matvec(responses[-1])
        responses.append([
            _csub(_cscale(value, TWO), previous)
            for value, previous in zip(product, responses[-2])
        ])
    target_output = _zero_vector(operator["dimension"])
    coefficient_response = _zero_vector(operator["dimension"])
    for k, response in enumerate(responses):
        target_output = [
            _cadd(value, _cscale(component, coefficient_target[k]))
            for value, component in zip(target_output, response)
        ]
        coefficient_response = [
            _cadd(value, _cscale(component, coefficient_delta[k]))
            for value, component in zip(coefficient_response, response)
        ]

    # Vector-valued Clenshaw propagates all local recurrence residuals in five
    # matrix-free matvecs, avoiding any dense 12,288-by-12,288 representation.
    propagated_1 = _zero_vector(operator["dimension"])
    propagated_2 = _zero_vector(operator["dimension"])
    for k in range(DEGREE, 0, -1):
        x_propagated = counted_exact_matvec(propagated_1)
        propagated = [
            _cadd(local, _csub(_cscale(value, TWO), old))
            for local, value, old in zip(local_residuals[k], x_propagated, propagated_2)
        ]
        propagated_2, propagated_1 = propagated_1, propagated
    propagated_local = [
        _cadd(local, _csub(value, old))
        for local, value, old in zip(
            local_residuals[0], counted_exact_matvec(propagated_1), propagated_2,
        )
    ]

    actual_output = _exact_vector(computed_output)
    actual_error = [_csub(actual, target)
                    for actual, target in zip(actual_output, target_output)]
    identity_rhs = [_cadd(local, coeff)
                    for local, coeff in zip(propagated_local, coefficient_response)]
    if actual_error != identity_rhs:
        raise ArithmeticError("exact full-slice Clenshaw error identity failed")

    norm_upper = max(Fraction(1), operator["row_sum_norm_upper"])
    scalar_bounds = _chebyshev_scalar_bounds(norm_upper, DEGREE)
    residual_norms = {
        k: _vector_norm_upper(local_residuals[k]) for k in range(DEGREE + 1)
    }
    local_contributions = [scalar_bounds[k] * residual_norms[k]
                           for k in range(DEGREE + 1)]
    local_bound = sum(local_contributions, Fraction(0))
    field_norm = _vector_norm_upper(psi_exact)
    coefficient_bound = sum(
        (abs(coefficient_delta[k]) * scalar_bounds[k] * field_norm
         for k in range(DEGREE + 1)), Fraction(0),
    )
    total_bound = local_bound + coefficient_bound
    error_squared = sum((real * real + imag * imag for real, imag in actual_error), Fraction(0))
    actual_error_norm = _sqrt_upper(error_squared)
    if error_squared > total_bound * total_bound:
        raise ArithmeticError("exact output error exceeds the propagated upper bound")

    result = {
        "status": "CONDITIONAL_EXACT_DYADIC_FULLSLICE_MATRIX_FREE_CLENSHAW_BOUND",
        "operator": {
            "dimension": operator["dimension"],
            "shape_zyx": operator["spatial_shape"],
            "nonzero_entries": operator["nonzero_entries"],
            "hermitian": operator["hermitian"],
            "hermiticity_checks": operator["hermiticity_checks"],
            "row_sum_norm_upper_fraction": operator["row_sum_norm_upper"],
            "row_sum_norm_upper_binary64": _float_outward(
                operator["row_sum_norm_upper"], upward=True,
            ),
            "norm_upper_used_for_chebyshev_fraction": norm_upper,
            "magnitude_cache_size": operator["magnitude_cache_size"],
        },
        "coefficients_binary64": coefficients,
        "coefficient_delta_fraction": coefficient_delta,
        "field_norm_upper_fraction": field_norm,
        "local_residual_norm_upper_fraction": residual_norms,
        "chebyshev_scalar_bounds_fraction": scalar_bounds,
        "local_error_contribution_fraction": local_contributions,
        "local_error_bound_fraction": local_bound,
        "coefficient_error_bound_fraction": coefficient_bound,
        "total_error_bound_fraction": total_bound,
        "actual_error_norm_upper_fraction": actual_error_norm,
        "actual_error_squared_fraction": error_squared,
        "error_identity_verified": True,
        "bound_contains_exact_output": True,
        "instrumented_matches_cpu_baseline_bytewise": True,
        "float_cpu_link_residual_cap": residual_cap,
        "link_operator_fraction": [links.shape[0] * math.prod(SPATIAL_SHAPE)] * 4,
        "recurrence_update_fraction": [DEGREE + 1] * 4,
        "operator_row_fraction": [operator["dimension"]] * 4,
        "assumptions": [
            "stored complex128 link and field components are interpreted as exact dyadic inputs",
            "the exact operator is the same periodic (z,y,x) spatial hopping stencil used by the current CPU candidate",
            "the explicit 1e-7 CPU consumer residual cap is checked by the runtime helper; exact link residual receipt is reported separately",
            "this audit excludes source authorization, determinant-one SU(3) provenance, GPU/MPI rounding, outer G^2 applications, and production RunSpec suitability",
        ],
    }
    if retain_private_vectors:
        result["_private_vectors"] = {
            "rows": rows,
            "input_exact": psi_exact,
            "target_exact": target_output,
            "filter_error_exact": actual_error,
            "filter_output_float": computed_output.copy(),
        }
    return result


def _plot(path: Path, audit: dict[str, Any], link_epsilon: Fraction) -> None:
    actual = float(audit["actual_error_norm_upper_fraction"])
    total = float(audit["total_error_bound_fraction"])
    contributions = [float(value) for value in audit["local_error_contribution_fraction"]]
    coefficient = float(audit["coefficient_error_bound_fraction"])
    floor = 1e-300
    fig, axes = plt.subplots(1, 2, figsize=(11.6, 4.5), constrained_layout=True)
    axes[0].bar(["exact output\ndifference", "propagated\nupper bound"],
                [max(actual, floor), max(total, floor)],
                color=["#3982a8", "#bd684a"])
    axes[0].set_yscale("log")
    axes[0].set_ylabel("L2 norm (fraction-backed; decimal display)")
    axes[0].set_title("Exact-dyadic end-to-end recurrence error")
    axes[0].grid(axis="y", alpha=0.25)
    axes[0].text(0, max(actual, floor) * 1.3, f"{actual:.2e}", ha="center", fontsize=9)
    axes[0].text(1, max(total, floor) * 0.7, f"{total:.2e}", ha="center", va="center",
                 fontsize=9, color="white", fontweight="bold")

    positions = np.arange(DEGREE + 1)
    nonzero_local = [(position, value) for position, value in enumerate(contributions) if value > 0]
    if nonzero_local:
        axes[1].bar([position for position, _ in nonzero_local],
                    [value for _, value in nonzero_local],
                    color="#627f58", label="local recurrence residual")
    if coefficient > 0:
        axes[1].bar([DEGREE + 1], [coefficient], color="#bd934a",
                    label="Bernstein-to-Chebyshev coefficient rounding")
    axes[1].set_yscale("log")
    positive_terms = [value for value in contributions + [coefficient] if value > 0]
    minimum_visible = min(positive_terms) if positive_terms else 1e-300
    axes[1].set_ylim(bottom=minimum_visible / 3)
    for position, value in enumerate(contributions):
        if value == 0:
            axes[1].text(position, minimum_visible / 1.7, "0 exact",
                         ha="center", va="bottom", fontsize=8)
    axes[1].set_xticks(np.arange(DEGREE + 2),
                       [f"k={k}" for k in range(DEGREE + 1)] + ["coeff"])
    axes[1].set_xlabel("degree / source")
    axes[1].set_ylabel("propagated upper-bound contribution")
    axes[1].set_title("Error budget terms")
    axes[1].grid(axis="y", alpha=0.25)
    axes[1].legend(frameon=False, fontsize=8)
    fig.suptitle(
        f"Q0 selected t={TIME_SLICE}, full 16³ slice; exact link residual upper={float(link_epsilon):.2e}"
    )
    fig.savefig(path, dpi=180)
    plt.close(fig)


def build(output: Path = DEFAULT_OUT) -> dict[str, Any]:
    output = output.resolve()
    if output.exists():
        raise FileExistsError(f"refusing to overwrite existing report directory: {output}")
    print(json.dumps({"event": "public_reader_start", "label": "Q0"}), flush=True)
    tensor, source = safe_load_configuration("Q0")
    if tensor.dtype != np.dtype("<c16"):
        raise ValueError("pinned Q0 reader returned an unexpected dtype")
    links = tensor[:3, :, :, :, TIME_SLICE, :, :].transpose(0, 3, 2, 1, 4, 5).copy()
    if links.shape != (3, *SPATIAL_SHAPE, 3, 3):
        raise AssertionError("selected full spatial slice has an unexpected layout")
    link_receipt = certify_stored_link_residuals(links.reshape(-1, 3, 3))
    print(json.dumps({
        "event": "fullslice_link_certificate_ready",
        "count": link_receipt["link_count"],
        "epsilon_upper": link_receipt["epsilon_binary64_upper"],
    }), flush=True)
    if link_receipt["link_count"] != 3 * math.prod(SPATIAL_SHAPE):
        raise AssertionError("exact residual receipt omitted links from the selected slice")
    link_epsilon = Fraction(link_receipt["epsilon_upper_fraction"])
    if Fraction.from_float(CPU_RESIDUAL_CAP) < link_epsilon:
        raise ValueError("selected Q0 slice exceeds the configured CPU consumer residual cap")
    worst_index = int(link_receipt["worst_link_index"])
    volume = math.prod(SPATIAL_SHAPE)
    worst_direction, worst_site = divmod(worst_index, volume)
    worst_z, remainder = divmod(worst_site, SPATIAL_SHAPE[1] * SPATIAL_SHAPE[2])
    worst_y, worst_x = divmod(remainder, SPATIAL_SHAPE[2])
    worst_link = {
        "flat_direction_time_slice_zyx_index": worst_index,
        "direction": worst_direction,
        "site_zyx": [worst_z, worst_y, worst_x],
        "certificate": link_receipt["per_link"][worst_index],
    }

    rng = np.random.default_rng(FIELD_SEED)
    field = (rng.standard_normal(size=(*SPATIAL_SHAPE, 3, 1))
             + 1j * rng.standard_normal(size=(*SPATIAL_SHAPE, 3, 1))).astype(np.complex128)
    audit = _audit_fullslice_clenshaw(
        links, field, CONTROL_POINTS, residual_cap=CPU_RESIDUAL_CAP,
    )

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
    _plot(output / "fullslice_clenshaw_error.png", audit, link_epsilon)

    summary = {
        "schema": "d11-public-q0-full-spatial-slice-matrix-free-clenshaw-v1",
        "status": audit["status"],
        "physical_status": "NOT_READY/UNCERTIFIED",
        "physical_score": None,
        "source": source,
        "selection": {
            "configuration": "LATTICE2025 Q0 / configuration 282 / Q=0",
            "source_tensor_axes": "U[mu,x,y,z,t,color,color]",
            "converted_link_axes": "links[direction,z,y,x,color,color]",
            "selected_time_slice": TIME_SLICE,
            "spatial_shape_zyx": list(SPATIAL_SHAPE),
            "boundary_contract": "periodic spatial shifts from current CPU candidate",
            "topology_selected_development_fixture": True,
            "gauge_only_not_optimize_runspec_source": True,
        },
        "stored_link_residual": {
            "schema": link_receipt["schema"],
            "link_count": link_receipt["link_count"],
            "planned_valid_failed_abstained": [link_receipt["link_count"], link_receipt["link_count"], 0, 0],
            "epsilon_upper_fraction": link_epsilon,
            "epsilon_upper_binary64": link_receipt["epsilon_binary64_upper"],
            "worst_link": worst_link,
            "arithmetic": "exact dyadic Gram residual and outward spectral norm enclosure",
        },
        "controls_binary64": CONTROL_POINTS,
        "field": {"seed": FIELD_SEED, "dtype": str(field.dtype), "shape": list(field.shape)},
        "audit": audit,
        "limits": [
            "the exact matrix-free replay covers one complete 16^3 spatial slice at t=10; it does not include time coupling",
            "Q0 is a topology-selected public quenched gauge-only development fixture, not an authorized Optimize production source or independent Markov sample",
            "the link residual is a stored-value certificate and does not establish determinant-one SU(3), source authorization, or production reader identity",
            "the error bound covers current CPU periodic X application inside degree-4 Clenshaw only; outer G^2, GPU/MPI arithmetic, risk evaluation, training and solver cost are excluded",
            "the float64 baseline's residual-cap precheck is a consumer acceptance check; this report does not claim it is an outward-rounded runtime guard",
        ],
    }
    _write_json(output / "summary.json", summary)
    rows = []
    for k in range(DEGREE + 1):
        rows.append({
            "degree_k": k,
            "local_residual_norm_upper_fraction": str(audit["local_residual_norm_upper_fraction"][k]),
            "chebyshev_scalar_bound_fraction": str(audit["chebyshev_scalar_bounds_fraction"][k]),
            "propagated_local_error_contribution_fraction": str(audit["local_error_contribution_fraction"][k]),
        })
    with (output / "error_budget.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    actual_decimal = float(audit["actual_error_norm_upper_fraction"])
    total_decimal = float(audit["total_error_bound_fraction"])
    link_decimal = float(link_epsilon)
    readme = f"""# D11 exact matrix-free Clenshaw replay on a full public Q0 spatial slice

**Evidence class: public-data CPU arithmetic development.** The reader authenticated the complete pinned Q0 archive bytes (`{source['input_sha256']}`) and reported a complex128 tensor with axes `(mu,x,y,z,t,color,color)`. This diagnostic selected all three spatial directions on the complete `16^3` slice `t={TIME_SLICE}`, permuting only axes to the current candidate layout `(direction,z,y,x,color,color)`. No link was sampled or locally rewrapped.

![Full-slice exact-dyadic Clenshaw error budget](fullslice_clenshaw_error.png)

The selected slice contains **{link_receipt['link_count']}/{link_receipt['link_count']}** stored spatial links (`planned/valid/failed/abstained = {link_receipt['link_count']}/{link_receipt['link_count']}/0/0`). Their exact-dyadic stored-value Gram residual enclosure is `epsilon <= {link_decimal:.12e}` (fraction endpoint in `summary.json`), below the CPU consumer's explicit `{CPU_RESIDUAL_CAP:.1e}` cap. That comparison allows the helper call; the cap itself is not an outward-rounded runtime guard.

The full operator has dimension **{audit['operator']['dimension']}**, exactly Hermitian sparse rows and **{audit['operator']['nonzero_entries']}** nonzero entries. Its maximum absolute row-sum upper bound is `{audit['operator']['row_sum_norm_upper_binary64']:.12g}`; the exact rational endpoint is in the summary. A deterministic complex128 RHS (seed `{FIELD_SEED}`) and controls `{CONTROL_POINTS}` run degree-4 Clenshaw. The instrumented candidate output matches `apply_hopping_filter_cpu` bytewise. Exact Fraction replay verifies the recurrence-error identity and contains the exact output difference: `||computed - exact-control target||₂ <= {actual_decimal:.6e}`, propagated CPU recurrence/coefficient upper bound `{total_decimal:.6e}`. Exact fraction endpoints, per-degree residuals, source snapshots and hashes are saved alongside the figure.

Text flow: `pinned Q0 archive hash -> allow-listed tensor reader -> full t={TIME_SLICE} slice / {link_receipt['link_count']} exact stored-link residuals -> sparse exact periodic X and Hermiticity checks -> NumPy CPU degree-4 Clenshaw -> Fraction local-error identity and norm bound -> stop before physical/production inference`.

## Interpretation and boundary

This closes the local-periodic-patch limitation of the prior 2×2×2 public-byte diagnostic: every spatial site and direction in one selected time slice now participates in the current periodic CPU stencil. The result still does not validate the other 31 slices, an independently authorized production source, determinant-one SU(3), production reader deployment, the outer `G^2` stages, GPU/MPI rounding, a training run, bounded block-risk calibration, or paired trainable-W / same-budget SLSQP / degree-4 Chebyshev costs and scores. The field and controls are arithmetic probes, not a smear-quality objective.

Q0 is a topology-selected, public, quenched gauge-only fixture. Therefore Optimize D04/D06/D11 remain `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed inputs remain closed. The graph's decimal labels are for readability; exact rational upper endpoints are authoritative in `summary.json` and `error_budget.csv`.

Reproduce with `python -m tasks.optimize_gaussian.d11_public_fullslice_matrix_free_diagnostic`. Output creation is no-clobber.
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
        "identity_verified": summary["audit"]["error_identity_verified"],
        "cpu_baseline_bytewise": summary["audit"]["instrumented_matches_cpu_baseline_bytewise"],
        "physical_score": None,
    }), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
