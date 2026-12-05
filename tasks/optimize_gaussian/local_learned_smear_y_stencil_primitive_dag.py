"""Primitive-level pointwise DAG trace for the spatially varying rational SU(3) Y fixture."""
from __future__ import annotations

import csv
import hashlib
import json
from fractions import Fraction
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .local_learned_smear_full_primitive_dag import _FullRecorder
from .local_learned_smear_macro_error_ledger import (
    _apply_sparse,
    _canonical_sha256,
    _exact_vector,
    _normal_rhs,
    _qtext,
    _sha256,
    _sparse_sha256,
    _sqrt_upper,
    _vector_add,
    _vector_norm_squared,
    _vector_sub,
)
from .local_learned_smear_primitive_dag import (
    ExactVector,
    Node,
    _array_sha256,
    _vector_sha256,
    validate_trace,
)
from .local_learned_smear_same_y_full_diagnostic import (
    LENGTH,
    NCOLOR,
    _matrix_free_y,
)
from .kernels import _divide_complex_by_real, apply_kernel
from .features import dagger, shift


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / "tasks/optimize_gaussian/local_learned_smear_y_stencil_dag_20261203_v7"
SOURCE_PATHS = (
    "tasks/optimize_gaussian/local_learned_smear_y_stencil_primitive_dag.py",
    "tasks/optimize_gaussian/local_learned_smear_full_primitive_dag.py",
    "tasks/optimize_gaussian/local_learned_smear_primitive_dag.py",
    "tasks/optimize_gaussian/local_learned_smear_macro_error_ledger.py",
    "tasks/optimize_gaussian/local_learned_smear_same_y_full_diagnostic.py",
    "tasks/optimize_gaussian/local_learned_smear_subnormal_domain_diagnostic.py",
    "tasks/optimize_gaussian/kernels.py",
    "tasks/optimize_gaussian/features.py",
    "tests/test_optimize_local_learned_smear_y_stencil_primitive_dag.py",
)
ARTIFACTS = ("README.md", "summary.json", "primitive_residuals.csv", "y_stencil_primitives.png")
Sparse = list[dict[int, Fraction]]
ComplexWeight = tuple[Fraction, Fraction]
ComplexSparse = list[dict[int, ComplexWeight]]


def _complex_sparse_sha256(matrix: ComplexSparse) -> str:
    return _canonical_sha256([
        [[column, _qtext(real), _qtext(imag)] for column, (real, imag) in sorted(row.items())]
        for row in matrix
    ])


def _apply_complex_sparse(matrix: ComplexSparse, vector: ExactVector) -> ExactVector:
    if len(matrix) != len(vector):
        raise ValueError("exact complex matrix/vector dimensions disagree")
    result = []
    for row in matrix:
        out_real = Fraction(0)
        out_imag = Fraction(0)
        for column, (weight_real, weight_imag) in row.items():
            value_real, value_imag = vector[column]
            out_real += weight_real * value_real - weight_imag * value_imag
            out_imag += weight_real * value_imag + weight_imag * value_real
        result.append((out_real, out_imag))
    return result


class _YRecorder(_FullRecorder):
    def _apply_map(self, kind: str, parameter: Any, vector: ExactVector) -> ExactVector:
        if kind == "complex_sparse":
            return _apply_complex_sparse(parameter, vector)
        return super()._apply_map(kind, parameter, vector)

    def final_residual(self, output: Node, target: ComplexSparse,
                       input_node: Node) -> tuple[ExactVector, ExactVector]:
        target_value = _apply_complex_sparse(target, input_node.exact_actual)
        residual = _vector_sub(output.exact_actual, target_value)
        contributions: ExactVector = [(Fraction(0), Fraction(0)) for _ in residual]
        for value in output.contributions.values():
            contributions = _vector_add(contributions, value)
        return residual, _vector_sub(residual, contributions)


def _site_index(z: int, y: int, x: int, length: int) -> int:
    return (z * length + y) * length + x


def _rational_rotation3(first: int, second: int, sign: int) -> list[list[Fraction]]:
    matrix = [[Fraction(int(row == column)) for column in range(3)] for row in range(3)]
    matrix[first][first] = Fraction(3, 5)
    matrix[second][second] = Fraction(3, 5)
    matrix[first][second] = Fraction(4 * sign, 5)
    matrix[second][first] = Fraction(-4 * sign, 5)
    return matrix


def _real_matrix_product(left: list[list[Fraction]],
                         right: list[list[Fraction]]) -> list[list[Fraction]]:
    return [[sum((left[row][middle] * right[middle][column] for middle in range(3)), Fraction(0))
             for column in range(3)] for row in range(3)]


def _shift_matrix(length: int, ncolor: int, direction: int, displacement: int) -> Sparse:
    """Exact permutation for features.shift(field, displacement, direction)."""
    volume = length**3
    matrix: Sparse = [dict() for _ in range(volume * ncolor)]
    axis = 2 - direction
    for z in range(length):
        for y in range(length):
            for x in range(length):
                site = [z, y, x]
                source = site.copy()
                source[axis] = (source[axis] + displacement) % length
                out_site = _site_index(z, y, x, length)
                in_site = _site_index(*source, length)
                for color in range(ncolor):
                    matrix[out_site * ncolor + color][in_site * ncolor + color] = Fraction(1)
    return matrix


def _rational_su3_fixture() -> tuple[tuple[int, int, int], np.ndarray, np.ndarray,
                                      list[list[list[list[ComplexWeight]]]],
                                      list[list[Fraction]]]:
    """Spatially varying complex SU(3) links and rational, nonconstant coefficients."""
    shape = (LENGTH, LENGTH, LENGTH)
    volume = LENGTH**3
    links = np.zeros((3, *shape, NCOLOR, NCOLOR), dtype=np.complex128)
    coefficients = np.zeros((3, *shape), dtype=np.float64)
    exact_links: list[list[list[list[Fraction]]]] = []
    exact_coefficients: list[list[Fraction]] = []
    for direction in range(3):
        direction_links = []
        direction_coefficients = []
        for site_id in range(volume):
            z, remainder = divmod(site_id, LENGTH * LENGTH)
            y, x = divmod(remainder, LENGTH)
            sign = 1 if (z + 2 * y + 3 * x + direction) % 2 else -1
            # U = diag(i, -i, 1) @ R12 @ R23 @ R13; each rotation is exact SU(2).
            rotation = _real_matrix_product(
                _real_matrix_product(
                    _rational_rotation3(0, 1, sign),
                    _rational_rotation3(1, 2, -sign),
                ),
                _rational_rotation3(0, 2, sign),
            )
            matrix: list[list[ComplexWeight]] = [
                [(Fraction(0), rotation[0][column]) for column in range(3)],
                [(Fraction(0), -rotation[1][column]) for column in range(3)],
                [(rotation[2][column], Fraction(0)) for column in range(3)],
            ]
            links[direction, z, y, x] = np.asarray(
                [
                    [complex(float(real), float(imag)) for real, imag in row]
                    for row in matrix
                ],
                dtype=np.complex128,
            )
            direction_links.append(matrix)
            coefficient = Fraction((z + 2 * y + 3 * x + direction) % 3 + 1, 4)
            coefficients[direction, z, y, x] = float(coefficient)
            direction_coefficients.append(coefficient)
        exact_links.append(direction_links)
        exact_coefficients.append(direction_coefficients)
    return shape, links, coefficients, exact_links, exact_coefficients


def _color_link_matrix(shape: tuple[int, int, int], ncolor: int,
                       exact_links: list[list[list[list[ComplexWeight]]]],
                       direction: int, *, backward: bool,
                       conjugate: bool = True) -> ComplexSparse:
    """Exact site-local color map for U(x) or U(x-mu)^dagger."""
    length = shape[0]
    volume = length**3
    matrix: ComplexSparse = [dict() for _ in range(volume * ncolor)]
    axis = 2 - direction
    for z in range(length):
        for y in range(length):
            for x in range(length):
                site = [z, y, x]
                link_site = site.copy()
                if backward:
                    link_site[axis] = (link_site[axis] - 1) % length
                link = exact_links[direction][_site_index(*link_site, length)]
                site_id = _site_index(z, y, x, length)
                for out_color in range(ncolor):
                    row = site_id * ncolor + out_color
                    for in_color in range(ncolor):
                        weight = (link[in_color][out_color] if backward
                                  else link[out_color][in_color])
                        if backward and conjugate:
                            weight = (weight[0], -weight[1])
                        if weight != (Fraction(0), Fraction(0)):
                            matrix[row][site_id * ncolor + in_color] = weight
    return matrix


def _coefficient_matrix(shape: tuple[int, int, int], ncolor: int,
                        exact_coefficients: list[list[Fraction]], direction: int,
                        *, backward: bool) -> Sparse:
    """Exact diagonal map for a(x) or the source-convention b(x)=a(x-mu)."""
    length = shape[0]
    volume = length**3
    axis = 2 - direction
    matrix: Sparse = [dict() for _ in range(volume * ncolor)]
    for z in range(length):
        for y in range(length):
            for x in range(length):
                site = [z, y, x]
                source = site.copy()
                if backward:
                    source[axis] = (source[axis] - 1) % length
                weight = exact_coefficients[direction][_site_index(*source, length)]
                site_id = _site_index(z, y, x, length)
                for color in range(ncolor):
                    row = site_id * ncolor + color
                    matrix[row][row] = weight
    return matrix


def _exact_rational_y(shape: tuple[int, int, int], ncolor: int,
                      exact_links: list[list[list[list[ComplexWeight]]]],
                      exact_coefficients: list[list[Fraction]]) -> ComplexSparse:
    """Build exact Y=(K+5I)/12, where apply_kernel starts K's accumulator at I."""
    length = shape[0]
    volume = length**3
    matrix: ComplexSparse = [dict() for _ in range(volume * ncolor)]
    for site_id in range(volume):
        z, remainder = divmod(site_id, length * length)
        y, x = divmod(remainder, length)
        for out_color in range(ncolor):
            row = site_id * ncolor + out_color
            matrix[row][row] = (Fraction(6, 12), Fraction(0))
            for direction in range(3):
                axis = 2 - direction
                forward_site = [z, y, x]
                backward_site = [z, y, x]
                forward_site[axis] = (forward_site[axis] + 1) % length
                backward_site[axis] = (backward_site[axis] - 1) % length
                forward_id = _site_index(*forward_site, length)
                backward_id = _site_index(*backward_site, length)
                backward_link = exact_links[direction][backward_id]
                a_forward = exact_coefficients[direction][site_id]
                a_backward = exact_coefficients[direction][backward_id]
                for in_color in range(ncolor):
                    forward_component = exact_links[direction][site_id][out_color][in_color]
                    backward_component = backward_link[in_color][out_color]
                    forward_weight = (a_forward * forward_component[0] / 12,
                                      a_forward * forward_component[1] / 12)
                    backward_weight = (a_backward * backward_component[0] / 12,
                                       -a_backward * backward_component[1] / 12)
                    forward_col = forward_id * ncolor + in_color
                    backward_col = backward_id * ncolor + in_color
                    old_forward = matrix[row].get(forward_col, (Fraction(0), Fraction(0)))
                    matrix[row][forward_col] = (old_forward[0] + forward_weight[0],
                                                old_forward[1] + forward_weight[1])
                    old_backward = matrix[row].get(backward_col, (Fraction(0), Fraction(0)))
                    matrix[row][backward_col] = (old_backward[0] + backward_weight[0],
                                                 old_backward[1] + backward_weight[1])
    return matrix


def _flat(value: np.ndarray) -> np.ndarray:
    return np.ascontiguousarray(value).reshape(-1, 1)


def _record_map(
    recorder: _FullRecorder,
    parent: Node,
    matrix: Sparse | ComplexSparse,
    actual: np.ndarray,
    *,
    name: str,
    kind: str,
    map_kind: str = "sparse",
    details: dict[str, Any] | None = None,
) -> Node:
    matrix_hash = (_complex_sparse_sha256(matrix) if map_kind == "complex_sparse"
                   else _sparse_sha256(matrix))
    operator = {"kind": kind, "operator_sha256": matrix_hash}
    if details:
        operator.update(details)
    return recorder.linear(
        name, _flat(actual), ((parent, map_kind, matrix),), operator,
    )


def _group_name(name: str) -> str:
    if ".field_shift." in name:
        return "field shift"
    if ".link_matmul." in name:
        return "spatially varying SU(3) link matmul"
    if ".coefficient_multiply." in name:
        return "coefficient multiply"
    if ".accumulate." in name:
        return "ordered stencil accumulation"
    if name == "Y.add_5I":
        return "add 5I"
    if name == "Y.multiply_5I":
        return "multiply by 5I"
    if name == "Y.divide_12":
        return "divide by 12"
    return "input"


def _named_rhs(seed: int) -> tuple[np.ndarray, dict[str, Any]]:
    if seed == 20261203:
        return _normal_rhs()
    rng = np.random.default_rng(seed)
    value = rng.standard_normal((LENGTH**3 * NCOLOR, 1))
    value = value + 1j * rng.standard_normal((LENGTH**3 * NCOLOR, 1))
    value = (value / np.linalg.norm(value)).astype(np.complex128)
    return value, {"seed": seed, "normalization": "binary64 Euclidean norm to one"}


def evaluate_y_stencil_primitive_dag(rhs_seed: int = 20261203) -> dict[str, Any]:
    shape, links, coefficients, exact_links, exact_coefficients = _rational_su3_fixture()
    value, rhs_contract = _named_rhs(rhs_seed)
    exact_y = _exact_rational_y(shape, NCOLOR, exact_links, exact_coefficients)
    y_hash = _complex_sparse_sha256(exact_y)
    recorder = _YRecorder(exact_y, y_hash, lambda argument: _matrix_free_y(
        argument, links, coefficients, shape,
    ))
    input_hash = hashlib.sha256(
        np.ascontiguousarray(value).tobytes() + f"named_rhs:normal_{rhs_seed}".encode()
    ).hexdigest()
    source = recorder.input(value, "normal_complex_named_rhs", input_hash)
    field = value.reshape(*shape, NCOLOR, 1)
    out = field
    out_node = source
    direction_rows = []
    link_hash = _array_sha256(links)
    coefficient_hash = _array_sha256(coefficients)

    for direction in range(3):
        coefficient = coefficients[direction]
        backward_coefficient = shift(coefficient, -1, direction)

        forward_shifted = shift(field, 1, direction)
        forward_shift_node = _record_map(
            recorder, source,
            _shift_matrix(LENGTH, NCOLOR, direction, 1), forward_shifted,
            name=f"Y.direction{direction}.field_shift.forward",
            kind="periodic_field_shift",
            details={"direction": direction, "displacement": 1, "layout_zyx": list(shape)},
        )
        forward = links[direction] @ forward_shifted
        forward_node = _record_map(
            recorder, forward_shift_node,
            _color_link_matrix(shape, NCOLOR, exact_links, direction, backward=False), forward,
            name=f"Y.direction{direction}.link_matmul.forward",
            kind="rational_su3_link_matmul",
            map_kind="complex_sparse",
            details={"direction": direction, "links_sha256": link_hash,
                     "links_slice_sha256": _array_sha256(links[direction])},
        )
        forward_term = coefficient[..., None, None] * forward
        forward_node = _record_map(
            recorder, forward_node,
            _coefficient_matrix(shape, NCOLOR, exact_coefficients, direction, backward=False),
            forward_term,
            name=f"Y.direction{direction}.coefficient_multiply.forward_a",
            kind="nonconstant_rational_coefficient_map",
            details={"direction": direction, "coefficient_sha256": _array_sha256(coefficient)},
        )

        backward_field = shift(field, -1, direction)
        backward_shift_node = _record_map(
            recorder, source,
            _shift_matrix(LENGTH, NCOLOR, direction, -1), backward_field,
            name=f"Y.direction{direction}.field_shift.backward",
            kind="periodic_field_shift",
            details={"direction": direction, "displacement": -1, "layout_zyx": list(shape)},
        )
        backward_links = dagger(shift(links[direction], -1, direction))
        backward = backward_links @ backward_field
        backward_node = _record_map(
            recorder, backward_shift_node,
            _color_link_matrix(shape, NCOLOR, exact_links, direction, backward=True), backward,
            name=f"Y.direction{direction}.link_matmul.backward_dagger_shift",
            kind="rational_su3_backward_dagger_matmul",
            map_kind="complex_sparse",
            details={"direction": direction, "links_sha256": link_hash,
                     "backward_links_sha256": _array_sha256(backward_links)},
        )
        backward_term = backward_coefficient[..., None, None] * backward
        backward_node = _record_map(
            recorder, backward_node,
            _coefficient_matrix(shape, NCOLOR, exact_coefficients, direction, backward=True),
            backward_term,
            name=f"Y.direction{direction}.coefficient_multiply.backward_b",
            kind="nonconstant_rational_coefficient_map",
            details={"direction": direction,
                     "coefficient_sha256": _array_sha256(backward_coefficient),
                     "source_coefficients_sha256": coefficient_hash},
        )

        out = out + coefficient[..., None, None] * forward + backward_coefficient[..., None, None] * backward
        out_node = recorder.add(
            out_node, forward_node, name=f"Y.direction{direction}.accumulate.forward",
        )
        out_node = recorder.add(
            out_node, backward_node, name=f"Y.direction{direction}.accumulate.backward",
        )
        direction_rows.append({
            "direction": direction,
            "forward_coefficient_sha256": _array_sha256(coefficient),
            "backward_coefficient_sha256": _array_sha256(backward_coefficient),
            "forward_link_sha256": _array_sha256(links[direction]),
            "backward_dagger_shift_link_sha256": _array_sha256(backward_links),
            "out_after_direction_sha256": _array_sha256(_flat(out)),
        })

    reference_kernel = apply_kernel(field, links, coefficients)
    if not np.array_equal(out, reference_kernel):
        raise ArithmeticError("primitive trace changed the kernel's binary64 operation order")
    scaled_identity_node = recorder.scale(
        source, name="Y.multiply_5I", float_factor=5.0, exact_factor=Fraction(5),
    )
    numerator = out + 5.0 * field
    numerator_node = recorder.add(out_node, scaled_identity_node, name="Y.add_5I")
    final = _divide_complex_by_real(numerator, 12.0)
    output_node = recorder.linear(
        "Y.divide_12", _flat(final),
        ((numerator_node, "scale", Fraction(1, 12)),),
        {"kind": "componentwise_binary64_real_division", "divisor": 12,
         "real_divisions_per_complex_component": 2,
         "runtime_divisor_hex": float(12).hex()},
    )
    reference = _matrix_free_y(value, links, coefficients, shape)
    if not np.array_equal(final.reshape(value.shape), reference):
        raise ArithmeticError("primitive Y trace differs byte-for-byte from _matrix_free_y")

    residual, remainder = recorder.final_residual(output_node, exact_y, source)
    if any(real or imag for real, imag in remainder):
        nonzero = [(index, _qtext(real), _qtext(imag))
                   for index, (real, imag) in enumerate(remainder) if real or imag]
        raise ArithmeticError(
            "Y primitive residual contributions do not close componentwise: "
            f"count={len(nonzero)}, first={nonzero[:3]}"
        )
    nodes_by_id = {node.node_id: node for node in recorder.nodes}
    grouped: dict[str, ExactVector] = {}
    grouped_counts: dict[str, int] = {}
    for origin, vector in output_node.contributions.items():
        category = _group_name(nodes_by_id[origin].name)
        grouped[category] = _vector_add(grouped[category], vector) if category in grouped else vector
        grouped_counts[category] = grouped_counts.get(category, 0) + 1
    grouped_sum = [(Fraction(0), Fraction(0)) for _ in residual]
    groups = []
    for category, vector in grouped.items():
        grouped_sum = _vector_add(grouped_sum, vector)
        groups.append({
            "group": category,
            "propagated_residual_norm_upper": _qtext(_sqrt_upper(_vector_norm_squared(vector))),
            "propagated_residual_norm_squared_exact": _qtext(_vector_norm_squared(vector)),
            "source_node_count": grouped_counts[category],
            "vector_sha256": _vector_sha256(vector),
        })
    if grouped_sum != residual:
        raise ArithmeticError("grouped primitive vectors do not sum to full Y residual")

    def validate_y_trace(records: object) -> dict[str, Any]:
        structural = validate_trace(records, scope="pointwise_named_rhs")
        if not structural["valid"]:
            return structural
        if len(records) != 28:
            return {"status": "ABSTAIN_TRACE_NODE_COUNT", "valid": False}
        if (records[0]["operator"].get("kind") != "named_input"
                or records[-1]["name"] != "Y.divide_12"):
            return {"status": "ABSTAIN_TERMINAL_PRIMITIVE", "valid": False}
        return structural

    trace_check = validate_y_trace(recorder.records)
    if not trace_check["valid"]:
        raise ArithmeticError(f"primitive Y trace rejected: {trace_check['status']}")
    missing = validate_y_trace(recorder.records[:-1])
    reordered_records = list(recorder.records)
    if len(reordered_records) > 4:
        reordered_records[3], reordered_records[4] = reordered_records[4], reordered_records[3]
    reordered = validate_y_trace(reordered_records)
    bad_hash_records = json.loads(json.dumps(recorder.records))
    bad_hash_records[1]["operator"]["direction"] = 99
    bad_hash = validate_trace(bad_hash_records, scope="pointwise_named_rhs")
    backward_shift_exact = _exact_vector(shift(field, -1, 0).reshape(-1, 1))
    correct_backward_matrix = _color_link_matrix(
        shape, NCOLOR, exact_links, 0, backward=True, conjugate=True,
    )
    wrong_conjugation_matrix = _color_link_matrix(
        shape, NCOLOR, exact_links, 0, backward=True, conjugate=False,
    )
    wrong_conjugation_detected = (
        _apply_complex_sparse(correct_backward_matrix, backward_shift_exact)
        != _apply_complex_sparse(wrong_conjugation_matrix, backward_shift_exact)
    )
    if missing["valid"] or reordered["valid"] or bad_hash["valid"] or not wrong_conjugation_detected:
        raise ArithmeticError("a Y trace negative control was accepted")

    return {
        "schema": "d11-rational-su3-y-stencil-pointwise-primitive-dag-v1",
        "classification": "SINGLE_RHS_CPU_SPATIALLY_VARYING_RATIONAL_SU3_POINTWISE_EXACT_DYADIC_LEDGER",
        "production_status": "NOT_READY/UNCERTIFIED",
        "physical_score": None,
        "fixture": {
            "shape_zyx": list(shape), "ncolor": NCOLOR, "dtype": str(value.dtype),
            "links": "site-varying dense complex SU(3): diag(i,-i,1) times three rational embedded SU(2) rotations across all color planes",
            "coefficients": "nonconstant exact rational field with values 1/4, 1/2, 3/4",
            "rhs_contract": rhs_contract,
            "input_sha256": input_hash,
            "links_sha256": link_hash,
            "coefficients_sha256": coefficient_hash,
            "Y_operator_sha256": y_hash,
        },
        "accounting": {
            "expected_internal_nodes": 28,
            "observed_internal_nodes_including_input": len(recorder.records),
            "direction_count": 3,
            "field_shift_nodes": sum(row["operator"]["kind"] == "periodic_field_shift" for row in recorder.records),
            "link_matmul_nodes": sum("matmul" in row["operator"]["kind"] for row in recorder.records),
            "coefficient_multiply_nodes": sum(row["operator"]["kind"] == "nonconstant_rational_coefficient_map" for row in recorder.records),
            "ordered_accumulation_nodes": sum(".accumulate." in row["name"] for row in recorder.records),
            "byte_match_kernel": True,
            "byte_match_matrix_free_y": True,
            "exact_target_residual_closure_remainder_squared": _qtext(_vector_norm_squared(remainder)),
            "primitive_group_vector_sum_matches_full_residual": grouped_sum == residual,
        },
        "planned_valid_failed_abstained": {
            "synthetic_named_rhs": {"planned": 1, "valid": 1, "failed": 0, "abstained": 0},
            "production_y_receipt": {"planned": 1, "valid": 0, "failed": 0, "abstained": 1},
        },
        "direction_rows": direction_rows,
        "primitive_groups": groups,
        "residual_norm_upper": _qtext(_sqrt_upper(_vector_norm_squared(residual))),
        "residual_norm_squared_exact": _qtext(_vector_norm_squared(residual)),
        "negative_controls": {
            "missing_final_division": missing["status"],
            "swapped_trace_rows": reordered["status"],
            "mutated_operator_hash": bad_hash["status"],
            "missing_backward_conjugation": "DETECTED" if wrong_conjugation_detected else "MISSED",
            "all_rejected": (not missing["valid"] and not reordered["valid"]
                             and not bad_hash["valid"] and wrong_conjugation_detected),
        },
        "text_flow": (
            "named normal RHS initializes K with I -> six periodic shifts -> spatially varying forward/backward SU(3) matmuls -> "
            "nonconstant rational a/b coefficient products -> source-order direction sums -> multiply/add 5I -> divide by 12 -> "
            "exact rational Y target -> propagate local dyadic residual vectors -> grouped vectors close exactly"
        ),
        "limitations": [
            "one CPU normal RHS on a real embedded SU(2) subgroup fixture in SU(3); no generic complex SU(3) ensemble or trained coefficient proof",
            "observed binary64 values converted after execution to exact dyadic fractions; this is pointwise accounting, not outward rounding",
            "no GPU/MPI, runtime residual cap, uniform operator norm, underflow-domain contract, or risk-unit propagation",
        ],
        "trace_records": recorder.records,
    }


def _plot(path: Path, summary: dict[str, Any]) -> None:
    rows = summary["primitive_groups"]
    names = [row["group"] for row in rows] + ["full Y residual"]
    values = [float(Fraction(row["propagated_residual_norm_upper"])) for row in rows]
    values.append(float(Fraction(summary["residual_norm_upper"])))
    colors = ["#4778a8"] * len(rows) + ["#9B2C2C"]
    fig, axis = plt.subplots(figsize=(10.5, 4.8))
    bars = axis.bar(range(len(names)), values, color=colors)
    axis.set_xticks(range(len(names)), names, rotation=18, ha="right")
    axis.set_yscale("log")
    axis.set_ylim(bottom=1e-24)
    axis.set_ylabel("L2 norm of residual propagated to Y output")
    axis.set_title("Canonical Y callback: primitive residual contributions")
    axis.grid(axis="y", alpha=0.25)
    for bar, row in zip(bars, rows + [{"source_node_count": 1}]):
        x = bar.get_x() + bar.get_width() / 2
        if bar.get_height() == 0:
            axis.text(x, 1.5e-24, f"{row['source_node_count']} nodes; exact 0",
                      ha="center", va="bottom", fontsize=7, rotation=90)
        else:
            axis.text(x, bar.get_height() * 1.25, str(row["source_node_count"]),
                      ha="center", va="bottom", fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=180)
    plt.close(fig)


def run(output: Path = DEFAULT_OUT) -> dict[str, Any]:
    if output.exists():
        raise FileExistsError(f"refusing to overwrite Y-stencil DAG report: {output}")
    summary = evaluate_y_stencil_primitive_dag()
    secondary = evaluate_y_stencil_primitive_dag(rhs_seed=20261204)
    summary["rhs_crosscheck"] = {
        "seed": secondary["fixture"]["rhs_contract"]["seed"],
        "input_sha256": secondary["fixture"]["input_sha256"],
        "byte_match_kernel": secondary["accounting"]["byte_match_kernel"],
        "byte_match_matrix_free_y": secondary["accounting"]["byte_match_matrix_free_y"],
        "exact_target_residual_closure_remainder_squared": secondary["accounting"]["exact_target_residual_closure_remainder_squared"],
        "grouped_vectors_close": secondary["accounting"]["primitive_group_vector_sum_matches_full_residual"],
        "residual_norm_upper": secondary["residual_norm_upper"],
        "negative_controls": secondary["negative_controls"],
    }
    summary["planned_valid_failed_abstained"]["synthetic_named_rhs"] = {
        "planned": 2, "valid": 2, "failed": 0, "abstained": 0,
    }
    output.mkdir(parents=True, exist_ok=False)
    csv_path = output / "primitive_residuals.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        fields = ("group", "source_node_count", "propagated_residual_norm_upper",
                  "propagated_residual_norm_squared_exact", "vector_sha256")
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(summary["primitive_groups"])
    _plot(output / "y_stencil_primitives.png", summary)
    summary["source_sha256"] = {name: _sha256(ROOT / name) for name in SOURCE_PATHS}
    readme = [
        "# Spatially varying rational SU(3) Y stencil primitive DAG", "",
        "This diagnostic expands the previously atomic Y callback on a periodic 4^3 CPU fixture with spatially varying, exactly rational complex SU(3) links and nonconstant rational coefficients. Each link is `diag(i,-i,1)` times the product of three real SU(2) rotations acting in all color planes, with rational cosine/sine 3/5 and +/-4/5; this creates dense color mixing while preserving exact unitarity and determinant one. It follows the repository's `kernels.apply_kernel` arithmetic order and compares the callback with `_matrix_free_y` byte-for-byte for two independently seeded normal RHS inputs. This is a source-level CPU replay, not production-device evidence.", "",
        "![Propagated primitive Y residuals](y_stencil_primitives.png)", "",
        "The bars are exact-dyadic L2 norms of each primitive's local residual after propagation through all later exact rational maps; the final red bar is the full residual against the exact sparse Y operator. Counts above bars give source primitive nodes. Periodic shifts are exact permutations. Link matmuls use the site-specific exact Fraction color matrices; coefficient maps use the exact rational a/b fields. The trace follows six direction contributions, multiplication by `5I`, addition, and division by 12. The named input is not merged with the `5I` scaling node in the plotted categories. Exact-zero shift contributions are labeled `exact 0` rather than given a fake log-axis bar.", "",
        f"The primary trace contains `{summary['accounting']['observed_internal_nodes_including_input']}` rows including the input; it records `{summary['accounting']['field_shift_nodes']}` field shifts, `{summary['accounting']['link_matmul_nodes']}` link matmuls and `{summary['accounting']['coefficient_multiply_nodes']}` coefficient products. Primary RHS residual upper bound is `{summary['residual_norm_upper']}`; independent RHS seed `{summary['rhs_crosscheck']['seed']}` also byte-matches both paths and closes with exact remainder squared `{summary['rhs_crosscheck']['exact_target_residual_closure_remainder_squared']}`. Missing-final-stage, reordered-row and mutated-operator-hash negative controls are rejected on both RHS.", "",
        "Text flow: `named RHS initializes K with I -> periodic field shifts -> spatially varying SU(3) forward/backward matmuls -> nonconstant rational a/b coefficient products -> forward/backward accumulation in source order -> add 5I -> divide 12 -> exact rational Y target -> propagate each pointwise dyadic residual -> grouped vectors close componentwise`.", "",
        "The fixture uses two RHS inputs, spatially varying dense complex SU(3) links, and rational coefficients; all observed complex128 values are converted after execution to exact dyadic Fractions. It exercises backward complex conjugation and color mixing, but it does not provide an ensemble of production links, outward rounding, a uniform operator norm, GPU/MPI receipt, dynamic-range guarantee, or conversion to bounded block-risk units. Production status remains `NOT_READY/UNCERTIFIED`; `physical_score=null`.", "",
    ]
    (output / "README.md").write_text("\n".join(readme), encoding="utf-8")
    (output / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8",
    )
    artifacts = {name: _sha256(output / name) for name in ARTIFACTS}
    (output / "SHA256SUMS").write_text(
        "".join(f"{digest}  {name}\n" for name, digest in artifacts.items()), encoding="utf-8",
    )
    summary["artifact_sha256"] = artifacts
    return summary


def main() -> int:
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    result = run(args.output)
    print(json.dumps({
        "output": str(args.output),
        "nodes": result["accounting"]["observed_internal_nodes_including_input"],
        "residual_norm_upper": result["residual_norm_upper"],
        "closure_remainder_squared": result["accounting"]["exact_target_residual_closure_remainder_squared"],
        "negative_controls": result["negative_controls"],
        "physical_score": None,
    }, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
